"""Read collected, zero-bias spectra without constructing a runner or re-collecting."""
from __future__ import annotations

from dataclasses import dataclass
import math
import os
from pathlib import Path, PureWindowsPath

import numpy as np

from .analysis import te_header
from .errors import DependencyMissing, StageError
from .junction.landauer import energy_order, read_te_channels, sort_by_energy
from .provenance import canonical_json, load_run_spec, sha256_text
from .siesta.io import read_json, sha
from .spin import SpinState
from .state import RunState, electronic_stages

NEGATIVE_TOLERANCE = 1e-12


class InputError(ValueError):
    def __init__(self, code, message):
        super().__init__(message)
        self.code = code


def checked_config(spec):
    """Check the immutable snapshot, not a config reconstructed with today's defaults."""
    config = spec.get("config", {})
    if "config_sha256" in spec and spec["config_sha256"] != sha256_text(canonical_json(config)):
        raise InputError("hash_mismatch", "run_spec.json 的 config 与 config_sha256 不符")
    return config


def verify_files(root, files):
    for item in files:
        path = (root / item["path"]).resolve()
        if not path.is_relative_to(root) or not path.is_file() or sha(path) != item["sha256"]:
            raise InputError("hash_mismatch", f"hash_mismatch: {path} 与记录不符，请重新核对并导出")


def verify_inputs(parameters, sources):
    for key in ("manifest", "response", "checks"):
        if key in parameters and sha(parameters[key]) != parameters[key + "_sha256"]:
            raise InputError("hash_mismatch", f"hash_mismatch: {parameters[key]} 在读取期间发生变化")
    for s in sources:
        if s.get("run_dir") and not s.get("binding_error"):
            verify_files(Path(s["run_dir"]), s["files"])


@dataclass
class KData:
    channels: list[np.ndarray]  # one (k, energy) array per spin
    coordinates: list[list[float]]
    weights: list[float]


@dataclass
class Spectrum:
    energy_eV: np.ndarray
    channels: np.ndarray  # (energy, physical spin columns); never duplicate a single column
    source: dict
    scf: dict | None
    k_data: KData | None = None
    original_indices: list[int] | None = None  # sorted -> original numeric data row, zero-based

    def signals(self):
        """The same per-spin convention for response and spectral measurements."""
        signals = {"total": self.channels.mean(axis=1)}
        if self.channels.shape[1] == 2:
            signals.update(up=self.channels[:, 0], down=self.channels[:, 1])
        return signals


def _digest(mapping, name):
    """Receipts may have basename, POSIX or Windows keys, including old absolute paths."""
    matches = [v for k, v in mapping.items() if PureWindowsPath(k).name == name]
    if len(matches) > 1:
        raise InputError("hash_mismatch", f"{name} 有多个同名摘要，无法唯一绑定")
    return matches[0] if matches else None


def _same(values, label):
    known = [v for v in values if v is not None]
    if known and any(v != known[0] for v in known[1:]):
        raise InputError("identity_conflict", f"{label} 在采集记录之间不一致")
    return known[0] if known else None


def _tbtrans(path, meta, result, transport):
    spin = _same([meta["spin"], result.get("spin"), transport.results.get("spin")], "spin")
    labels = {"unpolarized": ["T_per_spin"], "collinear": ["T_up", "T_down"]}
    if spin not in labels:
        raise ValueError(f"spectrum.json: 未支持的 spin={spin!r}")
    columns = ["E_minus_EF_eV", *labels[spin]]
    with path.open(encoding="utf-8-sig") as stream:
        header = stream.readline().strip().removeprefix("#").split()
        if meta["columns"] != columns or header != columns:
            raise ValueError(f"transmission.tsv、spectrum.json 与 spin 应一致：{columns}")
        table = np.loadtxt(stream, ndmin=2)
    if table.shape[1] != len(columns) or meta.get("transmission_unit", "dimensionless") != "dimensionless":
        raise ValueError("transmission.tsv: 自旋列数或透射单位不符")
    if "channel_L0" in result and len(result["channel_L0"]) != len(columns) - 1:
        raise ValueError("results.json.channel_L0 与 spin 不符")
    ef = _same([meta.get("fermi_eV"), result.get("fermi_eV")], "fermi_eV")
    if ef is not None and not math.isfinite(ef):
        raise ValueError("spectrum.json: fermi_eV 非有限")
    if "sources" in meta:
        if len(meta["sources"]) != len(columns) - 1:
            raise ValueError("spectrum.json.sources 与自旋通道数不符")
        for item in meta["sources"]:
            mu = np.asarray(item["chemical_potentials_relative_eV"], dtype=float)
            if mu.shape != (2,) or not np.allclose(mu, 0., rtol=0, atol=1e-8):
                raise ValueError("spectrum.json: 只支持两端平衡零偏压谱")
    return table[:, 0], table[:, 1:]


def _aitranss(path, result, transport):
    rows, count = read_te_channels(path)
    if te_header(path).get("bias_V", 0.) != 0.:
        raise ValueError("TE.dat: 只支持零偏压谱")
    observed = transport.results.get("aitranss_te", transport.results)
    spin = result.get("spin") or {}
    if count == 1 and (observed.get("single_channel_allowed") or result.get("spin_polarized")):
        raise InputError("missing_spin_channel", "旧开壳层记录仅保留一列，不能按自旋简并处理")
    _same([count, observed.get("transmission_channels"), spin.get("channels")], "TE.dat 自旋通道数")
    order = energy_order(rows)
    indices = None
    if order != "ascending":
        rows = sort_by_energy((*row, i) for i, row in enumerate(rows))
        indices = [row[-1] for row in rows]
    data = np.asarray(rows)
    return data[:, 1], data[:, 2:2 + count], order, indices


class Archive:
    """Keep the source and successfully read receipts even if a later check fails."""

    def __init__(self, root):
        self.root = Path(root).resolve()
        self.info = dict(run_dir=str(self.root), backend=None, job_id=None, protocol_sha256=None,
                         geometry_sha256=None, molecule_sha256=None, spectrum_sha256=None,
                         metadata_sha256=None, results_sha256=None, run_spec_sha256=None,
                         files=[], chain_status="unknown", check_flags=[],
                         original_verdict=None, verdict_source=None, temperature_K=None,
                         hash_status="unverified", missing_digests=[], duplicate_of=None)

    @property
    def source_id(self):
        key = [self.info["backend"], os.path.normcase(str(self.root)), self.info["job_id"]]
        return sha256_text(canonical_json(key))

    def _record(self, relative, *expected):
        path = self.root / relative
        if not path.resolve().is_relative_to(self.root):
            raise ValueError(f"{relative} 指向运行目录外的文件")
        actual = sha(path)
        self.info["files"].append(dict(path=relative, sha256=actual))
        if any(value is not None and value != actual for value in expected):
            self.info["hash_status"] = "hash_mismatch"
            raise InputError("hash_mismatch", f"{relative} 与归档摘要不符，请核对同一次采集的文件")
        if None in expected:
            self.info["missing_digests"].append(relative)
        return actual

    def record_file(self, relative, *receipts):
        """Bind a local artifact to all available stage receipts, including legacy keys."""
        name = Path(relative).name
        digests = [_digest(mapping, name) for mapping in receipts]
        known = [value for value in digests if value is not None]
        return self._record(relative, *(known or ([None] if receipts else [])))

    def _verdict(self, result, stage, name):
        # A saved report is historical context, not a way to override results.json.
        original = _same([result.get("physical_verdict"), result.get("physics_verdict")], "原判定")
        if original is not None:
            self.info.update(original_verdict=original, verdict_source="junction_analyze/results.json")
        elif (self.root / "manifest.json").is_file():
            self._record("manifest.json")
            man = read_json(self.root / "manifest.json")
            stages = man.get("stages", {})
            saved = (man.get("verdict") or {}).get("physics_verdict")
            self.info["manifest_verdict"] = saved
            provenance = man.get("provenance") or {}
            for key in ("run_spec_sha256", "protocol_sha256"):
                if provenance.get(key) is not None and provenance[key] != self.info[key]:
                    return
            job = stages.get(stage, {}).get("job_id")
            if job is not None and str(job) != self.info["job_id"]:
                return
            for key, file, digest in ((stage, name, self.info["spectrum_sha256"]),
                                      ("junction_analyze", "results.json", self.info["results_sha256"])):
                files = stages.get(key, {}).get("files", [])
                if [f.get("sha256") for f in files if f.get("name") == file] != [digest]:
                    return  # Unbound verdict: never assign it to the current calculation.
            if saved is not None:
                self.info.update(original_verdict=saved, verdict_source="manifest.json")

    def _upstream(self, state, meta, result):
        """Only consult present geometry/SCF artifacts. A partial chain stays partial."""
        tb = state.backend == "transiesta"
        stage, name = (("siesta_junction_relax", "final_geometry.json") if tb
                       else ("aims_scf", "geometry.in"))
        record = state.stage(stage)
        relative = f"{stage}/{name}"
        if record.status == "collected" and (self.root / relative).is_file():
            digest = _digest(record.outputs_sha256 if tb else record.inputs_sha256, name)
            upstream = [d.get("upstream_sha256", {}).get(relative) for d in (meta, result)] if tb else []
            self.info["geometry_sha256"] = self._record(relative, digest, *upstream)
        if tb:
            scf = state.stage("transiesta_scf")
            relative = "transiesta_scf/scf.json"
            if scf.status == "collected" and (self.root / relative).is_file():
                digest = _digest(scf.outputs_sha256, "scf.json")
                upstream = [d.get("upstream_sha256", {}).get(relative) for d in (meta, result)]
                self._record(relative, digest, *upstream)
                data = read_json(self.root / relative)
                if digest and data.get("open_boundary_converged") is True:
                    return data
        return None

    def _load_k(self, spectrum, transport, analysis, meta, result):
        """Only use the raw files named by the collected run, not neighbouring runs."""
        from .siesta.spectrum import _raw_files, read_spectra

        if not meta:
            raise InputError("k_data_unavailable", "有限簇谱没有横向 k 分解")
        saved = meta.get("sources", [])
        files = meta.get("files", {})
        paths = []
        for index, standard in enumerate(_raw_files(meta["spin"])):
            average = standard[:-3] + ".AV.nc"
            name = saved[index].get("filename") if saved else None
            if name is None:
                name = average if _digest(files, average) and not _digest(files, standard) else standard
            if name not in (standard, average):
                raise ValueError(f"spectrum.json 自旋文件应为 {standard} 或 {average}")
            relative = f"tbtrans_te/{name}"
            path = self.root / relative
            if not path.is_file():
                raise InputError("k_data_unavailable", f"未保留原始逐 k 文件：{relative}")
            receipts = [_digest(record, name) for record in (
                transport.outputs_sha256, analysis.inputs_sha256, files, result.get("source_files", {}))]
            known = [value for value in receipts if value is not None]
            if not known:
                raise InputError("k_data_unavailable", f"{relative} 无归档摘要，不能绑定到当前谱")
            self._record(relative, *known)
            paths.append(path)

        energy, averaged, sources, raw = read_spectra(paths, meta["spin"])
        if (energy.shape != spectrum.energy_eV.shape
                or not np.allclose(energy, spectrum.energy_eV, rtol=0, atol=1e-9)
                or not np.allclose(averaged, spectrum.channels, rtol=1e-8, atol=1e-12)):
            raise ValueError("NetCDF 能量轴或逐 k 加权结果与 transmission.tsv 不符")
        for original, observed in zip(saved, sources):
            for key in ("k_points", "k_weights", "k_aggregation", "raw_energy_unit"):
                if key in original and original[key] != observed[key]:
                    raise ValueError(f"NetCDF 与 spectrum.json 的 {key} 不符")
        if raw is None:
            raise InputError("k_data_unavailable", "仅保留了已平均的 .AV.nc，不能恢复逐 k 数据")
        return KData(raw, sources[0]["k_points"], sources[0]["k_weights"])

    def load(self, *, k_resolved=False):
        source = self.info
        self._record("state.json")
        state = RunState.load(self.root / "state.json")
        stages = electronic_stages(state.backend)
        stage = stages[-2]
        tb = state.backend == "transiesta"
        transport, analysis = state.stage(stage), state.stage("junction_analyze")
        collected = [k for k in stages if state.status(k) == "collected"]
        job = transport.job_id
        if job is not None and type(job) not in (str, int):
            raise ValueError(f"{stage}.job_id 不是有效作业号")
        source.update(backend=state.backend, job_id=str(job) if job is not None else None,
                      collected_stages=collected,
                      chain_status="all_collected" if len(collected) == len(stages) else "partial")
        source["source_id"] = self.source_id
        spec = {}
        if (self.root / "run_spec.json").is_file():
            source["run_spec_sha256"] = self._record("run_spec.json")
            spec = load_run_spec(self.root)
            if spec is None:
                raise ValueError("run_spec.json 无法解析")
        config = checked_config(spec)
        protocol = _same([spec.get("protocol_sha256"), transport.protocol_sha256,
                          analysis.protocol_sha256], "protocol_sha256")
        molecule = spec.get("molecule", {}).get("sha256")
        if any(v is not None and not isinstance(v, str) for v in (protocol, molecule)):
            raise ValueError("协议或分子摘要应为字符串")
        source.update(protocol_sha256=protocol, molecule_sha256=molecule)
        missing = [k for k in (stage, "junction_analyze") if k not in collected]
        if missing:
            raise InputError("not_collected", f"缺少已采集阶段：{', '.join(missing)}")
        name = "transmission.tsv" if tb else "TE.dat"
        relative = f"{stage}/{name}"
        source["spectrum_file"] = relative
        path = self.root / relative
        result_path = "junction_analyze/results.json"
        source["results_sha256"] = self._record(result_path, _digest(analysis.outputs_sha256, "results.json"))
        result = read_json(self.root / result_path)
        _same([state.backend, config.get("transport", {}).get("backend"), result.get("backend")], "backend")
        temperature = result.get("temperature_K")
        if type(temperature) not in (int, float) or not math.isfinite(temperature) or temperature < 0:
            raise ValueError("results.json.temperature_K 必须是有限非负温度")
        source["temperature_K"] = temperature
        meta = {}
        receipts = [_digest(transport.outputs_sha256, name), _digest(analysis.inputs_sha256, name)]
        if tb:
            key = "spectrum.json"
            source["metadata_sha256"] = self._record(
                f"{stage}/{key}", _digest(transport.outputs_sha256, key),
                _digest(analysis.inputs_sha256, key), result.get("spectrum_sha256"))
            meta = read_json(path.with_name(key))
            receipts.extend([_digest(meta.get("files", {}), name),
                             _digest(result.get("source_files", {}), name)])
        source["spectrum_sha256"] = self._record(relative, *receipts)
        self._verdict(result, stage, name)
        scf = self._upstream(state, meta, result)
        if tb:
            _same([config.get("siesta", {}).get("spin"), meta.get("spin"), (scf or {}).get("spin")],
                  "siesta.spin")
            energy, channels = _tbtrans(path, meta, result, transport)
            order, indices = "ascending", None
            grid = path.with_name("energies.dat")
            if grid.is_file():
                recorded = _digest(transport.inputs_sha256, grid.name)
                self._record(f"{stage}/{grid.name}", recorded)
                expected = np.loadtxt(grid, ndmin=2)[:, 0]
                if energy.shape != expected.shape or not np.allclose(energy, expected, rtol=1e-6, atol=1e-8):
                    raise ValueError("transmission.tsv 能量轴与 energies.dat 不符")
        else:
            energy, channels, order, indices = _aitranss(path, result, transport)
        if (len(energy) < 2 or not np.isfinite(energy).all() or not np.isfinite(channels).all()
                or not (np.diff(energy) > 0).all()):
            raise ValueError(f"{name}: 需要至少两个互异的升序能点和有限透射值")
        _same([len(energy), result.get("points"), transport.results.get(stage, transport.results).get("points")],
              "谱能点数")
        mol = config.get("molecule", {})
        spin = SpinState(int(mol.get("multiplicity", 1)), 0, broken_symmetry=mol.get("broken_symmetry", False))
        if spin.open_shell and channels.shape[1] != 2:
            raise InputError("missing_spin_channel", f"{name}: 开壳层缺少第二列自旋透射")
        if np.any(channels < -NEGATIVE_TOLERANCE):
            raise ValueError(f"{name}: 负透射超出容差 {NEGATIVE_TOLERANCE:g}")
        if energy[0] > 0 or energy[-1] < 0:
            raise InputError("ef_out_of_range", f"{name}: 能量轴未覆盖 E_F，不能外推")
        source.update(input_energy_order=order, points=len(energy), channel_count=channels.shape[1],
                      spin_convention="per_spin_degenerate" if channels.shape[1] == 1 else "up_down",
                      energy_reference="E-E_F [eV]", clipped_count=int(np.count_nonzero(channels < 0)),
                      hash_status="unverified" if source["missing_digests"] else "verified")
        spectrum = Spectrum(energy, np.maximum(channels, 0.), source, scf, original_indices=indices)
        if k_resolved:
            try:
                spectrum.k_data = self._load_k(spectrum, transport, analysis, meta, result)
                source.update(k_status="ok", k_count=len(spectrum.k_data.weights))
            except InputError as exc:
                if exc.code != "k_data_unavailable":
                    source["k_status"] = "invalid"
                    raise
                source.update(k_status="unavailable", k_reason=str(exc))
            except DependencyMissing as exc:
                source.update(k_status="unavailable", k_reason=str(exc))
            except (StageError, ValueError, OSError) as exc:
                source.update(k_status="invalid", k_reason=str(exc))
        return spectrum


def load_spectrum(run_dir):
    """Read one explicitly selected run. No raw NetCDF is needed for the normalized TSV."""
    return Archive(run_dir).load()
