"""Single-node Intel MPI launcher embedded verbatim in the Slurm script."""
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time


def query(kind, fields, *args):
    out = subprocess.check_output(["nvidia-smi", *args, "--query-" + kind + "=" + fields,
                                   "--format=csv,noheader,nounits"], text=True, timeout=10)
    return [[v.strip() for v in row.split(",")] for row in out.splitlines() if row.strip()]


def gpu_device():
    devices = query("gpu", "index,uuid,pci.bus_id")
    visible = os.getenv("CUDA_VISIBLE_DEVICES", "").strip()
    if (visible in ("-1", "NoDevFiles") or "," in visible
            or not visible and ("SLURM_JOB_ID" in os.environ or "CUDA_VISIBLE_DEVICES" in os.environ)):
        raise RuntimeError("no CUDA device visible to the Slurm job")
    # Slurm cgroups can remap e.g. physical GPU 1 to visible device 0.
    if len(devices) != 1:
        devices = [row for row in devices if visible in row[:2]]
    if len(devices) != 1:
        raise RuntimeError("expected exactly one visible GPU")
    _, uuid, pci = devices[0]
    return uuid, pci.lower()[-12:]


def pinned_cpus(allowed, ranks, local):
    if len(allowed) < ranks:
        raise RuntimeError("MPI ranks exceed CPUs in the job cpuset")
    return sorted(allowed, key=lambda cpu: (cpu not in local, cpu))[:ranks]


def monitor(uuid, receipt):
    for pid, memory in query("compute-apps", "pid,used_gpu_memory", "-i", uuid):
        proc = Path("/proc") / pid
        try:
            if (not proc.joinpath("cwd").samefile(".") or
                    proc.joinpath("comm").read_text().strip() != "siesta"):
                continue
            if "SLURM_JOB_ID" in os.environ:
                job = ("SLURM_JOB_ID=" + os.environ["SLURM_JOB_ID"]).encode()
                if job not in proc.joinpath("environ").read_bytes().split(b"\0"):
                    continue
        except OSError:
            continue
        if memory.isdigit() and int(memory) > 0:
            receipt["gpu_pid"] = int(pid)
            receipt["gpu_mib"] = max(receipt["gpu_mib"], int(memory))
            util = query("gpu", "utilization.gpu", "-i", uuid)[0][0]
            if util.isdigit():
                receipt["gpu_util"] = max(receipt["gpu_util"], int(util))
            break


def main():
    solver, bind, ranks, *cmd = sys.argv[1:]
    ranks = int(ranks)
    if int(os.getenv("SLURM_NTASKS", ranks)) != ranks:
        raise RuntimeError("Slurm task count differs from the prepared stage")
    gpu = solver == "elpa-gpu"
    receipt = dict(solver=solver, ranks=ranks, gpu=gpu, gpu_mib=0, gpu_util=0)
    local = set()
    if gpu:
        uuid, pci = gpu_device()
        receipt["gpu_uuid"] = uuid
        if bind == "gpu-local":
            node = Path("/sys/bus/pci/devices") / pci / "numa_node"
            if node.is_file():
                numa = int(node.read_text())
                receipt["gpu_numa"] = numa
                local = {int(p.name[3:]) for p in Path(f"/sys/devices/system/node/node{numa}").glob("cpu[0-9]*")}
    else:
        os.environ["CUDA_VISIBLE_DEVICES"] = ""
    if bind != "none":
        cpus = pinned_cpus(os.sched_getaffinity(0), ranks, local)
        receipt["cpus"] = cpus
        if bind == "gpu-local" and not set(cpus) <= local:
            print("SMJ warning: insufficient GPU-local CPUs in allocation, using allowed CPUs", flush=True)
        os.environ.update(I_MPI_PIN="1", I_MPI_PIN_RESPECT_CPUSET="1",
                          I_MPI_PIN_PROCESSOR_LIST=",".join(map(str, cpus)),
                          MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    if solver == "native":
        os.execvp(cmd[0], cmd)
    old = set(Path.cwd().glob("fdf*.log"))
    algo = "Divide-and-Conquer" if solver == "dc" else "ELPA-2stage"
    with subprocess.Popen(cmd) as proc:
        try:
            while gpu and proc.poll() is None and not receipt["gpu_util"]:
                # Fail as soon as a flushed FDF echo confirms an unintended fallback.
                for current in set(Path.cwd().glob("fdf*.log")) - old:
                    echo = current.read_text(errors="replace")
                    if re.search(r"(?im)^Diag\.ELPA\.GPU\s+F\b|^Diag\.Algorithm\s+"
                                 r"(?!ELPA-2stage\b)\S+\s", echo):
                        raise RuntimeError("GPU request fell back to another solver")
                monitor(uuid, receipt)
                if not receipt["gpu_util"]:
                    time.sleep(0.5)
            if proc.wait():
                raise SystemExit(proc.returncode)
        except Exception:
            if proc.poll() is None:
                proc.terminate()
            raise
    logs = set(Path.cwd().glob("fdf*.log")) - old
    if len(logs) != 1:
        raise RuntimeError("missing or ambiguous fresh SIESTA FDF echo")
    echo = logs.pop().read_text(errors="replace")
    if (not re.search(r"(?im)^Diag\.Algorithm\s+" + algo + r"(?:\s|$)", echo) or
            not re.search(r"(?im)^Diag\.ELPA\.GPU\s+" + ("T" if gpu else "F") + r"\b", echo)):
        raise RuntimeError("SIESTA effective solver or GPU switch differs from input")
    if gpu and not receipt["gpu_util"]:
        raise RuntimeError("no GPU activity observed for this job's SIESTA processes")
    receipt["algorithm"] = "D&C" if solver == "dc" else algo
    print("SMJ_RUNTIME " + json.dumps(receipt, sort_keys=True))


if __name__ == "__main__":
    main()
