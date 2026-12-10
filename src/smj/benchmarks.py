"""文献锚点表：机器可读的"计算 vs 实验"双列（C9）。

为什么要有这张表
----------------
一条算例的 G/G0 单独看没有意义：BDT 对 Strange 2008 的 PBE 0.24 是 +16%
（好），对实验 0.011–0.020 是 14–25×（差）。只报一列必然误导，所以这里的输出
**永远两列并排**，且比值一律用 ``×`` 而不是百分比——25× 写成 2500% 读起来像
另一个量。

数据来源
--------
``docs/benchmark-research-computational.md`` 的 Table 1（12 行）与
``docs/benchmark-research-experimental.md`` 的 Table 1（9 行）。**本模块只搬数，
不重新推导**；类型化的字段是 ``compute_rows()`` 的核心约束——
``EXPERIMENTS`` 里每一行都必须带 ``source`` 与 ``conditions``，没有来源的实验值
不许进表（否则就成了"听说"）。

同名不等于同体系
----------------
两处已经踩过的坑，写进 ``caveat`` 字段并强制在输出里显示：

* smj 的 ``2cn`` 是**二腈**（SMe/N 端），Miao 2022 的 "2CN" 是**亚胺桥连 +
  硫醚锚定**的实验体系，名字像、体系不同；计算侧可比的是 Markussen 2013 的
  BDCN（腈基锚定，8.4e-5 G0）。
* 实验侧的 "2,6-azulene（thiochroman 锚定）" 与 smj 的薁-1,3-二硫醇在异构体与
  锚定化学上都不一样，只能当量级参考，不能当锚点。

这两条都标 ``comparable=False``，输出里单列"不可直接对标"，不做比值。
"""

from __future__ import annotations

import json
from pathlib import Path

from .errors import SmjError

SCHEMA = "smj.benchmark-anchors.v1"

#: 退相干/可比性标记
COMPARABLE = "comparable"
CAVEAT = "caveat"

#: 计算侧文献锚点（docs/benchmark-research-computational.md Table 1）。
#: ``value`` 是原文代表性数值，``value_low``/``value_high`` 是原文给的区间
#: （没有区间时与 ``value`` 相同）。``ratio`` 是原文自己给的"计算/实验"倍数标注，
#: 用于核对本模块算出的比值没跑偏。
COMPUTATIONAL: tuple[dict, ...] = (
    {'id': 'strange2008-pbe', 'family': 'bdt',
     'method': 'PBE / SIESTA DZP（4×4 k∥）', 'value': 0.24, 'value_low': 0.24, 'value_high': 0.24,
     'exp_value': 0.011, 'ratio_note': '22',
     'source': 'Strange et al. 2008, J. Chem. Phys. 128, 114714', 'doi': '10.1063/1.2839275',
     'locator': 'Sec. VI, Fig. 6(b)',
     'note': 'Γ-only 0.37；SZ 明显偏低。硫醇盐、fcc hollow、d(Au–S)=2.45 Å',
     'comparable': True},
    {'id': 'strange2008-pbe-gamma', 'family': 'bdt',
     'method': 'PBE / SIESTA DZP（Γ-only k∥）', 'value': 0.37, 'value_low': 0.37, 'value_high': 0.37,
     'exp_value': 0.011, 'ratio_note': '34',
     'source': 'Strange et al. 2008, J. Chem. Phys. 128, 114714', 'doi': '10.1063/1.2839275',
     'locator': 'Sec. VI, Fig. 6(b)',
     'note': '同一体系的 Γ-only 变体，用来量 k 点影响（与 4×4 差约 50%）',
     'comparable': True},
    {'id': 'strange2011-gw', 'family': 'bdt',
     'method': '自洽 GW / GPAW', 'value': 0.83, 'value_low': 0.83, 'value_high': 0.83,
     'exp_value': 0.011, 'ratio_note': '75',
     'source': 'Strange et al. 2011, Phys. Rev. B 83, 115108', 'doi': '10.1103/PhysRevB.83.115108',
     'locator': 'Table 2, Sec. III.3',
     'note': 'GW 反而更差：裸硫醇盐共振钉在 E_F 附近。同文 DFT-PBE 0.28',
     'comparable': True},
    {'id': 'toher2008-lda', 'family': 'bdt',
     'method': 'LDA / SIESTA + SMEAGOL（hollow）', 'value': 0.23, 'value_low': 0.23, 'value_high': 0.23,
     'exp_value': 0.011, 'ratio_note': '21',
     'source': 'Toher & Sanvito 2008, Phys. Rev. B 77, 155402', 'doi': '10.1103/PhysRevB.77.155402',
     'locator': 'Sec. III.1–III.3, Fig. 5/9',
     'note': 'ASIC 同体系 0.06；bridge LDA 0.10',
     'comparable': True},
    {'id': 'strange2011-gw-tip', 'family': 'bdt',
     'method': '自洽 GW / GPAW（H 饱和 + Au 尖端）', 'value': 0.010, 'value_low': 0.010, 'value_high': 0.010,
     'exp_value': 0.011, 'ratio_note': '0.9',
     'source': 'Strange et al. 2011, Phys. Rev. B 83, 115108', 'doi': '10.1103/PhysRevB.83.115108',
     'locator': 'Table 2, Sec. III.7',
     'note': '锚定化学比泛函更关键：同文裸硫醇盐 GW 0.83，加 H 饱和 + 尖端降到 0.010',
     'comparable': True},
    {'id': 'quek2007-pbe', 'family': 'bda',
     'method': 'PBE / SIESTA（胺 atop 欠配位 Au）', 'value': 0.046, 'value_low': 0.032, 'value_high': 0.062,
     'exp_value': 0.0064, 'ratio_note': '7',
     'source': 'Quek et al. 2007, Nano Lett. 7, 3477–3482', 'doi': '10.1021/nl072058i',
     'locator': 'Fig. 4(a), 摘要', 'note': '15 个几何平均；HOMO 共振 −1.27…−0.94 eV',
     'comparable': True},
    {'id': 'strange2011-gw-bda', 'family': 'bda',
     'method': '自洽 GW / GPAW（Au 尖端）', 'value': 0.0042, 'value_low': 0.0042, 'value_high': 0.0042,
     'exp_value': 0.0064, 'ratio_note': '0.66',
     'source': 'Strange et al. 2011, Phys. Rev. B 83, 115108', 'doi': '10.1103/PhysRevB.83.115108',
     'locator': 'Table 2', 'note': '同文 DFT 0.021；GW 比 DFT 低 5×',
     'comparable': True},
    {'id': 'markussen2013-bda', 'family': 'bda',
     'method': 'PBE + DFT+Σ（Σ_GP + 镜像电荷）', 'value': 5.7e-3, 'value_low': 2.9e-3, 'value_high': 5.7e-3,
     'exp_value': 6.4e-3, 'ratio_note': '0.89',
     'source': 'Markussen et al. 2013, Phys. Status Solidi B 250, 2394–2402',
     'doi': '10.1002/pssb.201349217', 'locator': 'Table 2',
     'note': '像面 ±1 Å 为不确定度；DFT-PBE 24×10⁻³ 与 Quek 46×10⁻³ 的差来自接触 motif',
     'comparable': True},
    {'id': 'markussen2013-bdcn', 'family': '2cn',
     'method': 'PBE / GPAW（腈基锚定）', 'value': 1.9e-2, 'value_low': 1.9e-2, 'value_high': 1.9e-2,
     'exp_value': 8.4e-5, 'ratio_note': '226',
     'source': 'Markussen et al. 2013, Phys. Status Solidi B 250, 2394–2402',
     'doi': '10.1002/pssb.201349217', 'locator': 'Table 2, Sec. 3.2',
     'note': 'LUMO 严重低估 → 高估 >2 个数量级；同文 GW 6.3e-5、DFT+Σ 4.7e-4',
     'comparable': True},
    {'id': 'markussen2013-bdcn-gw', 'family': '2cn',
     'method': 'GW / GPAW（腈基锚定）', 'value': 6.3e-5, 'value_low': 6.3e-5, 'value_high': 6.3e-5,
     'exp_value': 8.4e-5, 'ratio_note': '0.75',
     'source': 'Markussen et al. 2013, Phys. Status Solidi B 250, 2394–2402',
     'doi': '10.1002/pssb.201349217', 'locator': 'Table 2, Sec. 3.2',
     'note': '同体系 GW 与实验同量级', 'comparable': True},
    {'id': 'darancet2012-bp', 'family': 'bpy',
     'method': 'PBE / SIESTA DZP（吡啶锚）', 'value': 5.8e-3, 'value_low': 2.2e-3, 'value_high': 9.4e-3,
     'exp_value': 6.0e-4, 'ratio_note': '3.7–15.7',
     'source': 'Darancet et al. 2012, Nano Lett. 12, 6250–6254', 'doi': '10.1021/nl3033137',
     'locator': 'Table 1, Fig. 1', 'note': 'DFT+Σ 同体系 1.5e-4–2.8e-4（0.25–0.47×）',
     'comparable': True},
    {'id': 'darancet2012-hda', 'family': 'hda',
     'method': 'PBE / SIESTA DZP（二胺，烷烃）', 'value': 5.25e-4, 'value_low': 5.1e-4, 'value_high': 5.4e-4,
     'exp_value': 1.2e-4, 'ratio_note': '4.3–4.5',
     'source': 'Darancet et al. 2012, Nano Lett. 12, 6250–6254', 'doi': '10.1021/nl3033137',
     'locator': 'Table 1', 'note': '烷烃无低能共振，DFT 误差仅 4×；与 BDT/BDA 的方向不同',
     'comparable': True},
    {'id': 'bilan2012-c60', 'family': 'c60',
     'method': 'BP86 / TURBOMOLE def-SVP（有限团簇 NEGF）', 'value': 1.85, 'value_low': 0.55, 'value_high': 1.85,
     'exp_value': 0.1, 'ratio_note': '18.5',
     'source': 'Bilan et al. 2012, Phys. Rev. B 85, 205403', 'doi': '10.1103/PhysRevB.85.205403',
     'locator': 'Fig. 1(b–d), Fig. 2, Sec. III',
     'note': 'hollow 1.85 / top 0.55；拉伸平台 0.07–0.2 与实验相符；无 vdW',
     'comparable': True},
    {'id': 'gulyaev2026-smeph', 'family': 'smeph',
     'method': 'PBE 透射 + PBE0/B3LYP 位移（DFT+Σ 近似）', 'value': 1.3e-2, 'value_low': 1.3e-2, 'value_high': 1.6e-2,
     'exp_value': 1.2e-2, 'ratio_note': '1.08',
     'source': 'Gulyaev et al. 2026, Nano Lett. 26, 7429–7434', 'doi': '10.1021/acs.nanolett.6c01462',
     'locator': 'Table 1, Fig. 3c',
     'note': '与 smj 同代码链（FHI-aims + AITRANSS）；硫醚锚，Au21 金字塔电极',
     'comparable': True},
)

#: 实验侧锚点（docs/benchmark-research-experimental.md Table 1 + §来源表）。
EXPERIMENTS: tuple[dict, ...] = (
    {'family': 'bdt', 'label': 'Xiao 2004（经典值）', 'value': 0.011, 'low': 0.011, 'high': 0.011,
     'scale': 'histogram 基峰，摘要级', 'source': 'Xiao, Xu & Tao 2004, Nano Lett. 4, 267',
     'doi': '10.1021/nl035000m', 'conditions': 'Au–S，真单结；室温',
     'caveat': '', 'comparable': True},
    {'family': 'bdt', 'label': 'Leary 2018（真 Au–S–Ph–S–Au）', 'value': 0.020, 'low': None, 'high': None,
     'scale': 'log(G/G0) = −1.7 ± 0.4（分布宽 ≈×2.5，非中心值误差）', 'source': 'Leary et al. 2018, J. Phys. Chem. C 122, 3211',
     'doi': '10.1021/acs.jpcc.7b11104', 'conditions': '真 Au–S–Ph–S–Au 结',
     'caveat': '与 Xiao 0.011 差 ~2×，两者都是"实验锚点"而非同一真值', 'comparable': True},
    {'family': 'bda', 'label': 'Venkataraman 2006', 'value': 0.0064, 'low': 0.0060, 'high': 0.0068,
     'scale': 'Gaussian 峰中心 ±0.0004（拟合误差，非分布宽度）',
     'source': 'Venkataraman et al. 2006, Nano Lett. 6, 458', 'doi': '10.1021/nl052373+',
     'conditions': 'Au point contacts；25 mV；>3000 traces；ambient TCB',
     'caveat': '', 'comparable': True},
    {'family': 'bpy', 'label': 'Xu & Tao 2003', 'value': 9.93e-3, 'low': 9.25e-3, 'high': 1.06e-2,
     'scale': '由 1.3 ± 0.1 MΩ 换算（±7.7%）', 'source': 'Xu & Tao 2003, Science 301, 1221',
     'doi': '10.1126/science.1087481', 'conditions': 'STM-BJ，摘要级',
     'caveat': '', 'comparable': True},
    {'family': '2cn', 'label': 'Markussen 2013 引用的实验（BDCN 腈基）', 'value': 8.4e-5,
     'low': 8.4e-5, 'high': 8.4e-5, 'scale': '单值，原文未给误差',
     'source': 'Markussen et al. 2013, Phys. Status Solidi B 250, 2394–2402',
     'doi': '10.1002/pssb.201349217', 'conditions': '腈基（N≡C）锚定 Au',
     'caveat': 'smj 的 2cn 是二腈 + SMe 端；与 Miao 2022 的 "2CN"（亚胺桥 + 硫醚锚，'
               '5.3e-4 G0）**不是同一体系**，不能互换', 'comparable': True},
    {'family': '2cn', 'label': 'Miao 2022（同名但体系不同）', 'value': 5.3e-4,
     'low': 5.3e-4, 'high': 5.3e-4, 'scale': 'Gaussian 拟合，未给误差',
     'source': 'Miao et al. 2022, Nano Lett. 22, 8331', 'doi': '10.1021/acs.nanolett.2c03288', 'conditions': '亚胺桥连 + SMe 硫醚锚；ambient air TCB',
     'caveat': '名字与 smj 的 2cn 相同，体系不同（桥连基与锚定化学都不同）。仅作量级参考',
     'comparable': False},
    {'family': 'az', 'label': '2,6-azulene（thiochroman 锚）', 'value': 3.2e-4,
     'low': 3.2e-4, 'high': 3.2e-4, 'scale': 'Table 1 平均电导，未给数值误差',
     'source': 'Xia et al. 2014, Nano Lett. 14, 2941', 'doi': '10.1021/nl5010702', 'conditions': '环内硫醚 S；TCB；250 mV；5000 traces',
     'caveat': '异构体（2,6-）与锚定化学（环内硫醚）都与 smj 的薁-1,3-二硫醇不同；'
               'smj 的 az 在计算侧也没有同锚定文献锚点。只作量级参考',
     'comparable': False},
    {'family': 'hda', 'label': 'Darancet 2012 引用', 'value': 1.2e-4, 'low': 1.2e-4, 'high': 1.2e-4,
     'scale': '单值', 'source': 'Darancet et al. 2012, Nano Lett. 12, 6250',
     'doi': '10.1021/nl3033137', 'conditions': '1,6-己二胺/Au', 'caveat': '', 'comparable': True},
    {'family': 'odt', 'label': 'Xu & Tao 2003（C8 二硫醇）', 'value': 2.53e-4, 'low': 2.28e-4, 'high': 2.78e-4,
     'scale': '由 51 ± 5 MΩ 换算（±9.8%）', 'source': 'Xu & Tao 2003, Science 301, 1221',
     'doi': '10.1126/science.1087481', 'conditions': 'STM-BJ，摘要级',
     'caveat': '', 'comparable': True},
    {'family': 'c60', 'label': 'Gillemot 2013（dumbbell/Au）', 'value': 1e-2, 'low': 1e-2, 'high': 1e-2,
     'scale': '量级（~1×10⁻²）', 'source': 'Gillemot et al. 2013, Small 9, 3812', 'doi': '10.1002/smll.201300310',
     'conditions': 'C60 dumbbell/Au', 'caveat': '与 C60/Cu(100) 的 0.25 是两个不同实验',
     'comparable': True},
)


def families() -> list[str]:
    """返回在任一侧有锚点的家族（排序后）。

    取并集而不是交集：``az`` 与 ``odt`` 只有实验锚点、``smeph`` 只有计算锚点，
    都是合法家族——"只有一侧有文献"本身就是一条要报出来的事实。
    """
    return sorted({row['family'] for row in COMPUTATIONAL}
                  | {row['family'] for row in EXPERIMENTS})


def _require_family(family: str) -> str:
    known = families()
    if family not in known:
        raise SmjError(f"未知家族 {family!r}（可选：{', '.join(known)}）")
    return family


def compute_rows(family: str) -> list[dict]:
    """同锚定化学的计算侧文献值。"""
    return [dict(row) for row in COMPUTATIONAL if row['family'] == family]


def experiments(family: str) -> list[dict]:
    """实验侧文献值（含 ``comparable=False`` 的同名近邻，输出时必须标出）。"""
    return [dict(row) for row in EXPERIMENTS if row['family'] == family]


def _ratio(value: float, anchor: float) -> float | None:
    if anchor <= 0 or value <= 0:
        return None
    return value / anchor


def compare(g_over_g0: float, family: str) -> dict:
    """把一次计算的 G/G0 同时对计算侧与实验侧各列一行。

    返回 ``{'schema','family','value','computational':[...],'experimental':[...]}``。
    每个条目带 ``ratio``（本计算/文献）与 ``deviation``（ratio−1，正=高估）。
    ``comparable=False`` 的条目不给 ``ratio``——不同体系之间算比值没有意义。
    """
    _require_family(family)
    if g_over_g0 <= 0:
        raise SmjError(f"G/G0 必须为正，收到 {g_over_g0!r}")

    computed_rows = []
    for row in compute_rows(family):
        ratio = _ratio(g_over_g0, row['value']) if row['comparable'] else None
        computed_rows.append({**row, 'ratio': ratio,
                              'deviation': (ratio - 1.0) if ratio is not None else None})

    experimental_rows = []
    for row in experiments(family):
        ratio = _ratio(g_over_g0, row['value']) if row['comparable'] else None
        experimental_rows.append({**row, 'ratio': ratio,
                                  'deviation': (ratio - 1.0) if ratio is not None else None})

    return {'schema': SCHEMA, 'family': family, 'value': g_over_g0,
            'computational': computed_rows, 'experimental': experimental_rows}


def anchors(family: str) -> dict:
    """只列锚点、不带本计算（``--family`` 不给 run 时用）。"""
    _require_family(family)
    return {'schema': SCHEMA, 'family': family, 'value': None,
            'computational': [{**row, 'ratio': None, 'deviation': None}
                              for row in compute_rows(family)],
            'experimental': [{**row, 'ratio': None, 'deviation': None}
                             for row in experiments(family)]}


def _fmt_ratio(ratio: float | None) -> str:
    if ratio is None:
        return "—"
    if ratio >= 100:
        return f"×{ratio:.0f}"
    if ratio >= 10:
        return f"×{ratio:.1f}"
    if ratio <= 0.1:
        return f"×{ratio:.2g}"
    return f"×{ratio:.2f}"


def _fmt_value(row: dict, key: str = 'value', low: str = 'value_low', high: str = 'value_high') -> str:
    value = row[key]
    lo, hi = row.get(low), row.get(high)
    if lo is not None and hi is not None and lo != hi:
        return f"{value:.3g}（{lo:.2g}–{hi:.2g}）"
    return f"{value:.3g}"


def render(payload: dict) -> str:
    """双列 markdown：计算锚点与实验锚点各自成列，比值一律 ``×``。"""
    head = (f"本计算 G/G0 = {payload['value']:.4g}" if payload.get('value') is not None
            else "（未给算例，只列锚点）")
    lines = [f"## 文献锚点 · 家族 `{payload['family']}`",
             "", head, "",
             "### 计算侧（同锚定化学的文献值）", "",
             "| 方法 | 文献 G/G0 | 本计算/文献 | 文献 |", "|---|---|---|---|"]
    for row in payload['computational']:
        lines.append(f"| {row['method']} | {_fmt_value(row)} | {_fmt_ratio(row['ratio'])} | "
                     f"{row['source']} |")
    if not payload['computational']:
        lines.append("| （无） | — | — | 该家族在计算侧没有同锚定的文献锚点——这本身是一条结论 |")
    lines += ["", "### 实验侧", "",
              "| 实验 | G/G0 | 本计算/实验 | 尺度/不确定度 | 文献 |", "|---|---|---|---|---|"]
    for row in payload['experimental']:
        flag = "" if row['comparable'] else " ⚠"
        lines.append(f"| {row['label']}{flag} | {_fmt_value(row, 'value', 'low', 'high')} | "
                     f"{_fmt_ratio(row['ratio'])} | {row['scale']} | {row['source']} |")
    if not payload['experimental']:
        lines.append("| （无） | — | — | 该家族在实验侧没有锚点 | — |")
    caveats = [row for row in payload['experimental'] if row.get('caveat')]
    if caveats:
        lines += ["", "### 不可直接对标 / 需注意", ""]
        for row in caveats:
            lines.append(f"- {row['label']}：{row['caveat']}")
    return "\n".join(lines)


def to_json(payload: dict) -> str:
    return json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True)


def load_rows(path: str | Path) -> dict:
    """从外部 JSON 载入覆盖用的锚点表（字段同 ``COMPUTATIONAL``/``EXPERIMENTS``）。"""
    target = Path(path)
    if not target.is_file():
        raise SmjError(f"找不到锚点表：{target}")
    try:
        payload = json.loads(target.read_text(encoding='utf-8'))
    except json.JSONDecodeError as exc:
        raise SmjError(f"锚点表不是合法 JSON：{target}: {exc}") from exc
    if not isinstance(payload, dict) or not payload:
        raise SmjError(f"锚点表必须是非空 JSON 对象：{target}")
    return payload
