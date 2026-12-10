"""C9：文献锚点双列。

钉子：计算侧与实验侧**必须同时出现**；`comparable=False` 的同名近邻只列不比；
比值用 ``×`` 而不是百分比。
"""

from __future__ import annotations

import json

import pytest

from smj import benchmarks
from smj.cli import main
from smj.errors import SmjError


def test_two_columns_present_for_known_family():
    payload = benchmarks.compare(0.2789, 'bdt')
    assert payload['computational'] and payload['experimental']
    methods = " ".join(row['method'] for row in payload['computational'])
    assert 'PBE' in methods and 'GW' in methods
    assert any('Xiao' in row['label'] for row in payload['experimental'])


def test_ratio_uses_own_computation():
    payload = benchmarks.compare(0.24, 'bdt')
    strange = next(row for row in payload['computational'] if row['id'] == 'strange2008-pbe')
    assert strange['ratio'] == pytest.approx(1.0)
    assert strange['deviation'] == pytest.approx(0.0)

    payload = benchmarks.compare(0.48, 'bdt')
    strange = next(row for row in payload['computational'] if row['id'] == 'strange2008-pbe')
    assert strange['ratio'] == pytest.approx(2.0)
    assert strange['deviation'] == pytest.approx(1.0)


def test_same_name_different_system_gets_no_ratio():
    """Miao 2022 的 "2CN" 与本仓 2cn 不是同一体系：只列不比。"""
    payload = benchmarks.compare(1.32e-3, '2cn')
    miao = next(row for row in payload['experimental'] if 'Miao' in row['label'])
    assert miao['comparable'] is False
    assert miao['ratio'] is None
    assert '体系不同' in miao['caveat']


def test_every_experiment_carries_a_source_and_conditions():
    for row in benchmarks.EXPERIMENTS:
        assert row['source'], row['label']
        assert row['conditions'], row['label']


def test_comparable_rows_all_carry_a_doi():
    """能算比值的实验行必须有 DOI——没有 DOI 的只许出现在 comparable=False。"""
    for row in benchmarks.EXPERIMENTS:
        if row['comparable']:
            assert row['doi'], row['label']


def test_unknown_family_is_rejected():
    with pytest.raises(SmjError):
        benchmarks.compare(0.1, 'not-a-family')


def test_non_positive_conductance_is_rejected():
    with pytest.raises(SmjError):
        benchmarks.compare(0.0, 'bdt')


def test_render_shows_both_columns_and_times_sign():
    text = benchmarks.render(benchmarks.compare(0.2789, 'bdt'))
    assert '计算侧' in text and '实验侧' in text
    assert '×' in text
    assert '%' not in text.split('### 实验侧')[1].split('###')[0]


def test_anchors_without_run_have_no_ratios():
    payload = benchmarks.anchors('bdt')
    assert payload['value'] is None
    assert all(row['ratio'] is None for row in payload['computational'])


def test_cli_json_roundtrip(workdir, capsys):
    code = main(['benchmark', '--family', 'bdt', '--json'])
    assert code == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload['schema'] == benchmarks.SCHEMA
    assert payload['family'] == 'bdt'


def test_cli_rejects_unknown_family(capsys):
    code = main(['benchmark', '--family', 'nope', '--json'])
    assert code == 1
    assert '未知家族' in capsys.readouterr().err


def test_cli_run_infers_family(workdir, capsys):
    """没有 --family 时用 run 目录名推断家族。"""
    run = workdir / "bdt"
    (run / "aitranss_te").mkdir(parents=True)
    lines = ["# bias = 0.000000 V efermi = 0.0 H"]
    lines += ["%.10f %.10f %.10e" % (i * 0.0002, -0.5 + i * 0.005, 0.5)
              for i in range(201)]
    (run / "aitranss_te" / "TE.dat").write_text("\n".join(lines) + "\n", encoding="utf-8")
    code = main(['benchmark', str(run)])
    assert code == 0
    out = capsys.readouterr().out
    assert '家族 `bdt`' in out
