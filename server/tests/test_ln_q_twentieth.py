"""第 8 型 (ln q)^20 幂型验收（n=20 原型，规格 ln_q_twentieth）。

直接运行：python server/tests/test_ln_q_twentieth.py

说明：二十次多项式矩助手在高次 (1-x)^n 搜索下才落入非负锥（n=19 实测首个可行
组合 m=1,n=44；n=20 可行域继续向高 n 推移到 m=1,n=47，具体以本文件实测为准），
单条用例冷启动较慢，timeout 放宽到 1200s；同一进程内积分闭式缓存
（_J_CACHE/_M_CACHE）跨用例复用。
"""

from __future__ import annotations

import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))
sys.path.insert(0, str(SERVER_DIR / "tests"))

from core.rational import parse_rational
from core.solver import solve_request
from orchestrator.decompose import decompose
from specs.registry import REGISTRY
from _integral import verify_integral


# type, power(q), comparison, rational, 说明
CASES = [
    ("ln_q_twentieth", "2", ">", "1/1526", "(ln 2)²⁰ > 1/1526（紧下界）"),
    ("ln_q_twentieth", "2", "<", "1/1525", "(ln 2)²⁰ < 1/1525（紧上界）"),
    ("ln_q_twentieth", "2", ">", "1/1600", "(ln 2)²⁰ > 1/1600（宽松下界）"),
]

COEFF_KEYS = ["a_val", "b_val", "c_val", "d_val", "e_val", "f_val", "g_val",
              "h_val", "i_val", "j_val", "k_val", "l_val", "m_val", "n_val",
              "o_val", "p_val", "q_val", "r_val", "s_val", "t_val", "u_val"]


def _coeffs(params: dict, n_vars: int) -> dict:
    syms = sp.symbols("a b c d e f g h i j k l m n o p q r s t u")
    return {syms[i]: sp.Rational(params[COEFF_KEYS[i]]) for i in range(n_vars)}


def run_case(type_name: str, power: str, comparison: str, rational: str,
             label: str) -> None:
    res = solve_request(REGISTRY, type_name, power, comparison, rational,
                        timeout=1200)
    assert res["success"], f"{label}: 求解失败 {res}"

    spec = REGISTRY[type_name]
    q = parse_rational(power)
    r = parse_rational(rational)
    C = spec.constant(q)
    target = C - r if comparison == ">" else r - C

    params = res["parameters"]
    m, n = params["m"], params["n"]
    coeffs = _coeffs(params, spec.n_vars)

    x = sp.symbols("x")
    integrand = spec.integrand(x, m, n, coeffs, q)
    integral = verify_integral(spec, integrand, x, q)

    diff = sp.simplify(integral - target)
    assert diff == 0 or abs(sp.N(diff)) < 1e-9, f"{label}: 积分等式不成立, diff={diff}"
    assert spec.nonnegative(coeffs), f"{label}: 多项式未通过非负判定"

    print(f"[OK] {label} (m={m}, n={n}): {res['equation'][:80]}…")


def test_leaf_routing():
    cases = [
        ("(\\ln 2)^20 > 1/1526", "ln_q_twentieth", "2", ">", "1/1526"),
        ("ln^20(2) < 1/1525", "ln_q_twentieth", "2", "<", "1/1525"),
        ("(ln 2)^20 > 1/1600", "ln_q_twentieth", "2", ">", "1/1600"),
    ]
    for text, t, p, op, r in cases:
        plan = decompose(text)
        assert plan.status == "basic" and plan.kind == "basic", text
        goal = plan.sub_goals[0].request
        assert (goal["type"], goal["power"], goal["comparison"],
                goal["rational"]) == (t, p, op, r), text
    print("[OK] (ln q)²⁰ 叶子自由文本路由")


def test_render_degree20():
    """回归守卫：20 次多项式渲染不得越出 POWERS 表（x^20），且 21 个参数齐全。"""
    spec = REGISTRY["ln_q_twentieth"]
    q = sp.Rational(2)
    syms = sp.symbols("a b c d e f g h i j k l m n o p q r s t u")[:spec.n_vars]
    coeffs = {v: sp.Rational(1) for v in syms}
    latex = spec.render_integrand(1, 47, coeffs, q)
    assert "x^{20}" in latex, latex
    assert spec.n_vars == 21
    print("[OK] (ln q)²⁰ 20 次多项式 LaTeX 渲染与 21 系数")


def test_moment_closed_form_anchor():
    """快速闭式锚点：P=1 时 ∫₀¹ ln¹⁹(1+x)/(1+x) dx = ln²⁰2/20（无搜索）。"""
    spec = REGISTRY["ln_q_twentieth"]
    x = sp.symbols("x")
    q = sp.Rational(2)
    expr = sp.log(1 + x) ** 19 / (1 + x)
    got = spec.integral_assistant(x, expr, 0, 1, q, None, 1)
    assert not got.has(sp.Integral), got
    expect = sp.log(2) ** 20 / 20
    assert sp.simplify(got - expect) == 0, (got, expect)
    print("[OK] (ln q)²⁰ 矩助手闭式锚点 M_0=ln²⁰2/20")


def main() -> int:
    for type_name, power, comp, rational, label in CASES:
        run_case(type_name, power, comp, rational, label)
    test_leaf_routing()
    test_render_degree20()
    test_moment_closed_form_anchor()
    print("\n(ln q)²⁰ 幂型全部用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
