"""第 8 型 (ln q)^15 幂型验收（n=15 原型，规格 ln_q_fifteenth）。

直接运行：python server/tests/test_ln_q_fifteenth.py

说明：十五次多项式矩助手在高次 (1-x)^n 搜索下才落入非负锥（实测首个可行组合
m=4,n=30），单条用例搜索约 1–3 分钟，故 timeout 放宽到 600s；同一进程内积分
闭式缓存跨用例复用。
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
    ("ln_q_fifteenth", "2", ">", "1/245", "(ln 2)¹⁵ > 1/245"),
    ("ln_q_fifteenth", "2", "<", "1/240", "(ln 2)¹⁵ < 1/240"),
    ("ln_q_fifteenth", "2", ">", "1/260", "(ln 2)¹⁵ > 1/260"),
]

COEFF_KEYS = ["a_val", "b_val", "c_val", "d_val", "e_val", "f_val", "g_val",
              "h_val", "i_val", "j_val", "k_val", "l_val", "m_val", "n_val",
              "o_val", "p_val"]


def _coeffs(params: dict, n_vars: int) -> dict:
    syms = sp.symbols("a b c d e f g h i j k l m n o p")
    return {syms[i]: sp.Rational(params[COEFF_KEYS[i]]) for i in range(n_vars)}


def run_case(type_name: str, power: str, comparison: str, rational: str,
             label: str) -> None:
    res = solve_request(REGISTRY, type_name, power, comparison, rational,
                        timeout=600)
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

    print(f"[OK] {label} (m={m}, n={n}): {res['equation']}")


def test_leaf_routing():
    cases = [
        ("(\\ln 2)^15 > 1/245", "ln_q_fifteenth", "2", ">", "1/245"),
        ("ln^15(2) < 1/240", "ln_q_fifteenth", "2", "<", "1/240"),
        ("(ln 2)^15 > 1/260", "ln_q_fifteenth", "2", ">", "1/260"),
    ]
    for text, t, p, op, r in cases:
        plan = decompose(text)
        assert plan.status == "basic" and plan.kind == "basic", text
        goal = plan.sub_goals[0].request
        assert (goal["type"], goal["power"], goal["comparison"],
                goal["rational"]) == (t, p, op, r), text
    print("[OK] (ln q)¹⁵ 叶子自由文本路由")


def test_render_degree15():
    """回归守卫：15 次多项式渲染不得越出 POWERS 表（x^15）。"""
    spec = REGISTRY["ln_q_fifteenth"]
    q = sp.Rational(2)
    syms = sp.symbols("a b c d e f g h i j k l m n o p")[:spec.n_vars]
    coeffs = {v: sp.Rational(1) for v in syms}
    latex = spec.render_integrand(2, 4, coeffs, q)
    assert "x^{15}" in latex, latex
    print("[OK] (ln q)¹⁵ 15 次多项式 LaTeX 渲染")


def main() -> int:
    for type_name, power, comp, rational, label in CASES:
        run_case(type_name, power, comp, rational, label)
    test_leaf_routing()
    test_render_degree15()
    print("\n(ln q)¹⁵ 幂型全部用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
