"""第 33 型黄金分割率 φ 验收（规格 golden），并核对 Γ 分数型递延路由。

直接运行：python server/tests/test_golden.py
"""

from __future__ import annotations

import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.rational import parse_rational
from core.solver import solve_request
from orchestrator.decompose import decompose
from specs.golden import PHI as PHI_SYM
from specs.registry import REGISTRY
from _integral import verify_integral


CASES = [
    ("golden", "1", "<", "89/55", "φ < 89/55（文章原例）"),
    ("golden", "1", ">", "8/5", "φ > 8/5"),
]

COEFF_KEYS = ["a_val", "b_val"]


def _coeffs(params: dict, n_vars: int) -> dict:
    syms = sp.symbols("a b c")
    return {syms[i]: sp.Rational(params[COEFF_KEYS[i]]) for i in range(n_vars)}


def run_case(type_name: str, power: str, comparison: str, rational: str,
             label: str) -> None:
    res = solve_request(REGISTRY, type_name, power, comparison, rational)
    assert res["success"], f"{label}: 求解失败 {res}"

    spec = REGISTRY[type_name]
    q = parse_rational(power)
    r = parse_rational(rational)
    target = spec.target(q, comparison, r)

    params = res["parameters"]
    m, n = params["m"], params["n"]
    coeffs = _coeffs(params, spec.n_vars)

    x = sp.symbols("x")
    integrand = spec.integrand(x, m, n, coeffs, q)
    # 助手闭式 + postprocess 把 √5 折回 φ 符号（与求解器一致）。
    integral = verify_integral(spec, integrand, x, q)

    # φ 在规格内是自由符号（无数值值），按 φ−线性式做符号等式校验：
    # 差式的 φ 系数与有理常数都必须为 0。
    diff = sp.simplify(integral - target)
    phi_coef = sp.simplify(diff.coeff(PHI_SYM)) if PHI_SYM in diff.free_symbols else sp.Integer(0)
    diff_rest = sp.simplify(diff - phi_coef * PHI_SYM)
    assert phi_coef == 0 and diff_rest == 0, f"{label}: 积分等式不成立, diff={diff}"
    assert spec.nonnegative(coeffs), f"{label}: 多项式未通过非负判定"

    print(f"[OK] {label}: {res['equation']}")


def test_leaf_routing():
    cases = [
        ("φ < 89/55", "golden", "1", "<", "89/55"),
        ("phi > 8/5", "golden", "1", ">", "8/5"),
        ("黄金分割率 < 89/55", "golden", "1", "<", "89/55"),
    ]
    for text, t, p, op, r in cases:
        plan = decompose(text)
        assert plan.status == "basic" and plan.kind == "basic", text
        goal = plan.sub_goals[0].request
        assert (goal["type"], goal["power"], goal["comparison"],
                goal["rational"]) == (t, p, op, r), text
    print("[OK] φ 叶子自由文本路由")


def test_deferred_routing():
    cases = [
        "Γ(1/4) < 11/3",
        "Γ(1/3) > 9/4",
    ]
    for text in cases:
        plan = decompose(text)
        assert plan.status == "deferred", f"{text}: 应为递延，实际 {plan.status}"
        assert plan.reason and plan.transform, f"{text}: 缺递延原因/变换提示"
        print(f"[OK] 递延 {text}: {plan.reason[:38]}…")


def main() -> int:
    for type_name, power, comp, rational, label in CASES:
        run_case(type_name, power, comp, rational, label)
    test_leaf_routing()
    test_deferred_routing()
    print("\nφ 落地与 Γ 递延用例全部通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
