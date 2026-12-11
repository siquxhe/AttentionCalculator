"""π/ϖ 双基准辅助核（pi_over_varpi）验收：ϖ 上界。

核 ∫₀¹ x^{4(m−1)+2}(1−x⁴)^n (a + b x³)/√(1−x⁴) dx，
a 块落 (π/ϖ)、b 块落 π；目标 π/ϖ − π/r > 0 等价 ϖ < r。

直接运行：python server/tests/test_pi_over_varpi.py
"""

from __future__ import annotations

import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.rational import parse_rational
from core.solver import solve_request
from core.integrals.lemniscate import VARPI
from specs.registry import REGISTRY


# (r, 期望首可行 m, 标签)。r=3 宽松、r=27/10 更紧；均为 ϖ 的真实上界。
CASES = [
    ("3", 3, "π/ϖ > π/3  ⇔  ϖ < 3"),
    ("27/10", 13, "π/ϖ > π/(27/10)  ⇔  ϖ < 27/10"),
]

COEFF_KEYS = ["a_val", "b_val"]


def _coeffs(params: dict) -> dict:
    syms = sp.symbols("a b")
    return {syms[i]: sp.Rational(params[COEFF_KEYS[i]]) for i in range(2)}


def run_case(rational: str, expect_m: int, label: str) -> None:
    res = solve_request(REGISTRY, "pi_over_varpi", "2", ">", rational,
                        max_order=20, timeout=180.0)
    assert res["success"], f"{label}: 求解失败 {res}"

    spec = REGISTRY["pi_over_varpi"]
    q = parse_rational("2")
    r = parse_rational(rational)
    target = spec.target(q, ">", r)

    params = res["parameters"]
    m, n = params["m"], params["n"]
    assert m == expect_m, f"{label}: 期望 m={expect_m}，实际 m={m}"
    coeffs = _coeffs(params)

    x = sp.symbols("x")
    integrand = spec.integrand(x, m, n, coeffs, q)
    integral = spec.integral_assistant(x, integrand, 0, 1, q, None, 1)
    assert integral is not None, f"{label}: 助手返回 None"

    diff = sp.expand(integral - target)
    assert sp.simplify(diff) == 0, f"{label}: 积分等式不成立, diff={diff}"

    # 数值交叉核对（自定义 ϖ 符号有 evalf）。
    assert abs(float(sp.N(diff, 30))) < 1e-18, f"{label}: 数值差非零"

    assert spec.nonnegative(coeffs), f"{label}: 多项式未通过非负判定"

    # 渲染必须保留公分母（a=30/7,b=-64/15 这类带分母系数）。
    eq = res["equation"]
    assert r"\frac" in eq and r"\sqrt{1-x^{4}}" in eq, f"{label}: 渲染缺分式/根式: {eq}"
    print(f"[OK] {label}: {eq}")


def test_target_equivalence() -> None:
    """π/ϖ − π/r > 0 与 ϖ < r 等价（r>0）。"""
    q = sp.Rational(2)
    for rs in ("3", "27/10"):
        r = sp.Rational(rs)
        t = REGISTRY["pi_over_varpi"].target(q, ">", r)
        # π/ϖ − π/r = (π/rϖ)(r − ϖ)，符号与 r−ϖ 相同。
        assert sp.simplify(t - sp.pi / (r * VARPI) * (r - VARPI)) == 0
    print("[OK] 目标差式等价于 ϖ < r")


def test_registry_schema() -> None:
    from orchestrator.schema import SUPPORTED_TYPES
    assert "pi_over_varpi" in REGISTRY
    assert "pi_over_varpi" in SUPPORTED_TYPES
    spec = REGISTRY["pi_over_varpi"]
    assert spec.n_vars == 2 and spec.max_order == 20
    assert spec.constant(sp.Rational(2)) == sp.pi / VARPI
    print("[OK] registry/schema 注册与规格元数据")


def test_varpi_upper_routing() -> None:
    """ϖ<r / r>ϖ 路由到 pi_over_varpi；ϖ>r 下界仍走 lemniscate。"""
    from orchestrator.decompose import decompose
    from orchestrator.agent import handle_text

    for text, r in (("ϖ < 3", "3"), ("3 > ϖ", "3"),
                    ("varpi < 27/10", "27/10"), ("双纽线周率 < 3", "3")):
        plan = decompose(text, REGISTRY)
        assert plan.status == "basic" and plan.kind == "basic", text
        req = plan.sub_goals[0].request
        assert req["type"] == "pi_over_varpi", (text, req)
        assert req["comparison"] == ">" and req["rational"] == r, (text, req)

    for text in ("ϖ > 2", "2 < ϖ", "varpi > 9/4"):
        plan = decompose(text, REGISTRY)
        assert plan.sub_goals[0].request["type"] == "lemniscate", text

    # handle_text 端到端：ϖ < 3 经 decompose→solve 直接出证。
    res = handle_text("ϖ < 3")
    assert res.get("success") and res.get("type") == "pi_over_varpi", res
    assert res["parameters"]["m"] == 3 and res["parameters"]["n"] == 0
    print("[OK] ϖ 上界自由文本路由（含 handle_text 端到端）")


def main() -> int:
    for rational, expect_m, label in CASES:
        run_case(rational, expect_m, label)
    test_target_equivalence()
    test_registry_schema()
    test_varpi_upper_routing()
    print("\nπ/ϖ 双基准 ϖ 上界核用例全部通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
