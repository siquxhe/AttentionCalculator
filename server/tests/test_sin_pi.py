"""sin(πq) 模板验收：文章示例 sin(π/7) < 4/9（q=1/7）。

核 ∫₀^{π/2} sin^m x (1−sin x)^n (a+b·sin x) sin((1−2q)x) dx，区间 [0,π/2]。
助手 D 复指数矩闭式递推接管二阶振荡核；直接运行：python server/tests/test_sin_pi.py
"""

from __future__ import annotations

import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.nonnegative import check_linear
from core.solver import SolverError, solve_request
from orchestrator.agent import handle_text
from orchestrator.decompose import decompose
from orchestrator.expression import parse_side
from specs.registry import REGISTRY
from _integral import verify_integral

CASES = [
    ("sin_pi_q", "1/7", "<", "4/9", "sin(π/7) < 4/9"),
]


def test_leaf_recognition():
    cases = [
        ("sin(π/7)", "sin_pi_q", "1/7"),
        ("sin(1/7π)", "sin_pi_q", "1/7"),
        ("sin π/7", "sin_pi_q", "1/7"),
    ]
    for text, tname, q in cases:
        leaf = parse_side(text).as_leaf()
        assert leaf is not None, text
        assert leaf.type_name == tname, (text, leaf.type_name)
        assert leaf.arg == q, text
    # 普通有理自变量正弦仍归 sin_q，不误判为 sin(πq)
    plain = parse_side("sin(3/5)").as_leaf()
    assert plain is not None and plain.type_name == "sin_q", plain
    print("[OK] sin(πq) 叶子识别与普通 sin_q 区分正确")


def test_text_basic():
    plan = decompose("sin(π/7) < 4/9", REGISTRY)
    assert plan.status == "basic", plan.to_dict()
    req = plan.sub_goals[0].request
    assert req["type"] == "sin_pi_q" and req["power"] == "1/7"
    res = handle_text("sin(π/7) < 4/9")
    assert res["success"], res
    print(f"[OK] 文本基本型端到端: {res['equation']}")


def run_case(type_name: str, power: str, comparison: str, rational: str,
             label: str) -> None:
    res = solve_request(REGISTRY, type_name, power, comparison, rational)
    assert res["success"], f"{label}: 求解失败 {res}"

    params = res["parameters"]
    a = sp.Rational(params["a_val"])
    b = sp.Rational(params["b_val"])
    assert check_linear(a, b), f"{label}: 多项式不恒非负 {a},{b}"
    assert r"\int_{0}^{\frac{\pi}{2}}" in res["equation"], \
        f"{label}: 区间渲染错误 {res['equation']}"
    assert "\\sin" in res["equation"], f"{label}: 核渲染缺少 sin {res['equation']}"
    print(f"[OK] {label}: {res['equation']}")


def test_standard_angle_rational_constant():
    """标准角使主常数 sin(π/6)=1/2 自动求值为有理数：有理基准列折叠后，欠定
    系统取自由变量为 0 的基本特解仍可出证；严格相等（r=1/2）不得返回 0=0>0。"""
    spec = REGISTRY["sin_pi_q"]
    q = sp.Rational(1, 6)
    C = spec.constant(q)
    assert C == sp.Rational(1, 2), C  # 前置：q=1/6 确为有理主常数

    for comp, r in [("<", "1"), ("<", "3/4"), (">", "1/3"), (">", "2/5")]:
        res = solve_request(REGISTRY, "sin_pi_q", "1/6", comp, r, max_order=6)
        assert res["success"], (comp, r, res)
        params = res["parameters"]
        a = sp.Rational(params["a_val"])
        b = sp.Rational(params["b_val"])
        assert check_linear(a, b), (a, b)
        coeffs = {sp.Symbol("a"): a, sp.Symbol("b"): b}
        x = sp.symbols("x")
        integrand = spec.integrand(x, params["m"], params["n"], coeffs, q)
        integral = verify_integral(spec, integrand, x, q, None, 1)
        target = C - sp.Rational(r) if comp == ">" else sp.Rational(r) - C
        assert sp.simplify(integral - target) == 0, (comp, r, integral, target)
        print(f"[OK] 标准角 sin30° {comp} {r} 出证且积分等式成立")

    # 严格相等：sin30° < 1/2 为假，目标差式为 0，必须报错而非退化证书
    try:
        solve_request(REGISTRY, "sin_pi_q", "1/6", "<", "1/2", max_order=6)
    except SolverError as exc:
        assert exc.code == "no_nonnegative_polynomial", exc.code
        print("[OK] sin30° < 1/2 严格相等被拒绝（无退化 0=0 证书）")
    else:
        raise AssertionError("严格相等不应返回成功证明")


def main() -> int:
    test_leaf_recognition()
    test_text_basic()
    for type_name, power, cmp_, rational, label in CASES:
        run_case(type_name, power, cmp_, rational, label)
    test_standard_angle_rational_constant()
    print("\nsin(πq) 区间模板用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
