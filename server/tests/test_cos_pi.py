"""cos(πq) 模板验收：文章示例 cos 40° > 3/4（q=2/9）。

核 ∫₀^{π/2} sin^m x (1−sin x)^n (a+b·sin x) sin(2qx) dx，区间 [0,π/2]。
直接运行：python server/tests/test_cos_pi.py
"""

from __future__ import annotations

import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.nonnegative import check_linear
from core.solver import solve_request
from orchestrator.agent import handle_text
from orchestrator.decompose import decompose
from orchestrator.expression import parse_side
from specs.registry import REGISTRY

CASES = [
    ("cos_pi_q", "2/9", ">", "3/4", "cos(2π/9) > 3/4"),
]


def test_leaf_recognition():
    cases = [
        ("cos(2π/9)", "cos_pi_q", "2/9"),
        ("cos(π/3)", "cos_pi_q", "1/3"),
        ("cos(2/9π)", "cos_pi_q", "2/9"),
    ]
    for text, tname, q in cases:
        leaf = parse_side(text).as_leaf()
        assert leaf is not None, text
        assert leaf.type_name == tname, (text, leaf.type_name)
        assert leaf.arg == q, text
    # 普通有理自变量余弦仍归 cos_q，不误判为 cos(πq)
    plain = parse_side("cos(3/5)").as_leaf()
    assert plain is not None and plain.type_name == "cos_q", plain
    print("[OK] cos(πq) 叶子识别与普通 cos_q 区分正确")


def test_text_basic():
    plan = decompose("cos(2π/9) > 3/4", REGISTRY)
    assert plan.status == "basic", plan.to_dict()
    req = plan.sub_goals[0].request
    assert req["type"] == "cos_pi_q" and req["power"] == "2/9"
    res = handle_text("cos(2π/9) > 3/4")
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


def main() -> int:
    test_leaf_recognition()
    test_text_basic()
    for type_name, power, cmp_, rational, label in CASES:
        run_case(type_name, power, cmp_, rational, label)
    print("\ncos(πq) 区间模板用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
