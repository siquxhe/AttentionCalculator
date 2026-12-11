"""第 30 型有理幂 q1^{q2}（pow_q）与角度制 sin/cos(d°) 验收。

- 文章例 (5/3)^{5/3} < 5/2：核 ∫₀¹ x^m(1−x)^n(a+bx)(1+(q1−1)x)^{q2} dx；
- 角度制 d° 归约到 sin/cos(πq)，q=d/180。

直接运行：python server/tests/test_pow_q.py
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
from orchestrator.expression import parse_side
from specs.registry import REGISTRY
from _integral import verify_integral


def test_pow_q_leaf():
    leaf = parse_side("(5/3)^{5/3}").as_leaf()
    assert leaf is not None
    assert leaf.type_name == "pow_q"
    assert leaf.arg == "5/3" and leaf.arg2 == "5/3"
    plan = decompose("(5/3)^{5/3} < 5/2", REGISTRY)
    assert plan.status == "basic", plan.to_dict()
    req = plan.sub_goals[0].request
    assert req["type"] == "pow_q" and req["power"] == "5/3"
    assert req["power2"] == "5/3" and req["comparison"] == "<"
    print("[OK] q1^{q2} 叶子识别与基本型直通")


def test_pow_q_end_to_end():
    type_name, power, q2, cmp_, rational = "pow_q", "5/3", "5/3", "<", "5/2"
    res = solve_request(REGISTRY, type_name, power, cmp_, rational, power2=q2)
    assert res["success"], res

    spec = REGISTRY[type_name]
    q = parse_rational(power)
    qq2 = parse_rational(q2)
    r = parse_rational(rational)
    C = spec.constant(q, qq2)
    target = sp.expand(r - C)  # 比较方向 "<"：r − C

    params = res["parameters"]
    m, n, s = params["m"], params["n"], params["s"]
    coeffs = {sp.Symbol(v): sp.Rational(params[f"{v}_val"])
              for v in ("a", "b")}
    assert spec.nonnegative(coeffs), f"多项式未通过非负判定 {coeffs}"

    x = sp.symbols("x")
    integrand = spec.integrand(x, m, n, coeffs, q, qq2, s)
    integral = verify_integral(spec, integrand, x, q, qq2, s)
    diff = sp.simplify(integral - target)
    assert diff == 0 or abs(sp.N(diff)) < 1e-9, f"积分等式不成立 diff={diff}"
    print(f"[OK] (5/3)^{{5/3}} < 5/2 端到端: {res['equation']}")


def test_degree_leaf():
    cases = [
        ("sin 30°", "sin_pi_q", "1/6"),
        ("sin(30°)", "sin_pi_q", "1/6"),
        ("cos(40°)", "cos_pi_q", "2/9"),
        ("cos 40°", "cos_pi_q", "2/9"),
    ]
    for text, tname, q in cases:
        leaf = parse_side(text).as_leaf()
        assert leaf is not None, text
        assert leaf.type_name == tname, (text, leaf.type_name)
        assert leaf.arg == q, (text, leaf.arg)
    plan = decompose("sin 30° < 1", REGISTRY)
    assert plan.status == "basic", plan.to_dict()
    print("[OK] 角度制 d° 度转 πq 归约到 sin/cos_pi_q")


def main() -> int:
    test_pow_q_leaf()
    test_pow_q_end_to_end()
    test_degree_leaf()
    print("\n第 30 型与角度制用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
