"""助手 A（复指数多项式闭式递推）对照测试。

校验各角色助手返回的闭式不含未积出的 ``Integral``，且与 sympy 通用积分结果
差为 0；低阶核通用积分可在数秒内返回，仅作对照，不跑文章量级高阶核。

直接运行：python server/tests/test_integral_assistant.py
"""

from __future__ import annotations

import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.integrals.exp_trig import integral_exp_trig, make_assistant
from specs.registry import REGISTRY

x = sp.symbols("x")


def _check(role: str, P: sp.Expr, alpha, beta, kind: str, q, q2=None):
    assistant = make_assistant(role)
    expr = P * sp.exp(alpha * x)
    if kind == "sin":
        expr = P * sp.exp(alpha * x) * sp.sin(beta * x)
    elif kind == "cos":
        expr = P * sp.exp(alpha * x) * sp.cos(beta * x)

    closed = assistant(x, expr, sp.Integer(0), sp.Integer(1),
                       sp.Rational(q), q2, 1)
    assert not closed.has(sp.Integral), f"{role} 仍含未积出积分: {closed}"

    ref = sp.integrate(expr, (x, 0, 1))
    assert sp.simplify(closed - ref) == 0, f"{role} 闭式与通用积分不一致:\n{closed}\n{ref}"
    print(f"[OK] {role} 闭式与 sympy 通用积分一致")


def test_exp_fixed():
    P = x * (1 - x) * (1 + 2 * x)
    _check("exp_fixed", P, 1, 0, "exp", 1)


def test_exp_q():
    P = x * (1 - x) * (1 + 2 * x)
    _check("exp_q", P, 2, 0, "exp", 2)


def test_sin_q():
    P = x * (1 - x) * (1 + 2 * x + 3 * x ** 2)
    _check("sin_q", P, 0, 1, "sin", 1)


def test_cos_q():
    P = x * (1 - x) * (1 + 2 * x + 3 * x ** 2)
    _check("cos_q", P, 0, 1, "cos", 1)


def test_e_sin():
    P = x * (1 - x) * (1 + 2 * x + 3 * x ** 2)
    _check("e_sin", P, 3, sp.Rational(3, 5), "sin", 3, sp.Rational(3, 5))


def test_e_cos():
    P = x * (1 - x) * (1 + 2 * x + 3 * x ** 2)
    _check("e_cos", P, 3, sp.Rational(3, 5), "cos", 3, sp.Rational(3, 5))


def _check_hyper(role: str, fn, q: sp.Rational):
    assistant = make_assistant(role)
    P = x * (1 - x) * (1 + 2 * x + 3 * x ** 2)
    expr = P * fn(q * x)
    closed = assistant(x, expr, sp.Integer(0), sp.Integer(1), q, None, 1)
    assert not closed.has(sp.Integral), f"{role} 仍含未积出积分: {closed}"
    assert not closed.has(sp.exp, sp.log), f"{role} 残留指数/对数: {closed}"

    ref = sp.integrate(expr, (x, 0, 1))
    assert sp.simplify(closed - ref) == 0, f"{role} 闭式与通用积分不一致:\n{closed}\n{ref}"
    print(f"[OK] {role} 闭式与 sympy 通用积分一致")


def test_sinh_q():
    _check_hyper("sinh_q", sp.sinh, sp.Rational(2, 3))


def test_cosh_q():
    _check_hyper("cosh_q", sp.cosh, sp.Rational(5, 2))


def test_specs_have_assistant():
    for t in ("e", "e_q", "sin_q", "cos_q", "e_sin_q", "e_cos_q",
              "sinh_q", "cosh_q"):
        assert REGISTRY[t].integral_assistant is not None, t
    print("[OK] 八个规格均已挂闭式助手")


def main() -> int:
    test_exp_fixed()
    test_exp_q()
    test_sin_q()
    test_cos_q()
    test_e_sin()
    test_e_cos()
    test_sinh_q()
    test_cosh_q()
    test_specs_have_assistant()
    print("\n助手 A 对照用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
