"""第 30 类：有理幂 q1^{q2}（q1、q2 为有理数，q1>1、q2>0）模板。

∫₀¹ x^m(1−x)^n(a+bx)(1+(q1−1)x)^{q2} dx，结果为 ``q1^{q2}``、有理数的
有理线性组合；一次多项式 ``a+bx`` 在 [0,1] 恒非负等价于 a≥0、a+b≥0。
请求中 ``power`` = q1，``power2`` = q2。
"""

from __future__ import annotations

import sympy as sp

from core.integrals.rational_power import make_rational_power_assistant
from core.latex import (frac, one_minus_pow, render_linear_poly,
                        var_pow, wrap_poly)
from core.nonnegative import check_linear
from core.solver import TypeSpec


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


def constant(q1: sp.Rational, q2: sp.Rational) -> sp.Expr:
    return q1 ** q2


def integrand(x, m: int, n: int, coeffs: dict, q1: sp.Rational,
              q2: sp.Rational, s: int = 1) -> sp.Expr:
    a, b = _values(coeffs)
    return (x ** m * (1 - x) ** n * (a + b * x)
            * (1 + (q1 - 1) * x) ** q2)


def nonnegative(coeffs: dict) -> bool:
    a, b = _values(coeffs)
    return check_linear(a, b)


def render(m: int, n: int, coeffs: dict, q1: sp.Rational,
           q2: sp.Rational, s: int = 1) -> str:
    a, b = _values(coeffs)
    poly, denom, g = render_linear_poly(a, b)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    base = f"1+{sp.latex(q1 - 1)}x"
    kern = f"\\left({base}\\right)^{{{sp.latex(q2)}}}"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}{kern}"
    out = frac(num, str(denom))
    return f"{g}{out}" if g > 1 else out


power_q_spec = TypeSpec(
    name="pow_q",
    n_vars=2,
    constant=constant,
    basis=lambda q1, q2: [],
    integrand=integrand,
    nonnegative=nonnegative,
    render_integrand=render,
    power_role="argument",
    constant_latex=lambda q1, q2: f"\\left({sp.latex(q1)}\\right)^{{{sp.latex(q2)}}}",
    dual_param=True,
    integral_assistant=make_rational_power_assistant(),
)
