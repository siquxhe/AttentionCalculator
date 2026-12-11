"""e 类模板：∫₀¹ x^m(1-x)^n(a+bx)e^x dx。

积分结果为 e、有理数的有理线性组合。power 是 e 的有理系数。
"""

from __future__ import annotations

import sympy as sp

from core.latex import (common_denom, frac, one_minus_pow, poly_latex,
                         render_linear_poly, var_pow, wrap_poly)
from core.nonnegative import check_linear
from core.solver import TypeSpec
from core.integrals.exp_trig import make_assistant


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


def constant(q: sp.Rational) -> sp.Expr:
    return sp.E


def basis(q: sp.Rational) -> list[sp.Expr]:
    return []


def integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> sp.Expr:
    a, b = _values(coeffs)
    return x ** m * (1 - x) ** n * (a + b * x) * sp.exp(x)


def nonnegative(coeffs: dict) -> bool:
    a, b = _values(coeffs)
    return check_linear(a, b)


def render_integrand(m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> str:
    a, b = _values(coeffs)
    if a == 0:
        nums, denom = common_denom([b])
        poly = poly_latex(nums)
        poly_part = "" if poly == "1" else wrap_poly(poly)
        body = f"{var_pow(m + 1)}{one_minus_pow(n)}{poly_part}e^{{x}}"
        return frac(body, str(denom))
    poly, denom, g = render_linear_poly(a, b)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    body = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}e^{{x}}"
    out = frac(body, str(denom))
    return f"{g}{out}" if g > 1 else out


spec = TypeSpec(
    name="e",
    n_vars=2,
    constant=constant,
    basis=basis,
    integrand=integrand,
    nonnegative=nonnegative,
    render_integrand=render_integrand,
    power_role="coefficient",
    integral_assistant=make_assistant("exp_fixed"),
)
