"""pi 类模板：∫₀¹ x^m(1-x)^n(a+bx+cx²)/(1+x²) dx。

积分结果为 π、ln2、有理数的有理线性组合。power 是 π 的有理系数。
"""

from __future__ import annotations

import sympy as sp

from core.latex import (common_denom, frac, one_minus_pow, poly_latex,
                         render_quadratic_poly, var_pow, wrap_poly)
from core.nonnegative import check_quadratic
from core.solver import TypeSpec


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


def constant(q: sp.Rational) -> sp.Expr:
    return sp.pi


def basis(q: sp.Rational) -> list[sp.Expr]:
    return [sp.log(2)]


def integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> sp.Expr:
    a, b, c = _values(coeffs)
    return x ** m * (1 - x) ** n * (a + b * x + c * x ** 2) / (1 + x ** 2)


def nonnegative(coeffs: dict) -> bool:
    a, b, c = _values(coeffs)
    return check_quadratic(a, b, c)


def render_integrand(m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> str:
    a, b, c = _values(coeffs)
    if a == 0:
        nums, denom = common_denom([b, c])
        poly = poly_latex(nums)
        poly_part = "" if poly == "1" else wrap_poly(poly)
        num = f"{var_pow(m + 1)}{one_minus_pow(n)}{poly_part}"
    else:
        poly, denom, g = render_quadratic_poly(a, b, c)
        poly_part = "" if poly == "1" else wrap_poly(poly)
        num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}"
        den = f"{denom}(1+x^{{2}})" if denom > 1 else "1+x^{2}"
        out = frac(num, den)
        return f"{g}{out}" if g > 1 else out
    den = f"{denom}(1+x^{{2}})" if denom > 1 else "1+x^{2}"
    return frac(num, den)


spec = TypeSpec(
    name="pi",
    n_vars=3,
    constant=constant,
    basis=basis,
    integrand=integrand,
    nonnegative=nonnegative,
    render_integrand=render_integrand,
    power_role="coefficient",
)
