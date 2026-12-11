"""批次 B：三角与双曲正余弦类模板。

- sin_q  / cos_q ：∫₀¹ x^m(1-x)^n(a+bx+cx²)·sin/cos(qx) dx，结果为 sin q、cos q、1 的线性组合；
- sinh_q / cosh_q：∫₀¹ x^m(1-x)^n(a+bx+cx²)·sinh/cosh(qx) dx，结果为 sinh q、cosh q、1 的线性组合。
power 在此类中是自变量 q（有理数）。
"""

from __future__ import annotations

import sympy as sp

from core.latex import (frac, func_latex, kernel_latex, one_minus_pow,
                         render_quadratic_poly, var_pow, wrap_poly)
from core.nonnegative import check_quadratic
from core.solver import TypeSpec
from core.integrals.exp_trig import make_assistant


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


def _make(name: str, const_fn, aux_fn, kernel, kernel_name: str,
          assistant_role: str | None = None) -> TypeSpec:
    def integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> sp.Expr:
        a, b, c = _values(coeffs)
        return x ** m * (1 - x) ** n * (a + b * x + c * x ** 2) * kernel(q * x)

    def nonnegative(coeffs: dict) -> bool:
        a, b, c = _values(coeffs)
        return check_quadratic(a, b, c)

    def render(m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> str:
        a, b, c = _values(coeffs)
        poly, denom, g = render_quadratic_poly(a, b, c)
        poly_part = "" if poly == "1" else wrap_poly(poly)
        kern = kernel_latex(kernel_name, q)
        num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}{kern}"
        out = frac(num, str(denom))
        return f"{g}{out}" if g > 1 else out

    return TypeSpec(
        name=name,
        n_vars=3,
        constant=const_fn,
        basis=aux_fn,
        integrand=integrand,
        nonnegative=nonnegative,
        render_integrand=render,
        power_role="argument",
        constant_latex=lambda q, kn=kernel_name: func_latex(kn, q),
        integral_assistant=make_assistant(assistant_role) if assistant_role else None,
    )


sin_q = _make("sin_q", lambda q: sp.sin(q), lambda q: [sp.cos(q)], sp.sin, "\\sin", "sin_q")
cos_q = _make("cos_q", lambda q: sp.cos(q), lambda q: [sp.sin(q)], sp.cos, "\\cos", "cos_q")
sinh_q = _make("sinh_q", lambda q: sp.sinh(q), lambda q: [sp.cosh(q)], sp.sinh, "\\sinh", "sinh_q")
cosh_q = _make("cosh_q", lambda q: sp.cosh(q), lambda q: [sp.sinh(q)], sp.cosh, "\\cosh", "cosh_q")
