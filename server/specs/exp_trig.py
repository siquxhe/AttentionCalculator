"""第 28/29 类：e^{q1}·sin q2 / e^{q1}·cos q2 双参数模板。

∫₀¹ x^m(1−x)^n(a+bx+cx²) e^{q1 x}·sin(q2 x) dx，结果为
``e^{q1} sin q2``、``e^{q1} cos q2``、1 的有理线性组合；二次多项式非负判定。
请求中 ``power`` = q1，``power2`` = q2。
"""

from __future__ import annotations

import sympy as sp

from core.latex import (frac, one_minus_pow, render_quadratic_poly,
                        var_pow, wrap_poly)
from core.nonnegative import check_quadratic
from core.solver import TypeSpec
from core.integrals.exp_trig import make_assistant


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


def _make(name: str, trig, other, trig_name: str, assistant_role: str) -> TypeSpec:
    def integrand(x, m: int, n: int, coeffs: dict, q1: sp.Rational,
                  q2: sp.Rational, s: int = 1) -> sp.Expr:
        a, b, c = _values(coeffs)
        return (x ** m * (1 - x) ** n * (a + b * x + c * x ** 2)
                * sp.exp(q1 * x) * trig(q2 * x))

    def nonnegative(coeffs: dict) -> bool:
        a, b, c = _values(coeffs)
        return check_quadratic(a, b, c)

    def render(m: int, n: int, coeffs: dict, q1: sp.Rational,
               q2: sp.Rational, s: int = 1) -> str:
        a, b, c = _values(coeffs)
        poly, denom, g = render_quadratic_poly(a, b, c)
        poly_part = "" if poly == "1" else wrap_poly(poly)
        kern = f"{trig_name}\\left({sp.latex(q2)}x\\right)"
        num = (f"{var_pow(m)}{one_minus_pow(n)}{poly_part}"
               f"e^{{{sp.latex(q1)}x}}{kern}")
        out = frac(num, str(denom))
        return f"{g}{out}" if g > 1 else out

    return TypeSpec(
        name=name,
        n_vars=3,
        constant=lambda q1, q2: sp.exp(q1) * trig(q2),
        basis=lambda q1, q2: [sp.exp(q1) * other(q2)],
        integrand=integrand,
        nonnegative=nonnegative,
        render_integrand=render,
        power_role="argument",
        constant_latex=lambda q1, q2: f"e^{{{sp.latex(q1)}}}{trig_name} {sp.latex(q2)}",
        dual_param=True,
        integral_assistant=make_assistant(assistant_role),
    )


e_sin_q = _make("e_sin_q", sp.sin, sp.cos, "\\sin", "e_sin")
e_cos_q = _make("e_cos_q", sp.cos, sp.sin, "\\cos", "e_cos")
