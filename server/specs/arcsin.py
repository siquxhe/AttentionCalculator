"""arcsin q 反三角平方根核模板。

∫₀¹ x^m(1−x)^n(a+bx+cx²)/√(1−(qx)²) dx，结果为
``arcsin q``、``√(1−q²)``、1 的有理线性组合；0<q<1，二次多项式非负判定
``check_quadratic``。结构与 ``arsinh_q`` 对偶，仅根号内取号由 ``+`` 改为 ``−``。

SymPy 平方根核默认积分偏慢，``integrate_options`` 透传 ``manual=True`` 把单积分
压到亚秒级（与 arsinh 核一致）。
"""

from __future__ import annotations

import sympy as sp

from core.latex import (frac, one_minus_pow, render_quadratic_poly,
                        var_pow, wrap_poly)
from core.nonnegative import check_quadratic
from core.solver import TypeSpec


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


def _integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
               s: int = 1) -> sp.Expr:
    a, b, c = _values(coeffs)
    return x ** m * (1 - x) ** n * (a + b * x + c * x ** 2) / sp.sqrt(1 - (q * x) ** 2)


def _nonnegative(coeffs: dict) -> bool:
    a, b, c = _values(coeffs)
    return check_quadratic(a, b, c)


def _render(m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> str:
    a, b, c = _values(coeffs)
    poly, denom, g = render_quadratic_poly(a, b, c)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    xx = sp.symbols("x")
    den_inner = sp.latex(sp.sqrt(1 - (q * xx) ** 2))
    den = f"{denom}({den_inner})" if denom > 1 else den_inner
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}"
    out = frac(num, den)
    return f"{g}{out}" if g > 1 else out


arcsin_q = TypeSpec(
    name="arcsin_q",
    n_vars=3,
    constant=lambda q: sp.asin(q),
    basis=lambda q: [sp.sqrt(1 - q ** 2)],
    integrand=_integrand,
    nonnegative=_nonnegative,
    render_integrand=_render,
    power_role="argument",
    constant_latex=lambda q: f"\\arcsin {sp.latex(q)}",
    integrate_options={"manual": True},
)
