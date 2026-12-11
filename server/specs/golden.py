"""第 33 型：黄金分割率 φ=(1+√5)/2 模板。

核 ∫₀¹ x^m(1−x)^n(a+bx)√(4+x) dx，结果为 φ、1 的有理线性组合。
SymPy 现场积分先得到 √5 与有理数；由 φ=(1+√5)/2 即 √5=2φ−1，在
``postprocess`` 钩子里把 √5 替换回 φ 符号，再按基准链分解。一次多项式
a+bx 在 [0,1] 恒非负等价于 a≥0、a+b≥0。
"""

from __future__ import annotations

import sympy as sp

from core.latex import (frac, one_minus_pow, render_linear_poly, var_pow,
                         wrap_poly)
from core.nonnegative import check_linear
from core.solver import TypeSpec
from core.integrals.golden import make_golden_assistant

PHI = sp.symbols("phi")


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


def _postprocess(expr: sp.Expr, q: sp.Rational) -> sp.Expr:
    """√5 = 2φ − 1：把积分结果里的 √5 折回 φ 基准符号。"""
    return sp.expand(expr.subs(sp.sqrt(5), 2 * PHI - 1))


def _integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
               s: int = 1) -> sp.Expr:
    a, b = _values(coeffs)
    return x ** m * (1 - x) ** n * (a + b * x) * sp.sqrt(4 + x)


def _nonnegative(coeffs: dict) -> bool:
    a, b = _values(coeffs)
    return check_linear(a, b)


def _target(q: sp.Rational, comparison: str, r: sp.Rational) -> sp.Expr:
    return sp.expand(PHI - r if comparison == ">" else r - PHI)


def _target_latex(q: sp.Rational, comparison: str, r: sp.Rational) -> str:
    if comparison == ">":
        return f"\\phi - {sp.latex(r)}"
    return f"{sp.latex(r)} - \\phi"


def _render(m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> str:
    a, b = _values(coeffs)
    poly, denom, g = render_linear_poly(a, b)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\sqrt{{4+x}}"
    den = str(denom) if denom > 1 else "1"
    out = frac(num, den)
    return f"{g}{out}" if g > 1 else out


golden_spec = TypeSpec(
    name="golden",
    n_vars=2,
    constant=lambda q: PHI,
    basis=lambda q: [],
    integrand=_integrand,
    nonnegative=_nonnegative,
    render_integrand=_render,
    power_role="coefficient",
    constant_latex=lambda q: "\\phi",
    target=_target,
    target_latex=_target_latex,
    postprocess=_postprocess,
    integrate_options={"manual": True},
    integral_assistant=make_golden_assistant(),
)
