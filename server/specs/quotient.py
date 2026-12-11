"""商类：tan / cot / tanh / coth。

按文章技巧：``tan q > p`` 转化为 ``sin q − p·cos q > 0``（要求 ``cos q > 0``），
使用 ``sin(qx)`` 积分核；cot / tanh / coth 为对偶形式。

目标差式是两个基准项带理数系数的线性组合，通过 ``TypeSpec.target`` 回调构造；
求解器按各基准项系数分别匹配，不再要求次要基准项消 0。
"""

from __future__ import annotations

import sympy as sp

from core.latex import (frac, func_latex, kernel_latex, one_minus_pow,
                         render_quadratic_poly, var_pow, wrap_poly)
from core.nonnegative import check_quadratic
from core.solver import TypeSpec


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


def _make(name: str, const_fn, aux_fn, kernel, kernel_name: str,
          const_name: str, aux_name: str) -> TypeSpec:
    def integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> sp.Expr:
        a, b, c = _values(coeffs)
        return x ** m * (1 - x) ** n * (a + b * x + c * x ** 2) * kernel(q * x)

    def nonnegative(coeffs: dict) -> bool:
        a, b, c = _values(coeffs)
        return check_quadratic(a, b, c)

    def target(q: sp.Rational, comparison: str, r: sp.Rational) -> sp.Expr:
        C, D = const_fn(q), aux_fn(q)[0]
        return sp.expand(C - r * D if comparison == ">" else r * D - C)

    def target_latex(q: sp.Rational, comparison: str, r: sp.Rational) -> str:
        c = func_latex(const_name, q)
        d = func_latex(aux_name, q)
        if comparison == ">":
            return f"{c} - {sp.latex(r)} {d}"
        return f"{sp.latex(r)} {d} - {c}"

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
        target=target,
        target_latex=target_latex,
    )


tan_q = _make("tan_q", lambda q: sp.sin(q), lambda q: [sp.cos(q)],
              sp.sin, "\\sin", "\\sin", "\\cos")
cot_q = _make("cot_q", lambda q: sp.cos(q), lambda q: [sp.sin(q)],
              sp.cos, "\\cos", "\\cos", "\\sin")
tanh_q = _make("tanh_q", lambda q: sp.sinh(q), lambda q: [sp.cosh(q)],
               sp.sinh, "\\sinh", "\\sinh", "\\cosh")
coth_q = _make("coth_q", lambda q: sp.cosh(q), lambda q: [sp.sinh(q)],
               sp.cosh, "\\cosh", "\\cosh", "\\sinh")
