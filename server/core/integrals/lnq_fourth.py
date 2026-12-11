"""(ln q)^4 型矩助手：ln³(1+(q-1)x)/(1+(q-1)x) 核的闭式归约。

核 ``∫₀¹ P(x)·ln³(1+αx)/(1+αx) dx``，α=q−1>0。换元 u=1+αx：

```
M_p = ∫₀¹ x^p ln³(1+αx)/(1+αx) dx
    = α^{-(p+1)} ∫₁^q (u-1)^p ln³u/u du
```

展开 ``(u-1)^p=Σ_j C(p,j) u^j (-1)^{p-j}``，逐项矩

- j=0：``∫ ln³u/u du = ln⁴u/4``；
- j≥1：``∫ u^{j-1}ln³u du = u^j[ln³u/j − 3ln²u/j² + 6ln u/j³ − 6/j⁴]``，
  在 u=1 处取值 −6/j⁴。

结果即 1、ln q、(ln q)²、(ln q)³、(ln q)⁴ 的有理线性组合，无残留 ``Integral``。
"""

from __future__ import annotations

import sympy as sp

from core.integrals.log_kernel import strip_log_kernel


def _J(j: int, q: sp.Rational, lnq: sp.Expr) -> sp.Expr:
    """∫₁^q u^{j−1} ln³u du。"""
    if j == 0:
        return lnq ** 4 / 4
    u = sp.Symbol("u")
    F = u ** j * (sp.log(u) ** 3 / j - 3 * sp.log(u) ** 2 / j ** 2
                  + 6 * sp.log(u) / j ** 3 - sp.Rational(6, j ** 4))
    return F.subs(u, q) + sp.Rational(6, j ** 4)


def lnq_fourth_moment(P: sp.Expr, x: sp.Symbol, q: sp.Rational) -> sp.Expr:
    """返回 ∫₀¹ P(x)·ln³(1+αx)/(1+αx) dx 的闭式（α=q−1）。"""
    alpha = q - 1
    poly = sp.expand(P).as_poly(x)
    lnq = sp.log(q)
    result: sp.Expr = sp.Integer(0)
    for deg, coef in enumerate(reversed(poly.all_coeffs())):
        if coef == 0:
            continue
        s: sp.Expr = sp.Integer(0)
        for j in range(deg + 1):
            s += sp.binomial(deg, j) * (-1) ** (deg - j) * _J(j, q, lnq)
        result += sp.sympify(coef) * s / alpha ** (deg + 1)
    return sp.expand(result)


def make_lnq_fourth_assistant():
    """构造求解核心钩子 ``assistant(x, expr, lo, hi, q, q2, s) -> Expr``。"""

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                  q: sp.Rational, q2: sp.Rational | None, s: int) -> sp.Expr:
        P = strip_log_kernel(expr, x)
        return lnq_fourth_moment(P, x, q)

    return assistant
