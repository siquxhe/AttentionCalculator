"""基础 ``ln q`` 型矩助手：1/(1+(q−1)x)^s 核的闭式归约。

核 ``∫₀¹ P(x)/(1+αx)^s dx``，α=q−1>0，s∈{1,2,3}。换元 u=1+αx：

```
M_deg = ∫₀¹ x^deg/(1+αx)^s dx
      = α^{-(deg+1)} ∫₁^q (u-1)^deg u^{-s} du
```

展开 ``(u-1)^deg=Σ_j C(deg,j)(−1)^{deg−j} u^j``，逐项矩

```
J_j = ∫₁^q u^{j-s} du
    = ln q                     （j=s）
    = (q^{j-s+1} − 1)/(j-s+1) （否则）
```

结果即 ``ln q`` 与有理数的有理线性组合，无残留 ``Integral``。
"""

from __future__ import annotations

import sympy as sp

from core.integrals.log_kernel import strip_log_kernel


def lnq_base_moment(P: sp.Expr, x: sp.Symbol, q: sp.Rational,
                     s: int) -> sp.Expr:
    """返回 ∫₀¹ P(x)/(1+αx)^s dx 的闭式（α=q−1）。

    对数项与有理项分别累加，避免 ``sp.expand`` 把 ``ln q`` 重新拆成
    分子/分母对数，导致求解基准 ``ln q`` 无法匹配。
    """
    alpha = q - 1
    poly = sp.expand(P).as_poly(x)
    log_coef: sp.Expr = sp.Integer(0)
    rational: sp.Expr = sp.Integer(0)

    for deg, coef in enumerate(reversed(poly.all_coeffs())):
        if coef == 0:
            continue
        mono_log: sp.Expr = sp.Integer(0)
        mono_rat: sp.Expr = sp.Integer(0)
        for j in range(deg + 1):
            binom = sp.binomial(deg, j) * (-1) ** (deg - j)
            if j == s - 1:
                mono_log += binom
            else:
                mono_rat += binom * (q ** (j - s + 1) - 1) / (j - s + 1)
        scale = alpha ** (-(deg + 1))
        log_coef += sp.sympify(coef) * mono_log * scale
        rational += sp.sympify(coef) * mono_rat * scale

    return log_coef * sp.log(q) + rational


def make_lnq_base_assistant():
    """构造求解核心钩子 ``assistant(x, expr, lo, hi, q, q2, s) -> Expr``。"""

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                  q: sp.Rational, q2: sp.Rational | None, s: int) -> sp.Expr:
        P = strip_log_kernel(expr, x)
        return lnq_base_moment(P, x, q, s)

    return assistant
