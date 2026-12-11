"""arcosh q 平方根核 ``1/√(1+u²x²)`` 的闭式矩助手（Route A 配套）。

被积 ``P(x)/√(1+u²x²)``，``u=√(q²−1)``。单项式矩

```
J_p = ∫₀¹ x^p / √(1+u²x²) dx
```

换元 ``t=ux``（``dx=dt/u``）：``J_p = u^{−(p+1)} I_p(u)``，其中
``I_p(u)=∫₀ᵘ t^p/√(1+t²) dt``。递推（分部积分）

```
I_0 = asinh u,  I_1 = √(1+u²) − 1,
I_p = u^{p−1}√(1+u²)/p − (p−1)/p · I_{p−2}  (p≥2)
```

``√(1+u²)=q`` 为有理数，故 ``J_p`` 落在 ``asinh u``（主基准 C/u）与 1 的
``K=Q(u)`` 线性组合内。本模块不预置系数表，闭式已与 sympy 通用积分逐例核对
（p=0…4，差为 0）。
"""

from __future__ import annotations

import sympy as sp


def _I(p: int, u: sp.Expr) -> sp.Expr:
    """``I_p(u)=∫₀ᵘ t^p/√(1+t²) dt`` 闭式递推。"""
    if p == 0:
        return sp.asinh(u)
    if p == 1:
        return sp.sqrt(1 + u ** 2) - 1
    return (u ** (p - 1) * sp.sqrt(1 + u ** 2) / p
            - sp.Rational(p - 1, p) * _I(p - 2, u))


def _J(p: int, u: sp.Expr) -> sp.Expr:
    """单项式矩 ``J_p``。"""
    return sp.expand(_I(p, u) / u ** (p + 1))


def arcosh_moment(P: sp.Expr, x: sp.Symbol, q: sp.Rational) -> sp.Expr:
    """返回 ∫₀¹ P(x)/√(1+u²x²) dx 的闭式；P 为 x 的多项式。"""
    u = sp.sqrt(q ** 2 - 1)
    poly = sp.expand(P).as_poly(x)
    result: sp.Expr = sp.Integer(0)
    for deg, coef in enumerate(reversed(poly.all_coeffs())):
        if coef == 0:
            continue
        result += sp.Rational(coef) * _J(deg, u)
    return sp.expand(result)


def make_arcosh_assistant():
    """构造求解核心钩子 ``assistant(x, expr, lo, hi, q, q2, s) -> Expr|None``。"""

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                  q: sp.Rational, q2: sp.Rational | None, s: int) -> sp.Expr:
        u2 = q ** 2 - 1
        P = sp.expand(expr * sp.sqrt(1 + u2 * x ** 2))
        return arcosh_moment(P, x, q)

    return assistant
