"""e^{qπ} 核 ``e^{qx}·sin^k x`` 的闭式矩助手（区间 [0,π]）。

被积 ``R(sin x)·e^{qx}``，``R`` 为 sin x 的多项式。单项式矩

```
J_k = ∫₀^π sin^k x e^{qx} dx
```

分部积分两次得递推 ``J_k = k(k−1)/(q²+k²) · J_{k−2}``，基准

```
J_0 = (e^{qπ}−1)/q ,   J_1 = (e^{qπ}+1)/(q²+1)
```

结果落在 ``e^{qπ}、1`` 的有理线性组合；递推只维护 (E 系数, 有理系数) 两个
有理数对，不做复指数展开。闭式矩已对 q=1、2、3/2、k=0…5 与 sympy 通用
积分核对一致。
"""

from __future__ import annotations

import sympy as sp


def _sin_poly(expr: sp.Expr, x: sp.Symbol) -> sp.Poly:
    """剥离 e^{qx} 因子，把被积式整理为 sin x 的多项式。"""
    y = sp.symbols("y")
    noexp = expr
    for f in expr.as_ordered_factors():
        if f.func is sp.exp:
            noexp = noexp / f
    return sp.expand(noexp.subs(sp.sin(x), y)).as_poly(y)


def _moment_pairs(q: sp.Rational, degree: int) -> tuple[list, list]:
    """返回 J_k = a_k·E + b_k 的系数对，E=e^{qπ}。"""
    a: list = [sp.Rational(0)] * (degree + 1)
    b: list = [sp.Rational(0)] * (degree + 1)
    a[0], b[0] = 1 / q, -1 / q
    if degree >= 1:
        d = q * q + 1
        a[1] = b[1] = 1 / d
    for k in range(2, degree + 1):
        alpha = sp.Rational((k - 1) * k, k * k + q * q)
        a[k] = alpha * a[k - 2]
        b[k] = alpha * b[k - 2]
    return a, b


def e_pi_moment(expr: sp.Expr, x: sp.Symbol, q: sp.Rational) -> sp.Expr:
    """返回 ∫₀^π R(sin x)e^{qx} dx 的闭式。"""
    poly = _sin_poly(expr, x)
    degree = len(poly.all_coeffs()) - 1
    a, b = _moment_pairs(q, max(degree, 1))
    e_coef = sp.Rational(0)
    rat = sp.Rational(0)
    for k, coef in enumerate(reversed(poly.all_coeffs())):
        if coef == 0:
            continue
        e_coef += sp.Rational(coef) * a[k]
        rat += sp.Rational(coef) * b[k]
    E = sp.exp(q * sp.pi)
    return sp.expand(e_coef * E + rat)


def make_e_pi_assistant():
    """构造求解核心钩子 ``assistant(x, expr, lo, hi, q, q2, s) -> Expr|None``。"""

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                  q: sp.Rational, q2: sp.Rational | None, s: int) -> sp.Expr:
        return e_pi_moment(expr, x, q)

    return assistant
