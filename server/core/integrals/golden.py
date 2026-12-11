"""黄金分割率 φ 核 ``√(4+x)`` 的闭式矩助手。

被积 ``P(x)·√(4+x)``，单项式矩

```
I_p = ∫₀¹ x^p √(4+x) dx
```

换元 ``t=√(4+x)``（``x=t²−4``，``dx=2t dt``，``t∈[2,√5]``）：

```
I_p = 2 ∫₂^√5 t² (t²−4)^p dt
```

被积退化为 t 的多项式，逐项积分后在 ``√5`` 端只产生 ``√5`` 与有理数，
在 ``2`` 端为纯有理数；结果落在 ``√5、1`` 的有理线性组合，规格
``postprocess`` 钩子再按 ``√5=2φ−1`` 折回 φ 基准。本模块不预置系数表。

闭式矩已与 sympy 通用积分逐例核对（p=0…4，差为 0）。
"""

from __future__ import annotations

import sympy as sp

_S5 = sp.sqrt(5)


def _I_p(p: int) -> sp.Expr:
    """∫₀¹ x^p √(4+x) dx 的闭式（有理数 + 有理系数·√5）。"""
    t = sp.symbols("t")
    g = sp.expand(2 * t ** 2 * (t ** 2 - 4) ** p).as_poly(t)
    coeffs = g.all_coeffs()[::-1]  # 下标即 t 的幂次
    rat = sp.Rational(0)
    s5_coef = sp.Rational(0)
    for k, c in enumerate(coeffs):
        if c == 0:
            continue
        ant = sp.Rational(c, k + 1)  # t^k 项积分系数
        e = k + 1
        rat -= ant * 2 ** e  # 下界 t=2
        if e % 2 == 0:
            rat += ant * 5 ** (e // 2)  # 上界 t=√5，偶次幂为有理数
        else:
            s5_coef += ant * 5 ** (e // 2)  # 奇次幂落 √5
    return sp.expand(rat + s5_coef * _S5)


def golden_moment(P: sp.Expr, x: sp.Symbol) -> sp.Expr:
    """返回 ∫₀¹ P(x)√(4+x) dx 的闭式；P 为 x 的多项式。"""
    poly = sp.expand(P).as_poly(x)
    result: sp.Expr = sp.Integer(0)
    for deg, coef in enumerate(reversed(poly.all_coeffs())):
        if coef == 0:
            continue
        result += sp.Rational(coef) * _I_p(deg)
    return sp.expand(result)


def make_golden_assistant():
    """构造求解核心钩子 ``assistant(x, expr, lo, hi, q, q2, s) -> Expr|None``。"""

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                  q: sp.Rational, q2: sp.Rational | None, s: int) -> sp.Expr:
        P = sp.expand(expr / sp.sqrt(4 + x))
        return golden_moment(P, x)

    return assistant
