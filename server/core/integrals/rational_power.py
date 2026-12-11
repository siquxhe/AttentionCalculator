"""助手 E：有理幂型 ``q1^{q2}`` 核的闭式递推（文章第 30 型）。

被积核

```
∫₀¹ x^m (1−x)^n (a+bx) (1+(q1−1)x)^{q2} dx
```

结果为 ``q1^{q2}`` 与有理数的有理线性组合。换元 ``u=1+(q1−1)x``（``dx=du/(q1−1)``），
多项式部分化为 ``Q(u)``，被积式变为 ``Q(u) u^{q2}/(q1−1)``；sympy 求不定积分后
在 ``u=1`` 与 ``u=q1`` 两端求值：

- ``u=1`` 端不含原子，归为有理常数；
- ``u=q1`` 端各项 ``q1^{q2+k}=q1^k·q1^{q2}``，除以原子 ``q1^{q2}`` 得到有理系数。

全程有理数精确；sympy 未能积出时返回 ``None`` 回退通用积分。
"""

from __future__ import annotations

import sympy as sp


def _strip_power_factor(expr: sp.Expr, x: sp.Symbol, q1: sp.Expr,
                       q2: sp.Expr) -> sp.Expr:
    """剥离 ``(1+(q1−1)x)^{q2}`` 幂因子，返回多项式部分 P(x)。"""
    rest: sp.Expr = sp.Integer(1)
    for f in expr.as_ordered_factors():
        if f.is_Pow and sp.simplify(f.base - (1 + (q1 - 1) * x)) == 0:
            continue
        rest = rest * f
    return sp.expand(rest)


def integrate_rational_power(expr: sp.Expr, x: sp.Symbol, q1: sp.Rational,
                             q2: sp.Rational) -> sp.Expr:
    """返回 ``∫₀¹ P(x)(1+(q1−1)x)^{q2} dx`` 的闭式（原子 + 有理常数）。"""
    P = _strip_power_factor(expr, x, q1, q2)
    u = sp.symbols("u")
    Q = sp.expand(P.subs(x, (u - 1) / (q1 - 1)))
    jac = q1 - 1
    ant = sp.simplify(sp.integrate(Q * u ** q2 / jac, u))
    if ant.has(sp.Integral):
        return None

    f_one = sp.simplify(ant.subs(u, 1))
    f_q1 = sp.simplify(ant.subs(u, q1))
    atom = q1 ** q2
    coef = sp.simplify(f_q1 / atom)
    const = sp.simplify(-f_one)
    if not coef.is_rational or not const.is_rational:
        return None
    return sp.expand(coef * atom + const)


def make_rational_power_assistant():
    """构造求解核心钩子 ``assistant(x, expr, lo, hi, q, q2, s) -> Expr|None``。"""

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                 q: sp.Rational, q2: sp.Rational | None, s: int) -> sp.Expr:
        if q2 is None:
            return None
        return integrate_rational_power(expr, x, q, q2)

    return assistant
