"""助手 C：三向分母 ``1+x+x²`` 核的闭式归约（模 3 等差级数 + 反射关系）。

展开

```
1/(1+x+x²) = (1−x)/(1−x³) = (1−x) Σ_{j=0}∞ x^{3j}
```

逐项用标准矩

```
∫₀¹ x^p ln(1/x) dx = 1/(p+1)²
```

按 ``p+1`` 模 3 归入三条等差级数：

- 余 1：``Σ 1/(3j+1)² = ψ′(1/3)/9``；
- 余 2：``Σ 1/(3j+2)² = ψ′(2/3)/9``；
- 余 0：``Σ 1/(3j+3k)² = ζ(2)/9 − 有限有理头项 = π²/54 − 头项``。

高阶起点对应的级数要减去有限有理头项（与助手 B 的 η/β 头项同理）。最后用反射关系

```
ψ′(1/3) + ψ′(2/3) = 4π²/3
```

消去 ψ′(2/3)，结果归约到 ``ψ′(1/3)、π²、有理数`` 的有理线性组合。本模块不预置
系数表，级数系数与头项均现场归约得到。
"""

from __future__ import annotations

import sympy as sp

from .log_kernel import strip_log_kernel

PSI1 = sp.polygamma(1, sp.Rational(1, 3))
PSI2 = sp.polygamma(1, sp.Rational(2, 3))
PI2 = sp.pi ** 2


def _head1(k: int) -> sp.Expr:
    """余 1 级数前 k 项头项：Σ_{h=0}^{k−1} 1/(3h+1)²。"""
    return sum(sp.Rational(1, (3 * h + 1) ** 2) for h in range(k))


def _head2(k: int) -> sp.Expr:
    """余 2 级数前 k 项头项：Σ_{h=0}^{k−1} 1/(3h+2)²。"""
    return sum(sp.Rational(1, (3 * h + 2) ** 2) for h in range(k))


def _head0(k: int) -> sp.Expr:
    """余 0 级数前 k−1 项头项：Σ_{h=1}^{k−1} 1/(3h)²（k=n0/3）。"""
    return sum(sp.Rational(1, (3 * h) ** 2) for h in range(1, k))


def three_way_integral(P: sp.Expr, x: sp.Symbol) -> sp.Expr:
    """返回 ``∫₀¹ P(x)·ln(1/x)/(1+x+x²) dx`` 的闭式。

    ``P`` 为剥离对数因子与三向分母后的待定多项式部分；结果归约到
    ``ψ′(1/3)、π²、有理数``。
    """
    Q = sp.expand((1 - x) * P)
    poly = Q.as_poly(x)
    result: sp.Expr = sp.Integer(0)
    for deg, coef in enumerate(reversed(poly.all_coeffs())):
        if coef == 0:
            continue
        n0 = deg + 1  # 矩中的 p+1
        residue = n0 % 3
        if residue == 1:
            k = (n0 - 1) // 3
            term = PSI1 / 9 - _head1(k)
        elif residue == 2:
            k = (n0 - 2) // 3
            term = PSI2 / 9 - _head2(k)
        else:
            k = n0 // 3
            term = PI2 / 54 - _head0(k)
        result += sp.sympify(coef) * term
    # 反射关系消去 ψ′(2/3)：ψ′(2/3) = 4π²/3 − ψ′(1/3)
    result = result.subs(PSI2, 4 * PI2 / 3 - PSI1)
    return sp.expand(result)


def make_three_way_assistant():
    """构造求解核心钩子 ``assistant(x, expr, lo, hi, q, q2, s) -> Expr``。"""

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                  q: sp.Rational, q2: sp.Rational | None, s: int) -> sp.Expr:
        P = strip_log_kernel(expr, x)
        return three_way_integral(P, x)

    return assistant
