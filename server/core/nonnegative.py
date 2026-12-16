"""多项式在 [0,1] 上恒非负的判定（规则来自公开原理文章）。

一次 f(x)=a+bx：线性函数，只需两端非负。
二次 f(x)=a+bx+cx²：
  - c <= 0（开口向下或退化为直线）：两端非负即可；
  - c > 0（开口向上）：
      对称轴 x*=-b/(2c) 落在 (0,1) 内（b<0 且 b+2c>0）时，要求顶点非负 4ac-b² >= 0；
      否则回到两端非负。
所有比较均在有理数上进行，不使用浮点。
"""

from __future__ import annotations

import sympy as sp


def _nonneg(x) -> bool:
    return sp.simplify(x) >= 0


def check_linear(a, b) -> bool:
    """f(x)=a+bx 在 [0,1] 恒非负：f(0)>=0 且 f(1)>=0。"""
    return _nonneg(a) and _nonneg(a + b)


def check_quadratic(a, b, c) -> bool:
    """f(x)=a+bx+cx² 在 [0,1] 恒非负。"""
    a, b, c = sp.Rational(a), sp.Rational(b), sp.Rational(c)
    endpoint_ok = _nonneg(a) and _nonneg(a + b + c)

    if c <= 0:
        return endpoint_ok

    # 开口向上
    axis_inside = b < 0 and b + 2 * c > 0
    if axis_inside:
        # 顶点值 f(x*) = (4ac - b²)/(4c)，分母 4c>0，只需判分子
        return _nonneg(4 * a * c - b * b)
    return endpoint_ok


def check_cubic(a, b, c, d) -> bool:
    """f(x)=a+bx+cx²+dx³ 在 [0,1] 恒非负（Bernstein 三次系数充分准则）。

    转 [0,1] 上三次 Bernstein 基：B0=a、B1=a+b/3、B2=a+2b/3+c/3、
    B3=a+b+c+d；Bernstein 系数全非负则多项式在 [0,1] 恒非负（充分条件，
    与既有一次/二次判定同为保守规则，全部在有理数上比较）。
    """
    a, b, c, d = (sp.Rational(v) for v in (a, b, c, d))
    b0 = a
    b1 = a + b / 3
    b2 = a + 2 * b / 3 + c / 3
    b3 = a + b + c + d
    return all(_nonneg(v) for v in (b0, b1, b2, b3))


def check_quartic(a, b, c, d, e) -> bool:
    """f(x)=a+bx+cx²+dx³+ex⁴ 在 [0,1] 恒非负（Bernstein 四次系数充分准则）。

    Bernstein 系数 ``B_k=Σ_{j=0}^k C(k,j)/C(4,j)·a_j``，全非负则多项式在
    [0,1] 恒非负（充分条件，与既有各次判定同为保守规则，有理数上比较）。
    """
    coeffs = [sp.Rational(v) for v in (a, b, c, d, e)]
    bernstein = []
    for k in range(5):
        bk = sum(sp.binomial(k, j) / sp.binomial(4, j) * coeffs[j]
                 for j in range(k + 1))
        bernstein.append(bk)
    return all(_nonneg(v) for v in bernstein)


def check_quintic(a, b, c, d, e, f) -> bool:
    """f(x)=a+bx+cx²+dx³+ex⁴+fx⁵ 在 [0,1] 恒非负（Bernstein 五次系数充分准则）。

    Bernstein 系数 ``B_k=Σ_{j=0}^k C(k,j)/C(5,j)·a_j``，全非负则多项式在
    [0,1] 恒非负（充分条件，与既有各次判定同为保守规则，有理数上比较）。
    """
    coeffs = [sp.Rational(v) for v in (a, b, c, d, e, f)]
    return _bernstein(5, coeffs)


def check_sixth(a, b, c, d, e, f, g) -> bool:
    """f(x)=a+bx+…+gx⁶ 在 [0,1] 恒非负（Bernstein 六次系数充分准则）。

    Bernstein 系数 ``B_k=Σ_{j=0}^k C(k,j)/C(6,j)·a_j``，全非负则多项式在
    [0,1] 恒非负（充分条件，有理数上比较）。
    """
    coeffs = [sp.Rational(v) for v in (a, b, c, d, e, f, g)]
    return _bernstein(6, coeffs)


def check_seventh(a, b, c, d, e, f, g, h) -> bool:
    """f(x)=a+bx+…+hx⁷ 在 [0,1] 恒非负（Bernstein 七次系数充分准则）。

    Bernstein 系数 ``B_k=Σ_{j=0}^k C(k,j)/C(7,j)·a_j``，全非负则多项式在
    [0,1] 恒非负（充分条件，有理数上比较）。
    """
    coeffs = [sp.Rational(v) for v in (a, b, c, d, e, f, g, h)]
    return _bernstein(7, coeffs)


def check_eighth(a, b, c, d, e, f, g, h, i) -> bool:
    """f(x)=a+bx+…+ix⁸ 在 [0,1] 恒非负（Bernstein 八次系数充分准则）。

    Bernstein 系数 ``B_k=Σ_{j=0}^k C(k,j)/C(8,j)·a_j``，全非负则多项式在
    [0,1] 恒非负（充分条件，有理数上比较）。
    """
    coeffs = [sp.Rational(v) for v in (a, b, c, d, e, f, g, h, i)]
    return _bernstein(8, coeffs)


def check_ninth(a, b, c, d, e, f, g, h, i, j) -> bool:
    """f(x)=a+bx+…+jx⁹ 在 [0,1] 恒非负（Bernstein 九次系数充分准则）。

    Bernstein 系数 ``B_k=Σ_{j=0}^k C(k,j)/C(9,j)·a_j``，全非负则多项式在
    [0,1] 恒非负（充分条件，有理数上比较）。
    """
    coeffs = [sp.Rational(v) for v in (a, b, c, d, e, f, g, h, i, j)]
    return _bernstein(9, coeffs)


def check_tenth(a, b, c, d, e, f, g, h, i, j, k) -> bool:
    """f(x)=a+bx+…+kx¹⁰ 在 [0,1] 恒非负（Bernstein 十次系数充分准则）。

    Bernstein 系数 ``B_k=Σ_{j=0}^k C(k,j)/C(10,j)·a_j``，全非负则多项式在
    [0,1] 恒非负（充分条件，有理数上比较）。
    """
    coeffs = [sp.Rational(v) for v in (a, b, c, d, e, f, g, h, i, j, k)]
    return _bernstein(10, coeffs)


def check_eleventh(a, b, c, d, e, f, g, h, i, j, k, l) -> bool:
    """f(x)=a+bx+…+lx¹¹ 在 [0,1] 恒非负（Bernstein 十一次系数充分准则）。

    Bernstein 系数 ``B_k=Σ_{j=0}^k C(k,j)/C(11,j)·a_j``，全非负则多项式在
    [0,1] 恒非负（充分条件，有理数上比较）。
    """
    coeffs = [sp.Rational(v) for v in (a, b, c, d, e, f, g, h, i, j, k, l)]
    return _bernstein(11, coeffs)


def check_twelfth(a, b, c, d, e, f, g, h, i, j, k, l, m) -> bool:
    """f(x)=a+bx+…+mx¹² 在 [0,1] 恒非负（Bernstein 十二次系数充分准则）。

    Bernstein 系数 ``B_k=Σ_{j=0}^k C(k,j)/C(12,j)·a_j``，全非负则多项式在
    [0,1] 恒非负（充分条件，有理数上比较）。
    """
    coeffs = [sp.Rational(v) for v in (a, b, c, d, e, f, g, h, i, j, k, l, m)]
    return _bernstein(12, coeffs)


def check_thirteenth(a, b, c, d, e, f, g, h, i, j, k, l, m, n) -> bool:
    """f(x)=a+bx+…+nx¹³ 在 [0,1] 恒非负（Bernstein 十三次系数充分准则）。

    Bernstein 系数 ``B_k=Σ_{j=0}^k C(k,j)/C(13,j)·a_j``，全非负则多项式在
    [0,1] 恒非负（充分条件，有理数上比较）。
    """
    coeffs = [sp.Rational(v) for v in (a, b, c, d, e, f, g, h, i, j, k, l, m, n)]
    return _bernstein(13, coeffs)


def check_fourteenth(a, b, c, d, e, f, g, h, i, j, k, l, m, n, o) -> bool:
    """f(x)=a+bx+…+ox¹⁴ 在 [0,1] 恒非负（Bernstein 十四次系数充分准则）。

    Bernstein 系数 ``B_k=Σ_{j=0}^k C(k,j)/C(14,j)·a_j``，全非负则多项式在
    [0,1] 恒非负（充分条件，有理数上比较）。
    """
    coeffs = [sp.Rational(v) for v in (a, b, c, d, e, f, g, h, i, j, k, l, m, n, o)]
    return _bernstein(14, coeffs)


def check_fifteenth(a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p) -> bool:
    """f(x)=a+bx+…+px¹⁵ 在 [0,1] 恒非负（Bernstein 十五次系数充分准则）。

    Bernstein 系数 ``B_k=Σ_{j=0}^k C(k,j)/C(15,j)·a_j``，全非负则多项式在
    [0,1] 恒非负（充分条件，有理数上比较）。
    """
    coeffs = [sp.Rational(v) for v in
              (a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p)]
    return _bernstein(15, coeffs)


def check_sixteenth(a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q) -> bool:
    """f(x)=a+bx+…+qx¹⁶ 在 [0,1] 恒非负（Bernstein 十六次系数充分准则）。

    Bernstein 系数 ``B_k=Σ_{j=0}^k C(k,j)/C(16,j)·a_j``，全非负则多项式在
    [0,1] 恒非负（充分条件，有理数上比较）。
    """
    coeffs = [sp.Rational(v) for v in
              (a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q)]
    return _bernstein(16, coeffs)


def check_seventeenth(a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r) -> bool:
    """f(x)=a+bx+…+rx¹⁷ 在 [0,1] 恒非负（Bernstein 十七次系数充分准则）。

    Bernstein 系数 ``B_k=Σ_{j=0}^k C(k,j)/C(17,j)·a_j``，全非负则多项式在
    [0,1] 恒非负（充分条件，有理数上比较）。
    """
    coeffs = [sp.Rational(v) for v in
              (a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r)]
    return _bernstein(17, coeffs)


def check_eighteenth(a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s) -> bool:
    """f(x)=a+bx+…+sx¹⁸ 在 [0,1] 恒非负（Bernstein 十八次系数充分准则）。

    Bernstein 系数 ``B_k=Σ_{j=0}^k C(k,j)/C(18,j)·a_j``，全非负则多项式在
    [0,1] 恒非负（充分条件，有理数上比较）。
    """
    coeffs = [sp.Rational(v) for v in
              (a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s)]
    return _bernstein(18, coeffs)


def check_nineteenth(a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t) -> bool:
    """f(x)=a+bx+…+tx¹⁹ 在 [0,1] 恒非负（Bernstein 十九次系数充分准则）。

    Bernstein 系数 ``B_k=Σ_{j=0}^k C(k,j)/C(19,j)·a_j``，全非负则多项式在
    [0,1] 恒非负（充分条件，有理数上比较）。
    """
    coeffs = [sp.Rational(v) for v in
              (a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t)]
    return _bernstein(19, coeffs)


def check_twentieth(a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t, u) -> bool:
    """f(x)=a+bx+…+ux²⁰ 在 [0,1] 恒非负（Bernstein 二十次系数充分准则）。

    Bernstein 系数 ``B_k=Σ_{j=0}^k C(k,j)/C(20,j)·a_j``，全非负则多项式在
    [0,1] 恒非负（充分条件，有理数上比较）。
    """
    coeffs = [sp.Rational(v) for v in
              (a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t, u)]
    return _bernstein(20, coeffs)


def check_twentyfirst(a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t, u, v) -> bool:
    """f(x)=a+bx+…+vx²¹ 在 [0,1] 恒非负（Bernstein 二十一次系数充分准则）。

    Bernstein 系数 ``B_k=Σ_{j=0}^k C(k,j)/C(21,j)·a_j``，全非负则多项式在
    [0,1] 恒非负（充分条件，有理数上比较）。
    """
    coeffs = [sp.Rational(v) for v in
              (a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t, u, v)]
    return _bernstein(21, coeffs)


def check_twentysecond(a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t, u, v, w) -> bool:
    """f(x)=a+bx+…+wx²² 在 [0,1] 恒非负（Bernstein 二十二次系数充分准则）。

    Bernstein 系数 ``B_k=Σ_{j=0}^k C(k,j)/C(22,j)·a_j``，全非负则多项式在
    [0,1] 恒非负（充分条件，有理数上比较）。
    """
    coeffs = [sp.Rational(v) for v in
              (a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t, u, v, w)]
    return _bernstein(22, coeffs)


def check_twentythird(a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t, u, v, w, x) -> bool:
    """f(x)=a+bx+…+wx²³ 在 [0,1] 恒非负（Bernstein 二十三次系数充分准则）。

    Bernstein 系数 ``B_k=Σ_{j=0}^k C(k,j)/C(23,j)·a_j``，全非负则多项式在
    [0,1] 恒非负（充分条件，有理数上比较）。
    """
    coeffs = [sp.Rational(v) for v in
              (a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t, u, v, w, x)]
    return _bernstein(23, coeffs)


def _bernstein(degree: int, coeffs: list[sp.Rational]) -> bool:
    """通用 Bernstein 系数充分准则：各次 Bernstein 系数全非负。"""
    bernstein = []
    for k in range(degree + 1):
        bk = sum(sp.binomial(k, j) / sp.binomial(degree, j) * coeffs[j]
                 for j in range(k + 1))
        bernstein.append(bk)
    return all(_nonneg(v) for v in bernstein)
