"""(ln q)^10 型矩助手：ln⁹(1+(q-1)x)/(1+(q-1)x) 核的闭式归约。

核 ``∫₀¹ P(x)·ln⁹(1+αx)/(1+αx) dx``，α=q−1>0。换元 u=1+αx：

```
M_p = ∫₀¹ x^p ln⁹(1+αx)/(1+αx) dx
    = α^{-(p+1)} ∫₁^q (u-1)^p ln⁹u/u du
```

展开 ``(u-1)^p=Σ_j C(p,j) u^j (-1)^{p-j}``，逐项矩（k=9）：

- j=0：``∫ ln⁹u/u du = ln¹⁰u/10``；
- j≥1：``∫ u^{j-1}ln⁹u du = u^j Σ_{m=0}^9 (−1)^m 9!/(j^{m+1}(9−m)!) ln^{9−m}u``，
  在 u=1 处常数项 ``C=(−1)^9 9!/j^{10}=−362880/j^{10}``（k 奇：F 常数负、
  回代时 ``J=F(q)−C=F(q)+362880/j^{10}``）。

结果即 1、ln q、…、(ln q)¹⁰ 的有理线性组合，无残留 ``Integral``。

实现按基准幂 ``[1, ln q, …, ln¹⁰ q]`` 的有理系数向量做二项式变换，避免符号
表达式在高层数多项式上反复展开导致的膨胀；最后再装配回 SymPy 表达式。
"""

from __future__ import annotations

import sympy as sp

from core.integrals.log_kernel import strip_log_kernel

_K = 9  # 核 ln 幂次；基准常数为 (ln q)^(K+1)
_BASIS = _K + 2  # 1, ln q, …, ln^(K+1) q


def _j_vector(j: int, q: sp.Rational, cache: dict[int, list]) -> list:
    """第 j 个单项矩 J(j) 在基准幂 [1, ln q, …, ln¹⁰ q] 上的有理系数向量。"""
    if j in cache:
        return cache[j]
    v: list = [sp.Integer(0)] * _BASIS
    if j == 0:
        v[10] = sp.Rational(1, 10)
    else:
        fact = sp.factorial(_K)
        for m in range(_K + 1):
            sign = -1 if m % 2 else 1
            coef = sp.Rational(sign * fact, sp.factorial(_K - m)) / j ** (m + 1)
            v[_K - m] += coef * q ** j
        v[0] += sp.Rational((-1) ** (_K + 1) * fact, 1) / j ** (_K + 1)
    cache[j] = v
    return v


def lnq_tenth_moment(P: sp.Expr, x: sp.Symbol, q: sp.Rational) -> sp.Expr:
    """返回 ∫₀¹ P(x)·ln⁹(1+αx)/(1+αx) dx 的闭式（α=q−1）。"""
    alpha = q - 1
    poly = sp.expand(P).as_poly(x)
    lnq = sp.log(q)
    cache: dict[int, list] = {}
    acc: list = [sp.Integer(0)] * _BASIS

    for deg, coef in enumerate(reversed(poly.all_coeffs())):
        if coef == 0:
            continue
        mv: list = [sp.Integer(0)] * _BASIS
        for j in range(deg + 1):
            jv = _j_vector(j, q, cache)
            binom = sp.binomial(deg, j) * (-1) ** (deg - j)
            for k in range(_BASIS):
                mv[k] += binom * jv[k]
        scale = alpha ** (-(deg + 1))
        for k in range(_BASIS):
            acc[k] += sp.sympify(coef) * mv[k] * scale

    return sp.expand(sum(acc[k] * lnq ** k for k in range(_BASIS)))


def make_lnq_tenth_assistant():
    """构造求解核心钩子 ``assistant(x, expr, lo, hi, q, q2, s) -> Expr``。"""

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                  q: sp.Rational, q2: sp.Rational | None, s: int) -> sp.Expr:
        P = strip_log_kernel(expr, x)
        return lnq_tenth_moment(P, x, q)

    return assistant
