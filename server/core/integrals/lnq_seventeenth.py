"""(ln q)^17 型矩助手：ln¹⁶(1+(q-1)x)/(1+(q-1)x) 核的闭式归约。

核 ``∫₀¹ P(x)·ln¹⁶(1+αx)/(1+αx) dx``，α=q−1>0。换元 u=1+αx：

```
M_p = ∫₀¹ x^p ln¹⁶(1+αx)/(1+αx) dx
    = α^{-(p+1)} ∫₁^q (u-1)^p ln¹⁶u/u du
```

展开 ``(u-1)^p=Σ_j C(p,j) u^j (-1)^{p-j}``，逐项矩（k=16）：

- j=0：``∫ ln¹⁶u/u du = ln¹⁷u/17``；
- j≥1：``∫ u^{j-1}ln¹⁶u du = u^j Σ_{m=0}^{16} (−1)^m 16!/(j^{m+1}(16−m)!) ln^{16−m}u``，
  在 u=1 处常数项 ``F(1)=(−1)^16 16!/j^{17}=+16!/j^{17}``（k 偶：F 常数为正，
  回代时 ``J=F(q)−F(1)=F(q)−16!/j^{17}``）。

结果即 1、ln q、…、(ln q)¹⁷ 的有理线性组合，无残留 ``Integral``。

实现按基准幂 ``[1, ln q, …, ln¹⁷ q]`` 的有理系数向量做二项式变换，避免符号
表达式在高层数多项式上反复展开导致的膨胀。沿用 n=16 助手的**单单项式矩**
``M_d``（只依赖 (q,d)）缓存：搜索时同一 (m,n) 的 18 个基多项式为
``x^{m+i}(1−x)^n``，其矩可由 ``M_{m+i+k}`` 的二项式线性组合得到，跨 (m,n,i)
复用同一批 d，避免每个组合都重算内层二项式变换（n≥17 高次搜索的主要重复开销）。
"""

from __future__ import annotations

import sympy as sp

from core.integrals.log_kernel import strip_log_kernel

_K = 16  # 核 ln 幂次；基准常数为 (ln q)^(K+1)
_BASIS = _K + 2  # 1, ln q, …, ln^(K+1) q

# 模块级单项矩缓存：J(j) 只依赖 (q, j)，跨 (m,n) 组合与 18 个基多项式复用。
_J_CACHE: dict[tuple, list] = {}
# 模块级单单项式矩缓存：M_d 只依赖 (q, d)，跨 (m,n,i) 复用（高次搜索剪枝）。
_M_CACHE: dict[tuple, list] = {}


def _j_vector(j: int, q: sp.Rational) -> list:
    """第 j 个单项矩 J(j) 在基准幂 [1, ln q, …, ln¹⁷ q] 上的有理系数向量。"""
    key = (q, j)
    cached = _J_CACHE.get(key)
    if cached is not None:
        return cached
    v: list = [sp.Integer(0)] * _BASIS
    if j == 0:
        v[_K + 1] = sp.Rational(1, _K + 1)
    else:
        fact = sp.factorial(_K)
        for m in range(_K + 1):
            sign = -1 if m % 2 else 1
            coef = sp.Rational(sign * fact, sp.factorial(_K - m)) / j ** (m + 1)
            v[_K - m] += coef * q ** j
        # F(1)=(−1)^K K!/j^(K+1)；定积分 J=F(q)−F(1)，故常数项减去该值。
        const = sp.Rational((-1) ** _K * fact, 1) / j ** (_K + 1)
        v[0] -= const
    _J_CACHE[key] = v
    return v


def _monomial_moment(d: int, q: sp.Rational) -> list:
    """``M_d=∫₀¹ x^d ln¹⁶(1+αx)/(1+αx) dx`` 的基准幂有理系数向量（带缓存）。"""
    key = (q, d)
    cached = _M_CACHE.get(key)
    if cached is not None:
        return cached
    alpha = q - 1
    mv: list = [sp.Integer(0)] * _BASIS
    for j in range(d + 1):
        jv = _j_vector(j, q)
        binom = sp.binomial(d, j) * (-1) ** (d - j)
        for k in range(_BASIS):
            mv[k] += binom * jv[k]
    scale = alpha ** (-(d + 1))
    for k in range(_BASIS):
        mv[k] *= scale
    _M_CACHE[key] = mv
    return mv


def lnq_seventeenth_moment(P: sp.Expr, x: sp.Symbol, q: sp.Rational) -> sp.Expr:
    """返回 ∫₀¹ P(x)·ln¹⁶(1+αx)/(1+αx) dx 的闭式（α=q−1）。"""
    poly = sp.expand(P).as_poly(x)
    lnq = sp.log(q)
    acc: list = [sp.Integer(0)] * _BASIS

    for deg, coef in enumerate(reversed(poly.all_coeffs())):
        if coef == 0:
            continue
        mv = _monomial_moment(deg, q)
        for k in range(_BASIS):
            acc[k] += sp.sympify(coef) * mv[k]

    return sp.expand(sum(acc[k] * lnq ** k for k in range(_BASIS)))


def make_lnq_seventeenth_assistant():
    """构造求解核心钩子 ``assistant(x, expr, lo, hi, q, q2, s) -> Expr``。"""

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                  q: sp.Rational, q2: sp.Rational | None, s: int) -> sp.Expr:
        P = strip_log_kernel(expr, x)
        return lnq_seventeenth_moment(P, x, q)

    return assistant
