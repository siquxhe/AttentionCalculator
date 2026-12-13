"""erf(q) 高斯核矩助手（原理文章第 45 型）。

定义
----
``ERFPI(q) = sqrt(pi) * erf(q)``（自定义占位函数，sympy 不求值）。

高斯单项式矩::

    J_k(q) = ∫_0^1 x^k e^{-q^2 x^2} dx

递推（分部积分，按奇偶回到 J_0 / J_1）::

    J_0 = ERFPI(q) / (2 q)                     （因 sqrt(pi) erf(q) = 2 q J_0）
    J_1 = (1 - e^{-q^2}) / (2 q^2)
    J_k = -e^{-q^2}/(2 q^2) + (k-1)/(2 q^2) J_{k-2}   (k >= 2)

故任意多项式 P(x) 与高斯核的积分只张成 ``{ERFPI(q), e^{-q^2}, 1}`` 的有理线性
组合。闭式系数与 mpmath 数值积分交叉核对（见 ``server/tests/test_erf.py``）。

注意
----
erf 核没有 Ein/Si 那种 ``1/x`` 奇异项，常数多项式 ``P=1``（n=0 的常数系数槽）
也必须走 J_0 闭式；若助手对 ``p`` 不含 x 时返回 ``None``，求解器会回退
``sp.integrate(exp(-q²x²))`` 得到**真实** ``sqrt(pi)*erf(q)``，与占位原子
``ERFPI(q)`` 不一致，污染线性系统（探针实测 TypeError）。
"""

from __future__ import annotations

import sympy as sp

#: ERFPI(q) = sqrt(pi)·erf(q) 目标原子（与 EIN 同型的应用函数占位符）。
ERFPI = sp.Function("ERFPI")


def erfpi_atom(q: sp.Rational) -> sp.Expr:
    return ERFPI(q)


def gaussian_moment(k: int, q: sp.Rational,
                    cache: dict[int, sp.Expr]) -> sp.Expr:
    """``J_k = ∫_0^1 x^k e^{-q²x²} dx``，返回 ``ERFPI(q)``、``e^{-q²}``、有理的组合。"""
    if k in cache:
        return cache[k]
    if k == 0:
        val = ERFPI(q) / (2 * q)
    elif k == 1:
        val = (1 - sp.exp(-q**2)) / (2 * q**2)
    else:
        # 全程用 sympy 有理数，避免 Python int/int 除法产生 float 污染线性系统。
        val = (-sp.exp(-q**2) / (2 * q**2)
               + sp.Rational(k - 1, 2 * q**2)
               * gaussian_moment(k - 2, q, cache))
    val = sp.expand(val)
    cache[k] = val
    return val


def _extract_poly(expr: sp.Expr, x: sp.Symbol, q: sp.Rational) -> sp.Expr:
    """从 ``P(x)·e^{-q²x²}`` 中剥离含 ``exp`` 的核因子，返回普通多项式 P。"""
    # 整体除以核因子：乘积式与 sp.expand 后的和式都能约出纯多项式 P
    # （逐因子扫描在展开和式上会把整个 Add 当一个因子而误得 P=1）。
    kernel = sp.exp(-q ** 2 * x ** 2)
    p = sp.expand(expr / kernel)
    if p.has(sp.exp):  # 理论上不触发；兜底退回逐因子扫描（乘积式）
        poly = sp.Integer(1)
        for f in expr.as_ordered_factors():
            if f.has(sp.exp):
                continue
            poly *= f
        p = sp.expand(poly)
    return p


def make_erf_assistant():
    """构造求解核心钩子 ``assistant(x, expr, lo, hi, q, q2, s) -> Expr|None``。

    对高斯核积分返回不含 ``Integral`` 的闭式；任何无法识别的表达式返回 ``None``
    交回 sympy 通用积分（本助手只挂在 erfpi_q 规格上，故不会误伤其他核）。
    """

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                   q: sp.Rational, q2: sp.Rational | None, s: int) -> sp.Expr | None:
        p = _extract_poly(expr, x, q)
        if p == 0:
            return sp.Integer(0)
        # 常数多项式（含 P=1）也走矩闭式，不能因 p 不含 x 而返回 None。
        poly = sp.Poly(sp.expand(p), x)
        cache: dict[int, sp.Expr] = {}
        total = sp.Integer(0)
        for j, coef in enumerate(reversed(poly.all_coeffs())):
            if coef != 0:
                total += coef * gaussian_moment(j, q, cache)
        return sp.expand(total)

    return assistant
