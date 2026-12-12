"""第 44 型 Li₂(q)（二重对数函数）模板：下界 / 上界双 spec，0<q<1。

文章模板（``q`` 为有理自变量）::

    Li₂(q) = ∫₀¹ -ln(1-qx)/x dx

    下界核 K_L = ln(1/(1-qx))：∫ (1-x)^n (u/x + v + w x) K_L dx
    上界核 K_U = qx/(1-qx) + ln(1-qx)：同多项式 × K_U

固定 ``1/x`` 项产 Li₂ 原子；上界核的 1/x 矩另含 ``-ln(1-q)`` 辅助原子，
由 v,w 槽抵消。求解器线性重构要求 integrand 对系数齐次（all-zero 时为 0），
故把 ``1/x`` 也设为待定系数槽 ``u``（n_vars=3），Li₂ 行强制 ``u=1``；
``v,w`` 为文章的 ``a,b``。

- ``li2_q``：下界核，目标 ``Li₂(q)-r``，用于 ``Li₂(q) > r``；
- ``li2_q_upper``：上界核，目标 ``r-Li₂(q)``，用于 ``Li₂(q) < r``。

方向路由在 ``orchestrator/decompose.py`` 的 ``_leaf_request`` 完成（同 Ein/ϖ 先例）。
"""

from __future__ import annotations

import sympy as sp

from core.latex import (common_denom, extract_gcd, one_minus_pow,
                        poly_latex, wrap_poly)
from core.nonnegative import check_quadratic
from core.solver import TypeSpec
from core.integrals.li2 import LI2, li2_kernel, make_li2_assistant


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


def _nonnegative(coeffs: dict) -> bool:
    # u/x + v + w x = (u + v x + w x²)/x；x>0，故等价 Q=u+v x+w x² 在 [0,1] 非负。
    u, v, w = _values(coeffs)
    return check_quadratic(u, v, w)


def _kernel_latex(q: sp.Rational, upper: bool) -> str:
    qx = sp.latex(q * sp.Symbol("x"))
    den = sp.latex(1 - q * sp.Symbol("x"))
    if upper:
        # 文章 1164 worked example 符号：qx/(1-qx) + ln(1-qx)（散文 -ln 为笔误）。
        return (r"\left(\frac{" + qx + r"}{" + den + r"}+\ln\left("
                + den + r"\right)\right)")
    return r"\ln\left(\frac{1}{" + den + r"}\right)"


def _render(m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1,
            upper: bool = False) -> str:
    u, v, w = _values(coeffs)
    # 1/x 槽位在解中恒为 1，按文章习惯渲染成固定 1/x；其余 v+wx 走公分母排版。
    if u == 1:
        u_part = r"\frac{1}{x}"
    else:
        u_part = r"\frac{" + sp.latex(u) + r"}{x}"

    nums, denom = common_denom([v, w])
    inner, g = extract_gcd(nums)
    poly = poly_latex(inner)
    poly_part = "" if poly == "0" else wrap_poly(poly)
    if poly_part:
        if denom == 1 and g == 1:
            vw = poly_part
        else:
            vw = (r"\frac{" + (f"{g}{poly_part}" if g > 1 else poly_part)
                  + r"}{" + str(denom) + r"}")
        inner_poly = f"{u_part}+{vw}"
    else:
        inner_poly = u_part

    om = one_minus_pow(n)
    left = (f"{om}\\left({inner_poly}\\right)" if om
            else f"\\left({inner_poly}\\right)")
    return f"{left}{_kernel_latex(q, upper)}"


def _constant_latex(q: sp.Rational) -> str:
    return r"\operatorname{Li}_{2}\left(" + sp.latex(q) + r"\right)"


def _make(name: str, upper: bool) -> TypeSpec:
    def integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                  s: int = 1) -> sp.Expr:
        u, v, w = _values(coeffs)
        kernel = li2_kernel(x, q, upper)
        return (1 - x) ** n * (u / x + v + w * x) * kernel

    return TypeSpec(
        name=name,
        n_vars=3,
        constant=lambda q: LI2(q),
        basis=lambda q: [sp.log(1 - q)],
        integrand=integrand,
        nonnegative=_nonnegative,
        render_integrand=lambda m, n, c, q, s=1, up=upper: _render(
            m, n, c, q, s, up),
        power_role="argument",
        constant_latex=_constant_latex,
        integral_assistant=make_li2_assistant("upper" if upper else "lower"),
    )


li2_q_spec = _make("li2_q", upper=False)
li2_q_upper_spec = _make("li2_q_upper", upper=True)
