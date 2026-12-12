"""第 41 型 Si(q) 正弦积分模板：下界 / 上界双 spec，q>0。

文章模板（``q`` 为有理自变量）::

    Si(q) = ∫₀¹ sin(qx)/x dx

    下界核 K_L = sin(qx)：∫ (1-x)^n (u/x + v + w x + z x²) K_L dx
    上界核 K_U = qx - sin(qx)：同多项式 × K_U

固定 ``1/x`` 项产 Si 原子；上界核的 1/x 矩另含 ``q`` 有理项，由 v,w,z 槽抵消。
求解器线性重构要求 integrand 对系数齐次（all-zero 时为 0），故把 ``1/x`` 也设为
待定系数槽 ``u``（n_vars=4），Si 行强制 ``u=1``；``v,w,z`` 为文章的 ``a,b,c``。

- ``si_q``：下界核，目标 ``Si(q)-r``，用于 ``Si(q) > r``；
- ``si_q_upper``：上界核，目标 ``r-Si(q)``，用于 ``Si(q) < r``。

方向路由在 ``orchestrator/decompose.py`` 的 ``_leaf_request`` 完成（同 Ein/Li₂ 先例）。
"""

from __future__ import annotations

import sympy as sp

from core.latex import (frac, one_minus_pow, render_quadratic_poly, wrap_poly)
from core.nonnegative import check_cubic
from core.solver import TypeSpec
from core.integrals.si import SI, make_si_assistant, si_kernel


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


def _nonnegative(coeffs: dict) -> bool:
    # u/x + v + w x + z x² = (u + v x + w x² + z x³)/x；x>0，
    # 故等价三次分子 Q=u+v x+w x²+z x³ 在 [0,1] 非负（Bernstein 充分准则）。
    u, v, w, z = _values(coeffs)
    return check_cubic(u, v, w, z)


def _kernel_latex(q: sp.Rational, upper: bool) -> str:
    qx = sp.latex(q * sp.Symbol("x"))
    if upper:
        return r"\left(" + qx + r"-\sin\left(" + qx + r"\right)\right)"
    return r"\sin\left(" + qx + r"\right)"


def _render(m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1,
            upper: bool = False) -> str:
    u, v, w, z = _values(coeffs)
    # 1/x 槽位在解中恒为 1，按文章习惯渲染成固定 1/x；其余 v+wx+zx² 走公分母排版。
    if u == 1:
        u_part = r"\frac{1}{x}"
    else:
        u_part = r"\frac{" + sp.latex(u) + r"}{x}"

    poly, denom, g = render_quadratic_poly(v, w, z)
    poly_part = "" if poly == "0" else wrap_poly(poly)
    if poly_part:
        if denom == 1 and g == 1:
            vwz = poly_part
        else:
            vwz = frac(f"{g}{poly_part}" if g > 1 else poly_part, str(denom))
        inner_poly = f"{u_part}+{vwz}"
    else:
        inner_poly = u_part

    om = one_minus_pow(n)
    left = (f"{om}\\left({inner_poly}\\right)" if om
            else f"\\left({inner_poly}\\right)")
    return f"{left}{_kernel_latex(q, upper)}"


def _constant_latex(q: sp.Rational) -> str:
    return r"\operatorname{Si}\left(" + sp.latex(q) + r"\right)"


def _make(name: str, upper: bool) -> TypeSpec:
    def integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                  s: int = 1) -> sp.Expr:
        u, v, w, z = _values(coeffs)
        kernel = si_kernel(x, q, upper)
        return (1 - x) ** n * (u / x + v + w * x + z * x ** 2) * kernel

    return TypeSpec(
        name=name,
        n_vars=4,
        constant=lambda q: SI(q),
        basis=lambda q: [sp.sin(q), sp.cos(q)],
        integrand=integrand,
        nonnegative=_nonnegative,
        render_integrand=lambda m, n, c, q, s=1, up=upper: _render(
            m, n, c, q, s, up),
        power_role="argument",
        constant_latex=_constant_latex,
        integral_assistant=make_si_assistant("upper" if upper else "lower"),
    )


si_q_spec = _make("si_q", upper=False)
si_q_upper_spec = _make("si_q_upper", upper=True)
