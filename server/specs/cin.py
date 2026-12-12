"""第 42 型 Cin(q) 余弦积分模板：下界 / 上界双 spec，q>0。

文章模板（``q`` 为有理自变量）::

    Cin(q) = ∫₀¹ (1-cos(qx))/x dx

    下界核 K_L = 1-cos(qx)：∫ (1-x)^n (u/x + v + w x + z x²) K_L dx
    上界核 K_U = q²x²/2 - 1 + cos(qx)：同多项式 × K_U

固定 ``1/x`` 项产 Cin 原子；上界核的 1/x 矩另含 ``q²/4`` 有理项，由 v,w,z 槽抵消。
求解器线性重构要求 integrand 对系数齐次（all-zero 时为 0），故把 ``1/x`` 也设为
待定系数槽 ``u``（n_vars=4），Cin 行强制 ``u=1``；``v,w,z`` 为文章的 ``a,b,c``。

- ``cin_q``：下界核，目标 ``Cin(q)-r``，用于 ``Cin(q) > r``；
- ``cin_q_upper``：上界核，目标 ``r-Cin(q)``，用于 ``Cin(q) < r``。

Ci(q)=γ+ln q−Cin(q) 走加法链（γ、ln_q 已落地），不在本双 spec 内。
方向路由在 ``orchestrator/decompose.py`` 的 ``_leaf_request`` 完成（同 Ein/Li₂/Si 先例）。
"""

from __future__ import annotations

import sympy as sp

from core.latex import frac, one_minus_pow, render_quadratic_poly, wrap_poly
from core.nonnegative import check_cubic
from core.solver import TypeSpec
from core.integrals.cin import CIN, make_cin_assistant, cin_kernel


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


def _nonnegative(coeffs: dict) -> bool:
    # u/x + v + w x + z x² = (u + v x + w x² + z x³)/x；x>0，
    # 故等价三次分子 Q=u+v x+w x²+z x³ 在 [0,1] 非负（Bernstein 充分准则）。
    u, v, w, z = _values(coeffs)
    return check_cubic(u, v, w, z)


def _kernel_latex(q: sp.Rational, upper: bool) -> str:
    x = sp.Symbol("x")
    return r"\left(" + sp.latex(cin_kernel(x, q, upper)) + r"\right)"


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
    return r"\operatorname{Cin}\left(" + sp.latex(q) + r"\right)"


def _make(name: str, upper: bool) -> TypeSpec:
    def integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                  s: int = 1) -> sp.Expr:
        u, v, w, z = _values(coeffs)
        kernel = cin_kernel(x, q, upper)
        return (1 - x) ** n * (u / x + v + w * x + z * x ** 2) * kernel

    return TypeSpec(
        name=name,
        n_vars=4,
        constant=lambda q: CIN(q),
        basis=lambda q: [sp.sin(q), sp.cos(q)],
        integrand=integrand,
        nonnegative=_nonnegative,
        render_integrand=lambda m, n, c, q, s=1, up=upper: _render(
            m, n, c, q, s, up),
        power_role="argument",
        constant_latex=_constant_latex,
        integral_assistant=make_cin_assistant("upper" if upper else "lower"),
    )


cin_q_spec = _make("cin_q", upper=False)
cin_q_upper_spec = _make("cin_q_upper", upper=True)
