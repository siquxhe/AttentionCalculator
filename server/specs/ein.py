"""第 43 型 Ein(q)（指数积分）模板：下界 / 上界双 spec。

文章模板（``q>0``）::

    Ein(q) = ∫₀¹ (1-e^{-qx})/x dx

    下界核 K_L = 1-e^{-qx}：∫ (1-x)^n (u/x + v + w x) K_L dx
    上界核 K_U = qx-1+e^{-qx}：同多项式 × K_U

其中固定的 ``1/x`` 项产 Ein 原子。求解器的线性重构要求 integrand 对系数齐次
（all-zero 时为 0），故把 ``1/x`` 也设为一个待定系数槽 ``u``（n_vars=3），
Ein 行强制 ``u=1``；``v,w`` 为文章的 ``a,b``。

- ``ein_q``：下界核，目标 ``Ein(q)-r``，用于 ``Ein(q) > r``；
- ``ein_q_upper``：上界核，目标 ``r-Ein(q)``，用于 ``Ein(q) < r``。

方向路由在 ``orchestrator/decompose.py`` 的 ``_leaf_request`` 完成（同 ϖ 先例）。
"""

from __future__ import annotations

import sympy as sp

from core.latex import (common_denom, extract_gcd, frac, one_minus_pow,
                        poly_latex, wrap_poly)
from core.nonnegative import check_quadratic
from core.solver import TypeSpec
from core.integrals.ein import EIN, make_ein_assistant


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


def _nonnegative(coeffs: dict) -> bool:
    # u/x + v + w x = (u + v x + w x²)/x；x>0，故等价 Q=u+v x+w x² 在 [0,1] 非负。
    u, v, w = _values(coeffs)
    return check_quadratic(u, v, w)


def _qx_latex(q: sp.Rational) -> str:
    if q == 1:
        return "x"
    return f"{sp.latex(q)}x"


def _kernel_latex(q: sp.Rational, upper: bool) -> str:
    qx = _qx_latex(q)
    exp = f"-{qx}"
    exp_tex = f"e^{{{exp}}}"  # 双花括号转义出字面 { }，得到 e^{-2x}
    if upper:
        return r"\left(" + f"{qx}-1+{exp_tex}" + r"\right)"
    return r"\left(1-" + exp_tex + r"\right)"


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
            vw = frac(f"{g}{poly_part}" if g > 1 else poly_part, str(denom))
        inner_poly = f"{u_part}+{vw}"
    else:
        inner_poly = u_part

    om = one_minus_pow(n)
    left = (f"{om}\\left({inner_poly}\\right)" if om
            else f"\\left({inner_poly}\\right)")
    return f"{left}{_kernel_latex(q, upper)}"


def _constant_latex(q: sp.Rational) -> str:
    return r"\operatorname{Ein}\left(" + sp.latex(q) + r"\right)"


def _make(name: str, upper: bool) -> TypeSpec:
    def integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                  s: int = 1) -> sp.Expr:
        u, v, w = _values(coeffs)
        kernel = (q * x - 1 + sp.exp(-q * x)) if upper else (1 - sp.exp(-q * x))
        return (1 - x) ** n * (u / x + v + w * x) * kernel

    return TypeSpec(
        name=name,
        n_vars=3,
        constant=lambda q: EIN(q),
        basis=lambda q: [sp.exp(-q)],
        integrand=integrand,
        nonnegative=_nonnegative,
        render_integrand=lambda m, n, c, q, s=1, up=upper: _render(
            m, n, c, q, s, up),
        power_role="argument",
        constant_latex=_constant_latex,
        integral_assistant=make_ein_assistant("upper" if upper else "lower"),
    )


ein_q_spec = _make("ein_q", upper=False)
ein_q_upper_spec = _make("ein_q_upper", upper=True)
