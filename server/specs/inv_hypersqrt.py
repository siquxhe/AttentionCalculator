"""反双曲正弦 / 反双曲余弦类平方根核模板。

- ``arsinh_q``：∫₀¹ x^m(1−x)^n(a+bx+cx²)/√(1+(qx)²) dx，结果为
  ``arsinh q``、``√(1+q²)``、1 的有理线性组合；q>0，二次多项式非负判定
  ``check_quadratic``。
- ``arcosh_q``：∫₀¹ x^m(1−x)^n(a+bx)/√(1+(q²−1)x²) dx，结果为
  ``√(q²−1)·arcosh q`` 与 1 的线性组合。

Route A（二次数域 K=Q(√d) 系数升级，2026-12-07 落地）：待证差式
``arcosh q − r = C/u − r``（C=u·arcosh q，u=√(q²−1)）的主基准系数
``1/u∈K`` 为无理代数数；求解器系数域放开到 K 后，待定系数 a、b 落在
``Q(√d)``，非负判定走 ``core/quadratic.py`` 的代数数精确符号检验。
"""

from __future__ import annotations

import sympy as sp

from core.latex import (frac, one_minus_pow, render_quadratic_poly,
                        var_pow, wrap_poly)
from core.nonnegative import check_quadratic
from core.quadratic import Quad
from core.integrals.arcosh import make_arcosh_assistant
from core.solver import TypeSpec


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


# --------------------------------------------------------------------------- #
# arsinh q
# --------------------------------------------------------------------------- #

def _arsinh_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                      s: int = 1) -> sp.Expr:
    a, b, c = _values(coeffs)
    return x ** m * (1 - x) ** n * (a + b * x + c * x ** 2) / sp.sqrt(1 + (q * x) ** 2)


def _arsinh_nonnegative(coeffs: dict) -> bool:
    a, b, c = _values(coeffs)
    return check_quadratic(a, b, c)


def _arsinh_render(m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> str:
    a, b, c = _values(coeffs)
    poly, denom, g = render_quadratic_poly(a, b, c)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    xx = sp.symbols("x")
    den_inner = sp.latex(sp.sqrt(1 + (q * xx) ** 2))
    den = f"{denom}({den_inner})" if denom > 1 else den_inner
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}"
    out = frac(num, den)
    return f"{g}{out}" if g > 1 else out


arsinh_q = TypeSpec(
    name="arsinh_q",
    n_vars=3,
    constant=lambda q: sp.asinh(q),
    basis=lambda q: [sp.sqrt(1 + q ** 2)],
    integrand=_arsinh_integrand,
    nonnegative=_arsinh_nonnegative,
    render_integrand=_arsinh_render,
    power_role="argument",
    constant_latex=lambda q: f"\\operatorname{{arsinh}} {sp.latex(q)}",
    integrate_options={"manual": True},
)


# --------------------------------------------------------------------------- #
# arcosh q（Route A：K=Q(√d) 系数，已接入注册表）
# --------------------------------------------------------------------------- #

def _arcosh_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                      s: int = 1) -> sp.Expr:
    a, b = _values(coeffs)
    u2 = q ** 2 - 1
    return x ** m * (1 - x) ** n * (a + b * x) / sp.sqrt(1 + u2 * x ** 2)


def _arcosh_nonnegative(coeffs: dict) -> bool:
    """一次多项式 a+bx 在 [0,1] 恒非负：两端 a≥0、a+b≥0（K 内代数数精确判定）。"""
    a, b = _values(coeffs)
    qa = Quad.from_expr_auto(a)
    qb = Quad.from_expr_auto(b)
    return qa.is_nonneg() and (qa + qb).is_nonneg()


def _quad_term(coef: Quad, var: str) -> str:
    """K 系数的单项排版；``var`` 为空表示常数项。含两分量的系数加括号。"""
    if coef.is_rational:
        c = coef.r0
        if c == 0:
            return ""
        if var == "":
            return sp.latex(c)
        if c == 1:
            return var
        if c == -1:
            return f"-{var}"
        return f"{sp.latex(c)}{var}"
    s = coef.latex()
    return s if var == "" else f"\\left({s}\\right){var}"


def _arcosh_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                   s: int = 1) -> str:
    a, b = _values(coeffs)
    qa = Quad.from_expr_auto(a)
    qb = Quad.from_expr_auto(b)
    parts = [t for t in (_quad_term(qa, ""), _quad_term(qb, "x")) if t]
    poly = " + ".join(parts) if parts else "0"
    poly_part = "" if poly == "1" else wrap_poly(poly)
    xx = sp.symbols("x")
    den_inner = sp.latex(sp.sqrt(1 + (q ** 2 - 1) * xx ** 2))
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}"
    return frac(num, den_inner)


def _arcosh_constant(q: sp.Rational) -> sp.Expr:
    """主基准项 C = u·arcosh q，u=√(q²−1)（SymPy 内部写作 asinh(u)）。"""
    u = sp.sqrt(q ** 2 - 1)
    return u * sp.asinh(u)


def _arcosh_target(q: sp.Rational, comparison: str, r: sp.Rational) -> sp.Expr:
    """待证差式 arcosh q − r = C/u − r；主基准系数 1/u∈K（Route A）。"""
    u = sp.sqrt(q ** 2 - 1)
    C = u * sp.asinh(u)
    return sp.expand(C / u - r if comparison == ">" else r - C / u)


def _arcosh_target_latex(q: sp.Rational, comparison: str, r: sp.Rational) -> str:
    body = f"\\operatorname{{arcosh}} {sp.latex(q)}"
    return f"{body} - {sp.latex(r)}" if comparison == ">" else f"{sp.latex(r)} - {body}"


arcosh_q = TypeSpec(
    name="arcosh_q",
    n_vars=2,
    constant=_arcosh_constant,
    basis=lambda q: [],
    integrand=_arcosh_integrand,
    nonnegative=_arcosh_nonnegative,
    render_integrand=_arcosh_render,
    power_role="argument",
    constant_latex=lambda q: f"\\operatorname{{arcosh}} {sp.latex(q)}",
    target=_arcosh_target,
    target_latex=_arcosh_target_latex,
    integrate_options={"manual": True},
    integral_assistant=make_arcosh_assistant(),
)
