"""批次 B：e^q 与 ln q 两类对偶模板。

- e_q：∫₀¹ x^m(1-x)^n(a+bx)e^{qx} dx，结果为 e^q、有理数的线性组合；
- ln_q：∫₀¹ x^m(1-x)^n(a+bx)/(1+(q-1)x)^s dx，结果为 ln q、有理数的线性组合；
  分母幂次 s 作为搜索维度，s>1 用于扩大大 q 收敛半径。
power 在此类中是自变量 q（有理数）。
"""

from __future__ import annotations

import sympy as sp

from core.latex import (common_denom, frac, one_minus_pow, poly_latex,
                         render_cubic_poly, render_linear_poly,
                         render_quadratic_poly, render_quartic_poly,
                         render_quintic_poly, render_sixth_poly,
                         render_seventh_poly, render_eighth_poly,
                         render_ninth_poly, render_tenth_poly,
                         render_eleventh_poly, render_twelfth_poly,
                         render_thirteenth_poly, render_fourteenth_poly,
                         render_fifteenth_poly, render_sixteenth_poly,
                         render_seventeenth_poly, render_eighteenth_poly,
                         render_nineteenth_poly, render_twentieth_poly,
                         render_twentyfirst_poly,
                         render_twentysecond_poly,
                         render_twentythird_poly,
                         var_pow, wrap_poly)
from core.nonnegative import (check_cubic, check_linear, check_quadratic,
                              check_quartic, check_quintic, check_sixth,
                              check_seventh, check_eighth, check_ninth,
                              check_tenth, check_eleventh, check_twelfth,
                              check_thirteenth, check_fourteenth,
                              check_fifteenth, check_sixteenth,
                              check_seventeenth, check_eighteenth,
                              check_nineteenth, check_twentieth,
                              check_twentyfirst,
                              check_twentysecond,
                              check_twentythird)
from core.solver import TypeSpec
from core.integrals.exp_trig import make_assistant
from core.integrals.lnq_base import make_lnq_base_assistant
from core.integrals.lnq_cube import make_lnq_cube_assistant
from core.integrals.lnq_fourth import make_lnq_fourth_assistant
from core.integrals.lnq_fifth import make_lnq_fifth_assistant
from core.integrals.lnq_sixth import make_lnq_sixth_assistant
from core.integrals.lnq_seventh import make_lnq_seventh_assistant
from core.integrals.lnq_eighth import make_lnq_eighth_assistant
from core.integrals.lnq_ninth import make_lnq_ninth_assistant
from core.integrals.lnq_tenth import make_lnq_tenth_assistant
from core.integrals.lnq_eleventh import make_lnq_eleventh_assistant
from core.integrals.lnq_twelfth import make_lnq_twelfth_assistant
from core.integrals.lnq_thirteenth import make_lnq_thirteenth_assistant
from core.integrals.lnq_fourteenth import make_lnq_fourteenth_assistant
from core.integrals.lnq_fifteenth import make_lnq_fifteenth_assistant
from core.integrals.lnq_sixteenth import make_lnq_sixteenth_assistant
from core.integrals.lnq_seventeenth import make_lnq_seventeenth_assistant
from core.integrals.lnq_eighteenth import make_lnq_eighteenth_assistant
from core.integrals.lnq_nineteenth import make_lnq_nineteenth_assistant
from core.integrals.lnq_twentieth import make_lnq_twentieth_assistant
from core.integrals.lnq_twentyfirst import make_lnq_twentyfirst_assistant
from core.integrals.lnq_twentysecond import make_lnq_twentysecond_assistant
from core.integrals.lnq_twentythird import make_lnq_twentythird_assistant


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


# ---------- e_q ----------

def _eq_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> sp.Expr:
    a, b = _values(coeffs)
    return x ** m * (1 - x) ** n * (a + b * x) * sp.exp(q * x)


def _eq_nonnegative(coeffs: dict) -> bool:
    a, b = _values(coeffs)
    return check_linear(a, b)


def _eq_render(m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> str:
    a, b = _values(coeffs)
    if a == 0:
        nums, denom = common_denom([b])
        poly = poly_latex(nums)
        poly_part = "" if poly == "1" else wrap_poly(poly)
        body = f"{var_pow(m + 1)}{one_minus_pow(n)}{poly_part}e^{{{sp.latex(q)}x}}"
        return frac(body, str(denom))
    poly, denom, g = render_linear_poly(a, b)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    body = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}e^{{{sp.latex(q)}x}}"
    out = frac(body, str(denom))
    return f"{g}{out}" if g > 1 else out


eq_spec = TypeSpec(
    name="e_q",
    n_vars=2,
    constant=lambda q: sp.exp(q),
    basis=lambda q: [],
    integrand=_eq_integrand,
    nonnegative=_eq_nonnegative,
    render_integrand=_eq_render,
    power_role="argument",
    constant_latex=lambda q: f"e^{{{sp.latex(q)}}}",
    integral_assistant=make_assistant("exp_q"),
)


# ---------- ln_q ----------

def _lnq_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> sp.Expr:
    a, b = _values(coeffs)
    return x ** m * (1 - x) ** n * (a + b * x) / (1 + (q - 1) * x) ** s


def _lnq_nonnegative(coeffs: dict) -> bool:
    a, b = _values(coeffs)
    return check_linear(a, b)


def _lnq_render(m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> str:
    a, b = _values(coeffs)
    poly, denom, g = render_linear_poly(a, b)
    poly_part = wrap_poly(poly)
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}"
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    den = inner if s == 1 else f"({inner})^{{{s}}}"
    den = f"{denom}({den})" if denom > 1 else den
    out = frac(num, den)
    return f"{g}{out}" if g > 1 else out


lnq_spec = TypeSpec(
    name="ln_q",
    n_vars=2,
    constant=lambda q: sp.log(q),
    basis=lambda q: [],
    integrand=_lnq_integrand,
    nonnegative=_lnq_nonnegative,
    render_integrand=_lnq_render,
    power_role="argument",
    constant_latex=lambda q: f"\\ln {sp.latex(q)}",
    denom_powers=(1, 2, 3),
    integral_assistant=make_lnq_base_assistant(),
)


# ---------- ln_q_square：(ln q)² 幂型（文章第 8 型，n=2 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+cx²)·ln(1+(q-1)x)/(1+(q-1)x) dx，结果为
# 1、ln q、(ln q)² 的有理线性组合；二次多项式在 [0,1] 恒非负。
# 仅落地 q>1、n=2 的原型；n≥3 需 degree-n 多项式非负判定与 ln^{n-1}/denom
# 高阶矩归约，列为后续项（见设计文档与 README 限制说明）。

def _lnq2_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                     s: int = 1) -> sp.Expr:
    a, b, c = _values(coeffs)
    inner = 1 + (q - 1) * x
    return x ** m * (1 - x) ** n * (a + b * x + c * x ** 2) * sp.log(inner) / inner


def _lnq2_nonnegative(coeffs: dict) -> bool:
    a, b, c = _values(coeffs)
    return check_quadratic(a, b, c)


def _lnq2_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                  s: int = 1) -> str:
    a, b, c = _values(coeffs)
    poly, denom, g = render_quadratic_poly(a, b, c)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{g}{out}" if g > 1 else out


lnq2_spec = TypeSpec(
    name="ln_q_square",
    n_vars=3,
    constant=lambda q: sp.log(q) ** 2,
    basis=lambda q: [sp.log(q)],
    integrand=_lnq2_integrand,
    nonnegative=_lnq2_nonnegative,
    render_integrand=_lnq2_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^2",
)


# ---------- ln_q_cube：(ln q)^3 幂型（文章第 8 型，n=3 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+cx²+dx³)·ln²(1+(q-1)x)/(1+(q-1)x) dx，结果为
# 1、ln q、(ln q)²、(ln q)³ 的有理线性组合；三次多项式在 [0,1] 恒非负
# 由 Bernstein 三次系数准则判定。仅落地 q>1、n=3 原型。

def _lnq3_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                     s: int = 1) -> sp.Expr:
    a, b, c, d = _values(coeffs)
    inner = 1 + (q - 1) * x
    return (x ** m * (1 - x) ** n * (a + b * x + c * x ** 2 + d * x ** 3)
            * sp.log(inner) ** 2 / inner)


def _lnq3_nonnegative(coeffs: dict) -> bool:
    a, b, c, d = _values(coeffs)
    return check_cubic(a, b, c, d)


def _lnq3_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                 s: int = 1) -> str:
    a, b, c, d = _values(coeffs)
    poly, denom, g = render_cubic_poly(a, b, c, d)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln^{{2}}({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{g}{out}" if g > 1 else out


lnq3_spec = TypeSpec(
    name="ln_q_cube",
    n_vars=4,
    constant=lambda q: sp.log(q) ** 3,
    basis=lambda q: [sp.log(q), sp.log(q) ** 2],
    integrand=_lnq3_integrand,
    nonnegative=_lnq3_nonnegative,
    render_integrand=_lnq3_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^3",
    integral_assistant=make_lnq_cube_assistant(),
)


# ---------- ln_q_fourth：(ln q)^4 幂型（文章第 8 型，n=4 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+cx²+dx³+ex⁴)·ln³(1+(q-1)x)/(1+(q-1)x) dx，结果为
# 1、ln q、(ln q)²、(ln q)³、(ln q)⁴ 的有理线性组合；四次多项式在 [0,1] 恒非负
# 由 Bernstein 四次系数准则判定。仅落地 q>1、n=4 原型。

def _lnq4_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                     s: int = 1) -> sp.Expr:
    a, b, c, d, e = _values(coeffs)
    inner = 1 + (q - 1) * x
    return (x ** m * (1 - x) ** n
            * (a + b * x + c * x ** 2 + d * x ** 3 + e * x ** 4)
            * sp.log(inner) ** 3 / inner)


def _lnq4_nonnegative(coeffs: dict) -> bool:
    a, b, c, d, e = _values(coeffs)
    return check_quartic(a, b, c, d, e)


def _lnq4_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                 s: int = 1) -> str:
    a, b, c, d, e = _values(coeffs)
    poly, denom, g = render_quartic_poly(a, b, c, d, e)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln^{{3}}({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{g}{out}" if g > 1 else out


lnq4_spec = TypeSpec(
    name="ln_q_fourth",
    n_vars=5,
    constant=lambda q: sp.log(q) ** 4,
    basis=lambda q: [sp.log(q), sp.log(q) ** 2, sp.log(q) ** 3],
    integrand=_lnq4_integrand,
    nonnegative=_lnq4_nonnegative,
    render_integrand=_lnq4_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^4",
    integral_assistant=make_lnq_fourth_assistant(),
)


# ---------- ln_q_fifth：(ln q)^5 幂型（文章第 8 型，n=5 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+cx²+dx³+ex⁴+fx⁵)·ln⁴(1+(q-1)x)/(1+(q-1)x) dx，
# 结果为 1、ln q、(ln q)²、(ln q)³、(ln q)⁴、(ln q)⁵ 的有理线性组合；
# 五次多项式在 [0,1] 恒非负由 Bernstein 五次系数准则判定。仅落地 q>1、n=5 原型。

def _lnq5_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                     s: int = 1) -> sp.Expr:
    a, b, c, d, e, f = _values(coeffs)
    inner = 1 + (q - 1) * x
    return (x ** m * (1 - x) ** n
            * (a + b * x + c * x ** 2 + d * x ** 3 + e * x ** 4 + f * x ** 5)
            * sp.log(inner) ** 4 / inner)


def _lnq5_nonnegative(coeffs: dict) -> bool:
    a, b, c, d, e, f = _values(coeffs)
    return check_quintic(a, b, c, d, e, f)


def _lnq5_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                 s: int = 1) -> str:
    a, b, c, d, e, f = _values(coeffs)
    poly, denom, g = render_quintic_poly(a, b, c, d, e, f)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln^{{4}}({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{g}{out}" if g > 1 else out


lnq5_spec = TypeSpec(
    name="ln_q_fifth",
    n_vars=6,
    constant=lambda q: sp.log(q) ** 5,
    basis=lambda q: [sp.log(q), sp.log(q) ** 2, sp.log(q) ** 3,
                      sp.log(q) ** 4],
    integrand=_lnq5_integrand,
    nonnegative=_lnq5_nonnegative,
    render_integrand=_lnq5_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^5",
    integral_assistant=make_lnq_fifth_assistant(),
)


# ---------- ln_q_sixth：(ln q)^6 幂型（文章第 8 型，n=6 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+…+gx⁶)·ln⁵(1+(q-1)x)/(1+(q-1)x) dx，
# 结果为 1、ln q、…、(ln q)⁶ 的有理线性组合；
# 六次多项式在 [0,1] 恒非负由 Bernstein 六次系数准则判定。仅落地 q>1、n=6 原型。

def _lnq6_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                     s: int = 1) -> sp.Expr:
    a, b, c, d, e, f, g = _values(coeffs)
    inner = 1 + (q - 1) * x
    return (x ** m * (1 - x) ** n
            * (a + b * x + c * x ** 2 + d * x ** 3 + e * x ** 4 + f * x ** 5
               + g * x ** 6)
            * sp.log(inner) ** 5 / inner)


def _lnq6_nonnegative(coeffs: dict) -> bool:
    a, b, c, d, e, f, g = _values(coeffs)
    return check_sixth(a, b, c, d, e, f, g)


def _lnq6_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                 s: int = 1) -> str:
    a, b, c, d, e, f, g = _values(coeffs)
    poly, denom, gfac = render_sixth_poly(a, b, c, d, e, f, g)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln^{{5}}({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{gfac}{out}" if gfac > 1 else out


lnq6_spec = TypeSpec(
    name="ln_q_sixth",
    n_vars=7,
    constant=lambda q: sp.log(q) ** 6,
    basis=lambda q: [sp.log(q), sp.log(q) ** 2, sp.log(q) ** 3,
                      sp.log(q) ** 4, sp.log(q) ** 5],
    integrand=_lnq6_integrand,
    nonnegative=_lnq6_nonnegative,
    render_integrand=_lnq6_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^6",
    integral_assistant=make_lnq_sixth_assistant(),
    max_order=8,
)


# ---------- ln_q_seventh：(ln q)^7 幂型（文章第 8 型，n=7 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+…+hx⁷)·ln⁶(1+(q-1)x)/(1+(q-1)x) dx，
# 结果为 1、ln q、…、(ln q)⁷ 的有理线性组合；
# 七次多项式在 [0,1] 恒非负由 Bernstein 七次系数准则判定。仅落地 q>1、n=7 原型。

def _lnq7_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                     s: int = 1) -> sp.Expr:
    a, b, c, d, e, f, g, h = _values(coeffs)
    inner = 1 + (q - 1) * x
    return (x ** m * (1 - x) ** n
            * (a + b * x + c * x ** 2 + d * x ** 3 + e * x ** 4 + f * x ** 5
               + g * x ** 6 + h * x ** 7)
            * sp.log(inner) ** 6 / inner)


def _lnq7_nonnegative(coeffs: dict) -> bool:
    a, b, c, d, e, f, g, h = _values(coeffs)
    return check_seventh(a, b, c, d, e, f, g, h)


def _lnq7_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                 s: int = 1) -> str:
    a, b, c, d, e, f, g, h = _values(coeffs)
    poly, denom, gfac = render_seventh_poly(a, b, c, d, e, f, g, h)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln^{{6}}({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{gfac}{out}" if gfac > 1 else out


lnq7_spec = TypeSpec(
    name="ln_q_seventh",
    n_vars=8,
    constant=lambda q: sp.log(q) ** 7,
    basis=lambda q: [sp.log(q), sp.log(q) ** 2, sp.log(q) ** 3,
                      sp.log(q) ** 4, sp.log(q) ** 5, sp.log(q) ** 6],
    integrand=_lnq7_integrand,
    nonnegative=_lnq7_nonnegative,
    render_integrand=_lnq7_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^7",
    integral_assistant=make_lnq_seventh_assistant(),
    max_order=9,
)


# ---------- ln_q_eighth：(ln q)^8 幂型（文章第 8 型，n=8 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+…+ix⁸)·ln⁷(1+(q-1)x)/(1+(q-1)x) dx，
# 结果为 1、ln q、…、(ln q)⁸ 的有理线性组合；
# 八次多项式在 [0,1] 恒非负由 Bernstein 八次系数准则判定。仅落地 q>1、n=8 原型。

def _lnq8_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                     s: int = 1) -> sp.Expr:
    a, b, c, d, e, f, g, h, i = _values(coeffs)
    inner = 1 + (q - 1) * x
    return (x ** m * (1 - x) ** n
            * (a + b * x + c * x ** 2 + d * x ** 3 + e * x ** 4 + f * x ** 5
               + g * x ** 6 + h * x ** 7 + i * x ** 8)
            * sp.log(inner) ** 7 / inner)


def _lnq8_nonnegative(coeffs: dict) -> bool:
    a, b, c, d, e, f, g, h, i = _values(coeffs)
    return check_eighth(a, b, c, d, e, f, g, h, i)


def _lnq8_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                 s: int = 1) -> str:
    a, b, c, d, e, f, g, h, i = _values(coeffs)
    poly, denom, gfac = render_eighth_poly(a, b, c, d, e, f, g, h, i)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln^{{7}}({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{gfac}{out}" if gfac > 1 else out


lnq8_spec = TypeSpec(
    name="ln_q_eighth",
    n_vars=9,
    constant=lambda q: sp.log(q) ** 8,
    basis=lambda q: [sp.log(q), sp.log(q) ** 2, sp.log(q) ** 3,
                      sp.log(q) ** 4, sp.log(q) ** 5, sp.log(q) ** 6,
                      sp.log(q) ** 7],
    integrand=_lnq8_integrand,
    nonnegative=_lnq8_nonnegative,
    render_integrand=_lnq8_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^8",
    integral_assistant=make_lnq_eighth_assistant(),
    max_order=16,
)


# ---------- ln_q_ninth：(ln q)^9 幂型（文章第 8 型，n=9 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+…+jx⁹)·ln⁸(1+(q-1)x)/(1+(q-1)x) dx，
# 结果为 1、ln q、…、(ln q)⁹ 的有理线性组合；
# 九次多项式在 [0,1] 恒非负由 Bernstein 九次系数准则判定。仅落地 q>1、n=9 原型。

def _lnq9_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                    s: int = 1) -> sp.Expr:
    a, b, c, d, e, f, g, h, i, j = _values(coeffs)
    inner = 1 + (q - 1) * x
    return (x ** m * (1 - x) ** n
            * (a + b * x + c * x ** 2 + d * x ** 3 + e * x ** 4 + f * x ** 5
               + g * x ** 6 + h * x ** 7 + i * x ** 8 + j * x ** 9)
            * sp.log(inner) ** 8 / inner)


def _lnq9_nonnegative(coeffs: dict) -> bool:
    a, b, c, d, e, f, g, h, i, j = _values(coeffs)
    return check_ninth(a, b, c, d, e, f, g, h, i, j)


def _lnq9_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                 s: int = 1) -> str:
    a, b, c, d, e, f, g, h, i, j = _values(coeffs)
    poly, denom, gfac = render_ninth_poly(a, b, c, d, e, f, g, h, i, j)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln^{{8}}({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{gfac}{out}" if gfac > 1 else out


lnq9_spec = TypeSpec(
    name="ln_q_ninth",
    n_vars=10,
    constant=lambda q: sp.log(q) ** 9,
    basis=lambda q: [sp.log(q), sp.log(q) ** 2, sp.log(q) ** 3,
                      sp.log(q) ** 4, sp.log(q) ** 5, sp.log(q) ** 6,
                      sp.log(q) ** 7, sp.log(q) ** 8],
    integrand=_lnq9_integrand,
    nonnegative=_lnq9_nonnegative,
    render_integrand=_lnq9_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^9",
    integral_assistant=make_lnq_ninth_assistant(),
    max_order=18,
)


# ---------- ln_q_tenth：(ln q)^10 幂型（文章第 8 型，n=10 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+…+kx¹⁰)·ln⁹(1+(q-1)x)/(1+(q-1)x) dx，
# 结果为 1、ln q、…、(ln q)¹⁰ 的有理线性组合；
# 十次多项式在 [0,1] 恒非负由 Bernstein 十次系数准则判定。仅落地 q>1、n=10 原型。

def _lnq10_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                     s: int = 1) -> sp.Expr:
    a, b, c, d, e, f, g, h, i, j, k = _values(coeffs)
    inner = 1 + (q - 1) * x
    return (x ** m * (1 - x) ** n
            * (a + b * x + c * x ** 2 + d * x ** 3 + e * x ** 4 + f * x ** 5
               + g * x ** 6 + h * x ** 7 + i * x ** 8 + j * x ** 9
               + k * x ** 10)
            * sp.log(inner) ** 9 / inner)


def _lnq10_nonnegative(coeffs: dict) -> bool:
    a, b, c, d, e, f, g, h, i, j, k = _values(coeffs)
    return check_tenth(a, b, c, d, e, f, g, h, i, j, k)


def _lnq10_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                  s: int = 1) -> str:
    a, b, c, d, e, f, g, h, i, j, k = _values(coeffs)
    poly, denom, gfac = render_tenth_poly(a, b, c, d, e, f, g, h, i, j, k)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln^{{9}}({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{gfac}{out}" if gfac > 1 else out


lnq10_spec = TypeSpec(
    name="ln_q_tenth",
    n_vars=11,
    constant=lambda q: sp.log(q) ** 10,
    basis=lambda q: [sp.log(q), sp.log(q) ** 2, sp.log(q) ** 3,
                      sp.log(q) ** 4, sp.log(q) ** 5, sp.log(q) ** 6,
                      sp.log(q) ** 7, sp.log(q) ** 8, sp.log(q) ** 9],
    integrand=_lnq10_integrand,
    nonnegative=_lnq10_nonnegative,
    render_integrand=_lnq10_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^10",
    integral_assistant=make_lnq_tenth_assistant(),
    max_order=20,
)


# ---------- ln_q_eleventh：(ln q)^11 幂型（文章第 8 型，n=11 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+…+lx¹¹)·ln¹⁰(1+(q-1)x)/(1+(q-1)x) dx，
# 结果为 1、ln q、…、(ln q)¹¹ 的有理线性组合；
# 十一次多项式在 [0,1] 恒非负由 Bernstein 十一次系数准则判定。仅落地 q>1、n=11 原型。

def _lnq11_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                     s: int = 1) -> sp.Expr:
    a, b, c, d, e, f, g, h, i, j, k, l = _values(coeffs)
    inner = 1 + (q - 1) * x
    return (x ** m * (1 - x) ** n
            * (a + b * x + c * x ** 2 + d * x ** 3 + e * x ** 4 + f * x ** 5
               + g * x ** 6 + h * x ** 7 + i * x ** 8 + j * x ** 9
               + k * x ** 10 + l * x ** 11)
            * sp.log(inner) ** 10 / inner)


def _lnq11_nonnegative(coeffs: dict) -> bool:
    a, b, c, d, e, f, g, h, i, j, k, l = _values(coeffs)
    return check_eleventh(a, b, c, d, e, f, g, h, i, j, k, l)


def _lnq11_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                  s: int = 1) -> str:
    a, b, c, d, e, f, g, h, i, j, k, l = _values(coeffs)
    poly, denom, gfac = render_eleventh_poly(a, b, c, d, e, f, g, h, i, j, k, l)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln^{{10}}({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{gfac}{out}" if gfac > 1 else out


lnq11_spec = TypeSpec(
    name="ln_q_eleventh",
    n_vars=12,
    constant=lambda q: sp.log(q) ** 11,
    basis=lambda q: [sp.log(q), sp.log(q) ** 2, sp.log(q) ** 3,
                      sp.log(q) ** 4, sp.log(q) ** 5, sp.log(q) ** 6,
                      sp.log(q) ** 7, sp.log(q) ** 8, sp.log(q) ** 9,
                      sp.log(q) ** 10],
    integrand=_lnq11_integrand,
    nonnegative=_lnq11_nonnegative,
    render_integrand=_lnq11_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^11",
    integral_assistant=make_lnq_eleventh_assistant(),
    max_order=22,
)


# ---------- ln_q_twelfth：(ln q)^12 幂型（文章第 8 型，n=12 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+…+mx¹²)·ln¹¹(1+(q-1)x)/(1+(q-1)x) dx，
# 结果为 1、ln q、…、(ln q)¹² 的有理线性组合；
# 十二次多项式在 [0,1] 恒非负由 Bernstein 十二次系数准则判定。仅落地 q>1、n=12 原型。

def _lnq12_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                     s: int = 1) -> sp.Expr:
    a, b, c, d, e, f, g, h, i, j, k, l, mm = _values(coeffs)
    inner = 1 + (q - 1) * x
    return (x ** m * (1 - x) ** n
            * (a + b * x + c * x ** 2 + d * x ** 3 + e * x ** 4 + f * x ** 5
               + g * x ** 6 + h * x ** 7 + i * x ** 8 + j * x ** 9
               + k * x ** 10 + l * x ** 11 + mm * x ** 12)
            * sp.log(inner) ** 11 / inner)


def _lnq12_nonnegative(coeffs: dict) -> bool:
    a, b, c, d, e, f, g, h, i, j, k, l, mm = _values(coeffs)
    return check_twelfth(a, b, c, d, e, f, g, h, i, j, k, l, mm)


def _lnq12_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                  s: int = 1) -> str:
    a, b, c, d, e, f, g, h, i, j, k, l, mm = _values(coeffs)
    poly, denom, gfac = render_twelfth_poly(a, b, c, d, e, f, g, h, i, j, k, l, mm)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln^{{11}}({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{gfac}{out}" if gfac > 1 else out


lnq12_spec = TypeSpec(
    name="ln_q_twelfth",
    n_vars=13,
    constant=lambda q: sp.log(q) ** 12,
    basis=lambda q: [sp.log(q), sp.log(q) ** 2, sp.log(q) ** 3,
                      sp.log(q) ** 4, sp.log(q) ** 5, sp.log(q) ** 6,
                      sp.log(q) ** 7, sp.log(q) ** 8, sp.log(q) ** 9,
                      sp.log(q) ** 10, sp.log(q) ** 11],
    integrand=_lnq12_integrand,
    nonnegative=_lnq12_nonnegative,
    render_integrand=_lnq12_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^12",
    integral_assistant=make_lnq_twelfth_assistant(),
    max_order=24,
)


# ---------- ln_q_thirteenth：(ln q)^13 幂型（文章第 8 型，n=13 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+…+nx¹³)·ln¹²(1+(q-1)x)/(1+(q-1)x) dx，
# 结果为 1、ln q、…、(ln q)¹³ 的有理线性组合；
# 十三次多项式在 [0,1] 恒非负由 Bernstein 十三次系数准则判定。仅落地 q>1、n=13 原型。

def _lnq13_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                     s: int = 1) -> sp.Expr:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn = _values(coeffs)
    inner = 1 + (q - 1) * x
    return (x ** m * (1 - x) ** n
            * (a + b * x + c * x ** 2 + d * x ** 3 + e * x ** 4 + f * x ** 5
               + g * x ** 6 + h * x ** 7 + i * x ** 8 + j * x ** 9
               + k * x ** 10 + l * x ** 11 + mm * x ** 12 + nn * x ** 13)
            * sp.log(inner) ** 12 / inner)


def _lnq13_nonnegative(coeffs: dict) -> bool:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn = _values(coeffs)
    return check_thirteenth(a, b, c, d, e, f, g, h, i, j, k, l, mm, nn)


def _lnq13_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                  s: int = 1) -> str:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn = _values(coeffs)
    poly, denom, gfac = render_thirteenth_poly(a, b, c, d, e, f, g, h, i, j,
                                                k, l, mm, nn)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln^{{12}}({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{gfac}{out}" if gfac > 1 else out


lnq13_spec = TypeSpec(
    name="ln_q_thirteenth",
    n_vars=14,
    constant=lambda q: sp.log(q) ** 13,
    basis=lambda q: [sp.log(q), sp.log(q) ** 2, sp.log(q) ** 3,
                      sp.log(q) ** 4, sp.log(q) ** 5, sp.log(q) ** 6,
                      sp.log(q) ** 7, sp.log(q) ** 8, sp.log(q) ** 9,
                      sp.log(q) ** 10, sp.log(q) ** 11, sp.log(q) ** 12],
    integrand=_lnq13_integrand,
    nonnegative=_lnq13_nonnegative,
    render_integrand=_lnq13_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^13",
    integral_assistant=make_lnq_thirteenth_assistant(),
    max_order=26,
)


# ---------- ln_q_fourteenth：(ln q)^14 幂型（文章第 8 型，n=14 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+…+ox¹⁴)·ln¹³(1+(q-1)x)/(1+(q-1)x) dx，
# 结果为 1、ln q、…、(ln q)¹⁴ 的有理线性组合；
# 十四次多项式在 [0,1] 恒非负由 Bernstein 十四次系数准则判定。仅落地 q>1、n=14 原型。

def _lnq14_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                     s: int = 1) -> sp.Expr:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo = _values(coeffs)
    inner = 1 + (q - 1) * x
    return (x ** m * (1 - x) ** n
            * (a + b * x + c * x ** 2 + d * x ** 3 + e * x ** 4 + f * x ** 5
               + g * x ** 6 + h * x ** 7 + i * x ** 8 + j * x ** 9
               + k * x ** 10 + l * x ** 11 + mm * x ** 12 + nn * x ** 13
               + oo * x ** 14)
            * sp.log(inner) ** 13 / inner)


def _lnq14_nonnegative(coeffs: dict) -> bool:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo = _values(coeffs)
    return check_fourteenth(a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo)


def _lnq14_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                  s: int = 1) -> str:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo = _values(coeffs)
    poly, denom, gfac = render_fourteenth_poly(a, b, c, d, e, f, g, h, i, j,
                                               k, l, mm, nn, oo)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln^{{13}}({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{gfac}{out}" if gfac > 1 else out


lnq14_spec = TypeSpec(
    name="ln_q_fourteenth",
    n_vars=15,
    constant=lambda q: sp.log(q) ** 14,
    basis=lambda q: [sp.log(q), sp.log(q) ** 2, sp.log(q) ** 3,
                      sp.log(q) ** 4, sp.log(q) ** 5, sp.log(q) ** 6,
                      sp.log(q) ** 7, sp.log(q) ** 8, sp.log(q) ** 9,
                      sp.log(q) ** 10, sp.log(q) ** 11, sp.log(q) ** 12,
                      sp.log(q) ** 13],
    integrand=_lnq14_integrand,
    nonnegative=_lnq14_nonnegative,
    render_integrand=_lnq14_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^14",
    integral_assistant=make_lnq_fourteenth_assistant(),
    max_order=28,
)


# ---------- ln_q_fifteenth：(ln q)^15 幂型（文章第 8 型，n=15 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+…+px¹⁵)·ln¹⁴(1+(q-1)x)/(1+(q-1)x) dx，
# 结果为 1、ln q、…、(ln q)¹⁵ 的有理线性组合；
# 十五次多项式在 [0,1] 恒非负由 Bernstein 十五次系数准则判定。仅落地 q>1、n=15 原型。

def _lnq15_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                     s: int = 1) -> sp.Expr:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp = _values(coeffs)
    inner = 1 + (q - 1) * x
    return (x ** m * (1 - x) ** n
            * (a + b * x + c * x ** 2 + d * x ** 3 + e * x ** 4 + f * x ** 5
               + g * x ** 6 + h * x ** 7 + i * x ** 8 + j * x ** 9
               + k * x ** 10 + l * x ** 11 + mm * x ** 12 + nn * x ** 13
               + oo * x ** 14 + pp * x ** 15)
            * sp.log(inner) ** 14 / inner)


def _lnq15_nonnegative(coeffs: dict) -> bool:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp = _values(coeffs)
    return check_fifteenth(a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp)


def _lnq15_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                  s: int = 1) -> str:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp = _values(coeffs)
    poly, denom, gfac = render_fifteenth_poly(
        a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln^{{14}}({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{gfac}{out}" if gfac > 1 else out


lnq15_spec = TypeSpec(
    name="ln_q_fifteenth",
    n_vars=16,
    constant=lambda q: sp.log(q) ** 15,
    basis=lambda q: [sp.log(q), sp.log(q) ** 2, sp.log(q) ** 3,
                     sp.log(q) ** 4, sp.log(q) ** 5, sp.log(q) ** 6,
                     sp.log(q) ** 7, sp.log(q) ** 8, sp.log(q) ** 9,
                     sp.log(q) ** 10, sp.log(q) ** 11, sp.log(q) ** 12,
                     sp.log(q) ** 13, sp.log(q) ** 14],
    integrand=_lnq15_integrand,
    nonnegative=_lnq15_nonnegative,
    render_integrand=_lnq15_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^15",
    integral_assistant=make_lnq_fifteenth_assistant(),
    max_order=30,
)


# ---------- ln_q_sixteenth：(ln q)^16 幂型（文章第 8 型，n=16 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+…+qx¹⁶)·ln¹⁵(1+(q-1)x)/(1+(q-1)x) dx，
# 结果为 1、ln q、…、(ln q)¹⁶ 的有理线性组合；
# 十六次多项式在 [0,1] 恒非负由 Bernstein 十六次系数准则判定。仅落地 q>1、n=16 原型。

def _lnq16_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                     s: int = 1) -> sp.Expr:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq = _values(coeffs)
    inner = 1 + (q - 1) * x
    return (x ** m * (1 - x) ** n
            * (a + b * x + c * x ** 2 + d * x ** 3 + e * x ** 4 + f * x ** 5
               + g * x ** 6 + h * x ** 7 + i * x ** 8 + j * x ** 9
               + k * x ** 10 + l * x ** 11 + mm * x ** 12 + nn * x ** 13
               + oo * x ** 14 + pp * x ** 15 + qq * x ** 16)
            * sp.log(inner) ** 15 / inner)


def _lnq16_nonnegative(coeffs: dict) -> bool:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq = _values(coeffs)
    return check_sixteenth(a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq)


def _lnq16_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                  s: int = 1) -> str:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq = _values(coeffs)
    poly, denom, gfac = render_sixteenth_poly(
        a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln^{{15}}({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{gfac}{out}" if gfac > 1 else out


lnq16_spec = TypeSpec(
    name="ln_q_sixteenth",
    n_vars=17,
    constant=lambda q: sp.log(q) ** 16,
    basis=lambda q: [sp.log(q), sp.log(q) ** 2, sp.log(q) ** 3,
                     sp.log(q) ** 4, sp.log(q) ** 5, sp.log(q) ** 6,
                     sp.log(q) ** 7, sp.log(q) ** 8, sp.log(q) ** 9,
                     sp.log(q) ** 10, sp.log(q) ** 11, sp.log(q) ** 12,
                     sp.log(q) ** 13, sp.log(q) ** 14, sp.log(q) ** 15,
                     sp.log(q) ** 16],
    integrand=_lnq16_integrand,
    nonnegative=_lnq16_nonnegative,
    render_integrand=_lnq16_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^16",
    integral_assistant=make_lnq_sixteenth_assistant(),
    # 2026-12-12 实测三界（>1/353、<1/352、>1/354）首个可行组合均为 m=1,n=36
    # （n=15 为 m=4,n=30，可行域继续向高 n 推移）；取 40 留余量。
    max_order=40,
)


# ---------- ln_q_seventeenth：(ln q)^17 幂型（文章第 8 型，n=17 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+…+rx¹⁷)·ln¹⁶(1+(q-1)x)/(1+(q-1)x) dx，
# 结果为 1、ln q、…、(ln q)¹⁷ 的有理线性组合；
# 十七次多项式在 [0,1] 恒非负由 Bernstein 十七次系数准则判定。仅落地 q>1、n=17 原型。

def _lnq17_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                     s: int = 1) -> sp.Expr:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr = _values(coeffs)
    inner = 1 + (q - 1) * x
    return (x ** m * (1 - x) ** n
            * (a + b * x + c * x ** 2 + d * x ** 3 + e * x ** 4 + f * x ** 5
               + g * x ** 6 + h * x ** 7 + i * x ** 8 + j * x ** 9
               + k * x ** 10 + l * x ** 11 + mm * x ** 12 + nn * x ** 13
               + oo * x ** 14 + pp * x ** 15 + qq * x ** 16 + rr * x ** 17)
            * sp.log(inner) ** 16 / inner)


def _lnq17_nonnegative(coeffs: dict) -> bool:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr = _values(coeffs)
    return check_seventeenth(a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr)


def _lnq17_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                  s: int = 1) -> str:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr = _values(coeffs)
    poly, denom, gfac = render_seventeenth_poly(
        a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln^{{16}}({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{gfac}{out}" if gfac > 1 else out


lnq17_spec = TypeSpec(
    name="ln_q_seventeenth",
    n_vars=18,
    constant=lambda q: sp.log(q) ** 17,
    basis=lambda q: [sp.log(q), sp.log(q) ** 2, sp.log(q) ** 3,
                     sp.log(q) ** 4, sp.log(q) ** 5, sp.log(q) ** 6,
                     sp.log(q) ** 7, sp.log(q) ** 8, sp.log(q) ** 9,
                     sp.log(q) ** 10, sp.log(q) ** 11, sp.log(q) ** 12,
                     sp.log(q) ** 13, sp.log(q) ** 14, sp.log(q) ** 15,
                     sp.log(q) ** 16, sp.log(q) ** 17],
    integrand=_lnq17_integrand,
    nonnegative=_lnq17_nonnegative,
    render_integrand=_lnq17_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^17",
    integral_assistant=make_lnq_seventeenth_assistant(),
    # 2026-12-13 实测 q=2 三界（>1/509 紧下、<1/508 紧上、>1/510 宽松下）首个可行
    # 组合均为 m=1,n=39（n=16 为 m=1,n=36，可行域仅小幅高移），等式严格为 0 +
    # Bernstein 非负双校验通过；冷启动首条约 82s、缓存预热后约 28s。取 43
    # （首可行 n=39 +4 余量，同 n16 的 36→40 口径）。
    max_order=43,
)


# ---------- ln_q_eighteenth：(ln q)^18 幂型（文章第 8 型，n=18 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+…+sx¹⁸)·ln¹⁷(1+(q-1)x)/(1+(q-1)x) dx，
# 结果为 1、ln q、…、(ln q)¹⁸ 的有理线性组合；
# 十八次多项式在 [0,1] 恒非负由 Bernstein 十八次系数准则判定。仅落地 q>1、n=18 原型。

def _lnq18_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                     s: int = 1) -> sp.Expr:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss = _values(coeffs)
    inner = 1 + (q - 1) * x
    return (x ** m * (1 - x) ** n
            * (a + b * x + c * x ** 2 + d * x ** 3 + e * x ** 4 + f * x ** 5
               + g * x ** 6 + h * x ** 7 + i * x ** 8 + j * x ** 9
               + k * x ** 10 + l * x ** 11 + mm * x ** 12 + nn * x ** 13
               + oo * x ** 14 + pp * x ** 15 + qq * x ** 16 + rr * x ** 17
               + ss * x ** 18)
            * sp.log(inner) ** 17 / inner)


def _lnq18_nonnegative(coeffs: dict) -> bool:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss = _values(coeffs)
    return check_eighteenth(a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss)


def _lnq18_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                  s: int = 1) -> str:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss = _values(coeffs)
    poly, denom, gfac = render_eighteenth_poly(
        a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln^{{17}}({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{gfac}{out}" if gfac > 1 else out


lnq18_spec = TypeSpec(
    name="ln_q_eighteenth",
    n_vars=19,
    constant=lambda q: sp.log(q) ** 18,
    basis=lambda q: [sp.log(q), sp.log(q) ** 2, sp.log(q) ** 3,
                     sp.log(q) ** 4, sp.log(q) ** 5, sp.log(q) ** 6,
                     sp.log(q) ** 7, sp.log(q) ** 8, sp.log(q) ** 9,
                     sp.log(q) ** 10, sp.log(q) ** 11, sp.log(q) ** 12,
                     sp.log(q) ** 13, sp.log(q) ** 14, sp.log(q) ** 15,
                     sp.log(q) ** 16, sp.log(q) ** 17, sp.log(q) ** 18],
    integrand=_lnq18_integrand,
    nonnegative=_lnq18_nonnegative,
    render_integrand=_lnq18_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^18",
    integral_assistant=make_lnq_eighteenth_assistant(),
    # 2026-12-15 实测 q=2 三界（>1/734 紧下、<1/733 紧上、>1/735 宽松下）首个可行
    # 组合均为 m=1,n=41（n=17 为 m=1,n=39，仅高移 +2），等式严格为 0 + Bernstein
    # 非负双校验通过；冷启动首条约 172s、缓存预热后约 75s/58s，系数约 224–230 位
    # （比 n17 的约 100 位更病态）。取 45（首可行 n=41 +4 余量，同 n16/n17 口径）。
    max_order=45,
)


# ---------- ln_q_nineteenth：(ln q)^19 幂型（文章第 8 型，n=19 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+…+tx¹⁹)·ln¹⁸(1+(q-1)x)/(1+(q-1)x) dx，
# 结果为 1、ln q、…、(ln q)¹⁹ 的有理线性组合；
# 十九次多项式在 [0,1] 恒非负由 Bernstein 十九次系数准则判定。仅落地 q>1、n=19 原型。

def _lnq19_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                     s: int = 1) -> sp.Expr:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt = _values(coeffs)
    inner = 1 + (q - 1) * x
    return (x ** m * (1 - x) ** n
            * (a + b * x + c * x ** 2 + d * x ** 3 + e * x ** 4 + f * x ** 5
               + g * x ** 6 + h * x ** 7 + i * x ** 8 + j * x ** 9
               + k * x ** 10 + l * x ** 11 + mm * x ** 12 + nn * x ** 13
               + oo * x ** 14 + pp * x ** 15 + qq * x ** 16 + rr * x ** 17
               + ss * x ** 18 + tt * x ** 19)
            * sp.log(inner) ** 18 / inner)


def _lnq19_nonnegative(coeffs: dict) -> bool:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt = _values(coeffs)
    return check_nineteenth(a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt)


def _lnq19_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                  s: int = 1) -> str:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt = _values(coeffs)
    poly, denom, gfac = render_nineteenth_poly(
        a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln^{{18}}({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{gfac}{out}" if gfac > 1 else out


lnq19_spec = TypeSpec(
    name="ln_q_nineteenth",
    n_vars=20,
    constant=lambda q: sp.log(q) ** 19,
    basis=lambda q: [sp.log(q), sp.log(q) ** 2, sp.log(q) ** 3,
                     sp.log(q) ** 4, sp.log(q) ** 5, sp.log(q) ** 6,
                     sp.log(q) ** 7, sp.log(q) ** 8, sp.log(q) ** 9,
                     sp.log(q) ** 10, sp.log(q) ** 11, sp.log(q) ** 12,
                     sp.log(q) ** 13, sp.log(q) ** 14, sp.log(q) ** 15,
                     sp.log(q) ** 16, sp.log(q) ** 17, sp.log(q) ** 18,
                     sp.log(q) ** 19],
    integrand=_lnq19_integrand,
    nonnegative=_lnq19_nonnegative,
    render_integrand=_lnq19_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^19",
    integral_assistant=make_lnq_nineteenth_assistant(),
    # 2026-12-16 实测 q=2 三界（>1/1059 中紧下、<1/1050 中紧上、>1/1100 宽松下）首个可行
    # 组合均为 m=1,n=44（n18 为 m=1,n=41，仅高移 +3），等式严格为 0 + Bernstein
    # 非负双校验通过；冷启动首条约 211s、缓存预热后约 105s/73s，系数约 240–244 位
    # （比 n18 的约 224–230 位更病态）。取 48（首可行 n=44 +4 余量，同 n16/n17/n18 口径）。
    max_order=48,
)


# ---------- ln_q_twentieth：(ln q)^20 幂型（文章第 8 型，n=20 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+…+ux²⁰)·ln¹⁹(1+(q-1)x)/(1+(q-1)x) dx，
# 结果为 1、ln q、…、(ln q)²⁰ 的有理线性组合；
# 二十次多项式在 [0,1] 恒非负由 Bernstein 二十次系数准则判定。仅落地 q>1、n=20 原型。

def _lnq20_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                      s: int = 1) -> sp.Expr:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt, uu = _values(coeffs)
    inner = 1 + (q - 1) * x
    return (x ** m * (1 - x) ** n
            * (a + b * x + c * x ** 2 + d * x ** 3 + e * x ** 4 + f * x ** 5
               + g * x ** 6 + h * x ** 7 + i * x ** 8 + j * x ** 9
               + k * x ** 10 + l * x ** 11 + mm * x ** 12 + nn * x ** 13
               + oo * x ** 14 + pp * x ** 15 + qq * x ** 16 + rr * x ** 17
               + ss * x ** 18 + tt * x ** 19 + uu * x ** 20)
            * sp.log(inner) ** 19 / inner)


def _lnq20_nonnegative(coeffs: dict) -> bool:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt, uu = _values(coeffs)
    return check_twentieth(a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt, uu)


def _lnq20_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                  s: int = 1) -> str:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt, uu = _values(coeffs)
    poly, denom, gfac = render_twentieth_poly(
        a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt, uu)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln^{{19}}({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{gfac}{out}" if gfac > 1 else out


lnq20_spec = TypeSpec(
    name="ln_q_twentieth",
    n_vars=21,
    constant=lambda q: sp.log(q) ** 20,
    basis=lambda q: [sp.log(q), sp.log(q) ** 2, sp.log(q) ** 3,
                     sp.log(q) ** 4, sp.log(q) ** 5, sp.log(q) ** 6,
                     sp.log(q) ** 7, sp.log(q) ** 8, sp.log(q) ** 9,
                     sp.log(q) ** 10, sp.log(q) ** 11, sp.log(q) ** 12,
                     sp.log(q) ** 13, sp.log(q) ** 14, sp.log(q) ** 15,
                     sp.log(q) ** 16, sp.log(q) ** 17, sp.log(q) ** 18,
                     sp.log(q) ** 19, sp.log(q) ** 20],
    integrand=_lnq20_integrand,
    nonnegative=_lnq20_nonnegative,
    render_integrand=_lnq20_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^20",
    integral_assistant=make_lnq_twentieth_assistant(),
    # 2026-12-16 隔离探针（%TEMP%\zyd_probe_lnq20.py）：松界 r=1/4000 首可行 m=1,n=47，
    # 冷启动约 254s，21 系数最大约 265 位（比 n19 的约 240–244 位更病态），Bernstein(20)
    # 非负 + 严格等式双校验通过；符号池 a..u 足够。取 56（首可行 n=47 +9 余量）。
    max_order=56,
)


# ---------- ln_q_twentyfirst：(ln q)^21 幂型（文章第 8 型，n=21 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+…+vx²¹)·ln²⁰(1+(q-1)x)/(1+(q-1)x) dx，
# 结果为 1、ln q、…、(ln q)²¹ 的有理线性组合；
# 二十一次多项式在 [0,1] 恒非负由 Bernstein 二十一次系数准则判定。仅落地 q>1、n=21 原型。

def _lnq21_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                     s: int = 1) -> sp.Expr:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt, uu, vv = _values(coeffs)
    inner = 1 + (q - 1) * x
    return (x ** m * (1 - x) ** n
            * (a + b * x + c * x ** 2 + d * x ** 3 + e * x ** 4 + f * x ** 5
               + g * x ** 6 + h * x ** 7 + i * x ** 8 + j * x ** 9
               + k * x ** 10 + l * x ** 11 + mm * x ** 12 + nn * x ** 13
               + oo * x ** 14 + pp * x ** 15 + qq * x ** 16 + rr * x ** 17
               + ss * x ** 18 + tt * x ** 19 + uu * x ** 20 + vv * x ** 21)
            * sp.log(inner) ** 20 / inner)


def _lnq21_nonnegative(coeffs: dict) -> bool:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt, uu, vv = _values(coeffs)
    return check_twentyfirst(a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt, uu, vv)


def _lnq21_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                  s: int = 1) -> str:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt, uu, vv = _values(coeffs)
    poly, denom, gfac = render_twentyfirst_poly(
        a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt, uu, vv)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln^{{20}}({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{gfac}{out}" if gfac > 1 else out


lnq21_spec = TypeSpec(
    name="ln_q_twentyfirst",
    n_vars=22,
    constant=lambda q: sp.log(q) ** 21,
    basis=lambda q: [sp.log(q), sp.log(q) ** 2, sp.log(q) ** 3,
                     sp.log(q) ** 4, sp.log(q) ** 5, sp.log(q) ** 6,
                     sp.log(q) ** 7, sp.log(q) ** 8, sp.log(q) ** 9,
                     sp.log(q) ** 10, sp.log(q) ** 11, sp.log(q) ** 12,
                     sp.log(q) ** 13, sp.log(q) ** 14, sp.log(q) ** 15,
                     sp.log(q) ** 16, sp.log(q) ** 17, sp.log(q) ** 18,
                     sp.log(q) ** 19, sp.log(q) ** 20, sp.log(q) ** 21],
    integrand=_lnq21_integrand,
    nonnegative=_lnq21_nonnegative,
    render_integrand=_lnq21_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^21",
    integral_assistant=make_lnq_twentyfirst_assistant(),
    # 2026-12-16 隔离探针（%TEMP%\zyd_probe_lnq21.py）：松界 r=1/4000 首可行 m=1,n=50，
    # 冷启动约 313s，22 系数最大约 284 位（比 n20 的约 265 位更病态），Bernstein(21)
    # 非负 + 严格等式双校验通过；符号池 a..v（22 个）仍在 a..w 池内。取 64（首可行 n=50 +14 余量）。
    max_order=64,
)


# ---------- ln_q_twentysecond：(ln q)^22 幂型（文章第 8 型，n=22 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+…+wx²²)·ln²¹(1+(q-1)x)/(1+(q-1)x) dx，
# 结果为 1、ln q、…、(ln q)²² 的有理线性组合；
# 二十二次多项式在 [0,1] 恒非负由 Bernstein 二十二次系数准则判定。仅落地 q>1、n=22 原型。

def _lnq22_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                     s: int = 1) -> sp.Expr:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt, uu, vv, ww = _values(coeffs)
    inner = 1 + (q - 1) * x
    return (x ** m * (1 - x) ** n
            * (a + b * x + c * x ** 2 + d * x ** 3 + e * x ** 4 + f * x ** 5
               + g * x ** 6 + h * x ** 7 + i * x ** 8 + j * x ** 9
               + k * x ** 10 + l * x ** 11 + mm * x ** 12 + nn * x ** 13
               + oo * x ** 14 + pp * x ** 15 + qq * x ** 16 + rr * x ** 17
               + ss * x ** 18 + tt * x ** 19 + uu * x ** 20 + vv * x ** 21
               + ww * x ** 22)
            * sp.log(inner) ** 21 / inner)


def _lnq22_nonnegative(coeffs: dict) -> bool:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt, uu, vv, ww = _values(coeffs)
    return check_twentysecond(a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt, uu, vv, ww)


def _lnq22_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                  s: int = 1) -> str:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt, uu, vv, ww = _values(coeffs)
    poly, denom, gfac = render_twentysecond_poly(
        a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt, uu, vv, ww)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln^{{21}}({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{gfac}{out}" if gfac > 1 else out


lnq22_spec = TypeSpec(
    name="ln_q_twentysecond",
    n_vars=23,
    constant=lambda q: sp.log(q) ** 22,
    basis=lambda q: [sp.log(q), sp.log(q) ** 2, sp.log(q) ** 3,
                     sp.log(q) ** 4, sp.log(q) ** 5, sp.log(q) ** 6,
                     sp.log(q) ** 7, sp.log(q) ** 8, sp.log(q) ** 9,
                     sp.log(q) ** 10, sp.log(q) ** 11, sp.log(q) ** 12,
                     sp.log(q) ** 13, sp.log(q) ** 14, sp.log(q) ** 15,
                     sp.log(q) ** 16, sp.log(q) ** 17, sp.log(q) ** 18,
                     sp.log(q) ** 19, sp.log(q) ** 20, sp.log(q) ** 21,
                     sp.log(q) ** 22],
    integrand=_lnq22_integrand,
    nonnegative=_lnq22_nonnegative,
    render_integrand=_lnq22_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^22",
    integral_assistant=make_lnq_twentysecond_assistant(),
    # 2026-12-16 隔离探针（%TEMP%\zyd_probe_lnq22.py）：松界 r=1/4000 首可行 m=1,n=53，
    # 冷启动约 320s，23 系数最大约 308 位（比 n21 的约 284 位更病态），Bernstein(22)
    # 非负 + 严格等式双校验通过；符号池 a..w（23 个）恰好占满。取 68（首可行 n=53 +15 余量）。
    max_order=68,
)


# ---------- ln_q_twentythird：(ln q)^23 幂型（文章第 8 型，n=23 原型） ----------
#
# 核 ∫₀¹ x^m(1-x)^n(a+bx+…+wx²³)·ln²²(1+(q-1)x)/(1+(q-1)x) dx，
# 结果为 1、ln q、…、(ln q)²³ 的有理线性组合；
# 二十三次多项式在 [0,1] 恒非负由 Bernstein 二十三次系数准则判定。仅落地 q>1、n=23 原型。

def _lnq23_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                     s: int = 1) -> sp.Expr:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt, uu, vv, ww, xx = _values(coeffs)
    inner = 1 + (q - 1) * x
    return (x ** m * (1 - x) ** n
            * (a + b * x + c * x ** 2 + d * x ** 3 + e * x ** 4 + f * x ** 5
               + g * x ** 6 + h * x ** 7 + i * x ** 8 + j * x ** 9
               + k * x ** 10 + l * x ** 11 + mm * x ** 12 + nn * x ** 13
               + oo * x ** 14 + pp * x ** 15 + qq * x ** 16 + rr * x ** 17
               + ss * x ** 18 + tt * x ** 19 + uu * x ** 20 + vv * x ** 21
               + ww * x ** 22 + xx * x ** 23)
            * sp.log(inner) ** 22 / inner)


def _lnq23_nonnegative(coeffs: dict) -> bool:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt, uu, vv, ww, xx = _values(coeffs)
    return check_twentythird(a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt, uu, vv, ww, xx)


def _lnq23_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                  s: int = 1) -> str:
    a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt, uu, vv, ww, xx = _values(coeffs)
    poly, denom, gfac = render_twentythird_poly(
        a, b, c, d, e, f, g, h, i, j, k, l, mm, nn, oo, pp, qq, rr, ss, tt, uu, vv, ww, xx)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    inner = f"1+{sp.latex(q - 1)}x" if q - 1 != 1 else "1+x"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln^{{22}}({inner})"
    den = f"{denom}({inner})" if denom > 1 else inner
    out = frac(num, den)
    return f"{gfac}{out}" if gfac > 1 else out


lnq23_spec = TypeSpec(
    name="ln_q_twentythird",
    n_vars=24,
    constant=lambda q: sp.log(q) ** 23,
    basis=lambda q: [sp.log(q), sp.log(q) ** 2, sp.log(q) ** 3,
                     sp.log(q) ** 4, sp.log(q) ** 5, sp.log(q) ** 6,
                     sp.log(q) ** 7, sp.log(q) ** 8, sp.log(q) ** 9,
                     sp.log(q) ** 10, sp.log(q) ** 11, sp.log(q) ** 12,
                     sp.log(q) ** 13, sp.log(q) ** 14, sp.log(q) ** 15,
                     sp.log(q) ** 16, sp.log(q) ** 17, sp.log(q) ** 18,
                     sp.log(q) ** 19, sp.log(q) ** 20, sp.log(q) ** 21,
                     sp.log(q) ** 22, sp.log(q) ** 23],
    integrand=_lnq23_integrand,
    nonnegative=_lnq23_nonnegative,
    render_integrand=_lnq23_render,
    power_role="argument",
    constant_latex=lambda q: f"(\\ln {sp.latex(q)})^23",
    integral_assistant=make_lnq_twentythird_assistant(),
    # 2026-12-16 界值探针（%TEMP%\zyd_bounds_lnq23.py，真实注册 spec，同进程七候选）：
    # <1/4000、>1/6000、>1/5000、<1/4570、>1/4600、<1/4581、>1/4582 首个可行组合均为
    # m=1,n=56（n=22 为 n=53，+3，m 恒为 1），系数约 317–324 位；max_order=71（n=56+15）。
    max_order=71,
)

