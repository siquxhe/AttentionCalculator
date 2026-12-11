"""第 32 型：欧拉常数 γ 模板（助手 F 矩闭式原型）。

下界核 ∫₀¹ x^m(1−x)^n(a+bx)(1/ln x + 1/(1−x) − 1/2) dx，结果为
``γ``、``ln(k+1)``、有理数的有理线性组合。一次多项式 a+bx 在 [0,1] 恒非负
等价于 a≥0、a+b≥0。

注意：矩闭式已由助手 F 现场归约；n=1 包络矩的 γ—ln2 链式界已由 decompose
链式规划接通（解析包络步 + ln_q 子目标合并）。更高包络阶数 n≥2 的残差
ln(n+1) 链与配套有理分式辅助积分尚未扩展，紧界仍列为后续项。
"""

from __future__ import annotations

import sympy as sp

from core.integrals.euler_gamma import GAMMA, make_gamma_assistant
from core.latex import (frac, one_minus_pow, render_linear_poly,
                        var_pow, wrap_poly)
from core.nonnegative import check_linear
from core.solver import TypeSpec


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


def _integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
               s: int = 1) -> sp.Expr:
    a, b = _values(coeffs)
    singular = 1 / sp.log(x) + 1 / (1 - x) - sp.Rational(1, 2)
    return x ** m * (1 - x) ** n * (a + b * x) * singular


def _render(m: int, n: int, coeffs: dict, q: sp.Rational,
             s: int = 1) -> str:
    a, b = _values(coeffs)
    poly, denom, g = render_linear_poly(a, b)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    kern = "\\left(\\frac{1}{\\ln x}+\\frac{1}{1-x}-\\frac{1}{2}\\right)"
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}{kern}"
    den = str(denom) if denom > 1 else "1"
    out = frac(num, den)
    return f"{g}{out}" if g > 1 else out


gamma_spec = TypeSpec(
    name="gamma",
    n_vars=2,
    constant=lambda q: GAMMA,
    basis=lambda q: [],
    integrand=_integrand,
    nonnegative=lambda coeffs: check_linear(*_values(coeffs)),
    render_integrand=_render,
    power_role="coefficient",
    constant_latex=lambda q: "\\gamma",
    integral_assistant=make_gamma_assistant("lower"),
)
