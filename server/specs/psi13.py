"""三向分母 ψ′(1/3) 模板（助手 C 闭式归约）。

∫₀¹ x^m(1−x)^n(a+bx) ln(1/x)/(1+x+x²) dx，结果为
``ψ′(1/3)``、``π²``、有理数的有理线性组合；一次多项式 a+bx 在 [0,1] 恒非负
等价于 a≥0、a+b≥0（一次判定）。闭式由助手 C（模 3 等差级数 + 反射关系）现场
归约，不预置系数表。

辅助基准项 π² 用于吸收归约中残留的 π² 分量；ψ′(2/3) 由反射关系
``ψ′(1/3)+ψ′(2/3)=4π²/3`` 消去，不单列类型。
"""

from __future__ import annotations

import sympy as sp

from core.integrals.three_way import (PSI1, PI2, make_three_way_assistant)
from core.latex import (common_denom, extract_gcd, frac, poly_latex,
                        var_pow, wrap_poly, one_minus_pow)
from core.nonnegative import check_linear
from core.solver import TypeSpec


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


def _integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
               s: int = 1) -> sp.Expr:
    a, b = _values(coeffs)
    return (x ** m * (1 - x) ** n * (a + b * x)
            * sp.log(1 / x) / (1 + x + x ** 2))


def _render(m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> str:
    a, b = _values(coeffs)
    nums, denom = common_denom([a, b])
    inner, g = extract_gcd(nums)
    poly = poly_latex(inner)
    poly_part = "" if poly == "1" else wrap_poly(poly)
    num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}\\ln(1/x)"
    den = f"{denom}(1+x+x^{{2}})" if denom > 1 else "1+x+x^{2}"
    out = frac(num, den)
    return f"{g}{out}" if g > 1 else out


psi13 = TypeSpec(
    name="psi13",
    n_vars=2,
    constant=lambda q: PSI1,
    basis=lambda q: [PI2],
    integrand=_integrand,
    nonnegative=lambda coeffs: check_linear(*_values(coeffs)),
    render_integrand=_render,
    power_role="argument",
    constant_latex=lambda q: "\\psi'(1/3)",
    integral_assistant=make_three_way_assistant(),
)
