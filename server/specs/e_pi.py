"""e^{qπ} 模板：∫₀^π sin^m x (1−sin x)^n (a+b·sin x) e^{qx} dx。

积分结果为 e^{qπ}、有理数的有理线性组合；q 为有理数（e^π 对应 q=1）。
多项式 a+b·sin x 在 [0,π] 恒非负等价于 a≥0、a+b≥0，用一次多项式判定。
积分区间为 [0,π]，由 ``integrate_limits`` 显式配置。
"""

from __future__ import annotations

import sympy as sp

from core.latex import (common_denom, extract_gcd, frac, poly_latex,
                        wrap_poly)
from core.nonnegative import check_linear
from core.solver import TypeSpec
from core.integrals.e_pi import make_e_pi_assistant


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


def constant(q: sp.Rational) -> sp.Expr:
    return sp.exp(q * sp.pi)


def basis(q: sp.Rational) -> list[sp.Expr]:
    return []


def integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
              s: int = 1) -> sp.Expr:
    a, b = _values(coeffs)
    return (sp.sin(x) ** m * (1 - sp.sin(x)) ** n
            * (a + b * sp.sin(x)) * sp.exp(q * x))


def nonnegative(coeffs: dict) -> bool:
    a, b = _values(coeffs)
    return check_linear(a, b)


def _sin_pow(p: int) -> str:
    if p == 0:
        return ""
    return "\\sin x" if p == 1 else f"\\sin^{{{p}}} x"


def render_integrand(m: int, n: int, coeffs: dict, q: sp.Rational,
                     s: int = 1) -> str:
    a, b = _values(coeffs)
    # n=0 时 (1−sin x)^0=1，省略（#165）。
    om = ("" if n == 0 else
          "(1-\\sin x)" if n == 1 else f"(1-\\sin x)^{{{n}}}")
    nums, denom = common_denom([a, b])
    inner, g = extract_gcd(nums)
    # 一次多项式的变量是 sin x；poly_latex 按 x 出式后整体替换。
    poly = poly_latex(inner).replace("x", "\\sin x")
    poly_part = "" if poly == "1" else wrap_poly(poly)
    exp = "e^{x}" if q == 1 else f"e^{{{sp.latex(q)}x}}"
    body = f"{_sin_pow(m)}{om}{poly_part}{exp}"
    out = frac(body, str(denom))
    return f"{g}{out}" if g > 1 else out


e_pi_spec = TypeSpec(
    name="e_pi",
    n_vars=2,
    constant=constant,
    basis=basis,
    integrand=integrand,
    nonnegative=nonnegative,
    render_integrand=render_integrand,
    power_role="argument",
    constant_latex=lambda q: "e^{\\pi}" if q == 1 else f"e^{{{sp.latex(q)}\\pi}}",
    integrate_limits=(sp.Integer(0), sp.pi),
    search_timeout=90.0,
    integral_assistant=make_e_pi_assistant(),
)
