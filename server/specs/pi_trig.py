"""第 15/17 类：sin(πq)、cos(πq) 模板，积分区间 [0, π/2]。

- ``cos_pi_q``（已接入）：∫₀^{π/2} sin^m x (1−sin x)^n (a+b·sin x) sin(2qx) dx，
  结果为 cos(πq)、有理数的有理线性组合；
- ``sin_pi_q``（存档递延，未注册）：∫₀^{π/2} sin^m x (1−sin x)^n (a+b·sin x)
  sin((1−2q)x) dx，结果为 sin(πq)、有理数的有理线性组合。其一阶无非负解、
  必须上二阶，而二阶振荡核在 sympy 通用积分器下单个基元 >180s，需先补振荡
  积分闭式递推助手方可接入。

多项式 a+b·sin x 在 [0,1] 恒非负等价于 a≥0、a+b≥0（一次判定）。
power 为自变量 q（有理数，0<q<1/2）。
"""

from __future__ import annotations

import sympy as sp

from core.integrals.oscillatory import make_oscillatory_assistant
from core.latex import common_denom, extract_gcd, frac, poly_latex, wrap_poly
from core.nonnegative import check_linear
from core.solver import TypeSpec


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


def _sin_pow(p: int) -> str:
    if p == 0:
        return ""
    return "\\sin x" if p == 1 else f"\\sin^{{{p}}} x"


def _make(name: str, const_fn, osc_fn, osc_latex, const_name: str,
          target: str) -> TypeSpec:
    def integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                  s: int = 1) -> sp.Expr:
        a, b = _values(coeffs)
        return (sp.sin(x) ** m * (1 - sp.sin(x)) ** n
                * (a + b * sp.sin(x)) * osc_fn(q, x))

    def nonnegative(coeffs: dict) -> bool:
        a, b = _values(coeffs)
        return check_linear(a, b)

    def render(m: int, n: int, coeffs: dict, q: sp.Rational,
               s: int = 1) -> str:
        a, b = _values(coeffs)
        # n=0 时 (1−sin x)^0=1，省略（#165）。
        om = ("" if n == 0 else
              "(1-\\sin x)" if n == 1 else f"(1-\\sin x)^{{{n}}}")
        nums, denom = common_denom([a, b])
        inner, g = extract_gcd(nums)
        poly = poly_latex(inner).replace("x", "\\sin x")
        poly_part = "" if poly == "1" else wrap_poly(poly)
        body = f"{_sin_pow(m)}{om}{poly_part}{osc_latex(q)}"
        out = frac(body, str(denom))
        return f"{g}{out}" if g > 1 else out

    return TypeSpec(
        name=name,
        n_vars=2,
        constant=const_fn,
        basis=lambda q: [],
        integrand=integrand,
        nonnegative=nonnegative,
        render_integrand=render,
        power_role="argument",
        constant_latex=lambda q, cn=const_name: f"{cn}({sp.latex(q)}\\pi)",
        integrate_limits=(sp.Integer(0), sp.pi / 2),
        integral_assistant=make_oscillatory_assistant(target),
    )


sin_pi_q = _make(
    "sin_pi_q",
    lambda q: sp.sin(sp.pi * q),
    lambda q, x: sp.sin((1 - 2 * q) * x),
    lambda q: f"\\sin\\left({sp.latex(1 - 2 * q)}x\\right)",
    "\\sin",
    "sin_pi",
)

cos_pi_q = _make(
    "cos_pi_q",
    lambda q: sp.cos(sp.pi * q),
    lambda q, x: sp.sin(2 * q * x),
    lambda q: f"\\sin\\left({sp.latex(2 * q)}x\\right)",
    "\\cos",
    "cos_pi",
)
