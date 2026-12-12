"""反正切 / 反余切类模板。

- ``arctan_q``：∫₀¹ x^{2m}(1−x²)^n(a+bx²)/(1+(qx)²) dx，结果为 arctan q、有理数的
  线性组合；只取偶次幂，避免生成多余的 ln(1+q²)。
- ``arccot_q``：利用 arccot q = arctan(1/q)，对偶模板分母换为 1+(x/q)²。

SymPy 数值积分默认返回复对数形式，``postprocess`` 用 ``simplify`` 把它收敛回
``atan(q)`` 基准项；全程仍为有理数精确运算。
"""

from __future__ import annotations

import sympy as sp

from core.latex import (common_denom, extract_gcd, frac, one_minus_pow,
                         var_pow, wrap_poly)
from core.nonnegative import check_linear
from core.solver import TypeSpec


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


def _poly_x2(inner: list[int]) -> str:
    """渲染 a + b x^{2}（第二项幂次固定为 x²），符号两侧留空格便于加括号。"""
    parts: list[str] = []
    for i, c in enumerate(inner):
        if c == 0:
            continue
        abs_c = abs(c)
        if i == 0:
            tok = str(abs_c)
        else:
            tok = ("" if abs_c == 1 else str(abs_c)) + "x^{2}"
        if not parts:
            parts.append(("-" + tok) if c < 0 else tok)
        else:
            parts.append((" - " if c < 0 else " + ") + tok)
    return "".join(parts) if parts else "0"


def _make(name: str, reciprocal: bool, const_name: str) -> TypeSpec:
    def integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> sp.Expr:
        a, b = _values(coeffs)
        if reciprocal:
            denom = 1 + (x / q) ** 2
        else:
            denom = 1 + q ** 2 * x ** 2
        return x ** (2 * m) * (1 - x ** 2) ** n * (a + b * x ** 2) / denom

    def nonnegative(coeffs: dict) -> bool:
        a, b = _values(coeffs)
        return check_linear(a, b)

    def render(m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> str:
        a, b = _values(coeffs)
        nums, denom = common_denom([a, b])
        inner, g = extract_gcd(nums)
        poly = _poly_x2(inner)
        poly_part = "" if poly == "1" else wrap_poly(poly)
        xpart = var_pow(2 * m)
        # n=0 时 (1-x²)^0=1，省略（#165）。
        onepart = ("" if n == 0 else
                   "(1-x^{2})" if n == 1 else f"(1-x^{{2}})^{{{n}}}")
        xx = sp.symbols("x")
        den_expr = 1 + (xx / q) ** 2 if reciprocal else 1 + q ** 2 * xx ** 2
        den_inner = sp.latex(den_expr)
        den = f"{denom}({den_inner})" if denom > 1 else den_inner
        body = f"{xpart}{onepart}{poly_part}"
        out = frac(body, den)
        return f"{g}{out}" if g > 1 else out

    constant = (lambda q: sp.atan(1 / q)) if reciprocal else (lambda q: sp.atan(q))

    return TypeSpec(
        name=name,
        n_vars=2,
        constant=constant,
        basis=lambda q: [],
        integrand=integrand,
        nonnegative=nonnegative,
        render_integrand=render,
        power_role="argument",
        constant_latex=lambda q: f"\\operatorname{{{const_name}}} {sp.latex(q)}",
        postprocess=lambda I, q: sp.simplify(I),
    )


arctan_q = _make("arctan_q", reciprocal=False, const_name="arctan")
arccot_q = _make("arccot_q", reciprocal=True, const_name="arccot")
