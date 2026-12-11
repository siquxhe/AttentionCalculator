"""反双曲正切 / 反双曲余切类模板。

由对数变换归约到 ``ln q̃`` 有理数界问题：

- ``artanh q = ½ ln((1+q)/(1−q))``（``−1<q<1``）；
- ``arcoth q = ½ ln((q+1)/(q−1))``（``q>1``）。

不等式 ``artanh/arcoth q ? r`` 等价于 ``ln q̃ ? 2r``；积分核复用 ``ln_q`` 模板
（分母 ``1+(q̃−1)x``，分母幂次 ``s`` 作为搜索维度），非负规则同为 ``a≥0, a+b≥0``。
"""

from __future__ import annotations

import sympy as sp

from core.latex import frac, one_minus_pow, render_linear_poly, var_pow, wrap_poly
from core.nonnegative import check_linear
from core.solver import TypeSpec


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


def _make(name: str, qtilde, const_name: str) -> TypeSpec:
    """构造反双曲规格。``qtilde(q)`` 返回变换后的有理数 q̃。"""

    def integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> sp.Expr:
        a, b = _values(coeffs)
        qt = qtilde(q)
        return x ** m * (1 - x) ** n * (a + b * x) / (1 + (qt - 1) * x) ** s

    def nonnegative(coeffs: dict) -> bool:
        a, b = _values(coeffs)
        return check_linear(a, b)

    def render(m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> str:
        a, b = _values(coeffs)
        poly, denom, g = render_linear_poly(a, b)
        poly_part = wrap_poly(poly)
        num = f"{var_pow(m)}{one_minus_pow(n)}{poly_part}"
        qt = qtilde(q)
        inner = f"1+{sp.latex(qt - 1)}x" if qt - 1 != 1 else "1+x"
        den = inner if s == 1 else f"({inner})^{{{s}}}"
        den = f"{denom}({den})" if denom > 1 else den
        out = frac(num, den)
        return f"{g}{out}" if g > 1 else out

    def target(q: sp.Rational, comparison: str, r: sp.Rational) -> sp.Expr:
        # artanh/arcoth q ? r  ⟺  ln q̃ ? 2r
        L = sp.log(qtilde(q))
        return sp.expand(L - 2 * r if comparison == ">" else 2 * r - L)

    def target_latex(q: sp.Rational, comparison: str, r: sp.Rational) -> str:
        const = f"\\operatorname{{{const_name}}} {sp.latex(q)}"
        return f"{const} - {sp.latex(r)}" if comparison == ">" else f"{sp.latex(r)} - {const}"

    return TypeSpec(
        name=name,
        n_vars=2,
        # 内部基准常数取 ln q̃（积分结果按此基准项分解）；外层常数仍按反双曲名排版
        constant=lambda q: sp.log(qtilde(q)),
        basis=lambda q: [],
        integrand=integrand,
        nonnegative=nonnegative,
        render_integrand=render,
        power_role="argument",
        constant_latex=lambda q: f"\\operatorname{{{const_name}}} {sp.latex(q)}",
        target=target,
        target_latex=target_latex,
        denom_powers=(1, 2, 3),
    )


artanh_q = _make(
    "artanh_q",
    qtilde=lambda q: (1 + q) / (1 - q),
    const_name="artanh",
)
arcoth_q = _make(
    "arcoth_q",
    qtilde=lambda q: (q + 1) / (q - 1),
    const_name="arcoth",
)
