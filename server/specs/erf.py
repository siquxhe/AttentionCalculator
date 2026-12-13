"""第 45 型 erf(q) 高斯核模板：``ERFPI(q)=sqrt(pi)·erf(q)`` 下界 spec。

文章模板（``q>0``）::

    ERFPI(q) = sqrt(pi) erf(q) = 2 q ∫₀¹ e^{-q²x²} dx

    ∫₀¹ x^n (1-x)^n (a + b x + c x²) e^{-q²x²} dx

高斯矩只张成 ``{ERFPI(q), e^{-q²}, 1}``（见 ``core/integrals/erf.py``），故
``n_vars=3``（a/b/c 三槽），``check_quadratic`` 校验二次多项式在 [0,1] 非负；
``x^n(1-x)^n`` 在 [0,1] 非负，故被积函数非负等价于该二次多项式非负。

本 spec 只证 **ERFPI(q) > r**（下界）。用户态 ``erf(q)`` 经
``orchestrator/decompose.py::_erf_plan`` 与 π 上界做平方有理链：

    ERFPI(q) > A,  π < P  ⇒  erf(q) = ERFPI(q)/√π > A/√P，
    充分条件 A² > r²·P（全有理，无需有理化 √π）。

上界方向（ERFPI(q) < r，需带 −ERFPI 矩的互补高斯核）本期诚实 deferred。
"""

from __future__ import annotations

import sympy as sp

from core.nonnegative import check_quadratic
from core.solver import TypeSpec
from core.integrals.erf import ERFPI, make_erf_assistant


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


def _integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
               s: int = 1) -> sp.Expr:
    a, b, c = _values(coeffs)
    # m 维对本核冗余（文章族只取 x^n(1-x)^n），与 Ein 模板忽略 m 同例。
    return (x ** n * (1 - x) ** n
            * (a + b * x + c * x ** 2)
            * sp.exp(-q ** 2 * x ** 2))


def _nonnegative(coeffs: dict) -> bool:
    a, b, c = _values(coeffs)
    return check_quadratic(a, b, c)


def _poly_latex(a: sp.Expr, b: sp.Expr, c: sp.Expr) -> str:
    """二次多项式 a+b x+c x² 的紧凑 LaTeX（显式符号，系数 ±1 省略数字 1）。"""
    def term(coef: sp.Expr, power: int) -> str:
        if coef == 0:
            return ""
        sign = "+" if coef > 0 else "-"
        if power == 0:
            body = sp.latex(abs(coef))
        else:
            var = "x" if power == 1 else f"x^{{{power}}}"
            body = var if abs(coef) == 1 else f"{sp.latex(abs(coef))} {var}"
        return sign + body

    parts = [t for t in (term(a, 0), term(b, 1), term(c, 2)) if t]
    if not parts:
        return "0"
    if parts[0].startswith("+"):  # 首项不写前导 +
        parts[0] = parts[0][1:]
    return "".join(parts)


def _render(m: int, n: int, coeffs: dict, q: sp.Rational, s: int = 1) -> str:
    a, b, c = _values(coeffs)
    poly = _poly_latex(a, b, c)
    xn = f"x^{{{n}}}" if n else ""
    om = f"(1-x)^{{{n}}}" if n else ""
    head = f"{xn}{om}"
    if head:
        head += f"({poly})"
    else:
        head = poly
    q2 = q ** 2
    # q=1 时 q²=1，省略核系数 1，渲染为 e^{-x²}（避免 e^{-1x²}）。
    kernel = r"e^{-x^2}" if q2 == 1 else f"e^{{-{sp.latex(q2)}x^2}}"
    return f"{head}{kernel}"


def _constant_latex(q: sp.Rational) -> str:
    return r"\sqrt{\pi}\,\operatorname{erf}\left(" + sp.latex(q) + r"\right)"


erfpi_q_spec = TypeSpec(
    name="erfpi_q",
    n_vars=3,
    constant=lambda q: ERFPI(q),
    basis=lambda q: [sp.exp(-q ** 2)],
    integrand=_integrand,
    nonnegative=_nonnegative,
    render_integrand=_render,
    power_role="argument",
    constant_latex=_constant_latex,
    integral_assistant=make_erf_assistant(),
)
