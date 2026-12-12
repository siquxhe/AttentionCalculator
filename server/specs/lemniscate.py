"""双纽线周率 ϖ（第 35 型）模板。

核 ∫₀¹ x^{4(m−1)}(1−x⁴)^n·(a + b x³)/√(1−x⁴) dx，
结果为 ϖ 与有理数的有理线性组合：

- ``a`` 块（degree ≡ 0 mod 4）矩落在 ϖ·有理数；
- ``b`` 块（degree ≡ 3 mod 4）矩落在纯有理数。

一次式 ``a + b x³`` 在 [0,1] 恒非负等价于两端非负 ``a≥0, a+b≥0``。
闭式由 Beta 矩助手（``core.integrals.lemniscate``）现场计算，不预置系数表。
"""

from __future__ import annotations

import sympy as sp

from core.latex import (common_denom, extract_gcd, frac, poly_latex,
                        wrap_poly)
from core.nonnegative import check_linear
from core.solver import TypeSpec
from core.integrals.lemniscate import (VARPI, dual_upper_certificate,
                                       make_lemniscate_assistant,
                                       make_lemniscate_dual_assistant)


def _values(coeffs: dict) -> list:
    return list(coeffs.values())


def _one_minus_x4(n: int) -> str:
    # n=0 时 (1-x⁴)^0=1，省略以免出现 (1-x^{4})^{0} 排版瑕疵（#165）。
    if n == 0:
        return ""
    return "(1-x^{4})" if n == 1 else f"(1-x^{{4}})^{{{n}}}"


def _render(m: int, n: int, coeffs: dict, q: sp.Rational,
            s: int = 1) -> str:
    a, b = _values(coeffs)
    nums, denom = common_denom([a, b])
    inner, g = extract_gcd(nums)
    poly = poly_latex(inner).replace("x", "x^{3}")
    poly_part = "" if poly == "1" else wrap_poly(poly)

    # m=1 时 x^{4(m-1)}=x^0=1，省略该因子（#165）；n=0 时 (1-x⁴)^0 亦省略。
    xp = f"x^{{{4 * (m - 1)}}}" if 4 * (m - 1) > 0 else ""
    num = f"{xp}{_one_minus_x4(n)}{poly_part}"
    if not num:
        num = "1"
    den = (f"{denom}\\sqrt{{1-x^{{4}}}}" if denom > 1
           else "\\sqrt{1-x^{4}}")
    out = frac(num, den)
    return f"{g}{out}" if g > 1 else out


def _nonnegative(coeffs: dict) -> bool:
    a, b = _values(coeffs)
    return check_linear(a, b)


def _target(q: sp.Rational, comparison: str, r: sp.Rational) -> sp.Expr:
    return sp.expand(VARPI - r if comparison == ">" else r - VARPI)


def _target_latex(q: sp.Rational, comparison: str, r: sp.Rational) -> str:
    if comparison == ">":
        return f"\\varpi - {sp.latex(r)}"
    return f"{sp.latex(r)} - \\varpi"


def _integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
               s: int = 1) -> sp.Expr:
    a, b = _values(coeffs)
    return x ** (4 * (m - 1)) * (1 - x ** 4) ** n * (a + b * x ** 3) / sp.sqrt(1 - x ** 4)


lemniscate_spec = TypeSpec(
    name="lemniscate",
    n_vars=2,
    constant=lambda q: VARPI,
    basis=lambda q: [],
    integrand=_integrand,
    nonnegative=_nonnegative,
    render_integrand=_render,
    power_role="argument",
    constant_latex=lambda q: "\\varpi",
    target=_target,
    target_latex=_target_latex,
    integral_assistant=make_lemniscate_assistant(),
)


# ---------- π/ϖ 双基准辅助核（ϖ 上界） ----------
#
# 核 ∫₀¹ x^{4(m−1)+2}(1−x⁴)^n·(a + b x³)/√(1−x⁴) dx：
# - a 块（prefactor residue 2，x⁰）矩落在 (π/ϖ)·有理数（主原子，系数为正）；
# - b 块（residue 2+3≡1，x³）矩落在 π·有理数（辅助原子，系数为负）。
# 目标差式 π/ϖ − π/r > 0 等价于 ϖ < r（r>0），从而补 ϖ 上界。
# 一次式 a+b x³ 在 [0,1] 恒非负等价 a≥0、a+b≥0（b 可为负，只要 a≥−b）。
# 有限差分矩恒正，故 a=1/B>0、b=−1/(rA)<0；非负条件 a+b≥0 等价 rA≥B，
# 即可证上界 r≥B/A，而 B/A 随 m→∞ 从上方趋于 ϖ（Γ 反射 + ϖ 关系）。

def _dual_render(m: int, n: int, coeffs: dict, q: sp.Rational,
                 s: int = 1) -> str:
    a, b = _values(coeffs)
    nums, denom = common_denom([a, b])
    inner, g = extract_gcd(nums)
    poly = poly_latex(inner).replace("x", "x^{3}")
    poly_part = "" if poly == "1" else wrap_poly(poly)
    num = f"x^{{{4 * (m - 1) + 2}}}{_one_minus_x4(n)}{poly_part}"
    den = (f"{denom}\\sqrt{{1-x^{{4}}}}" if denom > 1
           else r"\sqrt{1-x^{4}}")
    out = frac(num, den)
    return f"{g}{out}" if g > 1 else out


def _dual_target(q: sp.Rational, comparison: str, r: sp.Rational) -> sp.Expr:
    if comparison == ">":
        # π/ϖ > π/r  ⇔  ϖ < r
        return sp.expand(sp.pi / VARPI - sp.pi / r)
    return sp.expand(sp.pi / r - sp.pi / VARPI)


def _dual_target_latex(q: sp.Rational, comparison: str, r: sp.Rational) -> str:
    rl = sp.latex(r)
    if comparison == ">":
        return rf"\frac{{\pi}}{{\varpi}} - \frac{{\pi}}{{{rl}}}"
    return rf"\frac{{\pi}}{{{rl}}} - \frac{{\pi}}{{\varpi}}"


def _dual_integrand(x, m: int, n: int, coeffs: dict, q: sp.Rational,
                    s: int = 1) -> sp.Expr:
    a, b = _values(coeffs)
    return (x ** (4 * (m - 1) + 2) * (1 - x ** 4) ** n
            * (a + b * x ** 3) / sp.sqrt(1 - x ** 4))


# 闭式引导直出的 m 上限（独立于暴力搜索 max_order=20）。n=0 时最小可证上界
# r_min(m)=2 R2(m−1)/R1(m) 随 m 约 1/m 收敛到 ϖ：m=20→2.672、m=27→2.66、
# m=36→2.65、m=125→2.63、m≈335→2.625。闭式矩现场计算，m=500 的有理系数仍仅
# 数百位，秒级出证；再紧的界（如 2.6225）需 m≫500，超出本引导上限，回退搜索。
_DUAL_GUIDED_MAX_M = 500


def _dual_guided_certificate(spec, q, comparison, r, target, basis, max_order):
    """π/ϖ 双基准核的闭式引导证书薄封装（仅 ϖ 上界 ``comparison==">"``）。

    闭式构造与最小 m 搜索在矩助手 ``dual_upper_certificate`` 内完成；ϖ 下界
    （``"<"``）由 lemniscate 单核承担，此处返回 None 回退通用搜索。
    """
    if comparison != ">":
        return None
    cert = dual_upper_certificate(r, _DUAL_GUIDED_MAX_M)
    if cert is None:
        return None
    m, a, b = cert
    return m, 0, 1, (a, b)


pi_over_varpi_spec = TypeSpec(
    name="pi_over_varpi",
    n_vars=2,
    constant=lambda q: sp.pi / VARPI,
    basis=lambda q: [sp.pi],
    integrand=_dual_integrand,
    nonnegative=_nonnegative,
    render_integrand=_dual_render,
    power_role="argument",
    constant_latex=lambda q: r"\frac{\pi}{\varpi}",
    target=_dual_target,
    target_latex=_dual_target_latex,
    integral_assistant=make_lemniscate_dual_assistant(),
    max_order=20,
    guided_certificate=_dual_guided_certificate,
)
