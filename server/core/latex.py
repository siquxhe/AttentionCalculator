"""积分式 LaTeX 排版化简。

不直接使用 SymPy 的表达式输出（它会把 1-x 改写成 x-1 并在因子间搬符号），
这里按文章习惯的形式手工渲染：
- 因子统一写成 (1-x)；
- 多项式按常数项、x、x² 的升幂排列；
- 各项公分母提到积分式外面；
- 系数为 ±1 时省略数字；幂次为 1 时省略指数。
"""

from __future__ import annotations

import math

import sympy as sp

POWERS = ["", "x", "x^{2}", "x^{3}", "x^{4}", "x^{5}", "x^{6}", "x^{7}",
          "x^{8}", "x^{9}", "x^{10}", "x^{11}"]


def _power_token(i: int) -> str:
    """第 i 次幂的 LaTeX；超出 POWERS 表时按一般幂次生成。"""
    if i < len(POWERS):
        return POWERS[i]
    return f"x^{{{i}}}"


def common_denom(coeffs: list[sp.Rational]) -> tuple[list[int], int]:
    """返回 (整数分子系数, 公分母)。所有系数 = 整数分子 / 公分母。"""
    denoms = [sp.Rational(c).q for c in coeffs]
    denom = 1
    for d in denoms:
        denom = math.lcm(denom, d)
    numerators = [int(sp.Rational(c) * denom) for c in coeffs]
    return numerators, denom


def poly_latex(int_coeffs: list[int]) -> str:
    """把整数系数多项式渲染为升幂 LaTeX，如 10 - 16x + 10x^{2}。"""
    parts: list[str] = []
    for i, c in enumerate(int_coeffs):
        if c == 0:
            continue
        abs_c = abs(c)
        if i == 0:
            tok = str(abs_c)  # 常数项不省略 1
        else:
            coef = "" if abs_c == 1 else str(abs_c)
            tok = coef + _power_token(i)
        if not parts:
            parts.append(("-" + tok) if c < 0 else tok)
        else:
            parts.append((" - " if c < 0 else " + ") + tok)
    return "".join(parts) if parts else "0"


def frac(num: str, den: str) -> str:
    """分母为 1 时不包分数号。"""
    if den == "1":
        return num
    return f"\\frac{{{num}}}{{{den}}}"


def var_pow(p: int) -> str:
    # p=0 时 x^0=1，省略以免出现 x^{0} 排版瑕疵（#165）。
    if p == 0:
        return ""
    return "x" if p == 1 else f"x^{{{p}}}"


def one_minus_pow(p: int) -> str:
    # n=0 时 (1-x)^0=1，省略以免出现 (1-x)^{0} 排版瑕疵（#165）。
    if p == 0:
        return ""
    return "(1-x)" if p == 1 else f"(1-x)^{{{p}}}"


def wrap_poly(poly: str) -> str:
    """单项多项式不加括号，多项才包括号。"""
    if " + " in poly or " - " in poly:
        return f"({poly})"
    return poly


def func_latex(name: str, q: sp.Rational) -> str:
    """函数值排版，如 \\sin \\frac{3}{5}、\\ln 3。"""
    return f"{name} {sp.latex(q)}"


def kernel_latex(name: str, q: sp.Rational) -> str:
    """积分核排版：q=1 时省略系数，如 \\sin x；否则 \\sin(qx)。"""
    if q == 1:
        return f"{name} x"
    return f"{name}\\left({sp.latex(q)}x\\right)"


def extract_gcd(nums: list[int]) -> tuple[list[int], int]:
    """提取整数系数的最大公因子，返回 (约去 gcd 后的系数, gcd)。"""
    nonzero = [abs(n) for n in nums if n != 0]
    if not nonzero:
        return nums, 1
    g = nonzero[0]
    for v in nonzero[1:]:
        g = math.gcd(g, v)
    return [n // g for n in nums], g


def render_linear_poly(a: sp.Rational, b: sp.Rational) -> tuple[str, int, int]:
    """一次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom([a, b])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_quadratic_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational) -> tuple[str, int, int]:
    """二次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom([a, b, c])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_cubic_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational,
                      d: sp.Rational) -> tuple[str, int, int]:
    """三次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom([a, b, c, d])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_quartic_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational,
                        d: sp.Rational, e: sp.Rational) -> tuple[str, int, int]:
    """四次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom([a, b, c, d, e])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_quintic_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational,
                        d: sp.Rational, e: sp.Rational,
                        f: sp.Rational) -> tuple[str, int, int]:
    """五次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom([a, b, c, d, e, f])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_sixth_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational,
                      d: sp.Rational, e: sp.Rational, f: sp.Rational,
                      g: sp.Rational) -> tuple[str, int, int]:
    """六次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom([a, b, c, d, e, f, g])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_seventh_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational,
                        d: sp.Rational, e: sp.Rational, f: sp.Rational,
                        g: sp.Rational, h: sp.Rational) -> tuple[str, int, int]:
    """七次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom([a, b, c, d, e, f, g, h])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_eighth_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational,
                       d: sp.Rational, e: sp.Rational, f: sp.Rational,
                       g: sp.Rational, h: sp.Rational,
                       i: sp.Rational) -> tuple[str, int, int]:
    """八次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom([a, b, c, d, e, f, g, h, i])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_ninth_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational,
                      d: sp.Rational, e: sp.Rational, f: sp.Rational,
                      g: sp.Rational, h: sp.Rational, i: sp.Rational,
                      j: sp.Rational) -> tuple[str, int, int]:
    """九次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom([a, b, c, d, e, f, g, h, i, j])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_tenth_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational,
                      d: sp.Rational, e: sp.Rational, f: sp.Rational,
                      g: sp.Rational, h: sp.Rational, i: sp.Rational,
                      j: sp.Rational, k: sp.Rational) -> tuple[str, int, int]:
    """十次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom([a, b, c, d, e, f, g, h, i, j, k])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_eleventh_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational,
                         d: sp.Rational, e: sp.Rational, f: sp.Rational,
                         g: sp.Rational, h: sp.Rational, i: sp.Rational,
                         j: sp.Rational, k: sp.Rational,
                         l: sp.Rational) -> tuple[str, int, int]:
    """十一次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom([a, b, c, d, e, f, g, h, i, j, k, l])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_twelfth_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational,
                        d: sp.Rational, e: sp.Rational, f: sp.Rational,
                        g: sp.Rational, h: sp.Rational, i: sp.Rational,
                        j: sp.Rational, k: sp.Rational, l: sp.Rational,
                        m: sp.Rational) -> tuple[str, int, int]:
    """十二次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom([a, b, c, d, e, f, g, h, i, j, k, l, m])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_thirteenth_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational,
                           d: sp.Rational, e: sp.Rational, f: sp.Rational,
                           g: sp.Rational, h: sp.Rational, i: sp.Rational,
                           j: sp.Rational, k: sp.Rational, l: sp.Rational,
                           m: sp.Rational, n: sp.Rational) -> tuple[str, int, int]:
    """十三次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom([a, b, c, d, e, f, g, h, i, j, k, l, m, n])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_fourteenth_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational,
                           d: sp.Rational, e: sp.Rational, f: sp.Rational,
                           g: sp.Rational, h: sp.Rational, i: sp.Rational,
                           j: sp.Rational, k: sp.Rational, l: sp.Rational,
                           m: sp.Rational, n: sp.Rational,
                           o: sp.Rational) -> tuple[str, int, int]:
    """十四次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom([a, b, c, d, e, f, g, h, i, j, k, l, m, n, o])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_fifteenth_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational,
                         d: sp.Rational, e: sp.Rational, f: sp.Rational,
                         g: sp.Rational, h: sp.Rational, i: sp.Rational,
                         j: sp.Rational, k: sp.Rational, l: sp.Rational,
                         m: sp.Rational, n: sp.Rational, o: sp.Rational,
                         p: sp.Rational) -> tuple[str, int, int]:
    """十五次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom(
        [a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_sixteenth_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational,
                          d: sp.Rational, e: sp.Rational, f: sp.Rational,
                          g: sp.Rational, h: sp.Rational, i: sp.Rational,
                          j: sp.Rational, k: sp.Rational, l: sp.Rational,
                          m: sp.Rational, n: sp.Rational, o: sp.Rational,
                          p: sp.Rational, q: sp.Rational) -> tuple[str, int, int]:
    """十六次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom(
        [a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_seventeenth_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational,
                             d: sp.Rational, e: sp.Rational, f: sp.Rational,
                             g: sp.Rational, h: sp.Rational, i: sp.Rational,
                             j: sp.Rational, k: sp.Rational, l: sp.Rational,
                             m: sp.Rational, n: sp.Rational, o: sp.Rational,
                             p: sp.Rational, q: sp.Rational,
                             r: sp.Rational) -> tuple[str, int, int]:
    """十七次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom(
        [a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_eighteenth_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational,
                           d: sp.Rational, e: sp.Rational, f: sp.Rational,
                           g: sp.Rational, h: sp.Rational, i: sp.Rational,
                           j: sp.Rational, k: sp.Rational, l: sp.Rational,
                           m: sp.Rational, n: sp.Rational, o: sp.Rational,
                           p: sp.Rational, q: sp.Rational, r: sp.Rational,
                           s: sp.Rational) -> tuple[str, int, int]:
    """十八次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom(
        [a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_nineteenth_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational,
                           d: sp.Rational, e: sp.Rational, f: sp.Rational,
                           g: sp.Rational, h: sp.Rational, i: sp.Rational,
                           j: sp.Rational, k: sp.Rational, l: sp.Rational,
                           m: sp.Rational, n: sp.Rational, o: sp.Rational,
                           p: sp.Rational, q: sp.Rational, r: sp.Rational,
                           s: sp.Rational, t: sp.Rational) -> tuple[str, int, int]:
    """十九次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom(
        [a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_twentieth_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational,
                          d: sp.Rational, e: sp.Rational, f: sp.Rational,
                          g: sp.Rational, h: sp.Rational, i: sp.Rational,
                          j: sp.Rational, k: sp.Rational, l: sp.Rational,
                          m: sp.Rational, n: sp.Rational, o: sp.Rational,
                          p: sp.Rational, q: sp.Rational, r: sp.Rational,
                          s: sp.Rational, t: sp.Rational, u: sp.Rational) -> tuple[str, int, int]:
    """二十次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom(
        [a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t, u])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_twentyfirst_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational,
                           d: sp.Rational, e: sp.Rational, f: sp.Rational,
                           g: sp.Rational, h: sp.Rational, i: sp.Rational,
                           j: sp.Rational, k: sp.Rational, l: sp.Rational,
                           m: sp.Rational, n: sp.Rational, o: sp.Rational,
                           p: sp.Rational, q: sp.Rational, r: sp.Rational,
                           s: sp.Rational, t: sp.Rational, u: sp.Rational,
                           v: sp.Rational) -> tuple[str, int, int]:
    """二十一次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom(
        [a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t, u, v])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_twentysecond_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational,
                           d: sp.Rational, e: sp.Rational, f: sp.Rational,
                           g: sp.Rational, h: sp.Rational, i: sp.Rational,
                           j: sp.Rational, k: sp.Rational, l: sp.Rational,
                           m: sp.Rational, n: sp.Rational, o: sp.Rational,
                           p: sp.Rational, q: sp.Rational, r: sp.Rational,
                           s: sp.Rational, t: sp.Rational, u: sp.Rational,
                           v: sp.Rational, w: sp.Rational) -> tuple[str, int, int]:
    """二十二次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom(
        [a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t, u, v, w])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g


def render_twentythird_poly(a: sp.Rational, b: sp.Rational, c: sp.Rational,
                           d: sp.Rational, e: sp.Rational, f: sp.Rational,
                           g: sp.Rational, h: sp.Rational, i: sp.Rational,
                           j: sp.Rational, k: sp.Rational, l: sp.Rational,
                           m: sp.Rational, n: sp.Rational, o: sp.Rational,
                           p: sp.Rational, q: sp.Rational, r: sp.Rational,
                           s: sp.Rational, t: sp.Rational, u: sp.Rational,
                           v: sp.Rational, w: sp.Rational, x: sp.Rational) -> tuple[str, int, int]:
    """二十三次多项式，返回 (内部多项式 LaTeX, 公分母, 系数公因子)。"""
    nums, denom = common_denom(
        [a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t, u, v, w, x])
    inner, g = extract_gcd(nums)
    return poly_latex(inner), denom, g
