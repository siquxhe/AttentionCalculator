"""双纽线周率 ϖ 的 Beta 核矩助手。

核 ``1/√(1−x⁴)``，单项式矩

```
I_p = ∫₀¹ x^p / √(1−x⁴) dx = (1/4) B((p+1)/4, 1/2)
```

换元 ``t=x⁴`` 后按 p mod 4 分四类归约（Pochhammer 比全为有理数）：

- p=4j：``I_{4j} = (ϖ/2)·(1/4)_j/(3/4)_j = (ϖ/2)·∏_{k=0}^{j-1}(4k+1)/(4k+3)``；
- p=4j+1：``I_{4j+1} = (π/4)·(1/2)_j/j!``（π 辅助原子，模板不取）；
- p=4j+2：``I_{4j+2} = (π/(2ϖ))·(3/4)_j/(5/4)_j``（π/ϖ 辅助原子，模板不取）；
- p=4j+3：``I_{4j+3} = (1/2)·j!/(3/2)_j = (1/2)·∏ 2(k+1)/(2k+3)``（纯有理）。

规格模板只展开 residue 0 与 3 两个块，矩落在 α·ϖ + 有理数；residue 1/2
若出现在多项式中助手返回 ``None``，由求解核心回退通用积分并跳过。

闭式系数已与 mpmath 数值积分核对到 ~1e-17。
"""

from __future__ import annotations

import sympy as sp


class LemniscateConstant(sp.NumberSymbol):
    """双纽线周率 ϖ = 2.62205755429211981046483958989…"""

    is_real = True
    is_positive = True
    is_negative = False
    is_number = True
    __slots__ = ()

    _VALUE = "2.62205755429211981046483958989"

    def _eval_evalf(self, prec):
        return sp.Float(self._VALUE, prec)

    def _latex(self, printer):
        return r"\varpi"


VARPI = LemniscateConstant()


def _R0(j: int) -> sp.Rational:
    """(1/4)_j/(3/4)_j = ∏(4k+1)/(4k+3)，有理数。"""
    num, den = sp.Integer(1), sp.Integer(1)
    for k in range(j):
        num *= 4 * k + 1
        den *= 4 * k + 3
    return sp.Rational(num, den)


def _R3(j: int) -> sp.Rational:
    """j!/(3/2)_j = ∏ 2(k+1)/(2k+3)，有理数。"""
    num, den = sp.Integer(1), sp.Integer(1)
    for k in range(j):
        num *= 2 * (k + 1)
        den *= 2 * k + 3
    return sp.Rational(num, den)


def _moment(p: int) -> sp.Expr | None:
    """单项式 x^p/√(1−x⁴) 的闭式矩；residue 1/2 返回 None。"""
    if p % 4 == 0:
        j = p // 4
        return VARPI * sp.Rational(1, 2) * _R0(j)
    if p % 4 == 3:
        j = (p - 3) // 4
        return sp.Rational(1, 2) * _R3(j)
    return None


def lemniscate_moment(P: sp.Expr, x: sp.Symbol) -> sp.Expr | None:
    """返回 ∫₀¹ P(x)/√(1−x⁴) dx 的闭式；含 residue 1/2 单项式时返回 None。"""
    poly = sp.expand(P).as_poly(x)
    result: sp.Expr = sp.Integer(0)
    for deg, coef in enumerate(reversed(poly.all_coeffs())):
        if coef == 0:
            continue
        moment = _moment(deg)
        if moment is None:
            return None
        result += sp.sympify(coef) * moment
    return sp.expand(result)


def make_lemniscate_assistant():
    """构造求解核心钩子 ``assistant(x, expr, lo, hi, q, q2, s) -> Expr``。"""

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                  q: sp.Rational, q2: sp.Rational | None, s: int) -> sp.Expr | None:
        # expr = P(x)/√(1−x⁴)；乘回根式即得多项式 P。
        P = sp.expand(expr * sp.sqrt(1 - x ** 4))
        return lemniscate_moment(P, x)

    return assistant


# ---------- residue 1/2 双基准核（π / π/ϖ），供 ϖ 上界辅助规格 ----------

def _R1(j: int) -> sp.Rational:
    """(1/2)_j/j! = ∏(2k+1)/(2k+2)，有理数。"""
    num, den = sp.Integer(1), sp.Integer(1)
    for k in range(j):
        num *= 2 * k + 1
        den *= 2 * k + 2
    return sp.Rational(num, den)


def _R2(j: int) -> sp.Rational:
    """(3/4)_j/(5/4)_j = ∏(4k+3)/(4k+5)，有理数。"""
    num, den = sp.Integer(1), sp.Integer(1)
    for k in range(j):
        num *= 4 * k + 3
        den *= 4 * k + 5
    return sp.Rational(num, den)


def _dual_moment(p: int) -> sp.Expr | None:
    """residue 1/2 单项式矩（π 与 π/ϖ 原子）；residue 0/3 返回 None。

    - p=4j+1：``I = (π/4)·(1/2)_j/j!``；
    - p=4j+2：``I = (π/(2ϖ))·(3/4)_j/(5/4)_j = (π/ϖ)·(1/2)·R2(j)``。
    """
    if p % 4 == 1:
        j = (p - 1) // 4
        return sp.pi * sp.Rational(1, 4) * _R1(j)
    if p % 4 == 2:
        j = (p - 2) // 4
        return (sp.pi / VARPI) * sp.Rational(1, 2) * _R2(j)
    return None


def lemniscate_dual_moment(P: sp.Expr, x: sp.Symbol) -> sp.Expr | None:
    """∫₀¹ P(x)/√(1−x⁴) dx 的闭式，只接受 residue 1/2 单项式（否则 None）。"""
    poly = sp.expand(P).as_poly(x)
    result: sp.Expr = sp.Integer(0)
    for deg, coef in enumerate(reversed(poly.all_coeffs())):
        if coef == 0:
            continue
        moment = _dual_moment(deg)
        if moment is None:
            return None
        result += sp.sympify(coef) * moment
    return sp.expand(result)


def make_lemniscate_dual_assistant():
    """构造 π/ϖ 双基准核钩子（模板只含 residue 1/2 项）。"""

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                  q: sp.Rational, q2: sp.Rational | None, s: int) -> sp.Expr | None:
        P = sp.expand(expr * sp.sqrt(1 - x ** 4))
        return lemniscate_dual_moment(P, x)

    return assistant


def dual_upper_certificate(r: sp.Rational, max_m: int = 500):
    """π/ϖ 双基准核 n=0 的闭式引导证书：返回 ``(m, a, b)`` 或 ``None``。

    n=0 模板下 a 块矩为 ``(π/ϖ)·(1/2)R2(m−1)``、b 块矩为 ``π·(1/4)R1(m)``。
    取 ``a=2/R2(m−1)``、``b=−4/(r·R1(m))`` 使积分恰为 ``π/ϖ−π/r``；非负条件
    ``a+b≥0`` 等价 ``r≥2R2(m−1)/R1(m)=r_min(m)``。取满足该式的最小 m（精确有理
    比较，不做浮点判定）。``r_min(m)`` 随 m 约 1/m 从上方收敛到 ϖ，故对任意
    ``r>ϖ`` 存在有限 m；超过 ``max_m`` 仍不满足则返回 None（交由暴力搜索/如实报错）。

    数值锚点（2026-12-12 精确扫描）：m=13→2.7、m=20→2.672、m=27→2.66、
    m=36→2.65、m=125→2.63、m≈335→2.625。
    """
    m = 1
    while m <= max_m:
        r_min = 2 * _R2(m - 1) / _R1(m)
        if r >= r_min:
            a = sp.Rational(2) / _R2(m - 1)
            b = -sp.Rational(4) / (r * _R1(m))
            return m, a, b
        m += 1
    return None
