"""助手 F：欧拉常数 γ 奇性核的矩闭式（文章第 32 型）。

核含两个在 x=1 相互抵消奇性的因子

```
g(x) = 1/ln x + 1/(1−x),   ∫₀¹ g(x) dx = γ
```

单个单项式矩（现场由 digamma / Frullani 恒等式导出，不预置系数表）：

```
J_k = ∫₀¹ x^k g(x) dx = γ + ln(k+1) − H_k,  H_k = Σ_{j=1}^k 1/j
```

文章用两条包络线把 g(x) 夹在中间：

- 下界核（证 γ > r）：`g(x) − 1/2`，矩
  `L_k = J_k − 1/[2(k+1)]`；
- 上界核（证 γ < r）：`(2−x)/2 − g(x)`，包络矩
  `E_k = 1/(k+1) − 1/[2(k+2)]`，矩 `U_k = E_k − J_k`。

闭式结果落在 ``γ``、``ln(k+1)``、有理数的有理线性组合；残留的
``ln(k+1)`` 需由 ln_q 链式子目标另行给界（见 decompose 链式规划）。
本模块不做链式合并，只负责把多项式部分逐单项式归约到上述闭式。
"""

from __future__ import annotations

import sympy as sp

GAMMA = sp.EulerGamma


def _harmonic(k: int) -> sp.Expr:
    return sum(sp.Rational(1, j) for j in range(1, k + 1))


def _singular(x: sp.Symbol) -> sp.Expr:
    """奇性因子 g(x)=1/ln x + 1/(1−x)。"""
    return 1 / sp.log(x) + 1 / (1 - x)


def gamma_moment(k: int, envelope: str = "lower") -> sp.Expr:
    """第 k 个单项式矩闭式；envelope 取 ``lower``（g−1/2）或 ``upper``（包络−g）。"""
    jk = GAMMA + sp.log(k + 1) - _harmonic(k)
    if envelope == "lower":
        return jk - sp.Rational(1, 2 * (k + 1))
    env = sp.Rational(1, k + 1) - sp.Rational(1, 2 * (k + 2))
    return env - jk


def gamma_integral(P: sp.Expr, x: sp.Symbol,
                   envelope: str = "lower") -> sp.Expr:
    """返回 ``∫₀¹ P(x)·核(x) dx`` 的闭式；P 为剥离奇性/包络因子后的多项式。"""
    poly = sp.expand(P).as_poly(x)
    result: sp.Expr = sp.Integer(0)
    for deg, coef in enumerate(reversed(poly.all_coeffs())):
        if coef == 0:
            continue
        result += sp.sympify(coef) * gamma_moment(deg, envelope)
    return sp.expand(result)


def _strip_envelope(expr: sp.Expr, x: sp.Symbol,
                    envelope: str) -> sp.Expr:
    """从被积式反解多项式部分 P(x)。"""
    g = _singular(x)
    factor = g - sp.Rational(1, 2) if envelope == "lower" else (
        (2 - x) / 2 - g)
    return sp.simplify(expr / factor)


def make_gamma_assistant(envelope: str = "lower"):
    """构造求解核心钩子 ``assistant(x, expr, lo, hi, q, q2, s) -> Expr``。"""

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                  q: sp.Rational, q2: sp.Rational | None, s: int) -> sp.Expr:
        P = _strip_envelope(expr, x, envelope)
        return gamma_integral(P, x, envelope)

    return assistant
