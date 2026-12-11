"""ζ′(2) 加权矩闭式助手（原型，未注册为可出界类型）。

核 ``ln x · ln(−ln x)/(1−x)``，展开 ``1/(1−x)=Σ_{j=0}∞ x^j``，逐项标准矩

```
K(a) = ∫₀¹ x^a ln x ln(−ln x) dx
     = [ln(a+1) − (1−γ)]/(a+1)²
```

（令 u=−ln x，由 Γ'(2)=ψ(2)=1−γ 得到）。对单项式 ``x^p`` 求和：

```
M_p = ∫₀¹ x^p ln x ln(−ln x)/(1−x) dx
    = −ζ′(2) − (1−γ)ζ(2) − H_p^ln + (1−γ)H_p
```

其中 ``H_p=Σ_{n=1}^p 1/n²``，``H_p^ln=Σ_{n=1}^p ln n/n²``。多项式
``P(x)=Σ_p c_p x^p`` 的矩：

```
I = −S·ζ′(2) − S·ζ(2) + S·γ·ζ(2) + R,
S = Σ_p c_p,  R = Σ_p c_p(−H_p^ln +(1−γ)H_p)
```

## 原型评估结论（扩宽多项式自由度后仍不可端到端出 ζ′(2) 有理界）

闭式矩已与 mpmath 数值积分逐项核对（残差 ~1e-12，来自 ζ′(2) 数值差分噪声），
但在本框架的有理系数几何级数矩空间内，存在三层结构性阻塞，提高多项式次数
/系数个数均无法解除：

1. **主原子与 ζ(2) 辅助原子被 S 锁定**：矩中 ζ′(2)、ζ(2)、γζ(2) 的领头系数
   都正比于同一个 ``S=Σc_p``。要保留 ζ′(2) 主原子（系数非零），就无法把
   ζ(2)、γζ(2) 辅助系数消到 0；反之消去辅助原子则主原子一并归零。
2. **有限对数头项不可约**：``H_p^ln=Σ ln n/n²`` 给出 ``ln 2, ln 3, …`` 残留
   原子；要逐项抵消需令对应尾部权重全为 0，退化为平凡多项式。
3. **γ·有理头项不可约**：``(1−γ)H_p`` 残留 ``γ·H_p`` 乘积原子，与 ln 头项
   同理，非平凡权重下无法消净。

因此本模块只作为矩归约器保留，**不接入 registry / schema / 叶子路由**，也不做
端到端 ζ′(2) 有理界求解。ln A 依赖链真正需要的是商基准 ``ζ′(2)/ζ(2)``（独立
门②），与本原型的 standalone ζ′(2) 界不是同一问题。
"""

from __future__ import annotations

import sympy as sp

GAMMA = sp.EulerGamma
ZETA2 = sp.zeta(2)

# ζ′(2) 原子（sympy 无内置 zeta 导数 NumberSymbol；用唯一 Symbol 穿过核心
# coeff / linSolve / 等式校验，与 GAMMA 原子同型）。
ZP2 = sp.Symbol("zeta'2", commutative=True)


def _heads(p: int) -> tuple[sp.Expr, sp.Expr]:
    """H_p = Σ 1/n²，H_p^ln = Σ ln n/n²。"""
    h2 = sp.Rational(0)
    hln = sp.Rational(0)
    for n in range(1, p + 1):
        h2 += sp.Rational(1, n ** 2)
        hln += sp.log(n) / n ** 2
    return h2, hln


def zp2_moment(p: int) -> sp.Expr:
    """单项式矩 ``M_p`` 的闭式（p=0 时有限头项为 0）。"""
    h2, hln = _heads(p)
    return -ZP2 - (1 - GAMMA) * ZETA2 - hln + (1 - GAMMA) * h2


def zp2_integral(P: sp.Expr, x: sp.Symbol) -> sp.Expr:
    """返回 ``∫₀¹ P(x)·ln x·ln(−ln x)/(1−x) dx`` 的闭式。"""
    poly = sp.expand(P).as_poly(x)
    s_total = sp.Rational(0)
    rational = sp.Rational(0)
    for deg, coef in enumerate(reversed(poly.all_coeffs())):
        if coef == 0:
            continue
        coef = sp.sympify(coef)
        s_total += coef
        h2, hln = _heads(deg)
        rational += coef * (-hln + (1 - GAMMA) * h2)
    return -s_total * ZP2 - s_total * ZETA2 + s_total * GAMMA * ZETA2 + rational


def _strip_kernel(expr: sp.Expr, x: sp.Symbol) -> sp.Expr:
    """从被积式反解多项式部分 P(x)（剥离两个对数因子与 1/(1−x) 分母）。"""
    rest: sp.Expr = sp.Integer(1)
    for f in expr.as_ordered_factors():
        if f.func is sp.log:
            continue
        if f.is_Pow and f.exp.is_negative:
            continue
        rest = rest * f
    return sp.expand(rest)


def make_zp2_assistant():
    """构造求解核心钩子 ``assistant(x, expr, lo, hi, q, q2, s) -> Expr``。"""

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                  q: sp.Rational, q2: sp.Rational | None, s: int) -> sp.Expr:
        P = _strip_kernel(expr, x)
        return zp2_integral(P, x)

    return assistant
