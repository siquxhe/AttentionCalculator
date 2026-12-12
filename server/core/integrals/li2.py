"""Li₂(q) 二重对数函数矩助手（原理文章第 44 型，0<q<1）。

定义
----
``Li₂(q) = ∫₀¹ -ln(1-qx)/x dx = Σ_{k≥1} q^k/k²``。

模板（文章 44 型，``P(x)=(1-x)^n (u/x + v + w x)``，u 槽被 Li₂ 行固定为 1）：

- 下界核 ``K_L = ln(1/(1-qx)) = -ln(1-qx)``，其 ``1/x`` 矩为 ``+Li₂(q)``；
- 上界核 ``K_U = qx/(1-qx) + ln(1-qx) = qx/(1-qx) - K_L``。
  文章 1152 行散文把上界核写成 ``qx/(1-qx) - ln(1-qx)`` 是符号笔误：1158 行
  闭式与 1164 行 worked example（Li₂(1/3)<11/29）均用 ``+ln(1-qx)``，探针与
  数值复算确认上界核的 ``1/x`` 矩为 ``-Li₂(q) - ln(1-q)``。

单项式矩（k 为整数，k=-1 对应固定的 1/x 项）。令
``J_m = ∫₀¹ x^m/(1-qx) dx``，则

```
J_0 = -ln(1-q)/q,  J_m = (J_{m-1} - 1/m)/q  (m>=1)
L_k = ∫ x^k K_L dx：L_{-1}=Li₂(q)，
      L_k = -ln(1-q)/(k+1) - q/(k+1) J_{k+1}  (k>=0)
U_k = ∫ x^k K_U dx：U_{-1}=-ln(1-q)-Li₂(q)，
      U_k = q J_{k+1} - L_k  (k>=0)
```

故积分只张成 ``{Li₂(q), ln(1-q), 1}`` 的有理线性组合。闭式系数与 mpmath
数值积分交叉核对（见 ``server/tests/test_li2.py``）。
"""

from __future__ import annotations

import sympy as sp

#: Li₂(q) 目标原子（q 为有理自变量；与 sp.sin(q) 同型的应用函数原子）。
LI2 = sp.Function("Li2")


def li2_kernel(x: sp.Symbol, q: sp.Rational, upper: bool) -> sp.Expr:
    """模板核：下界 ``ln(1/(1-qx))``（单 log 因子，避免 -log 拆出独立 -1）；
    上界 ``qx/(1-qx) + ln(1-qx)``（文章 worked example 符号）。"""
    if upper:
        return q * x / (1 - q * x) + sp.log(1 - q * x)
    return sp.log(1 / (1 - q * x))


def _j_moment(m: int, q: sp.Rational, cache: dict[int, sp.Expr]) -> sp.Expr:
    """``J_m = ∫₀¹ x^m/(1-qx) dx``，返回 ``有理 + 有理·ln(1-q)``。"""
    if m in cache:
        return cache[m]
    if m == 0:
        val = -sp.log(1 - q) / q
    else:
        # 全程 sympy 有理，避免 Python int/int 除法产生 float 污染线性系统。
        val = (_j_moment(m - 1, q, cache) - sp.Rational(1, m)) / q
    # 关键：log=False，否则 expand 会把 log(1-q)（如 log(2/3)）拆成
    # log(2)-log(3)，导致 solver._decompose 按基原子 log(1-q) 提取失败
    # （与 lnq_base.py 同一坑）。
    val = sp.expand(val, log=False)
    cache[m] = val
    return val


def _lower_moment(k: int, q: sp.Rational, cache: dict[int, sp.Expr]) -> sp.Expr:
    if k == -1:
        return LI2(q)
    return (-sp.log(1 - q) / (k + 1)
            - q / (k + 1) * _j_moment(k + 1, q, cache))


def _upper_moment(k: int, q: sp.Rational, cache: dict[int, sp.Expr]) -> sp.Expr:
    if k == -1:
        # q J_0 - L_{-1} = -ln(1-q) - Li₂(q)
        return -sp.log(1 - q) - LI2(q)
    return q * _j_moment(k + 1, q, cache) - _lower_moment(k, q, cache)


def _extract_poly(expr: sp.Expr, x: sp.Symbol, q: sp.Rational,
                  upper: bool) -> sp.Expr:
    """从 ``P(x)·kernel`` 中取出 Laurent 多项式 P。

    首选**用已知核整除** ``expr / kernel``：当 P=1（如 n=0 的常数系数槽）时
    expr 退化为裸核 Add，``as_ordered_factors()`` 会把上界核 Add 的有理项
    ``qx/(1-qx)`` 拆成独立因子，因子剥离会误纳该项并使 ``sp.Poly`` 失败；
    整除对 ``P·kernel`` 与裸核 ``kernel`` 两种形态都稳健。因子剥离仅作回退。
    """
    kernel = li2_kernel(x, q, upper)
    try:
        p = sp.cancel(expr / kernel)
    except Exception:
        p = None
    if p is not None and not p.has(sp.log) and not p.has(sp.Integral):
        return sp.expand(p, log=False)

    # 回退：跳过含 log 的核因子（下界核为单 log 因子；上界核为含 log 的 Add）。
    p = sp.Integer(1)
    for f in expr.as_ordered_factors():
        if f.has(sp.log):
            continue
        p *= f
    return sp.expand(p, log=False)


def _laurent_coeffs(p: sp.Expr, x: sp.Symbol) -> dict[int, sp.Expr]:
    """把 Laurent 多项式 P 转成 ``{幂次 k: 系数}``（P 最低次为 -1）。"""
    qpoly = sp.expand(p * x)  # 乘 x 后为普通多项式
    poly = sp.Poly(qpoly, x)
    coeffs: dict[int, sp.Expr] = {}
    for j, coef in enumerate(reversed(poly.all_coeffs())):
        if coef != 0:
            coeffs[j - 1] = sp.sympify(coef)  # Q=P*x，故 Q 的 x^j 对应 P 的 x^{j-1}
    return coeffs


def make_li2_assistant(kind: str):
    """构造求解核心钩子 ``assistant(x, expr, lo, hi, q, q2, s) -> Expr|None``。

    ``kind``: ``"lower"``（核 ``ln(1/(1-qx))``，产 +Li₂）/
    ``"upper"``（核 ``qx/(1-qx)+ln(1-qx)``，产 -Li₂-ln(1-q)）。
    """
    if kind not in ("lower", "upper"):
        raise ValueError(f"未知 Li₂ 助手类型: {kind}")

    upper = kind == "upper"

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                  q: sp.Rational, q2: sp.Rational | None, s: int) -> sp.Expr | None:
        p = _extract_poly(expr, x, q, upper)
        # _laurent_coeffs 对常数 P 也成立：P=0→{}（积分 0），P=1→{0:1}（k=0 矩）。
        coeffs = _laurent_coeffs(p, x)
        cache: dict[int, sp.Expr] = {}
        total = sp.Integer(0)
        for k, c in coeffs.items():
            moment = (_lower_moment(k, q, cache) if kind == "lower"
                      else _upper_moment(k, q, cache))
            total += c * moment
        # 同样 log=False 保留 log(1-q) 基原子，勿用裸 sp.expand。
        return sp.expand(total, log=False)

    return assistant
