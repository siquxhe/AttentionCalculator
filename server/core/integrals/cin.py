"""第 42 型 Cin(q) 余弦积分族矩助手（原理文章第 42 型，q>0）。

定义
----
``Cin(q) = ∫_0^q (1-cos t)/t dt = ∫_0^1 (1-cos(qx))/x dx``（q>0；q<0 由
偶性 ``Cin(-q) = Cin(q)`` 处理，本型先覆盖 q>0）。

模板（文章 42 型，``P(x)=(1-x)^n(1/x+a+bx+cx²)``）：

- 下界核 ``K_L(x)=1-cos(qx)``，其 ``1/x`` 矩为 ``+Cin(q)``；
- 上界核 ``K_U(x)=q²x²/2-1+cos(qx)=q²x²/2-K_L(x)``（由 ``cos t ≥ 1-t²/2``
  知其非负），其 ``1/x`` 矩为 ``q²/4-Cin(q)``（即 ``-Cin(q)`` 加有理项）。

单项式矩（k 为整数，k=-1 对应固定的 1/x 项）：

```
L_k = ∫_0^1 x^k (1-cos(qx)) dx
L_{-1} = Cin(q)；k>=0: L_k = 1/(k+1) - C_k，C_k = ∫_0^1 x^k cos(qx) dx
U_k = ∫ x^k (q²x²/2-1+cos(qx)) dx = q²/(2(k+3)) - L_k  (k>=-1)
```

故积分只张成 ``{Cin(q), sin q, cos q, 1}`` 的有理线性组合。闭式系数与 mpmath
数值积分交叉核对（见 ``server/tests/test_cin.py``）。
"""

from __future__ import annotations

import sympy as sp

from core.integrals.exp_trig import integral_exp_trig

#: Cin(q) 目标原子（自定义应用函数，避免与 sympy 内置耦合）。
CIN = sp.Function("Cin")

#: 跨组合/跨 (m,n) 复用的单项式三角矩缓存：(str(q), k) -> 闭式。
_M_CACHE: dict[tuple[str, int], sp.Expr] = {}


def cin_kernel(x: sp.Symbol, q: sp.Rational, upper: bool) -> sp.Expr:
    """下界核 ``1-cos(qx)``；上界核 ``q²x²/2-1+cos(qx)``。"""
    if upper:
        return q ** 2 * x ** 2 / 2 - 1 + sp.cos(q * x)
    return 1 - sp.cos(q * x)


def _trig_moment(k: int, q: sp.Rational) -> sp.Expr:
    """``L_k = ∫_0^1 x^k (1-cos(qx)) dx``；k=-1 为 Cin(q) 主原子。"""
    if k == -1:
        return CIN(q)
    key = (str(q), k)
    cached = _M_CACHE.get(key)
    if cached is not None:
        return cached
    x = sp.Symbol("x")
    cos_moment = integral_exp_trig(x ** k, x, sp.Rational(0), q, "cos")
    val = sp.Rational(1, k + 1) - sp.expand(cos_moment, log=False)
    val = sp.expand(val, log=False)
    _M_CACHE[key] = val
    return val


def _moment(k: int, q: sp.Rational, upper: bool) -> sp.Expr:
    lk = _trig_moment(k, q)
    if upper:
        # U = q²x²/2 - (1-cos(qx))；k=-1 时 q²/(2(k+3))=q²/4，
        # 故 U_{-1}=q²/4-Cin(q)。
        return q ** 2 / sp.Integer(2 * (k + 3)) - lk
    return lk


def _extract_poly(expr: sp.Expr, x: sp.Symbol, q: sp.Rational,
                  upper: bool) -> sp.Expr:
    """从 ``P(x)·kernel`` 中取出 Laurent 多项式 P。

    首选**用已知核整除** ``expr / kernel``：当 P=1（如 n=0 的常数系数槽）时
    expr 退化为裸核 Add，因子剥离会误纳核项并使 ``sp.Poly`` 失败；整除对
    ``P·kernel`` 与裸核 ``kernel`` 两种形态都稳健。因子剥离仅作回退（跳过含
    cos/sin 的核因子）。
    """
    kernel = cin_kernel(x, q, upper)
    try:
        p = sp.cancel(expr / kernel)
    except Exception:
        p = None
    if (p is not None and not p.has(sp.sin) and not p.has(sp.cos)
            and not p.has(sp.Integral)):
        return sp.expand(p, log=False)

    p = sp.Integer(1)
    for f in expr.as_ordered_factors():
        if f.has(sp.sin) or f.has(sp.cos):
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


def make_cin_assistant(kind: str):
    """构造求解核心钩子 ``assistant(x, expr, lo, hi, q, q2, s) -> Expr|None``。

    ``kind``: ``"lower"``（核 ``1-cos(qx)``，产 +Cin）/
    ``"upper"``（核 ``q²x²/2-1+cos(qx)``，产 q²/4-Cin）。
    """
    if kind not in ("lower", "upper"):
        raise ValueError(f"未知 Cin 助手类型: {kind}")

    upper = kind == "upper"

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                  q: sp.Rational, q2: sp.Rational | None, s: int) -> sp.Expr | None:
        p = _extract_poly(expr, x, q, upper)
        # _laurent_coeffs 对常数 P 也成立：P=0→{}（积分 0），P=1→{0:1}（k=0 矩）。
        coeffs = _laurent_coeffs(p, x)
        total = sp.Integer(0)
        for k, c in coeffs.items():
            total += c * _moment(k, q, upper)
        return sp.expand(total, log=False)

    return assistant
