"""Ein(q) 指数积分族矩助手（原理文章第 43 型）。

定义
----
``Ein(q) = ∫_0^q (1-e^{-t})/t dt = ∫_0^1 (1-e^{-qx})/x dx``（q>0）。

模板（文章 43 型，``P(x)=(1-x)^n(1/x+a+bx)``）：

- 下界核 ``K_L(x)=1-e^{-qx}``，其 ``1/x`` 矩为 ``+Ein(q)``；
- 上界核 ``K_U(x)=qx-1+e^{-qx}=qx-K_L(x)``，其 ``1/x`` 矩为 ``q-Ein(q)``
  （即 ``-Ein(q)``；文章 1138 行闭式首项误写为 ``+Ein``，worked example
  与数值复算均确认上界核产 ``-Ein``）。

单项式矩（k 为整数，k=-1 对应固定的 1/x 项）：

```
E_k = ∫_0^1 x^k e^{-qx} dx,  E_0=(1-e^{-q})/q,
      E_k = -e^{-q}/q + (k/q) E_{k-1}  (k>=1)
L_k = ∫ x^k K_L dx = 1/(k+1) - E_k  (k>=0),  L_{-1}=Ein(q)
U_k = ∫ x^k K_U dx = q/(k+2) - L_k  (k>=-1)
```

故积分只张成 ``{Ein(q), e^{-q}, 1}`` 的有理线性组合。闭式系数与 mpmath
数值积分交叉核对（见 ``server/tests/test_ein.py``）。
"""

from __future__ import annotations

import sympy as sp

#: Ein(q) 目标原子（q 为有理自变量；与 sp.sin(q) 同型的应用函数原子）。
EIN = sp.Function("Ein")


def ein_atom(q: sp.Rational) -> sp.Expr:
    return EIN(q)


def _exp_moment(k: int, q: sp.Rational, cache: dict[int, sp.Expr]) -> sp.Expr:
    """``E_k = ∫_0^1 x^k e^{-qx} dx``，返回 ``有理 + 有理·e^{-q}``。"""
    if k in cache:
        return cache[k]
    if k == 0:
        val = (1 - sp.exp(-q)) / q
    else:
        # 全程用 sympy 有理数，避免 Python int/int 除法产生 float 污染线性系统。
        val = (-sp.exp(-q) / q
               + sp.Rational(k, q) * _exp_moment(k - 1, q, cache))
    val = sp.expand(val)
    cache[k] = val
    return val


def _lower_moment(k: int, q: sp.Rational, cache: dict[int, sp.Expr]) -> sp.Expr:
    if k == -1:
        return EIN(q)
    return sp.Rational(1, k + 1) - _exp_moment(k, q, cache)


def _upper_moment(k: int, q: sp.Rational, cache: dict[int, sp.Expr]) -> sp.Expr:
    # U = qx - K_L；k=-1 时 q/(k+2)=q，故 U_{-1}=q-Ein(q)。
    return q / sp.Integer(k + 2) - _lower_moment(k, q, cache)


def _extract_poly(expr: sp.Expr, x: sp.Symbol) -> sp.Expr:
    """从 ``P(x)·kernel`` 中剥离含 ``exp`` 的核因子，返回 Laurent 多项式 P。"""
    p = sp.Integer(1)
    for f in expr.as_ordered_factors():
        if f.has(sp.exp):
            continue
        p *= f
    return sp.expand(p)


def _laurent_coeffs(p: sp.Expr, x: sp.Symbol) -> dict[int, sp.Expr]:
    """把 Laurent 多项式 P 转成 ``{幂次 k: 系数}``（P 最低次为 -1）。"""
    qpoly = sp.expand(p * x)  # 乘 x 后为普通多项式
    poly = sp.Poly(qpoly, x)
    coeffs: dict[int, sp.Expr] = {}
    for j, coef in enumerate(reversed(poly.all_coeffs())):
        if coef != 0:
            coeffs[j - 1] = sp.sympify(coef)  # Q=P*x，故 Q 的 x^j 对应 P 的 x^{j-1}
    return coeffs


def make_ein_assistant(kind: str):
    """构造求解核心钩子 ``assistant(x, expr, lo, hi, q, q2, s) -> Expr|None``。

    ``kind``: ``"lower"``（核 ``1-e^{-qx}``，产 +Ein）/
    ``"upper"``（核 ``qx-1+e^{-qx}``，产 -Ein）。
    """
    if kind not in ("lower", "upper"):
        raise ValueError(f"未知 Ein 助手类型: {kind}")

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                  q: sp.Rational, q2: sp.Rational | None, s: int) -> sp.Expr | None:
        p = _extract_poly(expr, x)
        if not p.has(x):
            return None
        coeffs = _laurent_coeffs(p, x)
        cache: dict[int, sp.Expr] = {}
        total = sp.Integer(0)
        for k, c in coeffs.items():
            moment = (_lower_moment(k, q, cache) if kind == "lower"
                      else _upper_moment(k, q, cache))
            total += c * moment
        return sp.expand(total)

    return assistant
