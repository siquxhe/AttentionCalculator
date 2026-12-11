"""助手 A：多项式 × 复指数 / 三角核的闭式递推。

被积 ``P(x)e^{λx}``，``λ=α+iβ``。设原函数 ``F(x)=e^{λx}Q(x)``，由
``F′=P e^{λx}`` 得多项式方程 ``Q′+λQ=P``，按次数自上而下解系数：

```
q_k = (p_k − (k+1)q_{k+1}) / λ ,   q_{d+1}=0
```

``1/λ`` 在高斯有理数内完成，实/虚部均为有理数。定积分 ``[lo,hi]`` 取
``F(hi)−F(lo)``：sin 核取虚部，cos 核取实部；``β=0`` 退化为纯指数核，
``α=0`` 退化为纯三角核。

本模块不预置任何系数表；多项式系数、头项与基准归属均现场递推得到。
"""

from __future__ import annotations

import sympy as sp


def _poly_coeffs(P: sp.Expr, x: sp.Symbol) -> dict[int, tuple[sp.Rational, sp.Rational]]:
    P = sp.expand(P)
    if P == 0:
        return {0: (sp.Rational(0), sp.Rational(0))}
    poly = P.as_poly(x)
    coef: dict[int, tuple[sp.Rational, sp.Rational]] = {}
    for k, c in enumerate(reversed(poly.all_coeffs())):
        if c != 0:
            coef[k] = (sp.Rational(c), sp.Rational(0))
    if not coef:
        coef = {0: (sp.Rational(0), sp.Rational(0))}
    return coef


def _inv_lambda(alpha: sp.Rational, beta: sp.Rational,
                cr: sp.Rational, ci: sp.Rational) -> tuple[sp.Rational, sp.Rational]:
    """(cr+i ci)/(α+iβ)，返回有理实部、虚部。"""
    d0 = alpha ** 2 + beta ** 2
    return ((cr * alpha + ci * beta) / d0, (ci * alpha - cr * beta) / d0)


def _q_polynomial(coef: dict[int, tuple[sp.Rational, sp.Rational]],
                  alpha: sp.Rational, beta: sp.Rational) -> dict[int, tuple[sp.Rational, sp.Rational]]:
    deg = max(coef)
    q: dict[int, tuple[sp.Rational, sp.Rational]] = {
        deg + 1: (sp.Rational(0), sp.Rational(0))
    }
    for k in range(deg, -1, -1):
        pk = coef.get(k, (sp.Rational(0), sp.Rational(0)))
        sr = (k + 1) * q[k + 1][0]
        si = (k + 1) * q[k + 1][1]
        num = (pk[0] - sr, pk[1] - si)
        q[k] = _inv_lambda(alpha, beta, *num)
    return q


def _eval_q(q: dict[int, tuple[sp.Rational, sp.Rational]], t: sp.Expr) -> tuple[sp.Expr, sp.Expr]:
    R = sum(re * t ** k for k, (re, _im) in q.items())
    I = sum(im * t ** k for k, (_re, im) in q.items())
    return sp.expand(R), sp.expand(I)


def integral_exp_trig(P: sp.Expr, x: sp.Symbol, alpha: sp.Rational, beta: sp.Rational,
                      kind: str, lo: sp.Rational = sp.Integer(0),
                      hi: sp.Rational = sp.Integer(1)) -> sp.Expr:
    """返回 ``∫_lo^hi P(x)e^{αx}·sin/cos(βx) dx`` 的闭式。

    ``kind``: ``sin`` / ``cos`` / ``exp``（纯指数，β=0，取实部）。
    """
    coef = _poly_coeffs(P, x)
    q = _q_polynomial(coef, alpha, beta)

    def F(t: sp.Expr) -> tuple[sp.Expr, sp.Expr]:
        qR, qI = _eval_q(q, t)
        ea = sp.exp(alpha * t)
        cb, sb = sp.cos(beta * t), sp.sin(beta * t)
        real = ea * (cb * qR - sb * qI)
        imag = ea * (sb * qR + cb * qI)
        return sp.expand(real), sp.expand(imag)

    r0, i0 = F(lo)
    r1, i1 = F(hi)
    if kind in ("cos", "exp"):
        return sp.expand(r1 - r0)
    return sp.expand(i1 - i0)


def _strip_kernel(expr: sp.Expr, x: sp.Symbol) -> sp.Expr:
    """从被积式中剥离指数/三角因子，返回待定多项式部分 P(x)。"""
    rest: sp.Expr = sp.Integer(1)
    for f in expr.as_ordered_factors():
        if f.func in (sp.exp, sp.sin, sp.cos, sp.sinh, sp.cosh):
            continue
        rest = rest * f
    return sp.expand(rest)


def _hyper_integral(P: sp.Expr, x: sp.Symbol, q: sp.Rational,
                    kind: str, lo: sp.Expr, hi: sp.Expr) -> sp.Expr:
    """``∫ P(x)sinh/cosh(qx) dx`` 由 ``e^{±qx}`` 两条纯指数积分组合。

    设 ``I_± = e^{±q hi} Q_±(hi) − e^{±q lo} Q_±(lo)``。用
    ``e^q = cosh q + sinh q``、``e^{−q} = cosh q − sinh q`` 把 hi 端两条指数
    合并到双曲基准项；lo 端按缺省区间 ``0``（``e^0=1``）归为有理常数。

    不做 ``exp`` 原子的 ``subs``：sympy 会把 ``e^{−q}`` 当作 ``1/e^q`` 做倒数
    改写，替换后残留以双曲函数为底的奇异幂次，无法落到基准上。
    """
    coef = _poly_coeffs(P, x)
    qp = _q_polynomial(coef, q, sp.Rational(0))
    qm = _q_polynomial(coef, -q, sp.Rational(0))
    Ap, Am = _eval_q(qp, hi)[0], _eval_q(qp, lo)[0]
    Bp, Bm = _eval_q(qm, hi)[0], _eval_q(qm, lo)[0]

    c, h = sp.cosh(q), sp.sinh(q)
    if kind == "sinh":
        c_coef = (Ap - Bp) / 2
        h_coef = (Ap + Bp) / 2
        const = -(Am - Bm) / 2
    else:
        c_coef = (Ap + Bp) / 2
        h_coef = (Ap - Bp) / 2
        const = -(Am + Bm) / 2
    return sp.expand(c_coef * c + h_coef * h + const)


def make_assistant(role: str):
    """构造求解核心钩子签名 ``assistant(x, expr, lo, hi, q, q2, s) -> Expr|None``。

    ``role``:
    - ``exp_fixed``：``e^x`` 核（α=1，β=0）；
    - ``exp_q``：``e^{qx}`` 核（α=q，β=0）；
    - ``sin_q`` / ``cos_q``：纯三角核（α=0，β=q）；
    - ``e_sin`` / ``e_cos``：双参核（α=q，β=q2）；
    - ``sinh_q`` / ``cosh_q``：双曲核（``e^{±qx}`` 两条纯指数积分组合）。
    """

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                  q: sp.Rational, q2: sp.Rational | None, s: int) -> sp.Expr:
        P = _strip_kernel(expr, x)
        if role == "sinh_q":
            return _hyper_integral(P, x, q, "sinh", lo, hi)
        if role == "cosh_q":
            return _hyper_integral(P, x, q, "cosh", lo, hi)
        if role == "exp_fixed":
            return integral_exp_trig(P, x, sp.Rational(1), sp.Rational(0), "exp", lo, hi)
        if role == "exp_q":
            return integral_exp_trig(P, x, q, sp.Rational(0), "exp", lo, hi)
        if role == "sin_q":
            return integral_exp_trig(P, x, sp.Rational(0), q, "sin", lo, hi)
        if role == "cos_q":
            return integral_exp_trig(P, x, sp.Rational(0), q, "cos", lo, hi)
        if role == "e_sin":
            return integral_exp_trig(P, x, q, q2, "sin", lo, hi)
        if role == "e_cos":
            return integral_exp_trig(P, x, q, q2, "cos", lo, hi)
        raise ValueError(f"未知助手角色: {role}")

    return assistant
