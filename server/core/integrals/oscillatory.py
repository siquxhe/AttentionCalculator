"""助手 D（原型）：多项式 × sin x 幂 × 振荡三角核的闭式递推。

适用核型（文章第 15/17 类与 e^π 类）：

```
∫_lo^hi P(sin x) · e^{αx} · sin/cos(λx) dx
```

其中 ``P(sin x)`` 是 ``sin x`` 的多项式（含 ``sin^m x (1−sin x)^n(a+b·sin x)``
形态），通用积分器在二阶 ``sin²(1−sin)²`` 核上单个基元 >180s。本模块用复指数
矩 + ``sin^r x`` 傅里叶展开现场归约，不预置系数表。

## 递推推导

``sin x = (e^{ix}−e^{−ix})/(2i)``，故

```
sin^r x = (2i)^{−r} Σ_{k=0}^r (−1)^k C(r,k) e^{iω_k x},  ω_k = r−2k
```

复指数矩

```
E_α(μ) = ∫_lo^hi e^{(α+iμ)x} dx
       = (e^{(α+iμ)hi} − e^{(α+iμ)lo})/(α+iμ)   (μ≠0 或 α≠0)
```

乘振荡因子（积化和差）：

```
A_r(λ) = ∫ sin^r x e^{αx} sin(λx) dx
       = 1/(2i) Σ_k c_k [ E_α(λ+ω_k) − E_α(ω_k−λ) ]
B_r(λ) = ∫ sin^r x e^{αx} cos(λx) dx
       = 1/2  Σ_k c_k [ E_α(λ+ω_k) + E_α(ω_k−λ) ]
```

``P(sin x)=Σ c_r sin^r x`` 后线性叠加 ``Σ c_r A_r``（或 ``B_r``）。端点
``hi=π/2`` 时 ``e^{iμhi}`` 落到 ``e^{±iπq}``，再由 ``e^{±iπq}=cos πq ∓ i sin πq``
归约到 ``sin(πq)``、``cos(πq)`` 基准原子；积分本身为实数，取实部即可。
"""

from __future__ import annotations

import sympy as sp


def _exp_moment(mu: sp.Expr, alpha: sp.Expr, lo: sp.Expr,
                hi: sp.Expr) -> sp.Expr:
    """``∫_lo^hi e^{(α+iμ)x} dx``，α=μ=0 时退化为区间长度。"""
    if alpha == 0 and mu == 0:
        return sp.expand(hi - lo)
    base = alpha + sp.I * mu
    return sp.expand((sp.exp(base * hi) - sp.exp(base * lo)) / base)


def _sin_expansion(r: int) -> list[tuple[int, sp.Expr]]:
    """``sin^r x = Σ c_k e^{iω_k x}``，返回 ``[(ω_k, c_k), ...]``。"""
    out: list[tuple[int, sp.Expr]] = []
    for k in range(r + 1):
        omega = r - 2 * k
        c = (-1) ** k * sp.binomial(r, k) / (2 * sp.I) ** r
        out.append((omega, sp.simplify(c)))
    return out


def osc_moment(r: int, lam: sp.Expr, kind: str, alpha: sp.Expr,
               lo: sp.Expr, hi: sp.Expr) -> sp.Expr:
    """``∫ sin^r x e^{αx} sin/cos(λx) dx`` 的闭式矩。

    ``kind``: ``sin``（A_r）/ ``cos``（B_r）。
    """
    tot: sp.Expr = sp.Integer(0)
    for w, c in _sin_expansion(r):
        e_plus = _exp_moment(lam + w, alpha, lo, hi)
        e_minus = _exp_moment(w - lam, alpha, lo, hi)
        if kind == "sin":
            tot += c * (e_plus - e_minus)
        else:
            tot += c * (e_plus + e_minus)
    factor = 1 / (2 * sp.I) if kind == "sin" else sp.Rational(1, 2)
    return sp.expand(tot * factor)


def _sin_poly_coeffs(expr: sp.Expr, x: sp.Symbol) -> dict[int, sp.Expr]:
    """把剥离振荡/指数后的剩余式展开为 ``sin x`` 的多项式，返回 {幂次: 系数}。"""
    s = sp.sin(x)
    poly = sp.expand(expr).as_poly(s)
    coeffs: dict[int, sp.Expr] = {}
    for deg, coef in enumerate(reversed(poly.all_coeffs())):
        if coef != 0:
            coeffs[deg] = sp.sympify(coef)
    return coeffs


def _is_oscillator(f: sp.Expr, x: sp.Symbol, lam: sp.Expr) -> bool:
    """判断三角因子是否为振荡项 ``sin/cos(λx)``（参数为 λ·x，而非多项式 sin x）。"""
    if f.func not in (sp.sin, sp.cos):
        return False
    return sp.simplify(f.args[0] - lam * x) == 0


def oscillatory_integral(expr: sp.Expr, x: sp.Symbol, lam: sp.Expr,
                         kind: str = "sin", alpha: sp.Expr = sp.Rational(0),
                         lo: sp.Expr = sp.Integer(0),
                         hi: sp.Expr = sp.pi / 2) -> sp.Expr:
    """返回 ``∫ P(sin x) e^{αx} sin/cos(λx) dx`` 的闭式（复指数形式）。

    ``expr`` 为完整被积式；仅剥离参数为 ``λx`` 的振荡三角因子与指数因子，
    ``sin x`` 幂保留在剩余部分，按 ``sin x`` 多项式展开后叠加闭式矩。
    """
    rest: sp.Expr = sp.Integer(1)
    for f in expr.as_ordered_factors():
        if f.func is sp.exp or _is_oscillator(f, x, lam):
            continue
        rest = rest * f
    coeffs = _sin_poly_coeffs(rest, x)
    result: sp.Expr = sp.Integer(0)
    for r, c in coeffs.items():
        result += c * osc_moment(r, lam, kind, alpha, lo, hi)
    return sp.expand(result)


def to_real_trig(expr: sp.Expr, theta: sp.Expr) -> sp.Expr:
    """把 ``e^{±iθ}`` 归约为 ``cos θ ± i sin θ`` 并取实部（积分本身为实数）。"""
    expr = expr.subs(sp.exp(sp.I * theta), sp.cos(theta) + sp.I * sp.sin(theta))
    expr = expr.subs(sp.exp(-sp.I * theta), sp.cos(theta) - sp.I * sp.sin(theta))
    return sp.re(sp.expand(expr))


def _complementary_map(q: sp.Expr) -> dict:
    """余角/诱导公式映射：把 ``π/2 ± πq`` 的三角式折回 ``sin/cos(πq)``。

    ``sin_pi`` 分支端点角 ``λπ/2=π/2−πq``，闭式先落到 ``cos(π/2−πq)``，
    由 ``cos(π/2−θ)=sin θ`` 折回目标 ``sin(πq)``；相邻诱导角一并覆盖。
    """
    theta = sp.pi * q
    comp = sp.pi / 2 - theta
    return {
        sp.cos(comp): sp.sin(theta),
        sp.cos(-comp): sp.sin(theta),
        sp.cos(sp.pi / 2 + theta): -sp.sin(theta),
        sp.cos(-sp.pi / 2 - theta): -sp.sin(theta),
        sp.sin(comp): sp.cos(theta),
        sp.sin(-comp): -sp.cos(theta),
        sp.sin(sp.pi / 2 + theta): sp.cos(theta),
        sp.sin(-sp.pi / 2 - theta): -sp.cos(theta),
    }


def reduce_oscillatory(expr: sp.Expr, q: sp.Rational,
                       target: str) -> sp.Expr:
    """把复指数闭式归约为「目标基准原子 + 有理常数」的实表达式。

    ``target``: ``sin_pi``（基准 ``sin(πq)``）/ ``cos_pi``（基准 ``cos(πq)``）。
    步骤：复指数展开为三角 → 取实部（积分为实数）→ 余角诱导折回目标原子。
    """
    expr = sp.expand(sp.nsimplify(expr, rational=True))
    expr = sp.expand(expr.rewrite(sp.cos))
    expr = sp.expand(sp.re(expr))
    for src, dst in _complementary_map(q).items():
        expr = expr.subs(src, dst)
    return sp.expand(expr)


def _lam_for(target: str, q: sp.Rational) -> sp.Expr:
    if target == "sin_pi":
        return 1 - 2 * q
    return 2 * q


def make_oscillatory_assistant(target: str):
    """构造求解核心钩子 ``assistant(x, expr, lo, hi, q, q2, s) -> Expr|None``。

    ``target``: ``sin_pi``（核振荡 ``sin((1−2q)x)``，基准 ``sin(πq)``）/
    ``cos_pi``（核振荡 ``sin(2qx)``，基准 ``cos(πq)``）。
    """

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                  q: sp.Rational, q2: sp.Rational | None, s: int) -> sp.Expr:
        lam = _lam_for(target, q)
        closed = oscillatory_integral(expr, x, lam, "sin", sp.Rational(0), lo, hi)
        return reduce_oscillatory(closed, q, target)

    return assistant
