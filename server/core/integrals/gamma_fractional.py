"""分数 Gamma 根层最小尝试：分数次对数核矩原型（未注册为可出界类型）。

目标：评估能否在本框架内端到端证明单个分数 Gamma（Γ(1/4)、Γ(1/3) 等）的有理界。

## 两条候选路线的实测结论（2026-12-12，#163）

### 路线 A：现有代数 / Beta 核（lemniscate 1/√(1−x⁴)、立方 1/√(1−x³)、通用 Beta）

Beta 矩 ``B(u,v)=Γ(u)Γ(v)/Γ(u+v)`` 对有理 u,v 只能给出：

- 有理（某参数为整数时 Γ 抵消，如 ``B(1/4,1)=4``、``B(1/4,2)=16/5``）；
- 互补对乘积（``B(1/4,3/4)=Γ(1/4)Γ(3/4)=π√2``、``B(1/3,2/3)=2π/√3``）；
- 互补对比值（``B(1/4,1/2)=Γ(1/4)√π/Γ(3/4)``，即双纽线核 p=0 矩的形态，
  对应 ``ϖ=Γ(1/4)²/(2√(2π))``，只给 Γ 的平方/比值，不给单个 Γ）；
- 第三类立方核还混 ``Γ(5/6)/Γ(7/6)`` 第六类伙伴，不抵消除去。

结构原因：要让 ``Γ(s)`` 在 Beta 分子出现一次，另一参数要么是整数（使
``Γ(s)`` 经递推在分母抵消），要么是互补分数（``Γ(1−s)``，给出乘积/比值）。
**没有任何标准代数 Beta 核把单个分数 Γ 以一次幂线性产出。**

### 路线 B：分数次对数核（唯一能线性产出单个 Γ 的 [0,1] 核）

令核为 ``(-ln x)^{s−1}``（``0<s<1``，在 x=1 处像 ``(1−x)^{s−1}`` 可积），
则标准 Gamma 积分换元 ``u=−ln x`` 给出

```
M_p(s) = ∫₀¹ x^p (−ln x)^{s−1} dx = Γ(s)/(p+1)^s,   p=0,1,2,…
```

- ``s=1/4`` → 核 ``(−ln x)^{−3/4}``，主原子 ``Γ(1/4)``；
- ``s=1/3`` → 核 ``(−ln x)^{−2/3}``，主原子 ``Γ(1/3)``；
- ``s=2/3`` → 核 ``(−ln x)^{−1/3}``，主原子 ``Γ(2/3)``；
- ``s=3/4`` → 核 ``(−ln x)^{−1/4}``，主原子 ``Γ(3/4)``。

闭式矩已与 mpmath 数值积分逐项核对（见 ``test_gamma_fractional.py``）。

### 为什么仍不能端到端出证（根层缺口，非搜索规模问题）

1. **新核类**：``(−ln x)^{s−1}`` 是分数次对数奇异核，现有 ``spec.integrand`` /
   ``nonnegative`` / ``render_integrand`` / 搜索模板（代数根式核 + 整数次 ln 核）
   均不覆盖，需新建一整套规格与 LaTeX 渲染。
2. **高次根式系数域**：矩系数 ``(p+1)^{−s}`` 是三次/四次代数根（如
   ``2^{−1/4}``、``3^{−1/4}``），既非有理数，也不在 ``core/quadratic.py`` 的
   单一二次域 ``Q(√d)`` 内（该层只认整数底数的平方根）；通用 Bernstein 非负栈
   （``check_*`` 内 ``sp.Rational(v)`` 强转）直接拒绝这类系数。要落地需把系数域、
   精确非负判定与排版扩到多根式代数数。
3. **新基准原子**：需注册分数 ``Γ(s)`` 原子并让 ``_decompose`` / 等式严格校验 /
   ``_scalar`` 一致接受（注意 ``sp.gamma(1/4)`` 不是 ``NumberSymbol``，当前
   ``_scalar`` 的 NumberSymbol 拦截不会命中它，注册时需显式处理，避免被误当系数）。
4. **根提取替代路线同样受阻**：``Γ(1/4)=√(2ϖ·√(2π))`` 需对“超越原子乘积”
   ``ϖ·√π`` 开平方；``_sqrt_atom`` 只匹配有理底数的同底根式，``Q(√d)`` 只覆盖
   有理底数，均不做原子乘积的根提取。

因此本模块只作为**矩归约器 + 阻塞锁定**保留，**不接入 registry / schema / 叶子
路由**，也不做端到端分数 Γ 有理界求解。它与 ``zeta_prime2.py`` 同型：把“原理上
可行的矩”与“框架当前不具备的栈”分开固化，避免日后重复探测。
"""

from __future__ import annotations

import sympy as sp


def gamma_log_moment(s: sp.Rational, p: int) -> sp.Expr:
    """单项式矩 ``M_p(s)=Γ(s)/(p+1)^s``（``s∈(0,1)`` 有理，``p≥0`` 整数）。"""
    s = sp.Rational(s)
    if not (0 < s < 1):
        raise ValueError(f"分数次对数核要求 0<s<1，收到 {s}")
    if p < 0:
        raise ValueError("p 必须为非负整数")
    return sp.gamma(s) / (p + 1) ** s


def gamma_log_integral(s: sp.Rational, P: sp.Expr, x: sp.Symbol) -> sp.Expr:
    """``∫₀¹ P(x)·(−ln x)^{s−1} dx`` 的闭式（按多项式系数线性求和）。"""
    poly = sp.expand(P).as_poly(x)
    total = sp.Integer(0)
    for deg, coef in enumerate(reversed(poly.all_coeffs())):
        if coef == 0:
            continue
        total += sp.sympify(coef) * gamma_log_moment(s, deg)
    return sp.expand(total)


def beta_reduced(u: sp.Rational, v: sp.Rational) -> sp.Expr:
    """``B(u,v)=Γ(u)Γ(v)/Γ(u+v)`` 的 sympy 化简形式（用于结构核对）。"""
    return sp.simplify(sp.beta(sp.Rational(u), sp.Rational(v)))


def make_gamma_log_assistant(s: sp.Rational):
    """构造求解核心钩子 ``assistant(x, expr, lo, hi, q, q2, s) -> Expr``。

    仅在被积式恰为 ``P(x)·(−ln x)^{s−1}`` 时可靠：剥去已知核因子后对 P 求和。
    原型阶段不注册，供未来接线时复用。
    """
    s = sp.Rational(s)

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                   q: sp.Rational, q2: sp.Rational | None, s_param: int) -> sp.Expr:
        kernel_x = (-sp.log(x)) ** (s - 1)
        P = sp.simplify(sp.expand(expr) / kernel_x)
        return gamma_log_integral(s, P, x)

    return assistant
