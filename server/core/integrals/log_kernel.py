"""助手 B：ln^k x /(1+x²) 核的闭式归约（几何级数 + Hurwitz-η / Dirichlet-β）。

展开 ``1/(1+x²)=Σ_{j=0}∞ (−1)^j x^{2j}``，逐项用标准矩

```
∫₀¹ x^p ln^k x dx = (−1)^k k! / (p+1)^{k+1}
```

分母按奇偶等差归约到基准原子再减有限有理头项：

- 偶分母 ``E_s(r)=Σ_j (−1)^j/(2j+2r)^s = 2^{−s} S_s(r)``，
  ``S_s(r)=Σ_j (−1)^j/(r+j)^s = (−1)^{r−1}(η(s) − 头项)``，
  ``η(s)=(1−2^{1−s})ζ(s)``；
- 奇分母 ``O_s(r)=Σ_j (−1)^j/(2j+2r+1)^s = (−1)^r(β(s) − 头项)``。

头项全部为有理数；最终结果即「基准原子 + 有理数」的有理线性组合。本模块不预置
系数表，多项式系数与头项均现场归约得到。
"""

from __future__ import annotations

import sympy as sp


def _eta(s: int) -> sp.Expr:
    return (1 - sp.Rational(1, 2 ** (s - 1))) * sp.zeta(s)


def _even_sum(s: int, r: int, zeta_atom: sp.Expr) -> sp.Expr:
    """偶分母交替和 E_s(r)，归约到 ζ(s) + 有理。"""
    head = sum((-1) ** j * sp.Rational(1, (j + 1) ** s) for j in range(r - 1))
    hurwitz = (-1) ** (r - 1) * (_eta(s) - head)
    return sp.Rational(1, 2 ** s) * hurwitz


def _odd_sum(s: int, r: int, beta_atom: sp.Expr) -> sp.Expr:
    """奇分母交替和 O_s(r)，归约到 β(s) + 有理。"""
    head = sum((-1) ** j * sp.Rational(1, (2 * j + 1) ** s) for j in range(r))
    return (-1) ** r * (beta_atom - head)


def log_kernel_integral(P: sp.Expr, x: sp.Symbol, s: int, atom: sp.Expr,
                        log_inv: bool = False) -> sp.Expr:
    """返回 ``∫₀¹ P(x)·ln^{s−1}x/(1+x²) dx`` 的闭式。

    ``s = k+1``；``atom`` 为基准原子（ζ(s) 或 β(s) 常数）。
    ``log_inv=True`` 时按 ``ln(1/x)=−ln x`` 处理（矩符号取正）。
    """
    poly = sp.expand(P).as_poly(x)
    fact = sp.factorial(s - 1)
    sign = 1 if log_inv else (-1) ** (s - 1)
    result: sp.Expr = sp.Integer(0)
    for deg, coef in enumerate(reversed(poly.all_coeffs())):
        if coef == 0:
            continue
        if deg % 2 == 1:
            term = _even_sum(s, (deg + 1) // 2, atom)
        else:
            term = _odd_sum(s, deg // 2, atom)
        result += sign * fact * sp.sympify(coef) * term
    return sp.expand(result)


def _is_log_factor(f: sp.Expr) -> bool:
    if f.func is sp.log:
        return True
    return f.is_Pow and getattr(f.base, "func", None) is sp.log


def strip_log_kernel(expr: sp.Expr, x: sp.Symbol) -> sp.Expr:
    """剥离对数因子（含 ln^k x 幂）与分母 ``1/(1+x²)``，返回待定多项式部分 P(x)。"""
    rest: sp.Expr = sp.Integer(1)
    for f in expr.as_ordered_factors():
        if _is_log_factor(f):
            continue
        if f.is_Pow and f.exp.is_negative:
            continue
        rest = rest * f
    return sp.expand(rest)


def _pi_n_atom(N: int) -> sp.Expr:
    """π^N 型归约的基准闭式（直接落成有理系数 × π^N）。

    - N 偶：偶分母和走 η(N)；偶数 ζ(N) 由 sympy 自动收敛为 π^N 有理式。
    - N 奇：奇分母和走 Dirichlet β(N)；β(2m+1)=|E_{2m}|(π/2)^{2m+1}/[2(2m)!]，
      欧拉数为有理数，结果即有理系数 × π^N。
    """
    if N % 2 == 0:
        return sp.dirichlet_eta(N)
    m = (N - 1) // 2
    euler_abs = sp.Abs(sp.euler(2 * m))
    return euler_abs * (sp.pi / 2) ** N / (2 * sp.factorial(2 * m))


def pi_n_integral(P: sp.Expr, x: sp.Symbol, N: int) -> sp.Expr:
    """``∫₀¹ P(x)·ln^{N−1}(1/x)/(1+x²) dx``，归约到 π^N + 有理。"""
    return log_kernel_integral(P, x, N, _pi_n_atom(N), log_inv=True)


def make_zeta_odd_assistant(s: int):
    """奇 ζ 助手：``∫₀¹ P(x)·ln^{s−1}x/(1+x²) dx`` 归约到 ζ(s) + 有理。

    ``s`` 为大于 1 的奇数（s=3 → ζ(3)、s=5 → ζ(5)）；模板取奇次 x 幂，只走
    偶分母（Hurwitz-η）分支，基准原子为 ζ(s)。
    """
    atom = sp.zeta(s)

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                  q: sp.Rational, q2: sp.Rational | None, s_arg: int) -> sp.Expr:
        P = strip_log_kernel(expr, x)
        return log_kernel_integral(P, x, s, atom, log_inv=False)

    return assistant


def make_log_assistant(kind: str):
    """构造求解核心钩子 ``assistant(x, expr, lo, hi, q, q2, s) -> Expr``。

    ``kind``: ``catalan``（k=1，原子 Catalan，ln(1/x)）/
    ``pi_n``（k=N−1，原子 π^N，N=q）。奇 ζ 系列见 :func:`make_zeta_odd_assistant`。
    """

    def assistant(x: sp.Symbol, expr: sp.Expr, lo: sp.Expr, hi: sp.Expr,
                  q: sp.Rational, q2: sp.Rational | None, s: int) -> sp.Expr:
        P = strip_log_kernel(expr, x)
        if kind == "catalan":
            return log_kernel_integral(P, x, 2, sp.Catalan, log_inv=True)
        if kind == "pi_n":
            return pi_n_integral(P, x, int(q))
        raise ValueError(f"未知对数核助手角色: {kind}")

    return assistant
