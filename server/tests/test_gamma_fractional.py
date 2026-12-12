"""分数 Gamma 根层最小尝试原型对照测试（未注册为可出界类型）。

校验：
1. 分数次对数核 ``(-ln x)^{s-1}`` 的单项式矩 ``Γ(s)/(p+1)^s`` 与 mpmath 吻合；
2. 复合多项式核闭式与数值积分吻合；
3. 标准 Beta 核只给互补 Gamma 乘积/比值或有理值，结构上产不出单个分数 Γ；
4. 分数对数核产生的三次/四次根系数既不在 Q(√d) 二次域，也过不了现有
   Rational 强转的 Bernstein 非负栈——锁定“需扩栈”的根层缺口。

本类型不做端到端有理界求解，也不在 registry / schema / 叶子路由接线。

直接运行：python server/tests/test_gamma_fractional.py
"""

from __future__ import annotations

import pathlib
import sys

import mpmath as mp
import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.integrals.gamma_fractional import (  # noqa: E402
    beta_reduced,
    gamma_log_integral,
    gamma_log_moment,
    make_gamma_log_assistant,
)
from core.nonnegative import check_sixteenth  # noqa: E402
from core.quadratic import Quad  # noqa: E402

x = sp.symbols("x")
mp.mp.dps = 30


def _num_log_kernel(s: sp.Rational, P: sp.Expr) -> mp.mpf:
    a = float(s)
    f = lambda t: float(P.subs(x, t)) * (-mp.log(t)) ** (a - 1)
    return mp.quad(f, [0, 1])


def test_log_kernel_moments_vs_mpmath():
    for s in (sp.Rational(1, 4), sp.Rational(1, 3),
              sp.Rational(2, 3), sp.Rational(3, 4)):
        for p in range(0, 4):
            closed = mp.gamma(float(s)) / (p + 1) ** float(s)
            num = _num_log_kernel(s, x ** p)
            diff = abs(closed - num)
            assert diff < 1e-7, (s, p, diff)
    print("[OK] 分数次对数核单项式矩 Γ(s)/(p+1)^s 与 mpmath 吻合（s=1/4,1/3,2/3,3/4；p=0…3）")


def test_composite_polynomial_vs_mpmath():
    s = sp.Rational(1, 4)
    P = x * (1 - x) * (1 + 2 * x)
    closed = mp.mpf(str(sp.N(gamma_log_integral(s, P, x), 40)))
    num = _num_log_kernel(s, P)
    diff = abs(closed - num)
    assert diff < 1e-7, f"复合核偏差 {diff}"
    print(f"[OK] 复合多项式分数对数核闭式与 mpmath 吻合（diff={mp.nstr(diff, 2)}）")


def test_assistant_hook_returns_gamma():
    s = sp.Rational(1, 4)
    assistant = make_gamma_log_assistant(s)
    kernel = (-sp.log(x)) ** (s - 1)
    out = assistant(x, kernel, sp.Integer(0), sp.Integer(1),
                    sp.Rational(2), None, 1)
    assert sp.simplify(out - sp.gamma(s)) == 0, out
    print("[OK] 分数对数核 assistant 钩子对 P=1 直出 Γ(s)")


def test_beta_complementary_pair_inseparable():
    g = lambda a, b: sp.gamma(sp.Rational(a, b))

    def gamma_ratio(u, v):
        # B(u,v) 的定义式 Γ(u)Γ(v)/Γ(u+v)（不依赖 sympy 是否自动求值）。
        ru, rv = sp.Rational(*u), sp.Rational(*v)
        return sp.gamma(ru) * sp.gamma(rv) / sp.gamma(ru + rv)

    # B(1/4,3/4)=Γ(1/4)Γ(3/4)/Γ(1)：互补对乘积（反射公式 = π√2），非单个 Γ。
    r43 = gamma_ratio((1, 4), (3, 4))
    assert g(1, 4) in r43.atoms(sp.gamma)
    assert g(3, 4) in r43.atoms(sp.gamma)
    assert abs(mp.mpf(str(sp.N(r43, 40))) - mp.pi * mp.sqrt(2)) < 1e-20
    # 本版 sympy 符号上不展开 beta（simplify 仍为 beta(...)），用数值 N 锁定 = π√2。
    assert abs(mp.mpf(str(sp.N(sp.beta(sp.Rational(1, 4), sp.Rational(3, 4)), 40)))
               - mp.pi * mp.sqrt(2)) < 1e-20

    # B(1/3,2/3)=Γ(1/3)Γ(2/3)/Γ(1)（=2π/√3）。
    r32 = gamma_ratio((1, 3), (2, 3))
    assert g(1, 3) in r32.atoms(sp.gamma)
    assert g(2, 3) in r32.atoms(sp.gamma)
    assert abs(mp.mpf(str(sp.N(r32, 40))) - 2 * mp.pi / mp.sqrt(3)) < 1e-20
    assert abs(mp.mpf(str(sp.N(sp.beta(sp.Rational(1, 3), sp.Rational(2, 3)), 40)))
               - 2 * mp.pi / mp.sqrt(3)) < 1e-20

    # 整数第二参数使 Γ(s) 经递推抵消：B(s,1)=1/s、B(1/4,2)=16/5（纯有理）。
    assert sp.simplify(sp.beta(sp.Rational(1, 4), 1)) == sp.Rational(4)
    # B(1/4,2) 本版 sympy 不自动递推，用数值锁定 16/5（Γ 递推抵消）。
    assert abs(mp.mpf(str(sp.N(sp.beta(sp.Rational(1, 4), 2), 40))) - mp.mpf(16) / 5) < 1e-20
    assert abs(mp.mpf(str(sp.N(gamma_ratio((1, 4), (2, 1)), 40))) - mp.mpf(16) / 5) < 1e-20

    # B(1/4,1/2)=Γ(1/4)Γ(1/2)/Γ(3/4) 是 Γ(1/4)/Γ(3/4) 比值（双纽线核 p=0 矩形态），
    # 仍同时含 Γ(1/4) 与 Γ(3/4) 两个分数 Γ（外加 Γ(1/2)=√π）。
    r42 = gamma_ratio((1, 4), (1, 2))
    assert g(1, 4) in r42.atoms(sp.gamma)
    assert g(3, 4) in r42.atoms(sp.gamma)
    print("[OK] Beta 核只给互补 Γ 乘积/比值或有理值，结构上产不出单个分数 Γ")


def test_root_coefficient_field_gap():
    # 分数对数核矩系数 (p+1)^(-1/4) 是四次根，不是有理数。
    r4 = 2 ** sp.Rational(1, 4)
    assert not r4.is_Rational

    # Q(√d) 二次域层只认整数底数的平方根，四次根无法入域。
    try:
        Quad.from_expr_auto(r4)
        quad_accepted = True
    except ValueError:
        quad_accepted = False
    assert not quad_accepted, "四次根不应被 Q(√d) 层接受"

    # 通用 Bernstein 非负栈对每个系数 sp.Rational() 强转，四次根直接抛错。
    try:
        check_sixteenth(r4, *([sp.Integer(0)] * 16))
        bernstein_accepted = True
    except (TypeError, ValueError):
        bernstein_accepted = False
    assert not bernstein_accepted, "现有 Bernstein 栈不应接受四次根系数"
    print("[OK] 四次根系数落在 Q(√d) 与 Rational-Bernstein 栈之外（根层缺口锁定）")


def main() -> int:
    test_log_kernel_moments_vs_mpmath()
    test_composite_polynomial_vs_mpmath()
    test_assistant_hook_returns_gamma()
    test_beta_complementary_pair_inseparable()
    test_root_coefficient_field_gap()
    print("\n分数 Gamma 根层最小尝试原型用例通过（未注册为可出界类型）。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
