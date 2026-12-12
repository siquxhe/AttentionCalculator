"""ζ′(2) 加权矩助手原型对照测试（未注册为可出界类型）。

校验逐单项式矩闭式与 mpmath 数值积分吻合，并固化「主原子与 ζ(2) 辅助原子被
S 锁定、有限对数/γ 头项不可约」的原型评估结论。本类型不做端到端有理界求解，
也不在 registry / schema / 叶子路由中接线。

直接运行：python server/tests/test_zeta_prime2.py
"""

from __future__ import annotations

import pathlib
import sys

import mpmath as mp
import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.integrals.zeta_prime2 import (GAMMA, ZETA2, ZP2, zp2_integral,
                                         zp2_moment)
from core.solver import _decompose

x = sp.symbols("x")
mp.mp.dps = 30

_G = mp.euler
_Z2 = mp.zeta(2)
_h = mp.mpf("1e-6")
_ZP2 = (mp.zeta(2 + _h) - mp.zeta(2 - _h)) / (2 * _h)


def _num(P: sp.Expr) -> mp.mpf:
    f = lambda t: (float(P.subs(x, t)) * mp.log(t)
                   * mp.log(-mp.log(t)) / (1 - t))
    return mp.quad(f, [0, 1])


def _closed(expr: sp.Expr) -> mp.mpf:
    return mp.mpf(sp.N(expr.subs({ZP2: _ZP2, GAMMA: _G, ZETA2: _Z2})))


def test_monomial_moments_vs_mpmath():
    for p in range(0, 5):
        closed = _closed(zp2_moment(p))
        num = _num(x ** p)
        diff = abs(closed - num)
        assert diff < 1e-9, (p, diff)
    print("[OK] ζ′(2) 单项式矩闭式与 mpmath 数值积分吻合（p=0…4，diff<1e-9）")


def test_composite_vs_mpmath():
    P = x * (1 - x) * (1 + 2 * x)
    closed = _closed(zp2_integral(P, x))
    num = _num(P)
    diff = abs(closed - num)
    assert diff < 1e-9, f"复合核偏差 {diff}"
    print(f"[OK] 复合多项式核闭式与 mpmath 吻合（diff={mp.nstr(diff,2)}）")


def test_structural_lock_documented():
    """主原子与 ζ(2)/γζ(2) 领头系数被 S 锁定；残留 ln/γ 头项不可约。"""
    a, b, c, d = sp.symbols("a b c d")
    P = a + b * x + c * x ** 2 + d * x ** 3
    I = sp.expand(zp2_integral(P, x))
    basis = [ZP2, ZETA2, GAMMA * ZETA2]
    coefs, rest = _decompose(I, basis)
    S = a + b + c + d

    # 主原子系数 = -S；γζ(2) 系数 = +S（锁定关系）。
    assert sp.simplify(coefs[0] + S) == 0
    assert sp.simplify(coefs[2] - S) == 0

    # 残留不可约头项：ln 2/ln 3 与 γ·有理乘积。
    logs = [f.args[0] for f in sp.expand(rest).atoms(sp.log)]
    assert all((n in logs) for n in (2, 3))
    assert GAMMA in rest.atoms(sp.EulerGamma), "应残留 γ·有理头项"
    print("[OK] 锁定关系与不可约头项已固化：ζ′(2) standalone 界在本矩空间内不可达")


def test_div_ratio_absent_from_moment_space():
    """#164 复核（Div 原子 #145 + lnπ 单调链落地后）：目标侧商基准已支持，
    但 ζ′(2) 几何级数矩空间不产出商原子 ζ′(2)/ζ(2)，故 ln A 函数方程仍无法闭合。

    矩闭式 ``zp2_integral(P)`` 是 ZP2、ZETA2、GAMMA·ZETA2、γ/ln n 头项与有理项的
    线性组合，从不出现 ``ZP2/ZETA2`` 商；把 Div 基准放进 basis 后其系数恒为 0，
    主原子 ZP2 仍留在 rest。正对照证明 Div 匹配器本身正常（排除假阴性）。
    """
    D = ZP2 / ZETA2
    basis = [D, GAMMA]

    # S≠0 的多项式：商原子缺席、Div 系数 0、主原子 ZP2 未被商基准吸收。
    nonzero_sum_polys = [
        sp.Integer(1),
        x,
        sp.Symbol("a") + sp.Symbol("b") * x
        + sp.Symbol("c") * x ** 2 + sp.Symbol("d") * x ** 3,
    ]
    for P in nonzero_sum_polys:
        I = sp.expand(zp2_integral(P, x))
        assert D not in I.atoms(sp.Mul), f"矩中不应出现商原子: {P}"
        coefs, rest = _decompose(I, basis)
        assert sp.simplify(coefs[0]) == 0, (P, coefs)
        assert rest.has(ZP2), f"主原子 ZP2 应留在 rest: {P}"

    # S=0 的 x(1−x)：ZP2/ZETA2 领头项随 S 抵消（见结构锁），商原子同样缺席。
    P0 = x * (1 - x)
    I0 = sp.expand(zp2_integral(P0, x))
    assert D not in I0.atoms(sp.Mul)
    coefs0, _ = _decompose(I0, basis)
    assert sp.simplify(coefs0[0]) == 0

    # 正对照：合成商项 3·ZP2/ZETA2 + 2γ 被 Div 基准正确匹配。
    coefs, rest = _decompose(3 * D + 2 * GAMMA, basis)
    assert sp.simplify(coefs[0]) == 3 and sp.simplify(coefs[1]) == 2
    assert rest == 0
    print("[OK] Div 商原子在 ζ′(2) 矩空间不可达（目标侧 #145 已支持，矩侧仍阻塞 ln A）")


def main() -> int:
    test_monomial_moments_vs_mpmath()
    test_composite_vs_mpmath()
    test_structural_lock_documented()
    test_div_ratio_absent_from_moment_space()
    print("\nζ′(2) 助手原型用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
