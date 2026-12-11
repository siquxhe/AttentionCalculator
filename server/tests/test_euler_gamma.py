"""欧拉常数 γ（第 32 型）助手 F 矩闭式对照测试。

校验逐单项式矩闭式与文章 n=1,2,3 下界/上界逐项一致，复合多项式核与 mpmath
数值积分吻合。γ—ln q 链式界合并尚未接入，这里不做端到端有理界求解。

直接运行：python server/tests/test_euler_gamma.py
"""

from __future__ import annotations

import pathlib
import sys

import mpmath as mp
import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.integrals.euler_gamma import GAMMA, gamma_integral, gamma_moment
from orchestrator.expression import parse_side
from specs.registry import REGISTRY

x = sp.symbols("x")


def test_lower_moments_match_article():
    # 文章下界核 (1/ln x + 1/(1−x) − 1/2) x^n
    expected = {
        1: GAMMA + sp.log(2) - sp.Rational(5, 4),
        2: GAMMA + sp.log(3) - sp.Rational(5, 3),
        3: GAMMA + sp.log(4) - sp.Rational(47, 24),
    }
    for k, exp in expected.items():
        got = sp.simplify(gamma_moment(k, "lower"))
        assert sp.simplify(got - exp) == 0, (k, got, exp)
    print("[OK] γ 下界矩与文章 n=1,2,3 逐项一致")


def test_upper_moments():
    # 文章上界核 ((2−x)/2 − 1/ln x − 1/(1−x)) x^n
    u1 = sp.simplify(gamma_moment(1, "upper"))
    assert sp.simplify(u1 - (sp.Rational(4, 3) - sp.log(2) - GAMMA)) == 0
    u3 = sp.simplify(gamma_moment(3, "upper"))
    assert sp.simplify(u3 - (sp.Rational(119, 60) - sp.log(4) - GAMMA)) == 0
    print("[OK] γ 上界矩闭式成立")


def test_composite_vs_mpmath():
    P = x * (1 - x) * (1 + 2 * x)
    closed = gamma_integral(P, x, "lower")
    mp.mp.dps = 30

    def f(t):
        return (t * (1 - t) * (1 + 2 * t)
                * (1 / mp.log(t) + 1 / (1 - t) - mp.mpf(1) / 2))

    num = mp.quad(f, [0, 1])
    diff = abs(mp.mpf(sp.N(closed)) - num)
    assert diff < 1e-9, f"复合核闭式与数值积分偏差 {diff}"
    print(f"[OK] 复合多项式核闭式与 mpmath 吻合（diff={mp.nstr(diff,2)}）")


def test_gamma_leaf_recognition():
    for text in ("γ", "gamma", "欧拉常数"):
        leaf = parse_side(text).as_leaf()
        assert leaf is not None and leaf.type_name == "gamma", text
    assert "gamma" in REGISTRY
    print("[OK] γ 自由文本叶子识别")


def main() -> int:
    test_lower_moments_match_article()
    test_upper_moments()
    test_composite_vs_mpmath()
    test_gamma_leaf_recognition()
    print("\nγ 助手矩闭式用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
