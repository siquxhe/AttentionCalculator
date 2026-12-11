"""助手 D（原型）振荡积分闭式递推对照测试。

校验复指数矩 + sin^r 傅里叶展开的闭式与数值积分一致，并复算文章两类实例：
- sin(πq) 二阶核：4/9 − sin(π/7)（q=1/7，λ=5/7）；
- cos(πq) 一阶核：cos 40° > 3/4（q=2/9，λ=4/9）。

本原型只核闭式矩的数值正确性；向单一基准原子（sin/cos πq）的谐波归约尚未接入
求解器，故不做端到端出证断言。直接运行：python server/tests/test_oscillatory.py
"""

from __future__ import annotations

import mpmath as mp
import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.integrals.oscillatory import (
    osc_moment, oscillatory_integral, reduce_oscillatory,
)

x = sp.symbols("x")
mp.mp.dps = 25


def _quad(expr) -> mp.mpf:
    return mp.quad(sp.lambdify(x, expr, modules=["mpmath"]), [0, mp.pi / 2])


def test_moments():
    lam = sp.Rational(3, 7)
    for r in range(0, 5):
        ref_s = _quad(sp.sin(x) ** r * sp.sin(lam * x))
        ref_c = _quad(sp.sin(x) ** r * sp.cos(lam * x))
        cs = complex(sp.N(osc_moment(r, lam, "sin", 0, 0, sp.pi / 2))).real
        cc = complex(sp.N(osc_moment(r, lam, "cos", 0, 0, sp.pi / 2))).real
        assert abs(cs - ref_s) < 1e-10, f"A_{r} {cs} vs {ref_s}"
        assert abs(cc - ref_c) < 1e-10, f"B_{r} {cc} vs {ref_c}"
    print("[OK] A_r/B_r 振荡矩 r=0..4 与数值积分一致")


def _split_atom(expr, atom):
    expr = sp.expand(expr)
    coef = sp.simplify(expr.coeff(atom))
    const = sp.simplify(expr - coef * atom)
    return coef, const


def test_article_sin_pi_second_order():
    # 4/9 − sin(π/7) = 10/7512729 · ∫ sin²(1−sin)²(382249+169240 sin) sin(5x/7)
    q = sp.Rational(1, 7)
    lam = 1 - 2 * q
    A, B = 382249, 169240
    expr = (sp.sin(x) ** 2 * (1 - sp.sin(x)) ** 2
            * (A + B * sp.sin(x)) * sp.sin(lam * x))
    closed = oscillatory_integral(expr, x, lam, "sin")
    assert abs(complex(sp.N(closed)).real -
               mp.mpf(7512729) / 10 * (mp.mpf(4) / 9 - mp.sin(mp.pi / 7))) < 1e-8
    # 归约后只留目标原子 sin(π/7)，系数/常数与文章闭式一致
    red = reduce_oscillatory(closed, q, "sin_pi")
    atom = sp.sin(sp.pi * q)
    coef, const = _split_atom(red, atom)
    assert sorted(str(a) for a in red.atoms(sp.sin, sp.cos)) == [str(atom)]
    assert coef == sp.Rational(-7512729, 10), coef
    assert const == sp.Rational(5008486, 15), const
    print("[OK] sin(π/7) 二阶核闭式与文章右端一致，归约到单一基准原子")


def test_article_cos_pi_first_order():
    # cos 40° − 3/4 = 7/23328 · ∫ sin x(1−sin x)(1399−713 sin) sin(4x/9)
    q = sp.Rational(2, 9)
    lam = 2 * q
    A, B = 1399, -713
    expr = (sp.sin(x) * (1 - sp.sin(x))
            * (A + B * sp.sin(x)) * sp.sin(lam * x))
    closed = oscillatory_integral(expr, x, lam, "sin")
    assert abs(complex(sp.N(closed)).real - _quad(expr)) < 1e-8
    # 归约后只留目标原子 cos(πq)，系数/常数与文章闭式一致
    red = reduce_oscillatory(closed, q, "cos_pi")
    atom = sp.cos(sp.pi * q)
    coef, const = _split_atom(red, atom)
    assert sorted(str(a) for a in red.atoms(sp.sin, sp.cos)) == [str(atom)]
    assert coef == sp.Rational(23328, 7), coef
    assert const == sp.Rational(-17496, 7), const
    print("[OK] cos(2π/9) 一阶核闭式与数值积分一致，归约到单一基准原子")


def main() -> int:
    test_moments()
    test_article_sin_pi_second_order()
    test_article_cos_pi_first_order()
    print("\n振荡递推原型用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
