"""助手 C 三向分母规格测试：ψ′(1/3) 核闭式归约对照。

校验注册接线、助手不含未积出积分，以及文章 n=0,1,2 三行闭式（ψ′(1/3)、π²、
有理线性组合）逐行差为 0。

说明：ψ′(1/3) 的有理界在文章中走链式归约——三向子目标带 π² 分量，需配合
π² 的有理界子目标合并消去；本原型只核闭式归约正确性，不跑独立端到端界。

直接运行：python server/tests/test_three_way.py
"""

from __future__ import annotations

import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.integrals.three_way import PSI1, PI2, three_way_integral
from core.solver import _decompose, solve_request
from orchestrator.schema import SUPPORTED_TYPES
from specs.registry import REGISTRY

x = sp.symbols("x")
a, b = sp.symbols("a b")


def test_registered():
    assert "psi13" in REGISTRY
    assert "psi13" in SUPPORTED_TYPES
    spec = REGISTRY["psi13"]
    assert spec.integral_assistant is not None
    assert spec.n_vars == 2
    assert spec.basis(1) == [PI2]
    print("[OK] psi13 已注册并挂三向分母助手，辅助基准 π²")


def test_table():
    # 文章表 ψ′(1/3) 支三行（ln(1/x)/(1+x+x²) 核）
    cases = [
        # n=0：∫ (a+bx)ln(1/x)/D = (2a/9−b/9)ψ1 + (−4a/27+7b/54)π²
        (a + b * x,
         (2 * a / 9 - b / 9) * PSI1 + (-4 * a / 27 + 7 * b / 54) * PI2),
        # n=1：∫ x(a+bx) = (−a/9−b/9)ψ1 + (7a/54+b/54)π² + b
        (x * (a + b * x),
         (-a / 9 - b / 9) * PSI1 + (7 * a / 54 + b / 54) * PI2 + b),
        # n=2：∫ x²(a+bx) = (−a/9+2b/9)ψ1 + (a/54−4b/27)π² + (a−3b/4)
        (x ** 2 * (a + b * x),
         (-a / 9 + 2 * b / 9) * PSI1 + (a / 54 - 4 * b / 27) * PI2
         + (a - 3 * b / 4)),
    ]
    for i, (P, art) in enumerate(cases, 1):
        r = three_way_integral(P, x)
        assert sp.simplify(r - art) == 0, f"ψ′(1/3) 行{i}不一致:\n{r}\n{art}"
    print("[OK] ψ′(1/3) 三行闭式与文章表一致")


def test_decompose_basis():
    """高阶核结果必须能拆成 ψ′(1/3)、π²、有理三个分量，且无残留积分。"""
    spec = REGISTRY["psi13"]
    basis = [spec.constant(1), *spec.basis(1)]
    for m, n in [(1, 1), (2, 1), (1, 2)]:
        expr = spec.integrand(x, m, n, {"a": a, "b": b}, sp.Rational(1))
        I = spec.integral_assistant(x, expr, 0, 1, sp.Rational(1), None, 1)
        assert not I.has(sp.Integral), f"m={m} n={n} 仍含未积出积分"
        coefs, const = _decompose(I, basis)
        assert all(c.free_symbols <= {a, b} for c in coefs)
        assert const.free_symbols <= {a, b}
    print("[OK] 高阶核三分量分解正确、无残留积分")


def test_lower_bound_chain():
    """下界镜像：ψ′(1/3) > 59/6，三向子目标 + π² 下界两段相加消去 π²。"""
    r = sp.Rational(59, 6)
    u = r / 2
    tgt = {"main": "1", "basis": ["-1/2"], "const": str(-u)}
    res = solve_request(REGISTRY, "psi13", "1", ">", str(u),
                        target=tgt, max_order=10, timeout=20)
    assert res["success"], res
    rp = solve_request(REGISTRY, "pi_n", "2", ">", str(r), timeout=30)
    assert rp["success"], rp
    print("[OK] ψ′(1/3) > 59/6 下界链端到端出证")


def main() -> int:
    test_registered()
    test_table()
    test_decompose_basis()
    test_lower_bound_chain()
    print("\n三向分母（助手 C）原型用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
