"""反双曲正弦 / 反双曲余弦平方根核模板验收。

- ``arsinh_q``：文章示例 arsinh(1/3) > 3/10（有理系数）。
- ``arcosh_q``：Route A 二次数域系数升级后接入，文章示例
  arcosh(3/2) > 4/5，待定系数落在 K=Q(√5)，非负判定走代数数精确符号检验。

直接运行：python server/tests/test_inv_hypersqrt.py
"""

from __future__ import annotations

import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.nonnegative import check_quadratic
from core.quadratic import Quad
from core.solver import solve_request
from specs.inv_hypersqrt import arcosh_q, arsinh_q
from specs.registry import REGISTRY

ARHSIN_CASES = [
    ("arsinh_q", "1/3", ">", "3/10", "arsinh(1/3) > 3/10"),
]

ARCH_CASES = [
    ("arcosh_q", "3/2", ">", "4/5", "arcosh(3/2) > 4/5"),
]


def run_arsinh(type_name: str, power: str, comparison: str, rational: str,
               label: str) -> None:
    res = solve_request(REGISTRY, type_name, power, comparison, rational)
    assert res["success"], f"{label}: 求解失败 {res}"

    params = res["parameters"]
    a = sp.Rational(params["a_val"])
    b = sp.Rational(params["b_val"])
    c = sp.Rational(params["c_val"])
    assert check_quadratic(a, b, c), f"{label}: 多项式不恒非负 {a},{b},{c}"
    assert "dx" in res["equation"]
    print(f"[OK] {label}: {res['equation']}")


def run_arcosh(type_name: str, power: str, comparison: str, rational: str,
               label: str) -> None:
    res = solve_request(REGISTRY, type_name, power, comparison, rational)
    assert res["success"], f"{label}: 求解失败 {res}"

    params = res["parameters"]
    qa = Quad.from_expr_auto(sp.sympify(params["a_val"]))
    qb = Quad.from_expr_auto(sp.sympify(params["b_val"]))
    # 一次多项式 a+bx：两端 a≥0、a+b≥0
    assert qa.is_nonneg(), f"{label}: 常数项为负 {qa.latex()}"
    assert (qa + qb).is_nonneg(), f"{label}: 右端点为负 {(qa+qb).latex()}"
    assert "dx" in res["equation"]
    print(f"[OK] {label}: {res['equation']}")


def main() -> int:
    for type_name, power, cmp_, rational, label in ARHSIN_CASES:
        run_arsinh(type_name, power, cmp_, rational, label)
    for type_name, power, cmp_, rational, label in ARCH_CASES:
        run_arcosh(type_name, power, cmp_, rational, label)

    # 规格对象可导入；arcosh 已接入注册表
    assert arcosh_q.name == "arcosh_q"
    assert arsinh_q.name == "arsinh_q"
    assert "arcosh_q" in REGISTRY
    print("\n反双曲正弦 / 反双曲余弦平方根核模板用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
