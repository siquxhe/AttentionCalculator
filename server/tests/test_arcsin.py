"""arcsin q 反三角平方根核模板验收：文章示例 arcsin(1/3) < 3/5。

直接运行：python server/tests/test_arcsin.py
"""

from __future__ import annotations

import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.nonnegative import check_quadratic
from core.solver import solve_request
from specs.registry import REGISTRY

CASES = [
    ("arcsin_q", "1/3", "<", "3/5", "arcsin(1/3) < 3/5"),
]


def run_case(type_name: str, power: str, comparison: str, rational: str,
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


def main() -> int:
    for type_name, power, cmp_, rational, label in CASES:
        run_case(type_name, power, cmp_, rational, label)
    print("\narcsin 平方根核模板用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
