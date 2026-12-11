"""e^{qπ} 模板验收：∫₀^π sin^m(1−sin)^n(a+b sin x)e^{qx} dx。

文章第 5/6 类；积分区间 [0,π] 由规格 ``integrate_limits`` 配置。
直接运行：python server/tests/test_e_pi.py
"""

from __future__ import annotations

import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.nonnegative import check_linear
from core.solver import solve_request
from specs.registry import REGISTRY

CASES = [
    ("e_pi", "1", ">", "10", "e^π > 10"),
]


def run_case(type_name: str, power: str, comparison: str, rational: str,
             label: str) -> None:
    res = solve_request(REGISTRY, type_name, power, comparison, rational)
    assert res["success"], f"{label}: 求解失败 {res}"

    params = res["parameters"]
    a = sp.Rational(params["a_val"])
    b = sp.Rational(params["b_val"])
    assert check_linear(a, b), f"{label}: 多项式不恒非负 {a},{b}"
    assert r"\int_{0}^{\pi}" in res["equation"], f"{label}: 区间渲染错误 {res['equation']}"
    assert "\\sin" in res["equation"], f"{label}: 核渲染缺少 sin {res['equation']}"
    print(f"[OK] {label}: {res['equation']}")


def main() -> int:
    for type_name, power, cmp_, rational, label in CASES:
        run_case(type_name, power, cmp_, rational, label)
    print("\ne^{qπ} 区间模板用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
