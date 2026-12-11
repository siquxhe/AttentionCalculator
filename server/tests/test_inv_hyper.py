"""反双曲正切 / 反双曲余切类验收：文章示例 artanh(1/2)<5/9、arcoth(2)<5/9。

二者均归约为 ln 3 < 10/9 的对数界问题。
直接运行：python server/tests/test_inv_hyper.py
"""

from __future__ import annotations

import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.solver import solve_request
from specs.registry import REGISTRY

CASES = [
    ("artanh_q", "1/2", "<", "5/9", "artanh(1/2) < 5/9"),
    ("arcoth_q", "2", "<", "5/9", "arcoth(2) < 5/9"),
]


def run_case(type_name: str, power: str, comparison: str, rational: str, label: str) -> None:
    res = solve_request(REGISTRY, type_name, power, comparison, rational)
    assert res["success"], f"{label}: 求解失败 {res}"

    params = res["parameters"]
    a = sp.Rational(params["a_val"])
    b = sp.Rational(params["b_val"])
    assert a >= 0, f"{label}: a 为负 {a}"
    assert a + b >= 0, f"{label}: a+b 为负 {a + b}"
    assert "dx" in res["equation"]
    print(f"[OK] {label}: {res['equation']}")


def main() -> int:
    for type_name, power, cmp_, rational, label in CASES:
        run_case(type_name, power, cmp_, rational, label)
    print("\n反双曲正切 / 余切类用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
