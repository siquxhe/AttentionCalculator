"""基本型验收用例：复核积分等式成立、多项式恒非负。

直接运行：python server/tests/test_basic.py
"""

from __future__ import annotations

import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.rational import parse_rational
from core.solver import SolverError, solve_request
from specs.registry import REGISTRY
from _integral import verify_integral


CASES = [
    # type, power, comparison, rational, 说明
    ("pi", "1", ">", "3", "π > 3"),
    ("pi", "8", ">", "25", "8π > 25"),
    ("e", "1", "<", "3", "3 > e"),
    ("e", "9", "<", "25", "25 > 9e"),
    ("e", "1", ">", "19/7", "e > 19/7"),
]

COEFF_KEYS = ["a_val", "b_val", "c_val"]


def _coeffs(params: dict, n_vars: int) -> dict:
    syms = sp.symbols("a b c")
    return {syms[i]: sp.Rational(params[COEFF_KEYS[i]]) for i in range(n_vars)}


def run_case(type_name: str, power: str, comparison: str, rational: str, label: str) -> None:
    res = solve_request(REGISTRY, type_name, power, comparison, rational)
    assert res["success"], f"{label}: 求解失败 {res}"

    spec = REGISTRY[type_name]
    k = parse_rational(power)
    r = parse_rational(rational)
    C = spec.constant(k)
    if spec.power_role == "coefficient":
        target = k * C - r if comparison == ">" else r - k * C
    else:
        target = C - r if comparison == ">" else r - C

    params = res["parameters"]
    m, n = params["m"], params["n"]
    coeffs = _coeffs(params, spec.n_vars)

    x = sp.symbols("x")
    integrand = spec.integrand(x, m, n, coeffs, k)
    integral = verify_integral(spec, integrand, x, k)

    diff = sp.simplify(integral - target)
    assert diff == 0 or abs(sp.N(diff)) < 1e-9, f"{label}: 积分等式不成立, diff={diff}"
    assert spec.nonnegative(coeffs), f"{label}: 多项式未通过非负判定"

    print(f"[OK] {label}: {res['equation']}")


def main() -> int:
    for type_name, power, comp, rational, label in CASES:
        run_case(type_name, power, comp, rational, label)

    # 不支持类型应返回 unsupported_type
    try:
        solve_request(REGISTRY, "phi", "1", ">", "1")
    except SolverError as exc:
        assert exc.code == "unsupported_type"
        print(f"[OK] 不支持类型被拒绝: phi -> {exc.code}")
    else:
        raise AssertionError("未支持的类型应当报错")

    print("\n全部用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
