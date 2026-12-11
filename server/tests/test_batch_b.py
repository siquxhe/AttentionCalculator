"""批次 B 类型验收：ln_q / e_q / sin_q / cos_q / sinh_q / cosh_q。

直接运行：python server/tests/test_batch_b.py
"""

from __future__ import annotations

import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.rational import parse_rational
from core.solver import solve_request
from specs.registry import REGISTRY
from _integral import verify_integral


CASES = [
    # type, power(q), comparison, rational, 说明
    ("ln_q", "3", "<", "10/9", "ln 3 < 10/9"),
    ("e_q", "10/9", ">", "3", "e^{10/9} > 3"),
    ("sin_q", "3/5", ">", "1/3", "sin(3/5) > 1/3"),
    ("cos_q", "1", "<", "6/11", "cos 1 < 6/11"),
    ("sinh_q", "2/3", ">", "7/10", "sinh(2/3) > 7/10"),
    ("cosh_q", "5/2", ">", "6", "cosh(5/2) > 6"),
]

COEFF_KEYS = ["a_val", "b_val", "c_val"]


def _coeffs(params: dict, n_vars: int) -> dict:
    syms = sp.symbols("a b c")
    return {syms[i]: sp.Rational(params[COEFF_KEYS[i]]) for i in range(n_vars)}


def run_case(type_name: str, power: str, comparison: str, rational: str, label: str) -> None:
    res = solve_request(REGISTRY, type_name, power, comparison, rational)
    assert res["success"], f"{label}: 求解失败 {res}"

    spec = REGISTRY[type_name]
    q = parse_rational(power)
    r = parse_rational(rational)
    C = spec.constant(q)
    if spec.power_role == "coefficient":
        target = q * C - r if comparison == ">" else r - q * C
    else:
        target = C - r if comparison == ">" else r - C

    params = res["parameters"]
    m, n = params["m"], params["n"]
    coeffs = _coeffs(params, spec.n_vars)

    x = sp.symbols("x")
    integrand = spec.integrand(x, m, n, coeffs, q)
    integral = verify_integral(spec, integrand, x, q)

    diff = sp.simplify(integral - target)
    assert diff == 0 or abs(sp.N(diff)) < 1e-9, f"{label}: 积分等式不成立, diff={diff}"
    assert spec.nonnegative(coeffs), f"{label}: 多项式未通过非负判定"

    print(f"[OK] {label}: {res['equation']}")


def main() -> int:
    for type_name, power, comp, rational, label in CASES:
        run_case(type_name, power, comp, rational, label)
    print("\n批次 B 全部用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
