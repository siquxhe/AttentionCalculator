"""商类（tan/cot/tanh/coth）验收：双基准项线性组合目标式。

直接运行：python server/tests/test_quotient.py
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
    ("tan_q", "1/2", ">", "1/2", "tan(1/2) > 1/2"),
    ("tan_q", "2/5", "<", "1/2", "tan(2/5) < 1/2"),
    ("cot_q", "1/3", ">", "1", "cot(1/3) > 1"),
    ("tanh_q", "2/3", ">", "1/2", "tanh(2/3) > 1/2"),
    ("coth_q", "2", ">", "1", "coth(2) > 1"),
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
    target = sp.expand(spec.target(q, comparison, r))

    params = res["parameters"]
    m, n, s = params["m"], params["n"], params["s"]
    coeffs = _coeffs(params, spec.n_vars)

    x = sp.symbols("x")
    integrand = spec.integrand(x, m, n, coeffs, q, s)
    integral = verify_integral(spec, integrand, x, q, None, s)

    diff = sp.simplify(integral - target)
    assert diff == 0 or abs(sp.N(diff)) < 1e-9, f"{label}: 积分等式不成立, diff={diff}"
    assert spec.nonnegative(coeffs), f"{label}: 多项式未通过非负判定"

    print(f"[OK] {label}: {res['equation']}")


def main() -> int:
    for type_name, power, comp, rational, label in CASES:
        run_case(type_name, power, comp, rational, label)
    print("\n商类全部用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
