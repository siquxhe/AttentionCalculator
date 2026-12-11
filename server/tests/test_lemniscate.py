"""双纽线周率 ϖ（lemniscate）与高斯常数 G（ϖ/π）验收。

直接运行：python server/tests/test_lemniscate.py
"""

from __future__ import annotations

import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.rational import parse_rational
from core.solver import solve_request
from orchestrator.decompose import decompose
from orchestrator.tools import execute_plan
from core.integrals.lemniscate import VARPI
from specs.registry import REGISTRY


# 下界用例：当前 Beta 核模板只出 ϖ 的下界（ϖ>r）；上界需另立辅助核，保持递延。
CASES = [
    ("lemniscate", "1", ">", "1", "ϖ > 1"),
    ("lemniscate", "1", ">", "2", "ϖ > 2"),
    ("lemniscate", "1", ">", "9/4", "ϖ > 9/4"),
    ("lemniscate", "1", ">", "12/5", "ϖ > 12/5"),
]

COEFF_KEYS = ["a_val", "b_val"]


def _coeffs(params: dict, n_vars: int) -> dict:
    syms = sp.symbols("a b")
    return {syms[i]: sp.Rational(params[COEFF_KEYS[i]]) for i in range(n_vars)}


def run_case(type_name: str, power: str, comparison: str, rational: str,
             label: str) -> None:
    res = solve_request(REGISTRY, type_name, power, comparison, rational,
                        max_order=6, timeout=30.0)
    assert res["success"], f"{label}: 求解失败 {res}"

    spec = REGISTRY[type_name]
    q = parse_rational(power)
    r = parse_rational(rational)
    target = spec.target(q, comparison, r)

    params = res["parameters"]
    m, n = params["m"], params["n"]
    coeffs = _coeffs(params, spec.n_vars)

    x = sp.symbols("x")
    integrand = spec.integrand(x, m, n, coeffs, q)
    integral = spec.integral_assistant(x, integrand, 0, 1, q, None, 1)

    diff = sp.simplify(integral - target)
    varpi_coef = (sp.simplify(diff.coeff(VARPI))
                  if VARPI in diff.free_symbols else sp.Integer(0))
    diff_rest = sp.simplify(diff - varpi_coef * VARPI)
    assert varpi_coef == 0 and diff_rest == 0, f"{label}: 积分等式不成立, diff={diff}"
    assert spec.nonnegative(coeffs), f"{label}: 多项式未通过非负判定"

    print(f"[OK] {label}: {res['equation']}")


def test_leaf_routing() -> None:
    cases = [
        ("ϖ > 2", "lemniscate", "1", ">", "2"),
        ("varpi > 1", "lemniscate", "1", ">", "1"),
        ("双纽线周率 > 9/4", "lemniscate", "1", ">", "9/4"),
    ]
    for text, t, p, op, r in cases:
        plan = decompose(text, REGISTRY)
        assert plan.status == "basic" and plan.kind == "basic", text
        goal = plan.sub_goals[0].request
        assert (goal["type"], goal["power"], goal["comparison"],
                goal["rational"]) == (t, p, op, r), text
    print("[OK] ϖ 叶子自由文本路由")


def test_gauss_ratio() -> None:
    """G=ϖ/π：比值规划交叉相乘归 pair，ϖ 侧按方向走下界/上界核。

    - G>r（ϖ 侧为 ϖ>c）：下界型 lemniscate；
    - G<r（ϖ 侧为 ϖ<c）：改发 pi_over_varpi 双基准上界核（ϖ<c ⇔ π/ϖ>π/c）。
    """
    # 下界方向：ϖ 侧仍走 lemniscate
    for text in ("高斯常数 G > 4/5", "G > 4/5"):
        plan = decompose(text, REGISTRY)
        assert plan.status == "decomposed" and plan.kind == "ratio", (text, plan)
        types = {g.request["type"] for g in plan.sub_goals}
        assert "lemniscate" in types and "pi" in types, (text, types)
        print(f"[OK] {text} -> 下界 pair: {[g.request for g in plan.sub_goals]}")

    # 上界方向：ϖ 上界子目标必须改发 pi_over_varpi，不得再发不可解的 lemniscate<
    for text in ("ϖ/π < 1", "G < 3", "高斯常数 < 3"):
        plan = decompose(text, REGISTRY)
        assert plan.status == "decomposed" and plan.kind == "ratio", (text, plan)
        reqs = [g.request for g in plan.sub_goals]
        types = {r["type"] for r in reqs}
        assert "pi_over_varpi" in types and "pi" in types, (text, reqs)
        assert "lemniscate" not in types, (text, reqs)
        upper = next(r for r in reqs if r["type"] == "pi_over_varpi")
        assert upper["comparison"] == ">" and upper["power"] == "1", upper
        print(f"[OK] {text} -> 上界 pair: {reqs}")


def test_gauss_ratio_execute() -> None:
    """G<1 经 decompose→execute_plan 端到端：ϖ<3（pi_over_varpi）与 π>3 均出证。

    两条子目标分属根式核与有理核，通用单条积分合并应被安全守卫跳过（不卡死），
    但逐条求解全部成功，pair 按共享中间界 c=3 传递：ϖ<3<π ⇒ ϖ/π<1。
    """
    plan = decompose("ϖ/π < 1", REGISTRY)
    pd = plan.to_dict()
    out = execute_plan(pd["sub_goals"], pd)
    assert out["success"]
    assert all(r["solved"] for r in out["results"]), out["results"]
    assert out["combined"] is False, "根式核混合 pair 不应走通用符号合并"
    assert out.get("merge_skipped_reason"), out
    types = {r["request"]["type"] for r in out["results"]}
    assert types == {"pi_over_varpi", "pi"}, types
    print("[OK] G<1 execute_plan 两条子目标均出证，根式核合并安全跳过")


def test_gauss_ratio_tight_lower_execute() -> None:
    """G>4/5 紧下界：规划器默认选最简 c=13/5（ϖ 下界核在 order≤12 不可证）。

    执行器应经 pair_search 候选界换用靠近可行区间下端的 c，并把幂次提升到
    order=12，使 ϖ 与 (4/5)π 两条子目标均出证；选中的 c 必须落在 (4π/5, ϖ)。
    """
    plan = decompose("G > 4/5", REGISTRY)
    pd = plan.to_dict()
    assert plan.kind == "ratio" and pd.get("pair_search"), pd
    out = execute_plan(pd["sub_goals"], pd, max_order=6)
    assert all(r["solved"] for r in out["results"]), out["results"]
    assert out.get("pair_retry"), out
    chosen = out["pair_retry"]["chosen"]
    cval = float(sp.Rational(chosen))
    assert 4.0 * float(sp.pi) / 5.0 < cval < float(VARPI), chosen
    types = {r["request"]["type"] for r in out["results"]}
    assert types == {"lemniscate", "pi"}, types
    print(f"[OK] G>4/5 候选界重试 c={chosen} order={out['pair_retry']['order']} 双目标出证")


def main() -> int:
    for type_name, power, comp, rational, label in CASES:
        run_case(type_name, power, comp, rational, label)
    test_leaf_routing()
    test_gauss_ratio()
    test_gauss_ratio_execute()
    test_gauss_ratio_tight_lower_execute()
    print("\nϖ 落地与 G 比值路由用例全部通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
