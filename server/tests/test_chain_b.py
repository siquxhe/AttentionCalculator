"""B 档链式界合并端到端测试：ψ′(1/4,3/4)、ψ′(1/3) 与 γ。

- ψ′(1/4)=π²+8C、ψ′(3/4)=π²−8C：拆成 π²（pi_n, N=2）与 Catalan C 两条
  辅助基本型子目标，按 ±8 权重链式合并；
- ψ′(1/3)：三向核闭式为 ψ′(1/3)、π²、有理线性组合，配合 π² 子目标两段相加
  消去 π²（文章第 39 型上界路线）；
- γ：n=1 包络矩解析中间步给出 γ 与 ln2 的中间不等式，ln2 界交 ln_q 求解核心，
  再传递合并。

本套走 decompose → execute_plan 全链路，断言链式合并 verified=True。

直接运行：python server/tests/test_chain_b.py
"""

from __future__ import annotations

import pathlib
import sys

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from orchestrator.decompose import decompose
from orchestrator.expression import parse_side
from orchestrator.tools import execute_plan
from specs.registry import REGISTRY


def _run(text: str) -> dict:
    plan = decompose(text, REGISTRY)
    assert plan.kind == "chain", f"{text} 未走链式规划: {plan.reason}"
    pd = plan.to_dict()
    out = execute_plan(pd["sub_goals"], pd)
    assert out["combined"] and out["merged"]["verified"], out
    return out


def test_parser_recognizes_psi_gamma():
    for text, tag in [("ψ′(1/4)", "psi14"), ("ψ′(3/4)", "psi34"),
                      ("ψ′(1/3)", "psi13"), ("γ", "gamma")]:
        leaf = parse_side(text).as_leaf()
        assert leaf is not None and leaf.type_name == tag, text
    print("[OK] ψ′(1/4)/ψ′(3/4)/ψ′(1/3)/γ 叶子识别")


def test_psi14_upper_and_lower():
    out = _run("ψ′(1/4) < 18")
    types = [r["request"]["type"] for r in out["results"]]
    assert types == ["pi_n", "catalan"]

    out = _run("ψ′(1/4) > 17")
    types = [r["request"]["type"] for r in out["results"]]
    assert types == ["pi_n", "catalan"]
    print("[OK] ψ′(1/4)=π²+8C 上下界链式合并出证")


def test_psi34_upper_and_lower():
    out = _run("ψ′(3/4) > 1")
    types = [r["request"]["type"] for r in out["results"]]
    assert types == ["pi_n", "catalan"]

    out = _run("ψ′(3/4) < 3")
    types = [r["request"]["type"] for r in out["results"]]
    assert types == ["pi_n", "catalan"]
    print("[OK] ψ′(3/4)=π²−8C 上下界链式合并出证")


def test_psi_plan_weights_and_relation():
    p = decompose("ψ′(1/4) < 18", REGISTRY)
    terms = p.chain["terms"]
    assert terms[0]["weight"] == "1" and terms[1]["weight"] == "8"
    assert terms[1]["atom"] == "C"
    p34 = decompose("ψ′(3/4) > 1", REGISTRY)
    assert p34.chain["terms"][1]["weight"] == "-8"
    print("[OK] ψ′ 链式权重 ±8 与关系标注正确")


def test_gamma_lower_and_upper():
    out = _run("γ > 1/2")
    results = out["results"]
    assert results[0]["analytic"] is True
    assert results[1]["request"]["type"] == "ln_q"

    out = _run("γ < 7/10")
    assert out["results"][0]["analytic"] is True
    assert out["results"][1]["request"]["type"] == "ln_q"
    print("[OK] γ 包络矩 + ln(k+1) 链式合并出证")


def test_gamma_tighter_bounds():
    """高阶包络阶（k=3，残差 ln4）给出更紧界：γ>4/7、γ<3/5 端到端出证。"""
    out = _run("γ > 4/7")
    assert out["results"][1]["request"]["power"] == "4"

    out = _run("γ < 3/5")
    assert out["results"][1]["request"]["power"] == "4"
    print("[OK] γ 高阶包络阶紧界 γ>4/7、γ<3/5 链式合并出证")


def test_psi13_upper_chain():
    """文章例 ψ′(1/3) < 21/2：π² 上界 + 三向核闭式两段相加消去 π²。"""
    out = _run("ψ′(1/3) < 21/2")
    types = [r["request"]["type"] for r in out["results"]]
    assert types == ["pi_n", "psi13"]
    psi_req = out["results"][1]["request"]
    assert psi_req["target"] == {"main": "-1", "basis": ["1/2"], "const": "21/4"}
    print("[OK] ψ′(1/3) < 21/2 三向核 + π² 链式合并出证")


def test_psi13_lower_graceful_unsolved():
    """下界镜像在既有三向行内无非负多项式：π² 子目标出证，三向子目标留未解出，
    不中断整条计划，也不产出 verified 合并。"""
    plan = decompose("ψ′(1/3) > 9", REGISTRY)
    pd = plan.to_dict()
    out = execute_plan(pd["sub_goals"], pd)
    assert out["results"][0]["solved"] is True
    assert out["results"][1]["solved"] is False
    assert not out["combined"]
    print("[OK] ψ′(1/3) 下界镜像无非负多项式时优雅留未解出")


def test_gamma_infeasible_deferred():
    p = decompose("γ > 3/5", REGISTRY)
    assert p.status == "deferred" and p.reason
    print("[OK] 超出各阶包络矩可达范围的 γ 界正确递延")


def main() -> int:
    test_parser_recognizes_psi_gamma()
    test_psi14_upper_and_lower()
    test_psi34_upper_and_lower()
    test_psi_plan_weights_and_relation()
    test_gamma_lower_and_upper()
    test_gamma_tighter_bounds()
    test_gamma_infeasible_deferred()
    test_psi13_upper_chain()
    test_psi13_lower_graceful_unsolved()
    print("\nB 档链式合并（ψ′ 双基准 / ψ′1/3 三向 / γ 包络矩）端到端用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
