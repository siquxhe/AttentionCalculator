"""ln π 单调链分解与端到端测试。

ln 严格递增：下界 ln π > r 取有理数 a（e^r < a < π），先证 π > a、
再证 ln a > r；上界 ln π < r 取 b（π < b < e^r），先证 π < b、再证 ln b < r。
端点对数归 ln_q 子目标，链式合并出证。

直接运行：python server/tests/test_ln_pi_chain.py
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


def test_parser_recognizes_ln_pi():
    leaf = parse_side("ln π").as_leaf()
    assert leaf is not None
    assert leaf.type_name == "ln_pi"
    leaf2 = parse_side("ln(π)").as_leaf()
    assert leaf2 is not None and leaf2.type_name == "ln_pi"
    print("[OK] 表达式识别 ln π / ln(π) 叶子")


def test_chain_greater_than():
    plan = decompose("ln π > 11/10", REGISTRY)
    assert plan.kind == "chain" and plan.chain["family"] == "ln_pi"
    pi_g, ln_g = plan.sub_goals
    assert pi_g.request["type"] == "pi"
    assert pi_g.request["comparison"] == ">"
    assert ln_g.request["type"] == "ln_q"
    assert ln_g.request["comparison"] == ">"
    print(f"[OK] ln π > 11/10 链式：π > {pi_g.request['rational']}，"
          f"ln {ln_g.request['power']} > 11/10")


def test_chain_less_than():
    plan = decompose("ln π < 7/6", REGISTRY)
    assert plan.kind == "chain" and plan.chain["family"] == "ln_pi"
    pi_g, ln_g = plan.sub_goals
    assert pi_g.request["type"] == "pi"
    assert pi_g.request["comparison"] == "<"
    assert ln_g.request["type"] == "ln_q"
    assert ln_g.request["comparison"] == "<"
    print(f"[OK] ln π < 7/6 链式：π < {pi_g.request['rational']}，"
          f"ln {ln_g.request['power']} < 7/6")


def test_chain_end_to_end():
    for text in ("ln π > 11/10", "ln π < 7/6"):
        plan = decompose(text, REGISTRY)
        pd = plan.to_dict()
        out = execute_plan(pd["sub_goals"], pd)
        assert out["combined"] and out["merged"]["verified"], out
        solved = [r["request"]["type"] for r in out["results"]]
        assert solved == ["pi", "ln_q"]
    print("[OK] ln π 单调链端到端合并出证")


def main() -> int:
    test_parser_recognizes_ln_pi()
    test_chain_greater_than()
    test_chain_less_than()
    test_chain_end_to_end()
    print("\nln π 单调链用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
