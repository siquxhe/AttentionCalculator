"""arccos q 链式界分解测试。

恒等式 arccos q = π/2 − arcsin q：把 arccos 与有理数的比较拆成
π 与 arcsin 两条加权子目标（π 侧权重 1/2）。本套只验规划层的类型、
方向、权重与界约束，不跑慢速现场积分。

直接运行：python server/tests/test_arccos_chain.py
"""

from __future__ import annotations

import pathlib
import sys

from sympy import Rational

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from orchestrator.decompose import decompose
from orchestrator.expression import parse_side
from orchestrator.tools import execute_plan
from specs.registry import REGISTRY


def test_parser_recognizes_arccos():
    leaf = parse_side("arccos(2/3)").as_leaf()
    assert leaf is not None
    assert leaf.type_name == "arccos_q"
    assert leaf.arg == "2/3"
    print("[OK] 表达式识别 arccos(2/3) 叶子")


def test_chain_less_than():
    plan = decompose("arccos(2/3) < 6/7", REGISTRY)
    assert plan.kind == "chain"
    goals = plan.sub_goals
    assert len(goals) == 2

    arcsin_g, pi_g = goals
    assert arcsin_g.request["type"] == "arcsin_q"
    assert arcsin_g.request["comparison"] == ">"
    assert pi_g.request["type"] == "pi"
    assert pi_g.request["comparison"] == "<"
    assert pi_g.weight == "1/2"

    # 约束 b/2 − a = r（r = 6/7）
    a = Rational(arcsin_g.request["rational"])
    b = Rational(pi_g.request["rational"])
    r = Rational(6, 7)
    assert b / 2 - a == r
    print(f"[OK] arccos(2/3) < 6/7 链式界：arcsin > {a}，π < {b}（权重 1/2）")


def test_chain_greater_than():
    plan = decompose("arccos(2/3) > 1/2", REGISTRY)
    assert plan.kind == "chain"
    arcsin_g, pi_g = plan.sub_goals
    assert arcsin_g.request["type"] == "arcsin_q"
    assert arcsin_g.request["comparison"] == "<"
    assert pi_g.request["type"] == "pi"
    assert pi_g.request["comparison"] == ">"
    assert pi_g.weight == "1/2"

    # 约束 a − b/2 = r（r = 1/2）
    a = Rational(arcsin_g.request["rational"])
    b = Rational(pi_g.request["rational"])
    r = Rational(1, 2)
    assert a - b / 2 == r
    print(f"[OK] arccos(2/3) > 1/2 链式界：arcsin < {a}，π > {b}（权重 1/2）")


def test_chain_end_to_end():
    for text in ("arccos(2/3) < 6/7", "arccos(2/3) > 1/2"):
        plan = decompose(text, REGISTRY)
        pd = plan.to_dict()
        out = execute_plan(pd["sub_goals"], pd)
        assert out["combined"] and out["merged"]["verified"], out
        solved = [r["request"]["type"] for r in out["results"]]
        assert solved == ["arcsin_q", "pi"]
    print("[OK] arccos 链式界端到端合并出证")


def main() -> int:
    test_parser_recognizes_arccos()
    test_chain_less_than()
    test_chain_greater_than()
    test_chain_end_to_end()
    print("\narccos 链式界分解用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
