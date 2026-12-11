"""编排层测试：文本解析、结构化入口、复合形式拦截、工具分发。

直接运行：python server/tests/test_orchestrator.py
"""

from __future__ import annotations

import pathlib
import sys

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from orchestrator.agent import dispatch_tool, handle_request, handle_text
from orchestrator.decompose import decompose
from orchestrator.parser import ParseError, parse_text
from orchestrator.schema import SUPPORTED_TYPES
from specs.registry import REGISTRY


def test_parser_basic():
    cases = [
        ("证明 π > 3", "pi", "1", ">", "3"),
        ("25 > 9e", "e", "9", "<", "25"),
        ("8π > 25", "pi", "8", ">", "25"),
        ("e 小于 19/7", "e", "1", "<", "19/7"),
    ]
    for text, t, p, cmp_, r in cases:
        req = parse_text(text)
        assert (req.type, req.power, req.comparison, req.rational) == (t, p, cmp_, r), text
    print("[OK] 基本文本解析")


def test_parser_composite_rejected():
    for text in ["e/π < 79/91", "π·e > 22", "π^e > 22", "ln 22 < 3"]:
        try:
            parse_text(text)
        except ParseError:
            continue
        raise AssertionError(f"复合形式未被拦截: {text}")
    print("[OK] 复合形式被拦截")


def test_handle_request_basic():
    res = handle_request({"type": "pi", "power": "1", "comparison": ">", "rational": "3"})
    assert res["success"], res
    assert "equation" in res
    print(f"[OK] 结构化入口: {res['equation']}")


def test_handle_request_bad_type():
    res = handle_request({"type": "phi", "power": "1", "comparison": ">", "rational": "1"})
    assert not res["success"] and res["error"] == "unsupported_type"
    print("[OK] 不支持类型返回错误码")


def test_handle_text_composite():
    # 比值已能进入分解骨架，返回拆分计划
    res = handle_text("e/π < 79/91")
    assert res["success"] and res["plan"]["kind"] == "ratio"
    # 幂次嵌套仍超出骨架范围，返回递延
    res2 = handle_text("π^e > 22")
    assert not res2["success"] and res2["error"] == "needs_decomposition"
    print("[OK] 文本复合形式：可分解出计划，超范围递延")


def test_tool_dispatch():
    res = dispatch_tool("list_supported_types", {})
    assert [t["type"] for t in res["supported"]] == SUPPORTED_TYPES
    res2 = dispatch_tool("solve_basic_inequality",
                         {"type": "e", "power": "1", "comparison": "<", "rational": "3"})
    assert res2["success"]
    print("[OK] 工具按名分发")


def test_execute_plan_merge():
    # 成对计划自动回填中间值后，两条子目标全部求解并合并为单条积分
    plan = decompose("π > e", REGISTRY)
    res = dispatch_tool("execute_plan", {"goals": plan.to_dict()["sub_goals"]})
    assert res["combined"] is True
    assert res["merged"]["verified"] is True
    assert "\\int" in res["merged"]["equation"]
    assert all(r["solved"] for r in res["results"])
    print(f"[OK] 多子目标自动合并: {res['merged']['equation']}")


def test_execute_plan_placeholder_not_merged():
    # 含待选有理界占位符：跳过且不合并
    plan = decompose("π > e")
    res = dispatch_tool("execute_plan", {"goals": plan.to_dict()["sub_goals"]})
    assert res["combined"] is False
    assert res["merged"] is None
    assert all(not r["solved"] for r in res["results"])
    print("[OK] 占位符子目标跳过且不合并")


def test_execute_plan_single_not_merged():
    # 单条基本型：已有独立证明，不触发合并
    plan = decompose("π > 3")
    res = dispatch_tool("execute_plan", {"goals": plan.to_dict()["sub_goals"]})
    assert res["combined"] is False
    assert res["results"][0]["solved"] is True
    print("[OK] 单条基本型不合并")


def main() -> int:
    test_parser_basic()
    test_parser_composite_rejected()
    test_handle_request_basic()
    test_handle_request_bad_type()
    test_handle_text_composite()
    test_tool_dispatch()
    test_execute_plan_merge()
    test_execute_plan_placeholder_not_merged()
    test_execute_plan_single_not_merged()
    print("\n编排层全部用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
