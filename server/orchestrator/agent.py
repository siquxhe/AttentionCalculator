"""编排层入口：接收结构化请求或自然语言文本，路由到本地求解工具。

用法：
    python server/orchestrator/agent.py --text "证明 π > 3"
    python server/orchestrator/agent.py --json '{"type":"e","power":"9","comparison":"<","rational":"25"}'

复合不等式先走 decompose 分解规划：可拆分的返回子目标计划，
超出骨架范围的返回 needs_decomposition 提示。
"""

from __future__ import annotations

import argparse
import json
import pathlib
import sys

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.rational import parse_rational
from core.solver import SolverError
from orchestrator.decompose import decompose
from specs.registry import REGISTRY
from orchestrator.parser import ParseError, parse_text
from orchestrator.tools import TOOL_REGISTRY, solve_basic_inequality


def _validate(payload: dict) -> None:
    """轻量校验：字段齐全、有理数可解析。"""
    for key in ("type", "power", "comparison", "rational"):
        if key not in payload:
            raise SolverError("bad_argument", f"缺少参数: {key}")
    parse_rational(str(payload["power"]))
    parse_rational(str(payload["rational"]))
    if payload["comparison"] not in (">", "<"):
        raise SolverError("bad_argument", f"不等号方向非法: {payload['comparison']}")


def handle_request(payload: dict) -> dict:
    """处理结构化请求（LLM 函数调用后的入口）。"""
    try:
        _validate(payload)
        return solve_basic_inequality(
            type=payload["type"],
            power=str(payload["power"]),
            comparison=payload["comparison"],
            rational=str(payload["rational"]),
            power2=payload.get("power2"),
        )
    except SolverError as exc:
        return {"success": False, "error": exc.code, "message": exc.message}
    except ValueError as exc:
        return {"success": False, "error": "bad_argument", "message": str(exc)}


def handle_text(text: str) -> dict:
    """处理自然语言文本：先按基本型解析；失败则走分解规划。"""
    try:
        req = parse_text(text)
        return handle_request(req.to_dict())
    except ParseError:
        pass

    plan = decompose(text, REGISTRY)
    plan_dict = plan.to_dict()

    if plan.status == "deferred":
        if plan.sub_goals:
            # 已从子结构提升出可执行子目标：按分解阶段返回，交 execute_plan 逐条求解
            return {
                "success": True,
                "stage": "decomposition",
                "plan": plan_dict,
                "hint": "sub_goals 中 intermediate=true 的有理界为占位符，需先选定具体有理数，再调用 solve_basic_inequality 或 execute_plan。",
            }
        return {
            "success": False,
            "error": "needs_decomposition",
            "message": plan_dict["reason"],
            "hint": "该复合形式超出自动分解骨架范围，需人工选中间值/有理界，或扩展求解器支持。",
        }

    if plan.status == "basic":
        return handle_request(plan.sub_goals[0].request)

    return {
        "success": True,
        "stage": "decomposition",
        "plan": plan_dict,
        "hint": "sub_goals 中 intermediate=true 的有理界为占位符，需先选定具体有理数，再调用 solve_basic_inequality 或 execute_plan。",
    }


def dispatch_tool(name: str, arguments: dict) -> dict:
    """按工具名分发（供 LLM 编排循环调用）。"""
    fn = TOOL_REGISTRY.get(name)
    if fn is None:
        return {"success": False, "error": "unknown_tool", "message": f"未知工具: {name}"}
    return fn(**arguments)


def main() -> int:
    parser = argparse.ArgumentParser(description="本地注意力计算器编排层")
    parser.add_argument("--text", help="自然语言不等式，如 '证明 π > 3'")
    parser.add_argument("--json", dest="json_str", help="结构化请求 JSON")
    args = parser.parse_args()

    if args.json_str:
        payload = json.loads(args.json_str)
        result = handle_request(payload)
    elif args.text:
        result = handle_text(args.text)
    else:
        parser.error("需要提供 --text 或 --json")

    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0 if result.get("success") else 1


if __name__ == "__main__":
    sys.exit(main())
