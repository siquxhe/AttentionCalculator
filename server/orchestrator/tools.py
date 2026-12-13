"""暴露给 LLM 函数调用的工具接口。

本地核心是确定性求解器；编排层只做参数转发与结构编排，不做算术与非负判定。
"""

from __future__ import annotations

import copy

from core.solver import solve_request
from specs.registry import REGISTRY

from .decompose import decompose
from .merge import merge_chain, merge_plan, merge_safe
from .schema import (DECOMPOSE_SCHEMA, EXECUTE_PLAN_SCHEMA, REQUEST_SCHEMA,
                     SUPPORTED_TYPES, TYPE_DESCRIPTIONS)


def solve_basic_inequality(type: str, power: str, comparison: str, rational: str,
                           power2: str | None = None,
                           target: dict | None = None,
                           max_order: int = 6) -> dict:
    """求解一条基本型不等式，返回积分证明（LaTeX）。

    ``max_order`` 透传求解核心的 m/n 幂次搜索上限（紧界常数可能需要更高阶）。
    """
    return solve_request(REGISTRY, type, power, comparison, rational,
                         max_order=max_order, power2=power2, target=target)


def list_supported_types() -> dict:
    """列出本地核心当前支持的基本类型。"""
    return {
        "supported": [
            {"type": t, "description": TYPE_DESCRIPTIONS[t]} for t in SUPPORTED_TYPES
        ]
    }


def decompose_inequality(expression: str) -> dict:
    """对复合不等式做结构分类，返回拆分计划（子目标、符号假设、推导链）。"""
    return decompose(expression, REGISTRY).to_dict()


def _solve_goals(goals: list[dict], max_order: int):
    """逐条求解子目标，返回 ``(results, solved_items, skipped)``。

    - ``intermediate=true``：含待选有理界占位符，跳过不求解；
    - ``analytic=true``：包络矩解析中间步，按文章包络线非负成立，不交求解核心。
    """
    results = []
    solved_items = []
    skipped = False
    for goal in goals:
        req = goal["request"]
        if goal.get("analytic"):
            results.append({
                "request": req,
                "solved": True,
                "analytic": True,
                "note": "包络矩解析中间步，按文章包络线非负成立，不交积分求解。",
            })
            solved_items.append({"result": {"type": req["type"]}, "request": req,
                                 "weight": goal.get("weight") or "1"})
            continue
        if goal.get("intermediate"):
            skipped = True
            results.append({
                "request": req,
                "solved": False,
                "note": "有理界为占位符，需先选定具体有理数再调用 solve_basic_inequality",
            })
            continue
        try:
            outcome = solve_basic_inequality(**req, max_order=max_order)
            solved = outcome.get("success", False)
        except Exception as exc:  # 单子目标无解/超时：记录未解出，不中断整条计划
            outcome = {"success": False, "error": getattr(exc, "code", str(exc)),
                       "message": str(exc)}
            solved = False
        results.append({"request": req, "solved": solved, "result": outcome})
        if solved:
            solved_items.append({"result": outcome, "request": req,
                                 "weight": goal.get("weight") or "1"})
    return results, solved_items, skipped


def _all_solved(results: list[dict]) -> bool:
    return bool(results) and all(r.get("solved") for r in results)


def _shared_bound_pair(goals: list[dict], plan: dict) -> bool:
    """是否为 pair/ratio 两条共享同一有理中间界的可执行子目标。"""
    if plan.get("kind") not in ("pair", "ratio"):
        return False
    concrete = [g for g in goals
                if not g.get("analytic") and not g.get("intermediate")]
    if len(concrete) < 2:
        return False
    bounds = {g["request"].get("rational") for g in concrete}
    return len(bounds) == 1


def _rewrite_pair_bound(goals: list[dict], bound: str) -> list[dict]:
    """深拷贝子目标并把共享中间界统一改写为 ``bound``（不污染调用方计划）。"""
    trial = copy.deepcopy(goals)
    for goal in trial:
        if not goal.get("analytic") and not goal.get("intermediate"):
            goal["request"]["rational"] = bound
    return trial


def execute_plan(goals: list[dict], plan: dict | None = None,
                 max_order: int = 6) -> dict:
    """逐条求解分解计划中的子目标；全部成功后按计划类型合并证明。

    - ``intermediate=true``：含待选有理界占位符，跳过不求解；
    - ``analytic=true``：包络矩解析中间步，按文章包络线非负成立，不交求解核心；
    - ``plan.kind == "chain"``：辅助基本型界按恒等式线性合并（:func:`merge_chain`）；
      其余多子目标按同核积分体重构合并（:func:`merge_plan`）。
    - pair/ratio 共享中间界首遍未全解时，若计划带 ``pair_search`` 候选界，自动换界
      并把幂次上限提升到 ``max(max_order, 12)`` 重试（紧界常数如 ϖ 需更高阶）。
    含占位符、存在未解出子目标或仅一条基本型时，保持逐条返回。
    """
    plan = plan or {}
    is_chain = plan.get("kind") == "chain" and plan.get("chain")

    results, solved_items, skipped = _solve_goals(goals, max_order)

    pair_retry = None
    pair_search = plan.get("pair_search")
    if (not skipped and not _all_solved(results) and pair_search
            and _shared_bound_pair(goals, plan)):
        tried = {g["request"].get("rational") for g in goals
                 if not g.get("analytic") and not g.get("intermediate")}
        escalated = max(max_order, 12)
        for bound in pair_search.get("candidates", []):
            if bound in tried:
                continue
            trial = _rewrite_pair_bound(goals, bound)
            r2, si2, sk2 = _solve_goals(trial, escalated)
            if not sk2 and _all_solved(r2):
                results, solved_items, skipped = r2, si2, sk2
                pair_retry = {
                    "chosen": bound,
                    "order": escalated,
                    "candidates": pair_search.get("candidates", []),
                }
                break
            tried.add(bound)

    # 链级升阶：部分紧界（如 ein_q 下界核 n≈19、高 q 的 ein_q_upper 紧界 n≈16）
    # 在默认低阶找不到恒非负多项式；首遍有失败的具体子目标时，仅对这些失败目标
    # 升阶重试一次（已成功目标不重解），与 pair/ratio 的升阶重试同一思路。
    chain_retry = None
    if is_chain and not skipped and not _all_solved(results):
        escalated = max(max_order, 20)
        failed_idx = [i for i, r in enumerate(results)
                      if not r.get("solved") and not r.get("analytic")]
        if failed_idx:
            retry_goals = [goals[i] for i in failed_idx]
            r2, _si2, sk2 = _solve_goals(retry_goals, escalated)
            if not sk2:
                for j, i in enumerate(failed_idx):
                    results[i] = r2[j]
                    if r2[j].get("solved"):
                        solved_items.append({
                            "result": r2[j]["result"],
                            "request": retry_goals[j]["request"],
                            "weight": retry_goals[j].get("weight") or "1",
                        })
                if _all_solved(results):
                    chain_retry = {"order": escalated,
                                   "retried": len(failed_idx)}

    merged = None
    merge_skip_reason = ""
    if not skipped and len(solved_items) == len(goals) and len(goals) >= 1:
        try:
            if is_chain:
                merged = merge_chain(plan, solved_items, REGISTRY)
            elif len(goals) >= 2:
                # 非初等根式核（如 ϖ 的 √(1−x⁴)）混合求和后符号积分可能卡死，
                # 且跨常数 pair/ratio 靠共享中间界传递，跳过单条积分合并。
                safe, why = merge_safe(solved_items, REGISTRY)
                if safe:
                    merged = merge_plan(solved_items, REGISTRY)
                else:
                    merge_skip_reason = why
        except Exception:
            merged = None

    if merged is not None:
        note = "全部子目标已求解并合并证明。"
    elif merge_skip_reason:
        note = ("全部子目标已逐条求解；" + merge_skip_reason +
                "，pair/ratio 按共享中间有理界传递，不做单条积分合并。")
    else:
        note = "逐条求解子目标；含占位符、未解出子目标或仅一条基本型时不合并证明。"

    if pair_retry is not None and merged is None:
        note += (f" 共享中间界首遍未全解，已换用 c={pair_retry['chosen']} "
                 f"并提升至 order={pair_retry['order']} 重试成功。")
    if chain_retry is not None:
        note += (f" 链上紧界首遍未全解，已对 {chain_retry['retried']} 个失败子目标"
                 f"提升至 order={chain_retry['order']} 重试成功。")

    return {
        "success": True,
        "combined": merged is not None,
        "merged": merged,
        "merge_skipped_reason": merge_skip_reason or None,
        "pair_retry": pair_retry,
        "chain_retry": chain_retry,
        "note": note,
        "results": results,
    }


# function-calling 工具定义（可直接挂到 LLM 的 tools 字段）
TOOL_FUNCTIONS = [
    {
        "type": "function",
        "function": {
            "name": "solve_basic_inequality",
            "description": "调用本地求解核心，为一条基本型常数-有理数不等式生成恒非负定积分证明。",
            "parameters": REQUEST_SCHEMA,
        },
    },
    {
        "type": "function",
        "function": {
            "name": "list_supported_types",
            "description": "列出本地核心当前支持的基本不等式类型。",
            "parameters": {"type": "object", "properties": {}},
        },
    },
    {
        "type": "function",
        "function": {
            "name": "decompose_inequality",
            "description": "识别比值、乘积、双常数比较等复合不等式，给出分解计划：可执行的基本型子目标、所需符号假设与推导链；无法拆分时返回原因。",
            "parameters": DECOMPOSE_SCHEMA,
        },
    },
    {
        "type": "function",
        "function": {
            "name": "execute_plan",
            "description": "按分解计划逐条求解基本型子目标；全部成功后把多条积分证明合并为单条式子，含占位有理界的子目标会被跳过。",
            "parameters": EXECUTE_PLAN_SCHEMA,
        },
    },
]

# 工具名 -> 可调用对象，供编排循环按名分发
TOOL_REGISTRY = {
    "solve_basic_inequality": solve_basic_inequality,
    "list_supported_types": list_supported_types,
    "decompose_inequality": decompose_inequality,
    "execute_plan": execute_plan,
}
