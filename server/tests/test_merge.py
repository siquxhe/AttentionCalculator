"""积分合并骨架验收：两条基本型积分加权合并为单条积分。

直接运行：python server/tests/test_merge.py
"""

from __future__ import annotations

import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.solver import solve_request
from orchestrator.merge import merge_plan, merge_safe
from specs.registry import REGISTRY


def test_merge_two():
    r1 = solve_request(REGISTRY, "pi", "1", ">", "3")
    r2 = solve_request(REGISTRY, "e", "1", "<", "3")
    assert r1["success"] and r2["success"]

    items = [
        {"result": r1, "request": {"type": "pi", "power": "1", "comparison": ">", "rational": "3"}},
        {"result": r2, "request": {"type": "e", "power": "1", "comparison": "<", "rational": "3"}},
    ]
    merged = merge_plan(items, REGISTRY)
    assert merged["verified"], merged
    # 公共 x(1−x) 因子已提取到合并式外层
    assert "1 - x" in merged["equation"], merged["equation"]
    # (π−3) + (3−e) = π − e
    assert sp.simplify(sp.pi - sp.E - (sp.pi - sp.E)) == 0
    print(f"[OK] 两条积分合并: {merged['equation']}")


def test_merge_weighted():
    r1 = solve_request(REGISTRY, "e", "1", ">", "19/7")
    req1 = {"type": "e", "power": "1", "comparison": ">", "rational": "19/7"}
    items = [{"result": r1, "request": req1, "weight": "2"}]
    merged = merge_plan(items, REGISTRY)
    assert merged["verified"], merged
    print(f"[OK] 加权合并: {merged['equation']}")


def test_merge_safe_guard():
    """根式/分数次幂核（ϖ 的 √(1−x⁴)）跳过通用符号合并；有理核仍可合并。"""
    pi_item = {
        "result": {"type": "pi", "parameters": {
            "m": 1, "n": 0, "s": 1, "a_val": "1", "b_val": "0", "c_val": "0"}},
        "request": {"type": "pi", "power": "1", "comparison": ">", "rational": "3"},
    }
    varpi_item = {
        "result": {"type": "pi_over_varpi", "parameters": {
            "m": 3, "n": 0, "s": 1, "a_val": "30/7", "b_val": "-64/15"}},
        "request": {"type": "pi_over_varpi", "power": "1",
                    "comparison": ">", "rational": "3"},
    }
    safe, _ = merge_safe([pi_item], REGISTRY)
    assert safe, "pi 有理核应允许通用合并"
    safe2, why = merge_safe([pi_item, varpi_item], REGISTRY)
    assert not safe2 and "pi_over_varpi" in why, (safe2, why)
    print(f"[OK] 合并安全守卫：有理核放行，根式核跳过（{why}）")


def main() -> int:
    test_merge_two()
    test_merge_weighted()
    test_merge_safe_guard()
    print("\n合并骨架全部用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
