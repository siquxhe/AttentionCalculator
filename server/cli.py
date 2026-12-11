"""本地注意力计算器命令行入口。

示例：
    python server/cli.py --type pi --power 1 --comparison ">" --rational 3
    python server/cli.py --type e --power 1 --comparison "<" --rational 3
"""

from __future__ import annotations

import argparse
import json
import sys

from core.solver import SolverError, solve_request
from specs.registry import REGISTRY


def main() -> int:
    parser = argparse.ArgumentParser(description="本地注意力计算器求解核心")
    parser.add_argument("--type", required=True, help="不等式类型，如 pi / e")
    parser.add_argument("--power", required=True, help="系数或自变量，整数或分数")
    parser.add_argument("--comparison", choices=[">", "<"], required=True)
    parser.add_argument("--rational", required=True, help="右端有理数，整数或分数")
    parser.add_argument("--max-order", type=int, default=6, help="幂次搜索上限")
    args = parser.parse_args()

    try:
        result = solve_request(
            REGISTRY,
            type_name=args.type,
            power=args.power,
            comparison=args.comparison,
            rational=args.rational,
            max_order=args.max_order,
        )
        print(json.dumps(result, ensure_ascii=False, indent=2))
        return 0
    except SolverError as exc:
        print(json.dumps(
            {"success": False, "error": exc.code, "message": exc.message},
            ensure_ascii=False, indent=2,
        ))
        return 1


if __name__ == "__main__":
    sys.exit(main())
