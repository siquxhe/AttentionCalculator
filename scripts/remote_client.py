#!/usr/bin/env python3
"""
本地注意力计算器兼容客户端（原 scripts/remote_client.py 已从线上瘦客户端迁移）。

历史：本文件最初是调用托管服务 zhuyidao.net 的 HTTP 瘦客户端（旧 29 类词表）。
2026-12-12 起改为**进程内调用仓库本地 ``server/`` 109 类求解核心**，不再发起任何
网络请求，也不依赖线上服务；旧的 urllib / ``/calculate`` / ``/get_integral_image``
/ ``--base-url`` 代码已删除。

兼容旧调用：
- 109 个规范键（见 ``server/orchestrator/schema.py::SUPPORTED_TYPES``）原样透传；
- 旧 29 类词表中 4 个非规范名在此归一化到本地路径：
  * ``varpi``        复用 parser 的 ϖ 归一化：``c·ϖ ? r`` 先归约为 ``ϖ ? r/c``
                     （c>0），``>`` 走 lemniscate，``<`` 自动改发 pi_over_varpi
                     双基准上界核（如 ``--power 2 --comparison < --rational 6``
                     即 2ϖ<6 ⇔ ϖ<3）；
  * ``sin_q_degree`` 归约为 ``sin_pi_q``，q = 度数 / 180（30° -> 1/6）；
  * ``cos_q_degree`` 归约为 ``cos_pi_q``，q = 度数 / 180（40° -> 2/9）；
  * ``gauss``        复合比值 G = ϖ/π，走 decompose + execute_plan 逐条出证；
- 其余 25 个旧名与本地规范键同名，直接求解。

输出沿用旧客户端的 ``$$...$$`` 数学块。核心内部已做“方向反了”的翻转重试，
成功结果带 ``reversed`` / ``note``，本脚本不再在客户端二次翻转。
"""

from __future__ import annotations

import argparse
import json
import pathlib
import sys
from fractions import Fraction

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent / "server"
sys.path.insert(0, str(SERVER_DIR))

from core.solver import SolverError, solve_request  # noqa: E402
from specs.registry import REGISTRY  # noqa: E402
from orchestrator.decompose import decompose  # noqa: E402
from orchestrator.parser import ParseError, parse_text  # noqa: E402
from orchestrator.tools import execute_plan  # noqa: E402


# 旧角度制类型 -> 本地 sin(πq)/cos(πq) 规范键
_DEGREE_TYPES = {
    "sin_q_degree": "sin_pi_q",
    "cos_q_degree": "cos_pi_q",
}


def as_math_block(equation: str) -> str:
    equation = equation.strip()
    if equation.startswith("$$") or equation.startswith("\\["):
        return equation
    return f"$$\n{equation}\n$$"


def _solve_basic(type_name, power, comparison, rational, power2, max_order):
    return solve_request(
        REGISTRY,
        type_name=type_name,
        power=str(power),
        comparison=comparison,
        rational=str(rational),
        max_order=max_order,
        power2=power2,
    )


def _solve_varpi(power, comparison, rational, max_order):
    # 复用 parser.parse_text 的 ϖ 别名、系数归一化与上界翻转规则，保证与
    # agent --text 同口径：c·ϖ ? r ⇔ ϖ ? r/c（c>0），上界自动改发 pi_over_varpi。
    req = parse_text(f"{power} varpi {comparison} {rational}")
    d = req.to_dict()
    return _solve_basic(d["type"], d["power"], d["comparison"], d["rational"],
                        None, max_order)


def _solve_degree(type_name, power, comparison, rational, max_order):
    try:
        degree = Fraction(str(power))
    except (ValueError, ZeroDivisionError):
        raise SolverError("bad_argument", f"角度制度数非法: {power!r}")
    q = degree / 180
    target = _DEGREE_TYPES[type_name]
    return _solve_basic(target, str(q), comparison, rational, None, max_order)


def _solve_gauss(power, comparison, rational, max_order):
    # G = ϖ/π 复合比值：decompose 拆 pair，execute_plan 逐条求解并尝试合并。
    if str(power) in ("1", "1/1"):
        text = f"G {comparison} {rational}"
    else:
        text = f"{power} G {comparison} {rational}"
    plan = decompose(text, REGISTRY)
    pd = plan.to_dict()
    if plan.status == "basic" and plan.sub_goals:
        req = plan.sub_goals[0].request
        result = _solve_basic(req["type"], req["power"], req["comparison"],
                              req["rational"], req.get("power2"), max_order)
        return {"kind": "basic", "result": result}
    if plan.status != "decomposed":
        return {"kind": "deferred", "plan": pd}
    out = execute_plan(pd.get("sub_goals", []), pd, max_order=max_order)
    return {"kind": "plan", "result": out}


def render_result(payload) -> tuple[str, int]:
    """把本地结果渲染成 stdout 文本，返回 (text, exit_code)。"""
    if isinstance(payload, dict) and payload.get("kind") in (
        "plan", "basic", "deferred"
    ):
        kind = payload["kind"]
        if kind == "deferred":
            plan = payload["plan"]
            return (json.dumps(
                {
                    "success": False,
                    "error": "needs_decomposition",
                    "message": plan.get("reason", "该复合形式超出自动分解骨架范围"),
                    "plan": plan,
                },
                ensure_ascii=False, indent=2,
            ), 1)

        if kind == "basic":
            res = payload["result"]
            if not res.get("success"):
                return json.dumps(res, ensure_ascii=False, indent=2), 1
            note = res.get("note")
            body = (note + "\n" if note else "") + as_math_block(res["equation"])
            return body, 0

        out = payload["result"]
        lines: list[str] = []
        merged = out.get("merged")
        if merged and merged.get("equation"):
            if merged.get("note"):
                lines.append(merged["note"])
            lines.append(as_math_block(merged["equation"]))
        else:
            for item in out.get("results", []):
                res = item.get("result") or {}
                req = item.get("request", {})
                if item.get("solved") and res.get("equation"):
                    lines.append(as_math_block(res["equation"]))
                elif not item.get("solved"):
                    lines.append(
                        f"（子目标 {req.get('type')} {req.get('power')} "
                        f"{req.get('comparison')} {req.get('rational')} 未出证："
                        f"{res.get('error')} {res.get('message', '')}）"
                    )
            if out.get("note"):
                lines.append(out["note"])
        all_solved = bool(out.get("results")) and all(
            it.get("solved") for it in out["results"]
        )
        return "\n".join(lines), (0 if all_solved else 1)

    # 单条基本型
    if not payload.get("success"):
        return json.dumps(payload, ensure_ascii=False, indent=2), 1
    note = payload.get("note")
    text = (note + "\n" if note else "") + as_math_block(payload["equation"])
    return text, 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "本地注意力计算器兼容客户端：进程内调用 server/ 109 类求解核心，"
            "支持全部规范键与旧 29 类词表别名（varpi / gauss / 角度制）。"
        ),
        epilog="""\
示例:
  python scripts/remote_client.py --type pi --power 1 --comparison ">" --rational 3
  python scripts/remote_client.py --type varpi --power 1 --comparison "<" --rational 3
  python scripts/remote_client.py --type varpi --power 2 --comparison "<" --rational 6   # 2ϖ<6 ⇔ ϖ<3
  python scripts/remote_client.py --type sin_q_degree --power 30 --comparison "<" --rational 1
  python scripts/remote_client.py --type gauss --power 1 --comparison "<" --rational 1
  python scripts/remote_client.py --type arsinh_q --power 3/2 --comparison ">" --rational 4/5
说明:
  本脚本已不再访问 zhuyidao.net；旧 29 类到本地 109 类的映射见 references/API.md 附录 A。
  双参数类型可用 --power2；--max-order 调整幂次搜索上限（默认 6）。""",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--type", required=True,
                        help="109 规范键或旧 29 类别名")
    parser.add_argument("--power", required=True,
                        help="系数 / 自变量 / 角度制度数")
    parser.add_argument("--comparison", choices=[">", "<"], required=True)
    parser.add_argument("--rational", required=True,
                        help="右端有理数，整数或分数")
    parser.add_argument("--power2", default=None,
                        help="双参数类型第二自变量（可选）")
    parser.add_argument("--max-order", type=int, default=6,
                        help="幂次搜索上限（默认 6）")
    args = parser.parse_args(argv)

    try:
        t = args.type
        if t == "gauss":
            payload = _solve_gauss(args.power, args.comparison,
                                   args.rational, args.max_order)
        elif t in _DEGREE_TYPES:
            payload = _solve_degree(t, args.power, args.comparison,
                                    args.rational, args.max_order)
        elif t == "varpi":
            payload = _solve_varpi(args.power, args.comparison,
                                   args.rational, args.max_order)
        elif t in REGISTRY:
            payload = _solve_basic(t, args.power, args.comparison,
                                   args.rational, args.power2, args.max_order)
        else:
            raise SolverError(
                "unsupported_type",
                f"不支持的类型: {t}（既不是本地 109 规范键，也不是旧 29 类别名）",
            )
        text, code = render_result(payload)
        print(text)
        return code
    except ParseError as exc:
        print(json.dumps({"success": False, "error": exc.code,
                          "message": exc.message}, ensure_ascii=False, indent=2))
        return 1
    except SolverError as exc:
        print(json.dumps({"success": False, "error": exc.code,
                          "message": exc.message}, ensure_ascii=False, indent=2))
        return 1
    except ValueError as exc:
        print(json.dumps({"success": False, "error": "bad_argument",
                          "message": str(exc)}, ensure_ascii=False, indent=2))
        return 1
    except Exception as exc:  # 防御：不伪造证明，明确报错
        print(json.dumps({"success": False, "error": "internal_error",
                          "message": f"{type(exc).__name__}: {exc}"},
                         ensure_ascii=False, indent=2))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
