"""Ci(q) 余弦积分加法链模板验收（原理文章第 42 型，q>0）。

Ci(q) = γ + ln q − Cin(q)（文章 1128 行）。γ 有理界复用 ``_gamma_plan`` 的
包络矩（analytic 包络步 + ln(k+1) 子目标），ln q 与 Cin 交求解核心出证，
merge_chain 的 ``ci`` 家族按 (类型, power, 比较方向) 取界并线性合并。

注意：Ci 是**链叶子**（ci_q），不注册独立 spec、不占 117 类计数（同
arccos_q/ln_pi）；中文“余弦积分”已被 Cin 占用，Ci 只认拉丁 Ci/ci。

覆盖：
- 叶子识别（Ci/ci，且不与 Cin/sin 冲突）；
- decompose 结构（下界 4 目标 / 上界 4 目标 / q=1 省略 ln q / 右侧翻转）；
- execute_plan 端到端合并出证（Ci(2)>2/5、Ci(2)<1/2、Ci(1)>1/4）；
- merge_chain 对两条同 power ln_q 的 power+comparison 消歧；
- handle_text 分解阶段；
- mpmath 数值（Ci(2)≈0.42298、Ci(1)≈0.33740）。

直接运行：python server/tests/test_ci.py
"""

from __future__ import annotations

import pathlib
import sys

import mpmath as mp
import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from orchestrator.agent import handle_text
from orchestrator.decompose import decompose
from orchestrator.expression import parse_side
from orchestrator.merge import merge_chain
from orchestrator.tools import execute_plan
from specs.registry import REGISTRY

mp.mp.dps = 40


# ---------- 叶子识别 ----------

def test_leaf_recognition():
    cases = [
        ("Ci(2)", "2"), ("ci 2", "2"), ("Ci(1/2)", "1/2"), ("Ci(1)", "1"),
    ]
    for text, q in cases:
        leaf = parse_side(text).as_leaf()
        assert leaf is not None and leaf.type_name == "ci_q", (text, leaf)
        assert leaf.arg == q, (text, leaf.arg, q)
    # 不与 Cin / sin 冲突（Cin 先注册截获；ci 负向前瞻排除 cin 前缀）
    assert parse_side("Cin(2)").as_leaf().type_name == "cin_q"
    assert parse_side("cin 2").as_leaf().type_name == "cin_q"
    assert parse_side("sin(2)").as_leaf().type_name == "sin_q"
    print("[OK] Ci 叶子识别（Ci/ci）且不与 Cin/sin 冲突")


# ---------- decompose 结构 ----------

def _goals(text):
    plan = decompose(text, REGISTRY)
    assert plan.kind == "chain" and plan.chain["family"] == "ci", plan.to_dict()
    return plan


def test_decompose_lower_structure():
    plan = _goals("Ci(2) > 2/5")
    ch = plan.chain
    assert ch["op"] == ">" and ch["q"] == "2" and ch["envelope"] == "lower"
    k = ch["k"]
    types = [(g.request["type"], g.request.get("power"),
              g.request["comparison"], g.analytic, g.weight)
             for g in plan.sub_goals]
    # gamma 包络解析步 + ln(k+1) 上界 + ln 2 下界 + Cin(2) 上界
    assert types[0][0] == "gamma" and types[0][3] is True
    assert types[1] == ("ln_q", str(k + 1), "<", False, "1")
    assert types[2] == ("ln_q", "2", ">", False, "1")
    assert types[3] == ("cin_q_upper", "2", "<", False, "-1")
    for g in plan.sub_goals:
        assert g.request["rational"] not in ("", None)
    print(f"[OK] 下界结构：k={k}，{[t[0] for t in types]}，"
          f"relation={ch['relation']}")


def test_decompose_upper_structure():
    plan = _goals("Ci(2) < 1/2")
    ch = plan.chain
    assert ch["op"] == "<" and ch["envelope"] == "upper"
    k = ch["k"]
    types = [(g.request["type"], g.request.get("power"),
              g.request["comparison"], g.analytic, g.weight)
             for g in plan.sub_goals]
    assert types[0][0] == "gamma" and types[0][3] is True
    assert types[1] == ("ln_q", str(k + 1), ">", False, "1")
    assert types[2] == ("ln_q", "2", "<", False, "1")
    assert types[3] == ("cin_q", "2", ">", False, "-1")
    print(f"[OK] 上界结构：k={k}，{[t[0] for t in types]}，"
          f"relation={ch['relation']}")


def test_decompose_q1_omits_ln_q():
    # q=1 时 ln1=0 恒等：不发 ln_q power=1 子目标，只剩包络 ln(k+1) 与 Cin
    plan = _goals("Ci(1) > 1/4")
    powers = [(g.request["type"], g.request.get("power"))
              for g in plan.sub_goals]
    assert ("ln_q", "1") not in powers, powers
    assert any(t == "cin_q_upper" and p == "1" for t, p in powers), powers
    assert any(t == "gamma" for t, _ in powers)
    assert "ln 1=0" in plan.chain["relation"], plan.chain["relation"]
    print(f"[OK] q=1 省略 ln q 子目标：{powers}")


def test_right_side_flip():
    # 2/5 < Ci(2) 等价 Ci(2) > 2/5（方向翻转后结构一致）
    p1 = _goals("Ci(2) > 2/5")
    p2 = _goals("2/5 < Ci(2)")
    assert p2.chain["op"] == ">"
    assert [g.request["type"] for g in p2.sub_goals] == \
           [g.request["type"] for g in p1.sub_goals]
    print("[OK] 右侧叶子方向翻转一致")


# ---------- 端到端合并出证 ----------

def _run(text):
    plan = decompose(text, REGISTRY)
    pd = plan.to_dict()
    out = execute_plan(pd["sub_goals"], pd, max_order=12)
    assert out["combined"], out
    assert out["merged"] is not None and out["merged"]["verified"], out
    # 每个非 analytic 子目标都已求解
    for r in out["results"]:
        if not r.get("analytic"):
            assert r["solved"], (text, r["request"], r.get("result"))
    return out


def test_chain_end_to_end():
    for text in ("Ci(2) > 2/5", "Ci(2) < 1/2", "Ci(1) > 1/4"):
        out = _run(text)
        assert out["merged"]["family"] == "ci"
        print(f"[OK] 端到端 {text} -> {out['merged']['equation']}")


# ---------- merge_chain 同 power 消歧 ----------

def test_merge_disambiguation_same_power():
    """q=2、k=1 时包络残差 ln(k+1)=ln2 与恒等式 ln q=ln2 同 power，
    merge 必须按 comparison 区分：包络 ln2 是 '<' 界 B，恒等式 ln2 是 '>' 界 L。"""
    # R=5/4（k=1 下界包络常数），B=1/2（ln2 上界），L=1/3（ln2 下界），C=1/4
    chain = {"family": "ci", "op": ">", "r": "2/5", "q": "2", "k": 1,
             "R": "5/4", "target_latex": "Ci(2)"}
    items = [
        {"result": {"type": "gamma"}, "request":
         {"type": "gamma", "power": "1", "comparison": ">", "rational": "0"}},
        {"result": {"type": "ln_q"}, "request":
         {"type": "ln_q", "power": "2", "comparison": "<", "rational": "1/2"}},
        {"result": {"type": "ln_q"}, "request":
         {"type": "ln_q", "power": "2", "comparison": ">", "rational": "1/3"}},
        {"result": {"type": "cin_q_upper"}, "request":
         {"type": "cin_q_upper", "power": "2", "comparison": "<",
          "rational": "1/4"}},
    ]
    merged = merge_chain({"chain": chain}, items, REGISTRY)
    # g=R−B=3/4；combo=g+L−C=3/4+1/3−1/4=5/6 ≥ 2/5
    assert merged["verified"] is True, merged
    assert "5/6" in merged["equation"] or "\\frac{5}{6}" in merged["equation"], \
        merged["equation"]

    # 反向：把目标 r 抬到 combo 之上，应判 False（不伪造通过）
    chain_bad = dict(chain, r="9/10")
    merged_bad = merge_chain({"chain": chain_bad}, items, REGISTRY)
    assert merged_bad["verified"] is False, merged_bad
    print("[OK] merge_chain 同 power 双 ln_q 按比较方向消歧，且假不等式判 False")


# ---------- handle_text 分解阶段 ----------

def test_handle_text_decomposition():
    res = handle_text("Ci(2) > 2/5")
    assert res["success"] and res["stage"] == "decomposition", res
    assert res["plan"]["chain"]["family"] == "ci"
    print("[OK] handle_text 自然语言进入 Ci 链分解")


# ---------- 数值 ----------

def test_numeric_ci_values():
    def cin_mp(q):
        return mp.quad(lambda x: (1 - mp.cos(mp.mpf(str(q)) * x)) / x, [0, 1])

    for q, expect in ((2, "0.42298"), (1, "0.33740")):
        ci = mp.euler + mp.log(q) - cin_mp(q)
        assert abs(ci - mp.mpf(expect)) < mp.mpf("1e-4"), (q, ci)
    # 文章选例确实落在 Ci(2) 两侧
    ci2 = mp.euler + mp.log(2) - cin_mp(2)
    assert mp.mpf("2/5") < ci2 < mp.mpf("1/2")
    print(f"[OK] 数值 Ci(2)={mp.nstr(ci2, 8)}（2/5<Ci(2)<1/2）")


def main() -> int:
    test_leaf_recognition()
    test_decompose_lower_structure()
    test_decompose_upper_structure()
    test_decompose_q1_omits_ln_q()
    test_right_side_flip()
    test_chain_end_to_end()
    test_merge_disambiguation_same_power()
    test_handle_text_decomposition()
    test_numeric_ci_values()
    print("\nCi 加法链用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
