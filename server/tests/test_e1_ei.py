"""E1(q)/Ei(q) 加法链模板验收（原理文章第 43 型剩余部分）。

恒等式（文章 1146/1148 行，Q 为正自变量）：

- E1(q) = Ein(q) − ln q − γ（q>0），系数 (sE,sL,sG)=(+1,−1,−1)，Q=q；
- Ei(q) = −Ein(−q) + ln(−q) + γ（q<0），系数 (−1,+1,+1)，Q=−q。

γ 有理界复用 ``_gamma_plan`` 包络矩（analytic 包络步 + ln(k+1) 子目标），
ln Q 与 Ein 交求解核心出证；merge_chain 的 ``e1``/``ei`` 家族按链内系数
(sE,sL,sG) 与 (类型, power, 比较方向) 线性合并。

注意：E1/Ei 是**链叶子**（e1_q/ei_q），不注册独立 spec、不占 117 类计数
（同 ci_q/arccos_q）。Ein 下界核 ein_q 紧界需高 max_order（n≈19），
execute_plan 对链上失败子目标自动升阶到 20 重试一次。

覆盖：
- 叶子识别（E1/e1/E_1、Ei/ei 负自变量，且不与 Ein 冲突）；
- 定义域 deferred（E1 仅 q>0、Ei 仅 q<0）；
- decompose 结构（e1 上界/下界方向、q=1 省略 ln Q、Ei 负 q 转 Q=−q、右侧翻转）；
- execute_plan 端到端合并出证（6 个方向）+ 默认 order=6 自动升阶；
- merge_chain 同 power 双 ln_q 按比较方向消歧 + 假不等式判 False；
- handle_text 分解阶段；
- mpmath 数值交叉（E1/Ei 与 Ein−ln−γ 恒等式）。

直接运行：python server/tests/test_e1_ei.py
"""

from __future__ import annotations

import pathlib
import sys

import mpmath as mp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from orchestrator.agent import handle_text
from orchestrator.decompose import decompose
from orchestrator.expression import parse_side
from orchestrator.merge import merge_chain
from orchestrator.parser import ParseError, parse_text
from orchestrator.schema import SUPPORTED_TYPES
from orchestrator.tools import execute_plan
from specs.registry import REGISTRY

mp.mp.dps = 40


# ---------- 叶子识别 ----------

def test_leaf_recognition():
    e1_cases = [("E1(1)", "1"), ("e1 2", "2"), ("E_1(1/2)", "1/2"), ("e₁(3)", "3")]
    for text, q in e1_cases:
        leaf = parse_side(text).as_leaf()
        assert leaf is not None and leaf.type_name == "e1_q", (text, leaf)
        assert leaf.arg == q, (text, leaf.arg, q)
    ei_cases = [("Ei(-1)", "-1"), ("ei -2", "-2"), ("Ei(-1/2)", "-1/2")]
    for text, q in ei_cases:
        leaf = parse_side(text).as_leaf()
        assert leaf is not None and leaf.type_name == "ei_q", (text, leaf)
        assert leaf.arg == q, (text, leaf.arg, q)
    # 不与 Ein 冲突（ein 先注册；ei 负向前瞻排除 ein 前缀）
    assert parse_side("Ein(2)").as_leaf().type_name == "ein_q"
    assert parse_side("ein 1").as_leaf().type_name == "ein_q"
    # 链叶子不占类型计数
    assert "e1_q" not in SUPPORTED_TYPES and "ei_q" not in SUPPORTED_TYPES
    print("[OK] E1/Ei 叶子识别（含负自变量）且不与 Ein 冲突、不占计数")


# ---------- 定义域 ----------

def test_domain_deferred():
    for text in ("E1(-1) > 0", "E1(0) > 0"):
        p = decompose(text, REGISTRY)
        assert p.status == "deferred" and "q>0" in p.reason, (text, p.reason)
    for text in ("Ei(1) > 0", "Ei(0) > 0"):
        p = decompose(text, REGISTRY)
        assert p.status == "deferred" and "q<0" in p.reason, (text, p.reason)
    print("[OK] E1 仅 q>0、Ei 仅 q<0，越界诚实 deferred")


def test_parser_does_not_misread_e1_as_e():
    # 回归：E1/Ei 首字母 E/e 不得被基础解析器当成欧拉常数 e（旧弱边界把 E1(1)
    # 误读成 type=e,power=1，导致 handle_text 绕过链分解）。
    for text in ("E1(1) < 1/4", "e1 2 > 1/10", "Ei(-1) > -1/4"):
        try:
            parse_text(text)
        except ParseError:
            continue
        raise AssertionError(f"{text} 应落入 decompose 链而非基本型解析")
    # 真正的 e 常数基本型不受影响
    req = parse_text("e < 3")
    assert req.type == "e" and req.power == "1", req
    print("[OK] 基础解析器不再把 E1/Ei 误判为 e，真 e 基本型正常")


# ---------- decompose 结构 ----------

def _plan(text, family):
    plan = decompose(text, REGISTRY)
    assert plan.kind == "chain" and plan.chain["family"] == family, plan.to_dict()
    return plan


def test_e1_upper_structure_q1():
    # E1(1)<1/4：sE=+1,sL=-1,sG=-1；op< 时 E 走上界核、γ 走下界包络；q=1 省 ln Q
    plan = _plan("E1(1) < 1/4", "e1")
    ch = plan.chain
    assert ch["op"] == "<" and ch["qpos"] == "1"
    assert (ch["sE"], ch["sL"], ch["sG"]) == (1, -1, -1)
    types = [(g.request["type"], g.request.get("power"),
              g.request["comparison"], g.analytic, g.weight)
             for g in plan.sub_goals]
    assert types[0][0] == "gamma" and types[0][3] is True and types[0][4] == "-1"
    assert types[1] == ("ln_q", str(ch["k"] + 1), "<", False, "-1")
    assert types[2] == ("ein_q_upper", "1", "<", False, "1")
    assert not any(t == "ln_q" and p == "1" for t, p, *_ in types), types
    assert "ln 1=0" in ch["relation"]
    print(f"[OK] E1 上界结构（q=1 省 ln Q）：{[t[0] for t in types]}")


def test_e1_lower_structure_q1():
    # E1(1)>1/10：op> 时 E 走下界核 ein_q、γ 走上界包络
    plan = _plan("E1(1) > 1/10", "e1")
    ch = plan.chain
    assert ch["op"] == ">" and ch["envelope"] == "upper"
    types = [(g.request["type"], g.request.get("power"),
              g.request["comparison"], g.analytic)
             for g in plan.sub_goals]
    assert types[0][0] == "gamma" and types[0][3] is True
    assert types[1] == ("ln_q", str(ch["k"] + 1), ">", False)
    assert types[2] == ("ein_q", "1", ">", False)
    print(f"[OK] E1 下界结构（ein_q 下界核 + γ 上界包络）：{[t[0] for t in types]}")


def test_e1_q2_has_ln_q():
    plan = _plan("E1(2) < 1/10", "e1")
    ch = plan.chain
    assert ch["qpos"] == "2"
    powers = [(g.request["type"], g.request.get("power"), g.request["comparison"])
              for g in plan.sub_goals]
    # 包络残差 ln(k+1) 与恒等式 ln 2 两条 ln_q 并存（方向相反）
    assert ("ln_q", "2", ">") in powers, powers   # 恒等式 ln2 下界（sL=-1, op<）
    assert any(t == "ein_q_upper" and p == "2" and c == "<" for t, p, c in powers)
    print(f"[OK] E1 q=2 含恒等式 ln2 子目标：{powers}")


def test_ei_negative_q_maps_to_positive_q():
    # Ei(-1)>-1/4：Q=-q=1，系数 (-1,+1,+1)，E 走上界核（负系数在 op> 需上界）
    plan = _plan("Ei(-1) > -1/4", "ei")
    ch = plan.chain
    assert ch["q"] == "-1" and ch["qpos"] == "1"
    assert (ch["sE"], ch["sL"], ch["sG"]) == (-1, 1, 1)
    types = [(g.request["type"], g.request.get("power"),
              g.request["comparison"], g.weight) for g in plan.sub_goals]
    assert types[-1] == ("ein_q_upper", "1", "<", "-1")
    assert types[0][0] == "gamma" and types[0][3] == "1"
    # Ei(-1)<-1/10：Q=1，op< 时 E 走下界核 ein_q（q=2 的 Ein 下界方向受 γ 包络
    # 余量限制当前选不出界，见盘点文档；下界核结构用 q=1 锁定）
    plan2 = _plan("Ei(-1) < -1/10", "ei")
    assert plan2.chain["qpos"] == "1"
    assert any(g.request["type"] == "ein_q" and g.request["comparison"] == ">"
               for g in plan2.sub_goals)
    print("[OK] Ei 负 q 正确转 Q=-q 且系数/方向翻转")


def test_right_side_flip():
    p1 = _plan("E1(1) < 1/4", "e1")
    p2 = _plan("1/4 > E1(1)", "e1")
    assert p2.chain["op"] == "<"
    assert [g.request["type"] for g in p2.sub_goals] == \
           [g.request["type"] for g in p1.sub_goals]
    p3 = _plan("-1/4 < Ei(-1)", "ei")
    assert p3.chain["op"] == ">"
    print("[OK] 右侧叶子方向翻转一致")


# ---------- 端到端合并出证 ----------

def _run(text, order=20):
    plan = decompose(text, REGISTRY)
    pd = plan.to_dict()
    out = execute_plan(pd["sub_goals"], pd, max_order=order)
    assert out["combined"], out
    assert out["merged"] is not None and out["merged"]["verified"], out
    for r in out["results"]:
        if not r.get("analytic"):
            assert r["solved"], (text, r["request"], r.get("result"))
    return out


def test_chain_end_to_end():
    for text in ("E1(1) < 1/4", "E1(1) > 1/10", "E1(2) < 1/10",
                 "Ei(-1) > -1/4", "Ei(-1) < -1/10", "Ei(-2) > -1/10"):
        out = _run(text)
        assert out["merged"]["family"] in ("e1", "ei")
        print(f"[OK] 端到端 {text} -> {out['merged']['equation']}")


def test_default_order_auto_escalates():
    # 默认 max_order=6 下 ein_q_upper 紧界无解，链级升阶到 20 后应自动出证
    plan = decompose("E1(1) < 1/4", REGISTRY)
    pd = plan.to_dict()
    out = execute_plan(pd["sub_goals"], pd)  # 不传 max_order
    assert out["combined"] and out["merged"]["verified"], out
    assert out["chain_retry"] is not None and out["chain_retry"]["order"] == 20, out
    print(f"[OK] 默认 order=6 自动升阶：{out['chain_retry']}")


# ---------- merge_chain 同 power 消歧 ----------

def test_merge_disambiguation_same_power():
    """qpos=2、k=1 时包络残差 ln(k+1)=ln2 与恒等式 ln Q=ln2 同 power，
    merge 必须按 comparison 区分：包络 ln2 是 '<' 界 B，恒等式 ln2 是 '>' 界 L。"""
    # e1 op "<"：sE=+1,sL=-1,sG=-1；E 上界 4/3，L 下界 2/3，γ 下界包络 R=5/4，
    # B=3/4（ln2 上界），g=R−B=1/2；combo=E−L−g=4/3−2/3−1/2=1/6 ≤ 1/5。
    chain = {"family": "e1", "op": "<", "r": "1/5", "q": "2", "qpos": "2",
             "sE": 1, "sL": -1, "sG": -1, "k": 1, "R": "5/4",
             "target_latex": "E_1(2)"}
    items = [
        {"result": {"type": "gamma"}, "request":
         {"type": "gamma", "power": "1", "comparison": ">", "rational": "0"}},
        {"result": {"type": "ln_q"}, "request":
         {"type": "ln_q", "power": "2", "comparison": "<", "rational": "3/4"}},
        {"result": {"type": "ln_q"}, "request":
         {"type": "ln_q", "power": "2", "comparison": ">", "rational": "2/3"}},
        {"result": {"type": "ein_q_upper"}, "request":
         {"type": "ein_q_upper", "power": "2", "comparison": "<",
          "rational": "4/3"}},
    ]
    merged = merge_chain({"chain": chain}, items, REGISTRY)
    assert merged["verified"] is True, merged
    assert "1/6" in merged["equation"] or "\\frac{1}{6}" in merged["equation"], \
        merged["equation"]

    # 反向：r 抬到 combo 之上，应判 False（不伪造通过）
    merged_bad = merge_chain({"chain": dict(chain, r="1/10")}, items, REGISTRY)
    assert merged_bad["verified"] is False, merged_bad

    # Ei 系数符号：Ei(-1)>-1/4，sE=-1,sL=+1,sG=+1，Q=1 无 ln Q；
    # E 上界 4/5、γ 下界 g=11/20，combo=-E+g=-4/5+11/20=-1/4。
    chain_ei = {"family": "ei", "op": ">", "r": "-1/4", "q": "-1", "qpos": "1",
                "sE": -1, "sL": 1, "sG": 1, "k": 3, "R": "47/24",
                "target_latex": "Ei(-1)"}
    items_ei = [
        {"result": {"type": "gamma"}, "request":
         {"type": "gamma", "power": "1", "comparison": ">", "rational": "0"}},
        {"result": {"type": "ln_q"}, "request":
         {"type": "ln_q", "power": "4", "comparison": "<", "rational": "169/120"}},
        {"result": {"type": "ein_q_upper"}, "request":
         {"type": "ein_q_upper", "power": "1", "comparison": "<",
          "rational": "4/5"}},
    ]
    merged_ei = merge_chain({"chain": chain_ei}, items_ei, REGISTRY)
    assert merged_ei["verified"] is True, merged_ei
    print("[OK] merge_chain 同 power 双 ln_q 消歧、Ei 系数符号正确，假不等式判 False")


# ---------- handle_text ----------

def test_handle_text_decomposition():
    for text, fam in (("E1(1) < 1/4", "e1"), ("Ei(-1) > -1/4", "ei")):
        res = handle_text(text)
        assert res["success"] and res["stage"] == "decomposition", res
        assert res["plan"]["chain"]["family"] == fam
    print("[OK] handle_text 自然语言进入 E1/Ei 链分解")


# ---------- 数值交叉 ----------

def _ein_mp(q):
    return mp.quad(lambda x: (1 - mp.exp(-mp.mpf(str(q)) * x)) / x, [0, 1])


def test_numeric_identity():
    # E1(q)=Ein(q)−ln q−γ；Ei(q)=−Ein(−q)+ln(−q)+γ
    e1_1 = _ein_mp(1) - mp.log(1) - mp.euler
    e1_2 = _ein_mp(2) - mp.log(2) - mp.euler
    assert abs(e1_1 - mp.mpf("0.2193839344")) < mp.mpf("1e-8"), e1_1
    assert abs(e1_2 - mp.mpf("0.04890051071")) < mp.mpf("1e-8"), e1_2
    ei_m1 = -_ein_mp(1) + mp.log(1) + mp.euler
    ei_m2 = -_ein_mp(2) + mp.log(2) + mp.euler
    assert abs(ei_m1 - (-e1_1)) < mp.mpf("1e-20")
    assert abs(ei_m2 - (-e1_2)) < mp.mpf("1e-20")
    assert abs(ei_m1 - mp.mpf("-0.2193839344")) < mp.mpf("1e-8"), ei_m1
    # 测试选例确实落在目标侧
    assert mp.mpf("1/10") < e1_1 < mp.mpf("1/4")
    assert mp.mpf("1/100") < e1_2 < mp.mpf("1/10")
    assert mp.mpf("-1/4") < ei_m1 < mp.mpf("-1/10")
    assert mp.mpf("-1/10") < ei_m2 < mp.mpf("-1/100")
    print(f"[OK] 数值 E1(1)={mp.nstr(e1_1,8)} E1(2)={mp.nstr(e1_2,8)} "
          f"Ei(-1)={mp.nstr(ei_m1,8)} Ei(-2)={mp.nstr(ei_m2,8)}")


def main() -> int:
    test_leaf_recognition()
    test_domain_deferred()
    test_parser_does_not_misread_e1_as_e()
    test_e1_upper_structure_q1()
    test_e1_lower_structure_q1()
    test_e1_q2_has_ln_q()
    test_ei_negative_q_maps_to_positive_q()
    test_right_side_flip()
    test_chain_end_to_end()
    test_default_order_auto_escalates()
    test_merge_disambiguation_same_power()
    test_handle_text_decomposition()
    test_numeric_identity()
    print("\nE1/Ei 加法链用例全部通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
