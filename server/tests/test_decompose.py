"""复合不等式分解骨架验收：基本型直通、成对/比值/乘积拆分、递延分类。

直接运行：python server/tests/test_decompose.py
"""

from __future__ import annotations

import pathlib
import sys

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from orchestrator.agent import dispatch_tool, handle_text
from orchestrator.decompose import decompose
from orchestrator.expression import parse_side
from specs.registry import REGISTRY


def test_basic_passthrough():
    cases = [
        ("ln 3 < 10/9", "ln_q", "3", "<", "10/9"),
        ("e^{10/9} > 3", "e_q", "10/9", ">", "3"),
        ("证明 π > 3", "pi", "1", ">", "3"),
        ("sin(3/5) > 1/3", "sin_q", "3/5", ">", "1/3"),
    ]
    for text, t, p, cmp_, r in cases:
        plan = decompose(text)
        assert plan.status == "basic" and plan.kind == "basic", text
        goal = plan.sub_goals[0].request
        assert (goal["type"], goal["power"], goal["comparison"], goal["rational"]) == (t, p, cmp_, r), text
    print("[OK] 基本型直通分解")


def test_special_constant_routing():
    cases = [
        ("ζ(3) > 119/99", "zeta3", "1", ">", "119/99"),
        ("ζ3 > 119/99", "zeta3", "1", ">", "119/99"),
        ("ζ(5) > 1", "zeta5", "1", ">", "1"),
        ("ζ5 > 1", "zeta5", "1", ">", "1"),
        ("zeta(5) > 1", "zeta5", "1", ">", "1"),
        ("ζ(7) > 1", "zeta7", "1", ">", "1"),
        ("ζ7 > 1", "zeta7", "1", ">", "1"),
        ("ζ(13) > 1", "zeta13", "1", ">", "1"),
        ("C < 109/119", "catalan", "1", "<", "109/119"),
        ("catalan < 109/119", "catalan", "1", "<", "109/119"),
        ("π³ > 31", "pi_n", "3", ">", "31"),
        ("π^4 < 98", "pi_n", "4", "<", "98"),
    ]
    for text, t, p, op, r in cases:
        plan = decompose(text)
        assert plan.status == "basic" and plan.kind == "basic", text
        g = plan.sub_goals[0].request
        assert (g["type"], g["power"], g["comparison"], g["rational"]) == (t, p, op, r), text
    print("[OK] 特殊常数自由文本路由")


def test_psi13_chain_routing():
    plan = decompose("ψ'(1/3) < 21/2", REGISTRY)
    assert plan.status == "decomposed" and plan.kind == "chain", plan
    assert plan.chain["family"] == "psi13"
    g_pi, g_psi = plan.sub_goals
    assert g_pi.request == {"type": "pi_n", "power": "2", "comparison": "<",
                            "rational": "21/2"}
    assert g_psi.request["type"] == "psi13"
    assert g_psi.request["comparison"] == ">"
    assert g_psi.request["rational"] == "21/4"
    assert g_psi.request["target"]["main"] == "-1"
    # 下界镜像：ψ′(1/3) > 59/6，π² 下界 + 三向子目标两段相加
    plan2 = decompose("ψ'(1/3) > 59/6", REGISTRY)
    assert plan2.status == "decomposed" and plan2.kind == "chain", plan2
    g_pi2, g_psi2 = plan2.sub_goals
    assert g_pi2.request == {"type": "pi_n", "power": "2", "comparison": ">",
                             "rational": "59/6"}
    assert g_psi2.request["comparison"] == ">"
    assert g_psi2.request["rational"] == "59/12"
    assert g_psi2.request["target"]["main"] == "1"
    print("[OK] ψ′(1/3) π² 链式自由文本路由")


def test_psi12_chain_routing():
    plan = decompose("ψ'(1/2) < 5", REGISTRY)
    assert plan.status == "decomposed" and plan.kind == "chain", plan
    assert plan.chain["family"] == "psi12"
    g_pi = plan.sub_goals[0]
    assert g_pi.request == {"type": "pi_n", "power": "2", "comparison": "<",
                           "rational": "10"}
    plan2 = decompose("ψ'(1/2) > 4", REGISTRY)
    g2 = plan2.sub_goals[0]
    assert g2.request == {"type": "pi_n", "power": "2", "comparison": ">",
                          "rational": "8"}
    print("[OK] ψ′(1/2)=π²/2 链式自由文本路由")


def test_pair():
    plan = decompose("π > e")
    assert plan.status == "decomposed" and plan.kind == "pair"
    assert len(plan.sub_goals) == 2
    g0, g1 = plan.sub_goals
    assert g0.intermediate and g1.intermediate
    assert g0.request == {"type": "pi", "power": "1", "comparison": ">", "rational": "c"}
    assert g1.request == {"type": "e", "power": "1", "comparison": "<", "rational": "c"}
    assert "中间有理数" in plan.inference
    print("[OK] 双常数成对拆分")


def test_ratio():
    plan = decompose("e/π < 79/91")
    assert plan.status == "decomposed" and plan.kind == "ratio"
    assert any("π > 0" in a for a in plan.assumptions)
    g0, g1 = plan.sub_goals
    assert g0.request == {"type": "e", "power": "1", "comparison": "<", "rational": "c"}
    assert g1.request["type"] == "pi"
    assert g1.request["power"] == "79/91"
    assert g1.request["comparison"] == ">"
    assert g1.request["rational"] == "c"
    print("[OK] 比值交叉相乘后拆分")


def test_product():
    plan = decompose("π·e > 22")
    assert plan.status == "decomposed" and plan.kind == "product"
    assert len(plan.assumptions) >= 2
    g0, g1 = plan.sub_goals
    # 右端 22 被 Stern–Brocot 拆成 p1·p2=22 的两个有理界并自动回填
    from fractions import Fraction
    p1 = Fraction(g0.request["rational"])
    p2 = Fraction(g1.request["rational"])
    assert p1 * p2 == 22
    assert not g0.intermediate and not g1.intermediate
    assert "f1·f2" in plan.inference or "乘积" in plan.inference
    print("[OK] 乘积按有理界拆分并自动回填")


def test_pair_auto_fill():
    from specs.registry import REGISTRY
    plan = decompose("π > e", REGISTRY)
    g0, g1 = plan.sub_goals
    assert not g0.intermediate and not g1.intermediate
    assert g0.request["rational"] == g1.request["rational"]
    print("[OK] 成对不等式自动回填中间有理界")


def test_power_transform():
    plan = decompose("π^e > 22")
    assert plan.status == "deferred" and plan.kind == "deferred"
    assert len(plan.children) == 2
    assert plan.transform == "log: B·ln A ? ln r"
    assert "对数" in plan.reason


def test_right_side_composite_routed():
    # 右端乘积/比值：翻转不等号后复用左端乘积/比值计划，不再递延
    p1 = decompose("22 > π·e")
    assert p1.status == "decomposed" and p1.kind == "product"
    assert {g.request["type"] for g in p1.sub_goals} == {"pi", "e"}
    p2 = decompose("1 < e/π")
    assert p2.status == "decomposed" and p2.kind == "ratio"
    assert {g.request["type"] for g in p2.sub_goals} == {"e", "pi"}


def test_nested_composite_children():
    plan = decompose("(π·e)/22 > 1", REGISTRY)
    assert plan.status == "deferred" and plan.kind == "deferred"
    assert len(plan.children) >= 1


def test_product_context_promotion():
    plan = decompose("π·(e/3) > 2", REGISTRY)
    assert plan.promoted and len(plan.sub_goals) == 1
    assert plan.sub_goals[0].request["type"] == "pi"


def test_ratio_context_promotion():
    plan = decompose("(π·e)/22 > 1", REGISTRY)
    assert plan.promoted and len(plan.sub_goals) == 2
    types = {g.request["type"] for g in plan.sub_goals}
    assert types == {"pi", "e"}


def test_three_factor_promotion():
    # 三因子乘积：嵌套子计划递归提升全部基本型叶子目标
    plan = decompose("(π·e)·sin(3/5) > 22", REGISTRY)
    assert plan.promoted
    types = {g.request["type"] for g in plan.sub_goals}
    assert types == {"pi", "e", "sin_q"}
    print("[OK] 三因子乘积递归提升子目标")


def test_nested_product_not_misread_as_ratio():
    # 因子自变量含分数（如 sin(3/5)）时，外层乘积不得被斜杠误判为比值
    from orchestrator.expression import parse_side
    side = parse_side("(π·e)·sin(3/5)")
    assert side.op == "product"
    print("[OK] 嵌套乘积括号配对解析正确")


def test_product_three_factors():
    # 三因子乘积：拆成三个有理界，界的乘积等于右端 22
    from fractions import Fraction
    plan = decompose("π·e·sin(3/5) > 22", REGISTRY)
    assert plan.status == "decomposed" and plan.kind == "product"
    types = {g.request["type"] for g in plan.sub_goals}
    assert types == {"pi", "e", "sin_q"}
    prod = Fraction(1)
    for g in plan.sub_goals:
        prod *= Fraction(g.request["rational"])
    assert prod == 22
    print("[OK] 三因子乘积多界拆分")


def test_func_coefficient_normalized():
    # 2·sin(3/5) > 1 ⟺ sin(3/5) > 1/2，系数归约到有理界一侧
    plan = decompose("2sin(3/5) > 1")
    goal = plan.sub_goals[0].request
    assert goal["type"] == "sin_q" and goal["power"] == "3/5"
    assert goal["comparison"] == ">" and goal["rational"] == "1/2"
    print("[OK] 函数正系数归约到有理界")


def test_negative_coefficient_flips():
    # −2·sin(3/5) > −2 ⟺ sin(3/5) < 1，负系数翻转不等号
    plan = decompose("-2sin(3/5) > -2")
    goal = plan.sub_goals[0].request
    assert goal["comparison"] == "<" and goal["rational"] == "1"
    print("[OK] 函数负系数翻转不等号")


def test_product_vs_leaf():
    # 乘积对基本叶子：取中间有理数 c，叶子侧 π > c，乘积侧 sin·e < c 再按因子界拆分
    from fractions import Fraction
    plan = decompose("π > sin(3/5)·e", REGISTRY)
    assert plan.status == "decomposed" and plan.kind == "product"
    goals = {g.request["type"]: g.request for g in plan.sub_goals}
    assert goals["pi"]["comparison"] == ">"
    assert goals["sin_q"]["comparison"] == "<"
    assert goals["e"]["comparison"] == "<"
    c = Fraction(goals["pi"]["rational"])
    prod = Fraction(goals["sin_q"]["rational"]) * Fraction(goals["e"]["rational"])
    assert prod == c
    print("[OK] 乘积对叶子成对放缩")


def test_product_vs_leaf_reverse():
    # 反向：乘积 > 叶子，叶子侧 π < c，乘积侧因子 > 界
    plan = decompose("sin(3/5)·e > π", REGISTRY)
    assert plan.status == "decomposed" and plan.kind == "product"
    goals = {g.request["type"]: g.request for g in plan.sub_goals}
    assert goals["pi"]["comparison"] == "<"
    assert goals["sin_q"]["comparison"] == ">"
    assert goals["e"]["comparison"] == ">"
    print("[OK] 乘积对叶子反向放缩")


def test_product_rational_coefficient_reduced():
    # 3·sin(3/5) > 1 ⟺ sin(3/5) > 1/3：有理系数因子归约到界一侧
    plan = decompose("3·sin(3/5) > 1", REGISTRY)
    g = plan.sub_goals[0].request
    assert g["type"] == "sin_q" and g["power"] == "3/5"
    assert g["comparison"] == ">" and g["rational"] == "1/3"
    # 双因子带有理系数：界之积等于归约后的右端 2/3
    from fractions import Fraction
    plan2 = decompose("3·sin(3/5)·e > 2", REGISTRY)
    prod = Fraction(1)
    for gl in plan2.sub_goals:
        prod *= Fraction(gl.request["rational"])
    assert prod == Fraction(2, 3)
    print("[OK] 乘积有理系数因子归约到界")


def test_difference_composite_promotion():
    # (π·e) − 1 > 2 ⟺ π·e > 3：两侧常数合并后递归拆分并提升子目标
    from fractions import Fraction
    plan = decompose("π·e - 1 > 2", REGISTRY)
    assert plan.promoted and len(plan.sub_goals) == 2
    rs = [g.request["rational"] for g in plan.sub_goals]
    assert Fraction(rs[0]) * Fraction(rs[1]) == 3
    # 另一侧为非有理数复合结构：仍递延，不强行生成基本型
    p2 = decompose("e - 1 > π", REGISTRY)
    assert p2.status == "deferred"
    print("[OK] 差式复合侧常数合并并提升子目标")


def test_func_ratio_unit_cross_multiply():
    # 两个自变量型函数比值、右端为 1：交叉相乘后走成对放缩，不再递延
    plan = decompose("tan(1/2)/cos(3/5) < 1", REGISTRY)
    assert plan.status == "decomposed" and plan.kind == "ratio"
    types = {g.request["type"] for g in plan.sub_goals}
    assert types == {"tan_q", "cos_q"}
    # 右端非 1：函数带系数比较仍递延
    p2 = decompose("tan(1/2)/cos(3/5) < 2", REGISTRY)
    assert p2.status == "deferred"
    print("[OK] 函数比值右端 1 交叉相乘成对")


def test_composite_ratio_promotion_no_dup():
    # 复合比值交叉相乘后递归提升，子目标不得重复
    plan = decompose("(π/e)/sin(3/5) > 1", REGISTRY)
    types = [g.request["type"] for g in plan.sub_goals]
    assert len(types) == len(set(types))
    assert set(types) == {"pi", "e", "sin_q"}
    print("[OK] 复合比值递归提升无重复")


def test_unknown_leaf_reason():
    plan = decompose("χ > 1")
    assert plan.status == "deferred" and "χ" in plan.reason
    plan_paren = decompose("ln(θ) > 1")
    assert plan_paren.status == "deferred" and "未识别" in plan_paren.reason


def test_deferred():
    for text in ["π^e > 22", "π·cos 1 < e - 1"]:
        plan = decompose(text)
        assert plan.status == "deferred" and plan.kind == "deferred", text
        assert plan.reason
    print("[OK] 超骨架范围递延并给出原因")


def test_tools():
    res = dispatch_tool("decompose_inequality", {"expression": "π > e"})
    assert res["kind"] == "pair" and len(res["sub_goals"]) == 2

    plan = decompose("π > e")
    exec_res = dispatch_tool("execute_plan", {"goals": plan.to_dict()["sub_goals"]})
    assert exec_res["combined"] is False
    assert exec_res["results"][0]["solved"] is False  # 占位中间值被跳过
    # 换一条可直接求解的基本型子目标
    basic = decompose("π > 3")
    exec_res2 = dispatch_tool("execute_plan", {"goals": basic.to_dict()["sub_goals"]})
    assert exec_res2["results"][0]["solved"] is True
    print("[OK] 分解与计划执行工具分发")


def test_difference_and_nesting():
    # 差式另一侧为有理数：整理为基本型
    p = decompose("e - 1 > 2")
    assert p.status == "basic"
    # 差式另一侧为复合结构：递延
    p = decompose("e - 1 > π·cos 1")
    assert p.status == "deferred"
    # 幂次嵌套：给出取对数变换提示
    p = decompose("π^e > 22")
    assert p.status == "deferred" and "对数" in p.reason
    # 对数套非常数自变量：递延
    p = decompose("ln(θ) > 1")
    assert p.status == "deferred"
    print("[OK] 差式与嵌套分支")


def test_handle_text_integration():
    res = handle_text("e/π < 79/91")
    assert res["success"] and res["stage"] == "decomposition"
    assert res["plan"]["kind"] == "ratio"

    res2 = handle_text("π^e > 22")
    assert not res2["success"] and res2["error"] == "needs_decomposition"
    print("[OK] 文本入口衔接分解骨架")


def test_ratio_of_ratio_promotion():
    # 比值套比值：交叉相乘展开，四侧因子中的基本型叶子提升为占位子目标
    plan = decompose("(π/e)/(sin(3/5)/2) > 1", REGISTRY)
    assert plan.status == "deferred" and plan.kind == "deferred"
    assert plan.promoted
    types = [g.request["type"] for g in plan.sub_goals]
    assert len(types) == len(set(types))
    assert set(types) == {"pi", "e", "sin_q"}
    assert plan.transform and "N1·D2" in plan.transform
    print("[OK] 比值套比值递归提升基本叶子")


def test_nested_log_transform_hint():
    plan = decompose("ln(θ) > 1")
    assert plan.status == "deferred"
    assert plan.transform and ("单调" in plan.transform or "monotonic" in plan.transform)
    print("[OK] 对数/指数套非有理自变量给出单调变换提示")


def test_power_nesting_lift():
    plan = decompose("π^e > 22")
    assert plan.status == "deferred" and len(plan.children) == 2
    assert plan.transform == "log: B·ln A ? ln r"
    print("[OK] 幂次嵌套递延并附取对数变换")


def test_ln_a_deferred():
    plan = decompose("ln A > 2/9", REGISTRY)
    assert plan.status == "deferred" and plan.kind == "deferred"
    assert "ln A" in plan.reason
    assert plan.transform and "zeta" in plan.transform
    plan_paren = decompose("ln(A) > 2/9", REGISTRY)
    assert plan_paren.status == "deferred" and "ln A" in plan_paren.reason
    # 结构化递延链：函数方程项级可达性标注
    chain = plan.chain
    assert chain and chain["family"] == "ln_a"
    terms = {t["atom"]: t for t in chain["terms"]}
    assert terms["gamma"]["reachable"] is True
    assert terms["ln_2pi"]["reachable"] is True
    assert terms["zp2_over_z2"]["reachable"] is False
    print("[OK] ln A 奇性核递延并附 ζ′(−1) 归约提示与项级可达性链")


def test_zp2_leaf_deferred():
    # ζ′(2) 与 ζ′(2)/ζ(2) 递延叶子识别，并入 ln_a 结构化递延链
    leaf = parse_side("ζ′(2)/ζ(2)").as_leaf()
    assert leaf is not None and leaf.type_name == "zp2_over_z2"
    leaf1 = parse_side("ζ′(2)").as_leaf()
    assert leaf1 is not None and leaf1.type_name == "zeta_prime2"
    for text in ("ζ′(2)/ζ(2) > -1/2", "ζ′(2) > 0"):
        plan = decompose(text, REGISTRY)
        assert plan.status == "deferred" and plan.chain["family"] == "ln_a"
    print("[OK] ζ′(2) 与商基准叶子识别并递延到 ln_a 链")


def main() -> int:
    test_basic_passthrough()
    test_special_constant_routing()
    test_psi13_chain_routing()
    test_psi12_chain_routing()
    test_pair()
    test_pair_auto_fill()
    test_power_transform()
    test_right_side_composite_routed()
    test_nested_composite_children()
    test_product_context_promotion()
    test_ratio_context_promotion()
    test_three_factor_promotion()
    test_nested_product_not_misread_as_ratio()
    test_product_three_factors()
    test_func_coefficient_normalized()
    test_negative_coefficient_flips()
    test_product_vs_leaf()
    test_product_vs_leaf_reverse()
    test_product_rational_coefficient_reduced()
    test_difference_composite_promotion()
    test_func_ratio_unit_cross_multiply()
    test_composite_ratio_promotion_no_dup()
    test_unknown_leaf_reason()
    test_ratio()
    test_product()
    test_deferred()
    test_difference_and_nesting()
    test_tools()
    test_ratio_of_ratio_promotion()
    test_nested_log_transform_hint()
    test_power_nesting_lift()
    test_ln_a_deferred()
    test_zp2_leaf_deferred()
    test_handle_text_integration()
    print("\n分解层全部用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
