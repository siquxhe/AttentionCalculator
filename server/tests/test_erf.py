"""erf(q) 高斯核平方有理链验收（原理文章第 45 型，E 档最难）。

恒等式
------
``erf(q) = ERFPI(q) / sqrt(pi)``，其中 ``ERFPI(q) = sqrt(pi)·erf(q)`` 是高斯
积分占位原子::

    ERFPI(q) = 2 q ∫₀¹ e^{-q²x²} dx

高斯单项式矩 ``J_k = ∫₀¹ x^k e^{-q²x²} dx`` 只张成
``{ERFPI(q), e^{-q²}, 1}``（见 ``core/integrals/erf.py``），故任意二次多项式
加权核的积分都能闭式归约。

链（仅下界 ``erf(q)>r``，q>0、r>0）::

    ERFPI(q) > A （erfpi_q 高斯核），π < P （pi 规格经典 22/7 证书）
    ⇒ erf(q) = ERFPI/√π > A/√P；全有理充分条件 A² > r²·P。

上界方向 ``erf(q)<r`` 需带 −ERFPI 矩的互补高斯核，本期诚实 deferred。

注意：erf 是**链叶子**（erf_q），不进 SUPPORTED_TYPES；其基本型子目标
``erfpi_q`` 是注册 spec（占基本型计数）。

覆盖：
- 叶子识别（erf/Erf/ERF/误差函数、带系数）、链叶子不占计数、erfpi_q 已注册；
- 基础解析器不误读 erf；
- 高斯矩递推与 mpmath 数值积分交叉（q=1,2，k=0..6）；
- 文章勘误证书锁定：P=x(1−x)(204+83x−166x²)/32 实得 ERFPI(1)−45/64
  （文章误写 −64/45，分数倒置），乘积式/展开式两种入参一致；
- 紧目标 ERFPI(1)>64/45 经真实注册 spec 在 max_order=6 出证（n=2）；
- 定义域/方向 deferred（q≤0、上界、r 过紧、r≤0）；
- decompose 结构（family=erf、两子目标、精确 A²>r²P、右侧翻转、系数归约）；
- execute_plan 默认 order=6 端到端合并出证（含 q=2、右翻、带系数）；
- merge_chain 平方复核 + 假不等式判 False + 缺子目标判 False；
- handle_text 进入 erf 链；
- 数值恒等式 erf=ERFPI/√π 与文章锚点。

直接运行：python server/tests/test_erf.py
"""

from __future__ import annotations

import pathlib
import sys

import mpmath as mp
import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.integrals.erf import ERFPI, gaussian_moment, make_erf_assistant
from core.solver import solve_request
from orchestrator.agent import handle_text
from orchestrator.decompose import decompose
from orchestrator.expression import parse_side
from orchestrator.merge import merge_chain
from orchestrator.parser import ParseError, parse_text
from orchestrator.schema import SUPPORTED_TYPES
from orchestrator.tools import execute_plan
from specs.registry import REGISTRY

mp.mp.dps = 40


# ---------- 叶子识别 / 注册 ----------

def test_leaf_recognition():
    cases = [("erf(1)", "1", "1"), ("Erf 2", "2", "1"),
             ("ERF(1/2)", "1/2", "1"), ("误差函数(1)", "1", "1"),
             ("2erf(1)", "1", "2"), ("3 erf 2", "2", "3")]
    for text, q, coef in cases:
        leaf = parse_side(text).as_leaf()
        assert leaf is not None and leaf.type_name == "erf_q", (text, leaf)
        assert leaf.arg == q, (text, leaf.arg, q)
        assert leaf.coefficient == coef, (text, leaf.coefficient, coef)
    # 链叶子不占基本型计数；erfpi_q 是注册基本型
    assert "erf_q" not in SUPPORTED_TYPES
    assert "erfpi_q" in SUPPORTED_TYPES and "erfpi_q" in REGISTRY
    spec = REGISTRY["erfpi_q"]
    assert spec.n_vars == 3 and spec.power_role == "argument"
    print("[OK] erf 叶子识别（含中文/系数）、链叶子不占计数、erfpi_q 已注册")


def test_parser_does_not_misread_erf():
    # erf 不是基础常数型，parse_text 必须抛 ParseError 交给 decompose 链
    for text in ("erf(1)>4/5", "Erf 2 < 1/2", "误差函数(1)>1/2"):
        try:
            parse_text(text)
        except ParseError:
            continue
        raise AssertionError(f"{text} 应落入 decompose 链而非基本型解析")
    # 真正的 e 常数基本型不受影响
    req = parse_text("e < 3")
    assert req.type == "e" and req.power == "1", req
    print("[OK] 基础解析器不误读 erf，真 e 基本型正常")


# ---------- 高斯矩闭式 ----------

def test_moment_recurrence_against_mpmath():
    for qv in (1, 2):
        q = sp.Integer(qv)
        for k in range(7):
            got_expr = gaussian_moment(k, q, {})
            sub = {ERFPI(q): mp.sqrt(mp.pi) * mp.erf(qv),
                   sp.exp(-q ** 2): mp.exp(-qv * qv)}
            got = float(sp.N(got_expr.subs(sub), 30))
            want = mp.quad(lambda t: t ** k * mp.exp(-qv * qv * t * t), [0, 1])
            assert abs(got - want) < 1e-12, (qv, k, got, want)
    # J0/J1 闭式形态
    q = sp.Integer(1)
    assert sp.simplify(gaussian_moment(0, q, {}) - ERFPI(1) / 2) == 0
    assert sp.simplify(gaussian_moment(1, q, {}) - (1 - sp.exp(-1)) / 2) == 0
    print("[OK] 高斯矩 J_k 递推对 q=1,2、k=0..6 与 mpmath 一致")


# ---------- 文章勘误证书 ----------

def test_article_corrected_certificate():
    x = sp.symbols("x")
    # 文章 1182 行多项式（经 1/32 缩放）：实得 ERFPI(1) − 45/64，而非文章误写的 −64/45
    P = x * (1 - x) * (204 + 83 * x - 166 * x ** 2) / 32
    assist = make_erf_assistant()
    for tag, expr in (("product", P * sp.exp(-x ** 2)),
                       ("expanded", sp.expand(P * sp.exp(-x ** 2)))):
        I = assist(x, expr, 0, 1, sp.Integer(1), None, 1)
        assert sp.simplify(I - (ERFPI(1) - sp.Rational(45, 64))) == 0, (tag, I)
        # 锁定勘误：绝不是 ERFPI(1) − 64/45（分数倒置）
        assert sp.simplify(I - (ERFPI(1) - sp.Rational(64, 45))) != 0, tag
        num = float(I.subs(ERFPI(1), mp.sqrt(mp.pi) * mp.erf(1)))
        assert abs(num - mp.mpf("0.790523265624854")) < 1e-12, (tag, num)
    print("[OK] 文章勘误证书锁定：P 实得 ERFPI(1)−45/64（非 −64/45），两种入参一致")


def test_tight_64_45_solver_certificate():
    # 紧目标 ERFPI(1)>64/45：文章 x(1−x) 二次族（n=1）不可行，需 n=2 更高次
    res = solve_request(REGISTRY, "erfpi_q", "1", ">", "64/45", max_order=6)
    assert res["success"] is True, res
    p = res["parameters"]
    assert p["n"] == 2 and p["m"] == 1 and p["s"] == 1, p
    assert (p["a_val"], p["b_val"], p["c_val"]) == \
           ("38/15", "28/45", "-4/45"), p
    assert "erf" in res["equation"] and r"\frac{64}{45}" in res["equation"]
    print(f"[OK] 紧目标 ERFPI(1)>64/45 mo6 出证 n=2：{res['equation']}")


# ---------- 定义域 / 方向 deferred ----------

def test_domain_and_direction_deferred():
    cases = {
        "erf(-1)>0": "q>0",
        "erf(0)>0": "q>0",
        "erf(1)<1/2": "上界",
        "erf(1)>9/10": "下界一侧",
        "erf(1)>-1/2": "r>0",
    }
    for text, needle in cases.items():
        plan = decompose(text, REGISTRY)
        assert plan.status == "deferred" and needle in plan.reason, (text, plan.reason)
    print("[OK] q≤0 / 上界方向 / 过紧 r / r≤0 均诚实 deferred")


# ---------- decompose 结构 ----------

def _plan(text, family="erf"):
    plan = decompose(text, REGISTRY)
    assert plan.kind == "chain" and plan.chain["family"] == family, plan.to_dict()
    return plan


def test_plan_structure_article():
    plan = _plan("erf(1)>4/5")
    ch = plan.chain
    assert ch["op"] == ">" and ch["q"] == "1"
    assert ch["P"] == "22/7" and ch["A"] == "10/7", ch  # 确定性选界锁
    r, A, P = sp.Rational(4, 5), sp.Rational(10, 7), sp.Rational(22, 7)
    assert A ** 2 > r ** 2 * P  # 全有理链充分条件
    goals = [(g.request["type"], g.request.get("power"),
              g.request["comparison"], g.request["rational"])
             for g in plan.sub_goals]
    assert goals == [("erfpi_q", "1", ">", "10/7"),
                     ("pi", "1", "<", "22/7")], goals
    assert "A²" in ch["relation"] or "A^2" in ch["relation"]
    print(f"[OK] 文章例结构：{goals}，A²>r²P 成立")


def test_right_side_flip_and_coef():
    p1 = _plan("erf(1)>4/5")
    p2 = _plan("4/5<erf(1)")
    assert p2.chain["op"] == ">" and p2.chain["A"] == p1.chain["A"]
    assert [g.request["type"] for g in p2.sub_goals] == \
           [g.request["type"] for g in p1.sub_goals]
    # 2·erf(1)>4/5 ⟺ erf(1)>2/5（系数归约到 r/k）
    p3 = _plan("2erf(1)>4/5")
    assert p3.chain["r"] == "2/5", p3.chain
    print("[OK] 右侧叶子翻转一致；带系数 2erf 正确归约 r=2/5")


# ---------- 端到端出证 ----------

def _run(text, order=6):
    plan = decompose(text, REGISTRY)
    pd = plan.to_dict()
    out = execute_plan(pd["sub_goals"], pd, max_order=order)
    assert out["combined"], out
    assert out["merged"] is not None and out["merged"]["verified"], out
    assert out["merged"]["family"] == "erf"
    for r in out["results"]:
        if not r.get("analytic"):
            assert r["solved"], (text, r["request"], r.get("result"))
    return out


def test_chain_end_to_end():
    for text in ("erf(1)>4/5", "erf(1)>3/5", "erf(1)>1/2",
                 "erf(2)>1/2", "4/5<erf(1)", "2erf(1)>4/5"):
        out = _run(text)
        assert out["chain_retry"] is None, (text, out.get("chain_retry"))
        print(f"[OK] 端到端 {text} -> {out['merged']['equation']}")


# ---------- merge 平方复核 ----------

def _items(A="64/45", P="22/7"):
    return [
        {"result": {"type": "erfpi_q"}, "request":
         {"type": "erfpi_q", "power": "1", "comparison": ">", "rational": A}},
        {"result": {"type": "pi"}, "request":
         {"type": "pi", "power": "1", "comparison": "<", "rational": P}},
    ]


def test_merge_square_check():
    chain = {"family": "erf", "op": ">", "r": "4/5", "q": "1"}
    m = merge_chain({"chain": chain}, _items(), REGISTRY)
    assert m["verified"] is True, m
    # 同界对更紧的 r=9/10 必须判 False（不伪造通过）
    m_bad = merge_chain({"chain": dict(chain, r="9/10")}, _items(), REGISTRY)
    assert m_bad["verified"] is False, m_bad
    # 缺 π 子目标 → 无法复核，False
    m_missing = merge_chain({"chain": chain}, _items()[:1], REGISTRY)
    assert m_missing["verified"] is False, m_missing
    # 选界 10/7 也满足 r=4/5（与规划器一致）
    m107 = merge_chain({"chain": chain}, _items(A="10/7"), REGISTRY)
    assert m107["verified"] is True, m107
    print("[OK] merge 平方复核：64/45 与 10/7 对 4/5 成立，9/10 与缺项判 False")


# ---------- handle_text ----------

def test_handle_text_decomposition():
    res = handle_text("erf(1)>4/5")
    assert res["success"] and res["stage"] == "decomposition", res
    assert res["plan"]["chain"]["family"] == "erf"
    print("[OK] handle_text 自然语言进入 erf 链分解")


# ---------- 数值恒等式 ----------

def test_numeric_identity():
    for qv in (1, 2, mp.mpf("1/2")):
        erfpi = mp.sqrt(mp.pi) * mp.erf(qv)
        assert abs(erfpi / mp.sqrt(mp.pi) - mp.erf(qv)) < mp.mpf("1e-30")
    assert abs(mp.erf(1) - mp.mpf("0.842700792949715")) < mp.mpf("1e-12")
    assert abs(mp.sqrt(mp.pi) * mp.erf(1) - mp.mpf("1.49364826562485")) < mp.mpf("1e-12")
    assert abs(mp.erf(2) - mp.mpf("0.995322265018953")) < mp.mpf("1e-12")
    # 文章链充分条件的精确有理交叉乘：(64/45)^2 > (4/5)^2·22/7
    assert sp.Rational(64, 45) ** 2 > sp.Rational(4, 5) ** 2 * sp.Rational(22, 7)
    print("[OK] 数值恒等式 erf=ERFPI/√π 与文章锚点一致")


def main() -> int:
    test_leaf_recognition()
    test_parser_does_not_misread_erf()
    test_moment_recurrence_against_mpmath()
    test_article_corrected_certificate()
    test_tight_64_45_solver_certificate()
    test_domain_and_direction_deferred()
    test_plan_structure_article()
    test_right_side_flip_and_coef()
    test_chain_end_to_end()
    test_merge_square_check()
    test_handle_text_decomposition()
    test_numeric_identity()
    print("\nerf 高斯核平方有理链用例全部通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
