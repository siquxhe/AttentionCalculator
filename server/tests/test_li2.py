"""Li₂(q) 二重对数模板验收（原理文章第 44 型，0<q<1）。

Li₂(q) = ∫₀¹ -ln(1−qx)/x dx。下界核 ln(1/(1−qx)) 产 +Li₂（li2_q），上界核
qx/(1−qx)+ln(1−qx) 产 −Li₂−ln(1−q)（li2_q_upper），Li₂(q)<r 由 decompose
路由到上界核。注意文章 1152 行散文上界核误写 ``−ln``，以 1158 闭式与 1164
worked example 的 ``+ln`` 为准（见 server/docs/剩余类型盘点.md 4.4 勘误）。

覆盖：
- 叶子识别（Li2/Li₂/Li_2/中文别名，且不与 sin 等冲突）；
- decompose 方向路由（< 走 li2_q_upper，> 走 li2_q，右侧叶子方向整理）；
- handle_text 端到端；
- solver 用例（文章 Li₂(1/3)<11/29、Li₂(1/3)>1/3、Li₂(1/2)>1/2）+ 严格等式；
- 文章 n=3 原始证书系数 (u,v,w)=(1,1773/174,−625/174) 独立锁定；
- 助手矩闭式与 mpmath 数值积分交叉核对。

直接运行：python server/tests/test_li2.py
"""

from __future__ import annotations

import pathlib
import sys

import mpmath as mp
import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.solver import solve_request
from core.integrals.li2 import LI2
from orchestrator.agent import handle_text
from orchestrator.decompose import decompose
from orchestrator.expression import parse_side
from specs.registry import REGISTRY
from _integral import verify_integral

mp.mp.dps = 40
X = sp.symbols("x")
SYMS = sp.symbols("a b c")  # u(1/x 槽), v, w


# ---------- 叶子识别 ----------

def test_leaf_recognition():
    cases = [
        ("Li2(1/3)", "1/3"),
        ("li2 1/2", "1/2"),
        ("Li₂(1/3)", "1/3"),
        ("Li_2(1/3)", "1/3"),
        ("二重对数(1/3)", "1/3"),
        ("双对数(1/2)", "1/2"),
        ("二重对数函数(2/5)", "2/5"),
    ]
    for text, q in cases:
        leaf = parse_side(text).as_leaf()
        assert leaf is not None, text
        assert leaf.kind == "func" and leaf.type_name == "li2_q", (text, leaf)
        assert leaf.arg == q, (text, leaf.arg, q)
    # 不与普通三角函数叶子冲突
    plain = parse_side("sin(2)").as_leaf()
    assert plain is not None and plain.type_name == "sin_q", plain
    print("[OK] Li₂ 叶子识别（含 Unicode 下标/别名/大小写）且不与 sin 冲突")


# ---------- decompose 方向路由 ----------

def test_decompose_routing():
    # Li2(1/3) < 11/29 -> 上界核
    plan = decompose("Li2(1/3) < 11/29", REGISTRY)
    assert plan.status == "basic", plan.to_dict()
    req = plan.sub_goals[0].request
    assert req["type"] == "li2_q_upper", req
    assert req["power"] == "1/3" and req["comparison"] == "<"
    assert req["rational"] == "11/29", req

    # Li2(1/3) > 1/3 -> 下界核（不重定向）
    plan = decompose("Li2(1/3) > 1/3", REGISTRY)
    req = plan.sub_goals[0].request
    assert req["type"] == "li2_q" and req["comparison"] == ">", req

    # 右侧叶子：11/29 > Li2(1/3) 整理后仍走 < 的上界核
    plan = decompose("11/29 > Li2(1/3)", REGISTRY)
    req = plan.sub_goals[0].request
    assert req["type"] == "li2_q_upper" and req["comparison"] == "<", req
    assert req["rational"] == "11/29", req
    print("[OK] decompose 方向路由：< 上界核、> 下界核、右侧叶子整理正确")


# ---------- 端到端文本 ----------

def test_text_e2e():
    # handle_text 默认 max_order=6：下界选 n≤2 可解的宽松界（Li2(1/3)>1/3 需 n=8，
    # 放在 test_solver_cases 用显式 max_order=12 锁定）。
    for text in ("Li2(1/3) < 11/29", "Li2(1/3) > 1/4", "Li2(1/2) > 1/2"):
        res = handle_text(text)
        assert res["success"], (text, res)
        assert "Li" in res["equation"], res["equation"]
        print(f"[OK] 文本端到端 {text}: {res['equation']}")


# ---------- solver 用例 + 严格等式 ----------

def _target(spec, q, comp, r):
    C = spec.constant(q)
    return C - r if comp == ">" else r - C


def _reconstruct_and_verify(type_name, power, comp, rational, max_order=20):
    spec = REGISTRY[type_name]
    res = solve_request(REGISTRY, type_name, power, comp, rational,
                         max_order=max_order, timeout=180)
    assert res["success"], (type_name, power, comp, rational, res)
    p = res["parameters"]
    q = sp.Rational(power)
    r = sp.Rational(rational)
    coeffs = {
        SYMS[0]: sp.Rational(p["a_val"]),
        SYMS[1]: sp.Rational(p["b_val"]),
        SYMS[2]: sp.Rational(p["c_val"]),
    }
    # 1/x 槽 u 必须被 Li₂ 行强制为 1
    assert coeffs[SYMS[0]] == 1, coeffs
    assert spec.nonnegative(coeffs), (type_name, coeffs)
    integrand = spec.integrand(X, p["m"], p["n"], coeffs, q)
    integral = verify_integral(spec, integrand, X, q, None, 1)
    target = _target(spec, q, comp, r)
    assert sp.simplify(integral - target) == 0, (integral, target)
    print(f"[OK] {type_name} {power} {comp} {rational} "
          f"n={p['n']} u/v/w=({p['a_val']},{p['b_val']},{p['c_val']}) 等式成立")
    return res


def test_solver_cases():
    _reconstruct_and_verify("li2_q_upper", "1/3", "<", "11/29")
    _reconstruct_and_verify("li2_q", "1/3", ">", "1/4")
    _reconstruct_and_verify("li2_q", "1/2", ">", "1/2")
    # 较紧下界 Li2(1/3)>1/3：n=8 才出现非负多项式，显式放宽搜索上限锁定。
    _reconstruct_and_verify("li2_q", "1/3", ">", "1/3", max_order=12)


# ---------- 文章 n=3 原始证书锁定 ----------

def test_article_n3_certificate():
    """文章 44 型 worked example：Li₂(1/3)<11/29，n=3，
    多项式 1/x+(1773−625x)/174，上界核 x/(3−x)+ln(1−x/3)。"""
    spec = REGISTRY["li2_q_upper"]
    q = sp.Rational(1, 3)
    coeffs = {SYMS[0]: sp.Integer(1),
              SYMS[1]: sp.Rational(1773, 174),
              SYMS[2]: sp.Rational(-625, 174)}
    assert spec.nonnegative(coeffs), "文章多项式应恒非负"
    integrand = spec.integrand(X, 1, 3, coeffs, q)
    integral = verify_integral(spec, integrand, X, q, None, 1)
    target = sp.Rational(11, 29) - LI2(q)
    assert sp.simplify(integral - target) == 0, (integral, target)
    # 数值上确为正的小间隙：11/29 − Li₂(1/3) ≈ 0.01309711485
    gap = mp.mpf(11) / 29 - _li2_series(q)
    assert mp.mpf("0.01309") < gap < mp.mpf("0.01310"), gap
    print(f"[OK] 文章 n=3 证书复现：积分 = 11/29 − Li₂(1/3) ≈ {mp.nstr(gap, 8)}")


# ---------- 助手矩闭式 vs mpmath ----------

def _li2_series(q, dps=50):
    q = mp.mpf(str(q))
    s = mp.mpf(0)
    for k in range(1, 400):
        term = q ** k / k ** 2
        s += term
        if abs(term) < mp.mpf("1e-45"):
            break
    return s


def _assistant_numeric(spec, n, coeffs, q):
    cd = {SYMS[i]: sp.Rational(v) for i, v in enumerate(coeffs)}
    expr = spec.integrand(X, 1, n, cd, sp.Rational(q), 1)
    closed = spec.integral_assistant(X, expr, sp.Integer(0), sp.Integer(1),
                                     sp.Rational(q), None, 1)
    assert closed is not None and not closed.has(sp.Integral), closed
    closed = closed.subs(LI2(sp.Rational(q)),
                         sp.Float(str(_li2_series(q)), 50))
    return mp.mpf(str(sp.N(closed, 50)))


def _quad_numeric(spec, n, coeffs, q):
    cd = {SYMS[i]: sp.Rational(v) for i, v in enumerate(coeffs)}
    expr = spec.integrand(X, 1, n, cd, sp.Rational(q), 1)
    f = sp.lambdify(X, expr, "mpmath")
    return mp.quad(f, [0, 1])


def test_moment_mpmath():
    cases = [
        ("li2_q", 0, (1, 0, 0), 1 / 3),
        # n=0 下界证书 (1,-2,1)：b 槽 P=1，专门锁定裸核 Add 的整除提取路径。
        ("li2_q", 0, (1, -2, 1), 1 / 3),
        ("li2_q_upper", 3, (1, sp.Rational(1773, 174), sp.Rational(-625, 174)), 1 / 3),
        ("li2_q", 1, (1, sp.Rational(1, 2), sp.Rational(1, 4)), 1 / 2),
        ("li2_q_upper", 1, (1, sp.Rational(1, 2), sp.Rational(1, 4)), 1 / 3),
    ]
    for tname, n, co, q in cases:
        spec = REGISTRY[tname]
        a = _assistant_numeric(spec, n, co, q)
        b = _quad_numeric(spec, n, co, q)
        err = abs(a - b)
        # 含固定 1/x 槽的用例在 x=0 有可去奇点（log(1/(1-qx))/x），mpmath 自适应
        # 求积在近 0 节点的对数消去有约 1e-17 数值误差；精确性由上方符号恒等
        # （文章证书 diff=0、solver 严格等式）把关，这里只做量级交叉。
        assert err < mp.mpf("1e-12"), (tname, n, q, err, a, b)
        print(f"[OK] 矩闭式 {tname} n={n} q={q} 对 mpmath err={mp.nstr(err, 2)}")


def main() -> int:
    test_leaf_recognition()
    test_decompose_routing()
    test_text_e2e()
    test_solver_cases()
    test_article_n3_certificate()
    test_moment_mpmath()
    print("\nLi₂ 模板用例全部通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
