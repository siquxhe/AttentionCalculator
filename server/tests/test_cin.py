"""Cin(q) 余弦积分模板验收（原理文章第 42 型，q>0）。

Cin(q) = ∫₀¹ (1−cos(qx))/x dx（偶函数，q<0 由 Cin(−q)=Cin(q) 处理）。
下界核 1−cos(qx) 产 +Cin（cin_q），上界核 q²x²/2−1+cos(qx) 产
q²/4−Cin（cin_q_upper），Cin(q)<r 由 decompose 路由到上界核。
Ci(q)=γ+ln q−Cin(q) 走加法链（γ、ln_q 已落地），不在本双 spec 内。

覆盖：
- 叶子识别（Cin/cin/余弦积分，且不与 sin 冲突）；
- decompose 方向路由（< 走 cin_q_upper，> 走 cin_q，右侧叶子方向整理）；
- handle_text 端到端；
- solver 用例（Cin(2)>4/5、Cin(2)>1/2、Cin(2)<1、Cin(1)<1/2）+ 严格等式；
- 文章 n=5 原始证书系数 (u,v,w,z)=(1,15/315,40/315,8/315) 独立锁定；
- 助手矩闭式与 mpmath 数值积分交叉核对（含 P=1 裸核提取路径）。

直接运行：python server/tests/test_cin.py
"""

from __future__ import annotations

import pathlib
import sys

import mpmath as mp
import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.solver import solve_request
from core.integrals.cin import CIN
from orchestrator.agent import handle_text
from orchestrator.decompose import decompose
from orchestrator.expression import parse_side
from specs.registry import REGISTRY
from _integral import verify_integral

mp.mp.dps = 40
X = sp.symbols("x")
SYMS = sp.symbols("a b c d")  # u(1/x 槽), v, w, z


# ---------- 叶子识别 ----------

def test_leaf_recognition():
    cases = [
        ("Cin(2)", "2"),
        ("cin 2", "2"),
        ("余弦积分(2)", "2"),
        ("余弦积分函数(1/2)", "1/2"),
        ("Cin(1)", "1"),
    ]
    for text, q in cases:
        leaf = parse_side(text).as_leaf()
        assert leaf is not None, text
        assert leaf.kind == "func" and leaf.type_name == "cin_q", (text, leaf)
        assert leaf.arg == q, (text, leaf.arg, q)
    # 不与普通三角函数叶子冲突（cin 后必须紧跟自变量，sin 首字母不同且多一个 n）
    plain = parse_side("sin(2)").as_leaf()
    assert plain is not None and plain.type_name == "sin_q", plain
    print("[OK] Cin 叶子识别（含中文别名/大小写）且不与 sin 冲突")


# ---------- decompose 方向路由 ----------

def test_decompose_routing():
    # Cin(2) < 1 -> 上界核
    plan = decompose("Cin(2) < 1", REGISTRY)
    assert plan.status == "basic", plan.to_dict()
    req = plan.sub_goals[0].request
    assert req["type"] == "cin_q_upper", req
    assert req["power"] == "2" and req["comparison"] == "<"
    assert req["rational"] == "1", req

    # Cin(2) > 4/5 -> 下界核（不重定向）
    plan = decompose("Cin(2) > 4/5", REGISTRY)
    req = plan.sub_goals[0].request
    assert req["type"] == "cin_q" and req["comparison"] == ">", req

    # 右侧叶子：1 > Cin(2) 整理后仍走 < 的上界核
    plan = decompose("1 > Cin(2)", REGISTRY)
    req = plan.sub_goals[0].request
    assert req["type"] == "cin_q_upper" and req["comparison"] == "<", req
    assert req["rational"] == "1", req
    print("[OK] decompose 方向路由：< 上界核、> 下界核、右侧叶子整理正确")


# ---------- 端到端文本 ----------

def test_text_e2e():
    # 默认 max_order=6：均为 n≤4 可解的界（Cin(2)=0.84738…）。
    for text in ("Cin(2) > 4/5", "Cin(2) < 1", "Cin(2) > 1/2"):
        res = handle_text(text)
        assert res["success"], (text, res)
        assert "Cin" in res["equation"], res["equation"]
        print(f"[OK] 文本端到端 {text}: {res['equation']}")


# ---------- solver 用例 + 严格等式 ----------

def _target(spec, q, comp, r):
    C = spec.constant(q)
    return C - r if comp == ">" else r - C


def _reconstruct_and_verify(type_name, power, comp, rational, max_order=12):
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
        SYMS[3]: sp.Rational(p["d_val"]),
    }
    # 1/x 槽 u 必须被 Cin 行强制为 1
    assert coeffs[SYMS[0]] == 1, coeffs
    assert spec.nonnegative(coeffs), (type_name, coeffs)
    integrand = spec.integrand(X, p["m"], p["n"], coeffs, q)
    integral = verify_integral(spec, integrand, X, q, None, 1)
    target = _target(spec, q, comp, r)
    assert sp.simplify(integral - target) == 0, (integral, target)
    print(f"[OK] {type_name} {power} {comp} {rational} "
          f"n={p['n']} u/v/w/z=({p['a_val']},{p['b_val']},{p['c_val']},{p['d_val']}) 等式成立")
    return res


def test_solver_cases():
    _reconstruct_and_verify("cin_q", "2", ">", "4/5")
    _reconstruct_and_verify("cin_q", "2", ">", "1/2")
    _reconstruct_and_verify("cin_q_upper", "2", "<", "1")
    _reconstruct_and_verify("cin_q_upper", "1", "<", "1/2")


# ---------- 文章 n=5 原始证书锁定 ----------

def test_article_n5_certificate():
    """文章 42 型 worked example：Cin(2)>4/5，n=5，
    多项式 1/x+(15+40x+8x²)/315，下界核 1−cos(2x)。"""
    spec = REGISTRY["cin_q"]
    q = sp.Integer(2)
    coeffs = {
        SYMS[0]: sp.Integer(1),
        SYMS[1]: sp.Rational(15, 315),
        SYMS[2]: sp.Rational(40, 315),
        SYMS[3]: sp.Rational(8, 315),
    }
    assert spec.nonnegative(coeffs), "文章多项式应恒非负"
    integrand = spec.integrand(X, 1, 5, coeffs, q)
    integral = verify_integral(spec, integrand, X, q, None, 1)
    target = spec.constant(q) - sp.Rational(4, 5)
    assert sp.simplify(integral - target) == 0, (integral, target)
    # 数值上确为正的间隙：Cin(2) − 4/5 ≈ 0.0473820167
    gap = mp.quad(lambda x: (1 - mp.cos(2 * x)) / x, [0, 1]) - mp.mpf("0.8")
    assert mp.mpf("0.0473") < gap < mp.mpf("0.0474"), gap
    print(f"[OK] 文章 n=5 证书复现：积分 = Cin(2) − 4/5 ≈ {mp.nstr(gap, 8)}")


# ---------- 助手矩闭式 vs mpmath ----------

def _cin_mp(q, dps=50):
    return mp.quad(lambda x: (1 - mp.cos(mp.mpf(str(q)) * x)) / x, [0, 1])


def _assistant_numeric(spec, n, coeffs, q):
    cd = {SYMS[i]: sp.Rational(v) for i, v in enumerate(coeffs)}
    expr = spec.integrand(X, 1, n, cd, sp.Rational(q), 1)
    closed = spec.integral_assistant(X, expr, sp.Integer(0), sp.Integer(1),
                                     sp.Rational(q), None, 1)
    assert closed is not None and not closed.has(sp.Integral), closed
    closed = closed.subs(CIN(sp.Rational(q)), sp.Float(str(_cin_mp(q)), 50))
    return mp.mpf(str(sp.N(closed, 50)))


def _quad_numeric(spec, n, coeffs, q):
    cd = {SYMS[i]: sp.Rational(v) for i, v in enumerate(coeffs)}
    expr = spec.integrand(X, 1, n, cd, sp.Rational(q), 1)
    f = sp.lambdify(X, expr, "mpmath")
    return mp.quad(f, [0, 1])


def test_moment_mpmath():
    cases = [
        # u-only 1/x 槽（可去奇点），下界
        ("cin_q", 0, (1, 0, 0, 0), 1),
        # P=1 常数系数槽（u=0,v=1）：锁定裸 (1−cos) 核的整除提取路径
        ("cin_q", 0, (0, 1, 0, 0), 1),
        # P=1 裸上界 Add 核 q²x²/2−1+cos(qx)：锁定 P=1 裸核 Add 整除提取
        ("cin_q_upper", 0, (0, 1, 0, 0), 1),
        # 上界 u-only：q²/4−Cin(q)
        ("cin_q_upper", 0, (1, 0, 0, 0), 1),
        # 文章 n=5 完整证书
        ("cin_q", 5, (1, sp.Rational(15, 315), sp.Rational(40, 315),
                      sp.Rational(8, 315)), 2),
        # solver 找到的 n=0 下界证书 Cin(2)>1/2
        ("cin_q", 0, (1, sp.Rational(-9, 4), 3, sp.Rational(-3, 2)), 2),
    ]
    for tname, n, co, q in cases:
        spec = REGISTRY[tname]
        a = _assistant_numeric(spec, n, co, q)
        b = _quad_numeric(spec, n, co, q)
        err = abs(a - b)
        # 含固定 1/x 槽的用例在 x=0 有可去奇点（(1−cos(qx))/x→0），mpmath 自适应
        # 求积在近 0 节点有约 1e-17 数值误差；精确性由符号恒等（文章证书 diff=0、
        # solver 严格等式）把关，这里只做量级交叉。
        assert err < mp.mpf("1e-12"), (tname, n, q, err, a, b)
        print(f"[OK] 矩闭式 {tname} n={n} q={q} 对 mpmath err={mp.nstr(err, 2)}")


def main() -> int:
    test_leaf_recognition()
    test_decompose_routing()
    test_text_e2e()
    test_solver_cases()
    test_article_n5_certificate()
    test_moment_mpmath()
    print("\nCin 模板用例全部通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
