"""Ein(q) 指数积分模板验收（原理文章第 43 型）。

Ein(q) = ∫₀¹ (1−e^{−qx})/x dx。下界核 1−e^{−qx} 产 +Ein（ein_q），上界核
qx−1+e^{−qx} 产 −Ein（ein_q_upper），Ein(q)<r 由 decompose 路由到上界核。

覆盖：
- 叶子识别（Ein/ein/大小写/中文别名，且不与 sin 等冲突）；
- decompose 方向路由（< 走 ein_q_upper，> 走 ein_q，右侧叶子方向整理）；
- handle_text 端到端；
- solver 用例（文章 Ein(2)<7/5、Ein(2)>1、Ein(1/2)<1/2）+ verify_integral 严格等式；
- 文章 n=4 原始证书系数 (u,v,w)=(1,27/15,−7/15) 独立锁定；
- 助手矩闭式与 mpmath 数值积分交叉核对。

直接运行：python server/tests/test_ein.py
"""

from __future__ import annotations

import pathlib
import sys

import mpmath as mp
import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.solver import solve_request
from core.integrals.ein import EIN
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
        ("Ein(2)", "2"),
        ("ein 1/2", "1/2"),
        ("EIN(3)", "3"),
        ("Eintegral(1/3)", "1/3"),
        ("指数积分(2)", "2"),
    ]
    for text, q in cases:
        leaf = parse_side(text).as_leaf()
        assert leaf is not None, text
        assert leaf.kind == "func" and leaf.type_name == "ein_q", (text, leaf)
        assert leaf.arg == q, (text, leaf.arg, q)
    # 不与普通三角函数叶子冲突
    plain = parse_side("sin(2)").as_leaf()
    assert plain is not None and plain.type_name == "sin_q", plain
    print("[OK] Ein 叶子识别（含别名/大小写）且不与 sin 冲突")


# ---------- decompose 方向路由 ----------

def test_decompose_routing():
    # Ein(2) < 7/5 -> 上界核
    plan = decompose("Ein(2) < 7/5", REGISTRY)
    assert plan.status == "basic", plan.to_dict()
    req = plan.sub_goals[0].request
    assert req["type"] == "ein_q_upper", req
    assert req["power"] == "2" and req["comparison"] == "<"
    assert req["rational"] == "7/5", req

    # Ein(2) > 1 -> 下界核（不重定向）
    plan = decompose("Ein(2) > 1", REGISTRY)
    req = plan.sub_goals[0].request
    assert req["type"] == "ein_q" and req["comparison"] == ">", req

    # 右侧叶子：7/5 > Ein(2) 整理后仍走 < 的上界核
    plan = decompose("7/5 > Ein(2)", REGISTRY)
    req = plan.sub_goals[0].request
    assert req["type"] == "ein_q_upper" and req["comparison"] == "<", req
    assert req["rational"] == "7/5", req
    print("[OK] decompose 方向路由：< 上界核、> 下界核、右侧叶子整理正确")


# ---------- 端到端文本 ----------

def test_text_e2e():
    for text in ("Ein(2) < 7/5", "Ein(2) > 1", "Ein(1/2) < 1/2"):
        res = handle_text(text)
        assert res["success"], (text, res)
        assert "Ein" in res["equation"], res["equation"]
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
    # 1/x 槽 u 必须被 Ein 行强制为 1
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
    _reconstruct_and_verify("ein_q_upper", "2", "<", "7/5")
    _reconstruct_and_verify("ein_q", "2", ">", "1")
    _reconstruct_and_verify("ein_q_upper", "1/2", "<", "1/2")


# ---------- 文章 n=4 原始证书锁定 ----------

def test_article_n4_certificate():
    """文章 43 型 worked example：Ein(2)<7/5，n=4，
    多项式 1/x+(27−7x)/15，上界核 2x−1+e^{−2x}。"""
    spec = REGISTRY["ein_q_upper"]
    q = sp.Rational(2)
    coeffs = {SYMS[0]: sp.Integer(1),
              SYMS[1]: sp.Rational(27, 15),
              SYMS[2]: sp.Rational(-7, 15)}
    assert spec.nonnegative(coeffs), "文章多项式应恒非负"
    integrand = spec.integrand(X, 1, 4, coeffs, q)
    integral = verify_integral(spec, integrand, X, q, None, 1)
    target = sp.Rational(7, 5) - EIN(q)
    assert sp.simplify(integral - target) == 0, (integral, target)
    # 数值上确为正的小间隙：7/5 − Ein(2) ≈ 0.0807366
    gap = mp.mpf("1.4") - _ein_series(q)
    assert mp.mpf("0.0807") < gap < mp.mpf("0.0808"), gap
    print(f"[OK] 文章 n=4 证书复现：积分 = 7/5 − Ein(2) ≈ {mp.nstr(gap, 8)}")


# ---------- 助手矩闭式 vs mpmath ----------

def _ein_series(q, dps=50):
    q = mp.mpf(str(q))
    s = mp.mpf(0)
    for k in range(1, 300):
        term = ((-1) ** (k + 1)) * q ** k / (k * mp.factorial(k))
        s += term
        if abs(term) < mp.mpf("1e-45"):
            break
    return s


def _assistant_numeric(spec, n, coeffs, q):
    cd = {SYMS[i]: sp.Rational(v) for i, v in enumerate(coeffs)}
    expr = spec.integrand(X, 1, n, cd, sp.Rational(q), 1)
    closed = spec.integral_assistant(X, expr, sp.Integer(0), sp.Integer(1),
                                     sp.Rational(q), None, 1)
    closed = closed.subs(EIN(sp.Rational(q)), sp.Float(str(_ein_series(q)), 50))
    return mp.mpf(str(sp.N(closed, 50)))


def _quad_numeric(spec, n, coeffs, q):
    cd = {SYMS[i]: sp.Rational(v) for i, v in enumerate(coeffs)}
    expr = spec.integrand(X, 1, n, cd, sp.Rational(q), 1)
    f = sp.lambdify(X, expr, "mpmath")
    return mp.quad(f, [0, 1])


def test_moment_mpmath():
    cases = [
        ("ein_q", 0, (1, 0, 0), 2),
        ("ein_q_upper", 4, (1, sp.Rational(27, 15), sp.Rational(-7, 15)), 2),
        ("ein_q", 4, (1, sp.Rational(-8, 15), sp.Rational(1, 5)), 2),
        ("ein_q_upper", 2, (1, sp.Rational(3, 4), sp.Rational(1, 7)), 3),
    ]
    for tname, n, co, q in cases:
        spec = REGISTRY[tname]
        a = _assistant_numeric(spec, n, co, q)
        b = _quad_numeric(spec, n, co, q)
        err = abs(a - b)
        assert err < mp.mpf("1e-25"), (tname, n, q, err, a, b)
        print(f"[OK] 矩闭式 {tname} n={n} q={q} 对 mpmath err={mp.nstr(err, 2)}")


def main() -> int:
    test_leaf_recognition()
    test_decompose_routing()
    test_text_e2e()
    test_solver_cases()
    test_article_n4_certificate()
    test_moment_mpmath()
    print("\nEin(q) 模板用例全部通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
