"""π/ϖ 双基准辅助核（pi_over_varpi）验收：ϖ 上界。

核 ∫₀¹ x^{4(m−1)+2}(1−x⁴)^n (a + b x³)/√(1−x⁴) dx，
a 块落 (π/ϖ)、b 块落 π；目标 π/ϖ − π/r > 0 等价 ϖ < r。

直接运行：python server/tests/test_pi_over_varpi.py
"""

from __future__ import annotations

import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.rational import parse_rational
from core.solver import solve_request
from core.integrals.lemniscate import VARPI, dual_upper_certificate
from specs.registry import REGISTRY


# (r, 期望首可行 m, 标签)。r=3 宽松、r=27/10 更紧；均为 ϖ 的真实上界。
CASES = [
    ("3", 3, "π/ϖ > π/3  ⇔  ϖ < 3"),
    ("27/10", 13, "π/ϖ > π/(27/10)  ⇔  ϖ < 27/10"),
]

COEFF_KEYS = ["a_val", "b_val"]


def _coeffs(params: dict) -> dict:
    syms = sp.symbols("a b")
    return {syms[i]: sp.Rational(params[COEFF_KEYS[i]]) for i in range(2)}


def run_case(rational: str, expect_m: int, label: str) -> None:
    res = solve_request(REGISTRY, "pi_over_varpi", "2", ">", rational,
                        max_order=20, timeout=180.0)
    assert res["success"], f"{label}: 求解失败 {res}"

    spec = REGISTRY["pi_over_varpi"]
    q = parse_rational("2")
    r = parse_rational(rational)
    target = spec.target(q, ">", r)

    params = res["parameters"]
    m, n = params["m"], params["n"]
    assert m == expect_m, f"{label}: 期望 m={expect_m}，实际 m={m}"
    coeffs = _coeffs(params)

    x = sp.symbols("x")
    integrand = spec.integrand(x, m, n, coeffs, q)
    integral = spec.integral_assistant(x, integrand, 0, 1, q, None, 1)
    assert integral is not None, f"{label}: 助手返回 None"

    diff = sp.expand(integral - target)
    assert sp.simplify(diff) == 0, f"{label}: 积分等式不成立, diff={diff}"

    # 数值交叉核对（自定义 ϖ 符号有 evalf）。
    assert abs(float(sp.N(diff, 30))) < 1e-18, f"{label}: 数值差非零"

    assert spec.nonnegative(coeffs), f"{label}: 多项式未通过非负判定"

    # 渲染必须保留公分母（a=30/7,b=-64/15 这类带分母系数）。
    eq = res["equation"]
    assert r"\frac" in eq and r"\sqrt{1-x^{4}}" in eq, f"{label}: 渲染缺分式/根式: {eq}"
    print(f"[OK] {label}: {eq}")


def test_target_equivalence() -> None:
    """π/ϖ − π/r > 0 与 ϖ < r 等价（r>0）。"""
    q = sp.Rational(2)
    for rs in ("3", "27/10"):
        r = sp.Rational(rs)
        t = REGISTRY["pi_over_varpi"].target(q, ">", r)
        # π/ϖ − π/r = (π/rϖ)(r − ϖ)，符号与 r−ϖ 相同。
        assert sp.simplify(t - sp.pi / (r * VARPI) * (r - VARPI)) == 0
    print("[OK] 目标差式等价于 ϖ < r")


def test_registry_schema() -> None:
    from orchestrator.schema import SUPPORTED_TYPES
    assert "pi_over_varpi" in REGISTRY
    assert "pi_over_varpi" in SUPPORTED_TYPES
    spec = REGISTRY["pi_over_varpi"]
    assert spec.n_vars == 2 and spec.max_order == 20
    assert spec.constant(sp.Rational(2)) == sp.pi / VARPI
    print("[OK] registry/schema 注册与规格元数据")


def test_varpi_upper_routing() -> None:
    """ϖ<r / r>ϖ 路由到 pi_over_varpi；ϖ>r 下界仍走 lemniscate。"""
    from orchestrator.decompose import decompose
    from orchestrator.agent import handle_text

    for text, r in (("ϖ < 3", "3"), ("3 > ϖ", "3"),
                    ("varpi < 27/10", "27/10"), ("双纽线周率 < 3", "3")):
        plan = decompose(text, REGISTRY)
        assert plan.status == "basic" and plan.kind == "basic", text
        req = plan.sub_goals[0].request
        assert req["type"] == "pi_over_varpi", (text, req)
        assert req["comparison"] == ">" and req["rational"] == r, (text, req)

    for text in ("ϖ > 2", "2 < ϖ", "varpi > 9/4"):
        plan = decompose(text, REGISTRY)
        assert plan.sub_goals[0].request["type"] == "lemniscate", text

    # handle_text 端到端：ϖ < 3 经 decompose→solve 直接出证。
    res = handle_text("ϖ < 3")
    assert res.get("success") and res.get("type") == "pi_over_varpi", res
    assert res["parameters"]["m"] == 3 and res["parameters"]["n"] == 0
    print("[OK] ϖ 上界自由文本路由（含 handle_text 端到端）")


def test_coefficient_varpi_routing() -> None:
    """带非 1 系数的 ϖ：c·ϖ ? r ⇔ ϖ ? r/c（c>0），parser 归一化后按方向选核。

    上界 ϖ<r/c 走 pi_over_varpi（comparison 翻为 >、rational=r/c），
    下界 ϖ>r/c 走 lemniscate；power 统一归 1。
    """
    from orchestrator.agent import handle_text
    from orchestrator.parser import parse_text

    # (文本, 期望 type, power, comparison, rational)
    cases = [
        ("2ϖ<6", "pi_over_varpi", "1", ">", "3"),          # ϖ<3
        ("2ϖ>4", "lemniscate", "1", ">", "2"),             # ϖ>2
        ("6>2ϖ", "pi_over_varpi", "1", ">", "3"),          # 右侧常数翻转
        ("2varpi < 6", "pi_over_varpi", "1", ">", "3"),    # 英文别名
        ("3/2 varpi < 9/2", "pi_over_varpi", "1", ">", "3"),  # 分数系数
        ("2ϖ < 27/5", "pi_over_varpi", "1", ">", "27/10"),  # 右端除以 2
        # 裸 ϖ（c=1）回归，口径不得漂移
        ("ϖ<3", "pi_over_varpi", "1", ">", "3"),
        ("ϖ>2", "lemniscate", "1", ">", "2"),
    ]
    for text, t, p, op, r in cases:
        d = parse_text(text).to_dict()
        assert (d["type"], d["power"], d["comparison"], d["rational"]) == (t, p, op, r), (text, d)
    print("[OK] 带系数 ϖ 的 parser 归一化与选核（含分数系数/右侧翻转/裸 ϖ 回归）")

    # handle_text 端到端：2ϖ<6 ⇔ ϖ<3（m=3）；2ϖ>4 ⇔ ϖ>2（m=2）。
    res = handle_text("2ϖ<6")
    assert res.get("success") and res.get("type") == "pi_over_varpi", res
    assert res["parameters"]["m"] == 3, res
    res2 = handle_text("2ϖ>4")
    assert res2.get("success") and res2.get("type") == "lemniscate", res2
    assert res2["parameters"]["m"] == 2, res2
    print("[OK] 带系数 ϖ handle_text 端到端出证（上界/下界各一）")


def test_remote_client_varpi_coefficient() -> None:
    """scripts/remote_client.py 旧 varpi 键不再拒绝非 1 系数，透传 parser 归一化。"""
    scripts_dir = SERVER_DIR.parent / "scripts"
    sys.path.insert(0, str(scripts_dir))
    import remote_client as rc

    out = rc._solve_varpi("2", "<", "6", 20)
    assert out["success"] and out["type"] == "pi_over_varpi", out
    assert out["comparison"] == ">" and out["parameters"]["m"] == 3, out
    out2 = rc._solve_varpi("2", ">", "4", 20)
    assert out2["success"] and out2["type"] == "lemniscate", out2
    assert out2["comparison"] == ">" and out2["parameters"]["m"] == 2, out2
    print("[OK] remote_client 带系数 varpi 透传 parser 归一化并出证")


def test_explicit_pi_over_varpi_ratio_text() -> None:
    """显式 ``π/ϖ ? π/r`` 比值文本：约去 π 归到 ϖ 上/下界核，不再递延。

    代数：(a/b)·π/ϖ ? c·π ⇔ ϖ ? a/(bc)；``>`` 走 pi_over_varpi（ϖ<r），
    ``<`` 走 lemniscate（ϖ>r）。ϖ/π（G）与纯有理右端不得被本拦截器吞掉。
    """
    from orchestrator.agent import handle_text
    from orchestrator.decompose import decompose

    # (文本, 期望 type, comparison, rational)
    cases = [
        ("π/ϖ > π/3", "pi_over_varpi", ">", "3"),
        ("π/ϖ < π/2", "lemniscate", ">", "2"),
        ("π/3 < π/ϖ", "pi_over_varpi", ">", "3"),      # 右端比值，方向翻转
        ("π/ϖ > π·1/3", "pi_over_varpi", ">", "3"),
        ("2π/ϖ > π/3", "pi_over_varpi", ">", "6"),      # a=2,b=1,c=1/3 -> r=6
        ("π/ϖ > π/(27/10)", "pi_over_varpi", ">", "27/10"),
    ]
    for text, t, op, r in cases:
        plan = decompose(text, REGISTRY)
        assert plan.status == "basic" and plan.kind == "basic", (text, plan.status, plan.kind)
        req = plan.sub_goals[0].request
        assert (req["type"], req["comparison"], req["rational"]) == (t, op, r), (text, req)
    print("[OK] 显式 π/ϖ 比值文本路由（含方向翻转/系数/π·1/r）")

    # handle_text 端到端出证：上界 ϖ<3（m=3）、下界 ϖ>2（m=2）。
    res = handle_text("π/ϖ > π/3")
    assert res.get("success") and res.get("type") == "pi_over_varpi", res
    assert res["parameters"]["m"] == 3, res
    res2 = handle_text("π/ϖ < π/2")
    assert res2.get("success") and res2.get("type") == "lemniscate", res2
    assert res2["parameters"]["m"] == 2, res2
    print("[OK] 显式 π/ϖ 比值文本 handle_text 端到端出证")

    # 回归：ϖ/π（G）仍是 ratio pair；纯有理右端 π/ϖ<1 不被拦截。
    for text in ("ϖ/π < 1", "G > 4/5", "π/ϖ < 1"):
        plan = decompose(text, REGISTRY)
        assert plan.kind == "ratio" and plan.status == "decomposed", (
            text, plan.status, plan.kind)
    print("[OK] π/ϖ 拦截不误伤 ϖ/π(G) 与纯有理右端比值")


def test_guided_tight_upper_bounds() -> None:
    """闭式引导直出：高 m 紧上界不经 O(m·n) 暴力搜索，仍逐案严格校验。

    暴力搜索硬顶 spec.max_order=20（只能到约 ϖ<2.672）；闭式引导钩子按
    r_min(m)=2R2(m−1)/R1(m) 精确取最小 m，可在秒级出 ϖ<2.63（m=125）等紧界。
    所有返回证书仍由求解器做非负 + 严格等式校验，这里再独立复核一遍。
    """
    # 1) 闭式构造的精确越界 m（与浮点扫描一致，但这里是精确有理比较）。
    assert dual_upper_certificate(sp.Rational("334/125"))[0] == 20   # 2.672
    assert dual_upper_certificate(sp.Rational("263/100"))[0] == 125  # 2.63
    assert dual_upper_certificate(sp.Rational("21/8"))[0] == 335     # 2.625
    # 2.62 < ϖ（2.62205755…）不是真上界：引导上限内无 m 满足，不得构造证书。
    assert dual_upper_certificate(sp.Rational("262/100")) is None
    print("[OK] 闭式引导最小 m：2.672→20、2.63→125、2.625→335；假上界 2.62 拒绝")

    # 2) 钩子只服务 ϖ 上界（comparison==">"）；下界 "<" 回退 lemniscate 单核。
    spec = REGISTRY["pi_over_varpi"]
    assert spec.guided_certificate is not None
    assert spec.guided_certificate(
        spec, sp.Rational(1), "<", sp.Rational("3"), None, [], 20) is None
    print("[OK] 引导钩子方向门控：仅 '>' 上界，'<' 回退通用搜索")

    # 3) 端到端：即使调用方仍传 max_order=20，ϖ<2.63 也由引导直出 m=125。
    for rational, expect_m in (("334/125", 20), ("263/100", 125)):
        res = solve_request(REGISTRY, "pi_over_varpi", "1", ">", rational,
                             max_order=20, timeout=180.0)
        assert res["success"], f"{rational}: {res}"
        params = res["parameters"]
        assert params["m"] == expect_m and params["n"] == 0, (rational, params)

        q = parse_rational("1")
        r = parse_rational(rational)
        target = spec.target(q, ">", r)
        coeffs = _coeffs(params)
        x = sp.symbols("x")
        integrand = spec.integrand(x, params["m"], params["n"], coeffs, q)
        integral = spec.integral_assistant(x, integrand, 0, 1, q, None, 1)
        assert integral is not None
        assert sp.simplify(sp.expand(integral - target)) == 0, rational
        assert abs(float(sp.N(integral - target, 30))) < 1e-18, rational
        assert spec.nonnegative(coeffs), rational
        assert r"\sqrt{1-x^{4}}" in res["equation"]
        print(f"[OK] 引导端到端 ϖ<{rational}（m={expect_m}）等式/非负/渲染均通过")


def test_decimal_rational_input() -> None:
    """小数右端/系数精确转分数：ϖ<2.63 等自然语言与 CLI 小数写法可用。

    小数经 Fraction 精确归一（不经过二进制浮点），parser 规范化为分数字符串后
    再走同一套引导证书；非法有理数仍报错。
    """
    from core.rational import parse_rational
    from orchestrator.parser import parse_text, ParseError
    from orchestrator.agent import handle_text

    assert parse_rational("2.63") == sp.Rational(263, 100)
    assert parse_rational("0.5") == sp.Rational(1, 2)
    assert parse_rational("1e-3") == sp.Rational(1, 1000)
    assert parse_rational("3.0") == sp.Rational(3)
    for bad in ("abc", "1/0", ""):
        try:
            parse_rational(bad)
        except ValueError:
            pass
        else:
            raise AssertionError(f"非法有理数未拒绝: {bad!r}")

    # parser：小数右端规范化为精确分数，方向/选核不变。
    for text in ("ϖ < 2.63", "ϖ<2.63", "varpi < 2.63", "2.63 > ϖ"):
        d = parse_text(text).to_dict()
        assert d["type"] == "pi_over_varpi" and d["comparison"] == ">", (text, d)
        assert d["rational"] == "263/100", (text, d["rational"])

    # 小数系数 + 小数右端：0.5ϖ < 1.315 ⇔ ϖ < 2.63。
    d = parse_text("0.5ϖ < 1.315").to_dict()
    assert (d["type"], d["power"], d["comparison"], d["rational"]) == (
        "pi_over_varpi", "1", ">", "263/100"), d

    # 端到端自然语言出证（引导 m=125）。
    for text in ("ϖ < 2.63", "0.5ϖ < 1.315"):
        res = handle_text(text)
        assert res.get("success") and res.get("type") == "pi_over_varpi", (text, res)
        assert res["parameters"]["m"] == 125, (text, res["parameters"])

    # 非法小数/结构仍由 parser 拒绝（不静默当成基本型）。
    try:
        parse_text("ϖ < 2.63.1")
    except ParseError:
        pass
    else:
        raise AssertionError("畸形小数未被拒绝")
    print("[OK] 小数/指数有理数精确解析、parser 规范化与 ϖ<2.63 端到端")


def main() -> int:
    for rational, expect_m, label in CASES:
        run_case(rational, expect_m, label)
    test_target_equivalence()
    test_registry_schema()
    test_varpi_upper_routing()
    test_coefficient_varpi_routing()
    test_remote_client_varpi_coefficient()
    test_explicit_pi_over_varpi_ratio_text()
    test_guided_tight_upper_bounds()
    test_decimal_rational_input()
    print("\nπ/ϖ 双基准 ϖ 上界核用例全部通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
