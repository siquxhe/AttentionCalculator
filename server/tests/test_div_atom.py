"""可加性 Div 原子（商基准）核心支持测试。

门②：ln A 函数方程 `ln A=[ln(2π)+γ−ζ′(2)/ζ(2)]/12` 需要把商基准
`ζ′(2)/ζ(2)` 作为**可加性** basis 原子参与目标差式构造与矩结果归约。
本测试锁定核心两条路径：

1. `_decompose` 把表达式中的商项按有理系数匹配到 Div 基准（直除 / 乘逆 /
   有理倍数 / 负系数 / 不同分母不误配）；
2. `_solve_one` 端到端接受 Div 主原子与「Div 主原子 + 其余基准」的混合线性
   目标，线性方程组、非负校验、等式校验全部通过。

直接运行：python server/tests/test_div_atom.py
"""

from __future__ import annotations

import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.solver import TypeSpec, _decompose, _solve_one

# 占位原子：P 对应 ζ′(2)，Q 对应 ζ(2)，D=P/Q 为商基准
P = sp.Symbol("zp2")
Q = sp.Symbol("z2")
D = P / Q
G = sp.EulerGamma
x = sp.symbols("x")


# ---------- 1. 归约匹配 ----------

def _decomp(expr, basis):
    coefs, rest = _decompose(sp.expand(expr), basis)
    return [sp.simplify(c) for c in coefs], sp.simplify(rest)


def test_div_direct_and_inverse_power():
    basis = [D, G]
    coefs, rest = _decomp(sp.Rational(3, 2) * P / Q + 2 * G, basis)
    assert coefs == [sp.Rational(3, 2), 2] and rest == 0
    # 乘逆形式 P·Q⁻¹ 同样匹配
    coefs, rest = _decomp(3 * P * Q ** -1, basis)
    assert coefs == [3, 0] and rest == 0
    print("[OK] 商基准直除 / 乘逆形式均按有理系数匹配")


def test_div_rational_multiples():
    basis = [2 * P / Q, G]
    # 项 P/Q 对基准 2P/Q 的系数为 1/2
    coefs, _ = _decomp(P / Q, basis)
    assert coefs[0] == sp.Rational(1, 2)
    # 分子分母各带有理因子 (2A)/(3B) 对 A/B 的系数 2/3
    basis2 = [D, G]
    coefs, rest = _decomp(sp.Rational(2, 3) * P / Q, basis2)
    assert coefs == [sp.Rational(2, 3), 0] and rest == 0
    print("[OK] 商基准分子/分母有理倍数按比值换算")


def test_div_negative_and_unmatched():
    basis = [D, G]
    coefs, rest = _decomp(-P / Q, basis)
    assert coefs == [-1, 0] and rest == 0
    # 不同分母不误配：P/C 不归到 P/Q
    C = sp.Symbol("C")
    coefs, rest = _decomp(P / C, basis)
    assert coefs == [0, 0] and rest == P / C
    print("[OK] 负商正确取号；不同分母商项不误匹配")


def test_div_mixed_combo():
    basis = [D, G]
    expr = sp.Rational(5, 2) * P / Q + 3 * G + sp.Rational(2, 7)
    coefs, rest = _decomp(expr, basis)
    assert coefs == [sp.Rational(5, 2), 3] and rest == sp.Rational(2, 7)
    print("[OK] 商 + γ + 有理混合线性组合归约")


# ---------- 2. 端到端求解 ----------

def _probe_spec() -> TypeSpec:
    """合成规格：矩 = c0·D + c1·G；核取占位 ln x，助手现场归约。"""

    def integrand(x, m, n, coeffs, q, s=1):
        a, b = list(coeffs.values())
        return (a + b * x) * sp.log(x)

    def assistant(x, expr, lo, hi, q, q2, s):
        if expr.is_zero:
            return sp.Integer(0)
        rest = sp.Integer(1)
        for f in expr.as_ordered_factors():
            if f.func is sp.log:
                continue
            rest = rest * f
        poly = sp.expand(rest).as_poly(x)
        cc = list(reversed(poly.all_coeffs()))
        c0 = cc[0] if len(cc) > 0 else sp.Integer(0)
        c1 = cc[1] if len(cc) > 1 else sp.Integer(0)
        return c0 * D + c1 * G

    return TypeSpec(
        name="div_probe",
        n_vars=2,
        constant=lambda q: D,
        basis=lambda q: [G],
        integrand=integrand,
        nonnegative=lambda c: list(c.values())[0] >= 0 and sum(c.values()) >= 0,
        render_integrand=lambda m, n, c, q, s: "probe",
        integral_assistant=assistant,
    )


def test_end_to_end_div_main():
    spec = _probe_spec()
    res = _solve_one(spec, "1", ">", "0", max_order=2, timeout=10.0)
    assert res["success"]
    assert res["parameters"]["a_val"] == "1"
    assert res["parameters"]["b_val"] == "0"
    print("[OK] 端到端：Div 主原子目标差式求解并通过等式校验")


def test_end_to_end_mixed_div_target():
    spec = _probe_spec()
    # 目标：D + (1/3)·G > 0；main 系数 1，basis G 系数 1/3，const 0
    res = _solve_one(
        spec, "1", ">", "0", max_order=2, timeout=10.0,
        target={"main": 1, "basis": [sp.Rational(1, 3)], "const": 0},
    )
    assert res["success"]
    assert res["parameters"]["a_val"] == "1"
    assert res["parameters"]["b_val"] == "1/3"
    print("[OK] 端到端：Div 主原子 + 基准系数混合线性目标求解")


def main() -> int:
    test_div_direct_and_inverse_power()
    test_div_rational_multiples()
    test_div_negative_and_unmatched()
    test_div_mixed_combo()
    test_end_to_end_div_main()
    test_end_to_end_mixed_div_target()
    print("\n可加性 Div 原子用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
