"""双参数模板结构测试：e^{q1}·sin/cos q2（第 28/29 类）。

只校验规格接线、双参标记与被积函数/基准项构造，不跑慢速现场积分。
直接运行：python server/tests/test_exp_trig.py
"""

from __future__ import annotations

import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from orchestrator.schema import REQUEST_SCHEMA, SUPPORTED_TYPES
from orchestrator.expression import parse_side, Leaf
from orchestrator.decompose import decompose, _merge_dual_product
from specs.registry import REGISTRY


def test_registered():
    for t in ("e_sin_q", "e_cos_q"):
        assert t in REGISTRY, t
        assert t in SUPPORTED_TYPES, t
    print("[OK] e_sin_q / e_cos_q 已注册并在 schema 枚举中")


def test_dual_param_spec():
    for name in ("e_sin_q", "e_cos_q"):
        spec = REGISTRY[name]
        assert spec.dual_param is True
        assert spec.n_vars == 3
        assert spec.power_role == "argument"
    print("[OK] 双参标记、待定系数个数与自变量角色正确")


def test_constant_basis_integrand():
    q1, q2 = sp.Rational(3), sp.Rational(3, 5)
    x = sp.symbols("x")

    sin_spec = REGISTRY["e_sin_q"]
    assert sp.simplify(sin_spec.constant(q1, q2) - sp.exp(q1) * sp.sin(q2)) == 0
    basis = sin_spec.basis(q1, q2)
    assert len(basis) == 1
    assert sp.simplify(basis[0] - sp.exp(q1) * sp.cos(q2)) == 0

    cos_spec = REGISTRY["e_cos_q"]
    assert sp.simplify(cos_spec.constant(q1, q2) - sp.exp(q1) * sp.cos(q2)) == 0
    basis_c = cos_spec.basis(q1, q2)
    assert sp.simplify(basis_c[0] - sp.exp(q1) * sp.sin(q2)) == 0

    coeffs = {"a": sp.Rational(1), "b": sp.Rational(2), "c": sp.Rational(3)}
    f = sin_spec.integrand(x, 1, 1, coeffs, q1, q2)
    expect = x * (1 - x) * (1 + 2 * x + 3 * x ** 2) * sp.exp(q1 * x) * sp.sin(q2 * x)
    assert sp.simplify(f - expect) == 0
    print("[OK] 基准项与被积函数构造正确")


def test_schema_has_power2():
    assert "power2" in REQUEST_SCHEMA["properties"]
    print("[OK] 请求 schema 含第二自变量 power2")


def test_leaf_recognition():
    cases = [
        ("e^{3}·sin(3/5)", "e_sin_q", "3", "3/5"),
        ("e^3sin(3/5)", "e_sin_q", "3", "3/5"),
        ("e^{3}·cos(3/5)", "e_cos_q", "3", "3/5"),
    ]
    for text, tname, q1, q2 in cases:
        side = parse_side(text)
        leaf = side.as_leaf()
        assert leaf is not None, text
        assert leaf.type_name == tname, (text, leaf.type_name)
        assert leaf.arg == q1 and leaf.arg2 == q2, text
        req = leaf.to_request(">", "20/3")
        assert req["type"] == tname
        assert req["power"] == q1 and req["power2"] == q2, req
    print("[OK] 双参复合叶子识别与请求 power2 构造正确")


def test_decompose_basic_dual():
    plan = decompose("e^{3}·sin(3/5) > 20/3", REGISTRY)
    assert plan.status == "basic", plan.to_dict()
    req = plan.sub_goals[0].request
    assert req["type"] == "e_sin_q"
    assert req["power"] == "3" and req["power2"] == "3/5"
    assert req["comparison"] == ">" and req["rational"] == "20/3"
    print("[OK] 复合不等式直接归约为双参数基本型子目标")


def test_merge_dual_product():
    e = Leaf(kind="func", type_name="e_q", arg="3", latex="e^{3}")
    s = Leaf(kind="func", type_name="sin_q", arg="3/5", latex="sin(3/5)")
    merged = _merge_dual_product([e, s])
    assert merged is not None
    assert merged.type_name == "e_sin_q"
    assert merged.arg == "3" and merged.arg2 == "3/5"
    # 顺序翻转同样合并
    merged_rev = _merge_dual_product([s, e])
    assert merged_rev is not None and merged_rev.type_name == "e_sin_q"
    # 非配对组合不合并
    other = Leaf(kind="func", type_name="cos_q", arg="1/2", latex="cos(1/2)")
    assert _merge_dual_product([s, other]) is None
    print("[OK] 乘积因子合并到双参数叶子（含顺序翻转）")


def main() -> int:
    test_registered()
    test_dual_param_spec()
    test_constant_basis_integrand()
    test_schema_has_power2()
    test_leaf_recognition()
    test_decompose_basic_dual()
    test_merge_dual_product()
    print("\n双参数模板结构用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
