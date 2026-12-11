"""二次数域 K=Q(√d) 元素层单元验收（Route A 数域改造）。

覆盖：平方因子提取、域识别、有理对拆分、算术、逆元、精确符号判定、LaTeX。

直接运行：python server/tests/test_quadratic.py
"""

from __future__ import annotations

import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from core.quadratic import Quad, field_for, squarefree_part


def test_squarefree():
    assert squarefree_part(1) == 1
    assert squarefree_part(4) == 1
    assert squarefree_part(12) == 3
    assert squarefree_part(20) == 5
    assert squarefree_part(45) == 5
    print("[OK] 平方因子提取")


def test_field_for():
    d, root = field_for(sp.Rational(3, 2))
    assert d == 5
    assert root == sp.sqrt(5)
    d2, _ = field_for(sp.Rational(5, 3))
    # q²−1 = 25/9−1 = 16/9，prod=16·9=144=12²，d=1（退化为 ℚ）
    assert d2 == 1
    print("[OK] 二次域识别（含退化到 ℚ）")


def test_split_and_arithmetic():
    d, root = field_for(sp.Rational(3, 2))
    u = sp.sqrt(sp.Rational(3, 2) ** 2 - 1)
    inv_u = Quad.from_expr(1 / u, d, root)
    uq = Quad.from_expr(u, d, root)
    prod = uq * inv_u
    assert prod.is_rational and prod.r0 == 1
    a = Quad(sp.Rational(3, 2), sp.Rational(1, 4), d)
    b = Quad(sp.Rational(-1), sp.Rational(2), d)
    s = a + b
    assert s.r0 == sp.Rational(1, 2) and s.r1 == sp.Rational(9, 4)
    q = a / b
    # 商落在 Q(√5)，还原为表达式后与 sympy 直算一致
    assert sp.simplify(q.expr - a.expr / b.expr) == 0
    print("[OK] 有理对拆分、加减乘除与逆元")


def test_sign_exact():
    d = 5
    root = sp.sqrt(5)
    cases = [
        (sp.Rational(1, 2), True),
        (sp.Rational(-1), False),
        (sp.sqrt(5) - 2, True),    # ≈0.236
        (2 - sp.sqrt(5), False),   # ≈−0.236
        (sp.sqrt(5) / 2, True),
        (sp.Integer(0), True),
        (-sp.sqrt(5), False),
    ]
    for val, expected in cases:
        z = Quad.from_expr_auto(val)
        assert z.is_nonneg() == expected, f"{val} 符号判定错误"
    print("[OK] 代数数精确符号判定")


def test_latex():
    d = 5
    assert Quad(sp.Rational(1, 2), 0, d).latex() == sp.latex(sp.Rational(1, 2))
    z = Quad(sp.Rational(-15, 4), sp.Rational(155, 64), d)
    txt = z.latex()
    assert "\\sqrt{5}" in txt and "-" in txt
    pure = Quad(0, sp.Rational(2, 5), d)
    assert pure.latex() == "\\frac{2}{5}\\sqrt{5}"
    print("[OK] K 元素 LaTeX 排版")


def main() -> int:
    test_squarefree()
    test_field_for()
    test_split_and_arithmetic()
    test_sign_exact()
    test_latex()
    print("\n二次数域元素层用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
