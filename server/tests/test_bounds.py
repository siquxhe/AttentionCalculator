"""有理界选取模块验收。

直接运行：python server/tests/test_bounds.py
"""

from __future__ import annotations

import pathlib
import sys

import sympy as sp

SERVER_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SERVER_DIR))

from orchestrator.bounds import (middle_rational, rational_in_interval,
                                 split_product, split_product_n)


def test_interval_hit():
    assert rational_in_interval(1.4, 1.6, 10) == sp.Rational(3, 2)
    assert rational_in_interval(3.14, 3.15, 100) == sp.Rational(22, 7)
    # 区间内无小分母有理数时返回 None
    assert rational_in_interval(0.1, 0.11, 3) is None
    print("[OK] 区间内有理搜索")


def test_middle():
    c = middle_rational(2.718, 3.142, 100)
    assert c is not None and 2.718 < float(c) < 3.142
    print("[OK] 成对中间值选取")


def test_split_product():
    p1, p2 = split_product(sp.Rational(22))
    assert sp.Rational(p1) * sp.Rational(p2) == 22
    p1, p2 = split_product(sp.Rational(25, 9))
    assert sp.Rational(p1) * sp.Rational(p2) == sp.Rational(25, 9)
    print("[OK] 乘积有理界拆分")


def test_split_product_n():
    for r, k in [(22, 2), (22, 3), (25, 9), (7, 4)]:
        bounds = split_product_n(sp.Rational(r), k)
        assert len(bounds) == k
        prod = sp.Rational(1)
        for b in bounds:
            prod *= sp.Rational(b)
        assert prod == sp.Rational(r), (r, k, bounds)
    print("[OK] 多因子乘积有理界拆分")


def main() -> int:
    test_interval_hit()
    test_middle()
    test_split_product()
    test_split_product_n()
    print("\n选界模块全部用例通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
