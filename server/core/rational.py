"""有理数解析工具：全程使用 SymPy Rational，避免浮点误差。"""

from __future__ import annotations

from fractions import Fraction

import sympy as sp


def parse_rational(text: str) -> sp.Rational:
    """把 "3"、"22/7"、"-1/2"、"2.63"、"1e-3" 解析为 sp.Rational。

    小数与指数写法先经 ``Fraction`` 精确转成分数（不经过二进制浮点），
    非法格式（含分母为 0）抛 ValueError。
    """
    if text is None:
        raise ValueError("有理数为空")
    s = str(text).strip()
    if not s:
        raise ValueError("有理数为空")
    try:
        f = Fraction(s)
    except (ValueError, ZeroDivisionError):
        raise ValueError(f"有理数格式非法: {s}")
    return sp.Rational(f.numerator, f.denominator)
