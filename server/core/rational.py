"""有理数解析工具：全程使用 SymPy Rational，避免浮点误差。"""

from __future__ import annotations

import sympy as sp


def parse_rational(text: str) -> sp.Rational:
    """把 "3"、"22/7"、"-1/2" 解析为 sp.Rational。非法格式抛 ValueError。"""
    if text is None:
        raise ValueError("有理数为空")
    s = str(text).strip()
    if not s:
        raise ValueError("有理数为空")
    if "/" in s:
        num, den = s.split("/", 1)
        num = num.strip()
        den = den.strip()
        if not den or int(den) == 0:
            raise ValueError(f"分母非法: {s}")
        return sp.Rational(int(num), int(den))
    return sp.Rational(int(s))
