"""有理界选取（规划辅助，不参与证明判定）。

- :func:`rational_in_interval`：Stern–Brocot 搜索分母受限、落在区间内的有理数；
- :func:`split_product`：把右端有理数 r 拆成两个正有理界 ``p1·p2 = r``。

注意：本模块只在选界阶段做数值逼近；最终不等式证明仍由本地求解核心在
有理数精确运算下独立完成，这里的浮点结果不进入非负判定。
"""

from __future__ import annotations

import sympy as sp


def rational_in_interval(lo: float, hi: float, max_denom: int = 1000) -> sp.Rational | None:
    """在区间 ``(lo, hi)`` 内找一个分母不超过 ``max_denom`` 的有理数；找不到返回 None。"""
    if lo > hi:
        lo, hi = hi, lo
    ln, ld = 0, 1
    rn, rd = 1, 0  # 右端 +∞
    while True:
        mn, md = ln + rn, ld + rd
        if md > max_denom:
            return None
        value = mn / md
        if value < lo:
            ln, ld = mn, md
        elif value > hi:
            rn, rd = mn, md
        else:
            return sp.Rational(mn, md)


def middle_rational(lo: float, hi: float, max_denom: int = 1000) -> sp.Rational | None:
    """成对不等式的中间值 c：落在 ``(hi 侧, lo 侧)`` 之间的有理数。"""
    return rational_in_interval(lo, hi, max_denom)


def split_product(r: sp.Rational, max_denom: int = 1000) -> tuple[str, str]:
    """把正有理数 r 拆成 ``p1·p2 = r``，p1 取接近 √r 的小分母有理数。"""
    p1, p2 = split_product_n(r, 2, max_denom)
    return p1, p2


def split_product_n(r: sp.Rational, k: int,
                    max_denom: int = 1000) -> list[str]:
    """把正有理数 r 拆成 k 个正有理界 ``p1·…·pk = r``。

    前 k−1 个界各取接近 r^(1/k) 的小分母有理数，末项取余项以保证乘积精确等于 r。
    """
    r = sp.Rational(r)
    if r <= 0:
        raise ValueError("乘积拆分要求右端为正有理数")
    if k <= 1:
        return [str(r)]
    root = float(sp.Pow(r, sp.Rational(1, k)))
    bounds: list[sp.Rational] = []
    rem = r
    for _ in range(k - 1):
        p = rational_in_interval(root * 0.97, root * 1.03, max_denom)
        if p is None:
            p = sp.Rational(1)
        bounds.append(p)
        rem = rem / p
    bounds.append(rem)
    return [str(b) for b in bounds]
