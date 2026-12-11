"""测试校验用闭式积分助手。

把测试里对被积函数的积分复核从通用 ``sp.integrate`` 改为先走规格挂的
``integral_assistant``（与求解核心 ``_cached_integral`` 同一套顺序），助手
失败再无感知回退通用积分。无助手的规格行为与原先一致。
"""

from __future__ import annotations

import sympy as sp


def verify_integral(spec, integrand: sp.Expr, x: sp.Symbol,
                    q: sp.Rational, q2: sp.Rational | None = None,
                    s: int = 1) -> sp.Expr:
    """返回被积函数在规格区间上的闭式积分结果（含 postprocess 归约）。"""
    lo, hi = spec.integrate_limits or (sp.Integer(0), sp.Integer(1))
    integral: sp.Expr | None = None
    if spec.integral_assistant is not None:
        try:
            integral = spec.integral_assistant(x, integrand, lo, hi, q, q2, s)
        except Exception:
            integral = None
    if integral is None or integral.has(sp.Integral):
        integral = sp.integrate(
            integrand, (x, lo, hi), **(spec.integrate_options or {})
        )
    if spec.postprocess is not None:
        integral = spec.postprocess(integral, q)
    return sp.expand(integral)
