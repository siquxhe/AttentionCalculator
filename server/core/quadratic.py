"""二次数域 K=Q(√d) 元素层（Route A 数域改造）。

求解器系数域从 ℚ 扩到纯二次扩张 ``K=Q(√d)``：q 为有理数且 q>1 时
``u=√(q²−1)`` 的平方是有理数，去平方因子后落在某个 ``K=Q(√d)``，
``d>0`` 无平方因子。元素存有理对 ``(r0, r1)``（``r0 + r1·√d``），全程
用 SymPy Rational 精确运算，符号判定走代数数平方比较，不用浮点。

本模块只做元素的表示、算术、精确符号与 LaTeX 渲染；线性方程组仍由
``core/solver.py`` 在 SymPy 上求解，解出后归约到本层做非负检验与排版。
"""

from __future__ import annotations

import math

import sympy as sp


def squarefree_part(n: int) -> int:
    """返回整数 n 的无平方因子部分（提取所有偶次平方因子）。"""
    n = abs(int(n))
    if n == 0:
        return 1
    out = 1
    p = 2
    while p * p <= n:
        parity = 0
        while n % p == 0:
            n //= p
            parity ^= 1
        if parity:
            out *= p
        p = 3 if p == 2 else p + 2
    if n > 1:
        out *= n
    return out


def field_for(q: sp.Rational) -> tuple[int, sp.Pow]:
    """由自变量 q>1 取二次域 ``K=Q(√d)``，返回 ``(d, √d)``。

    ``u²=q²−1`` 是有理数；写成分母 ``a/b``，则 ``√(a/b)=√(ab)/b``，
    去平方因子后 ``√(ab)=k·√d``，域即 ``Q(√d)``。
    """
    u2 = sp.Rational(q) ** 2 - 1
    num, den = u2.as_numer_denom()
    prod = int(num * den)
    d = squarefree_part(prod)
    return d, sp.sqrt(d)


class Quad:
    """``K=Q(√d)`` 元素 ``r0 + r1·√d``；``r0, r1`` 为 SymPy Rational。"""

    __slots__ = ("r0", "r1", "d", "root")

    def __init__(self, r0: sp.Rational, r1: sp.Rational, d: int,
                 root: sp.Pow | None = None):
        self.r0 = sp.Rational(r0)
        self.r1 = sp.Rational(r1)
        self.d = d
        self.root = root if root is not None else sp.sqrt(d)

    # ------------------------------------------------------------------ #
    # 构造
    # ------------------------------------------------------------------ #
    @classmethod
    def zero(cls, d: int, root: sp.Pow | None = None) -> "Quad":
        return cls(0, 0, d, root)

    @classmethod
    def from_expr(cls, expr: sp.Expr, d: int,
                  root: sp.Pow | None = None) -> "Quad":
        """把 ``a+b√d`` 形式的 SymPy 表达式拆成有理对；域外元素抛 ValueError。"""
        root = root if root is not None else sp.sqrt(d)
        e = sp.simplify(expr)
        b = sp.Rational(sp.simplify(e.coeff(root)))
        rest = sp.simplify(e - b * root)
        if not rest.is_rational:
            raise ValueError(f"表达式不在 Q(√{d}) 内: {expr}")
        return cls(rest, b, d, root)

    @classmethod
    def from_expr_auto(cls, expr: sp.Expr) -> "Quad":
        """自动定位表达式中的 √d 因子构造 Quad；纯有理数返回 b=0 的 K 元素。"""
        e = sp.simplify(expr)
        roots = [a for a in e.atoms(sp.Pow)
                 if a.exp == sp.Rational(1, 2) and a.base.is_Integer]
        if not roots:
            if not e.is_rational:
                raise ValueError(f"无法识别二次域元素: {expr}")
            return cls(e, 0, 1, sp.Integer(1))
        root = roots[0]
        d = squarefree_part(int(root.base))
        return cls.from_expr(e, d, sp.sqrt(d))

    # ------------------------------------------------------------------ #
    # 算术
    # ------------------------------------------------------------------ #
    @property
    def expr(self) -> sp.Expr:
        return sp.expand(self.r0 + self.r1 * self.root)

    @property
    def is_rational(self) -> bool:
        return self.r1 == 0

    def __add__(self, other: "Quad") -> "Quad":
        o = _as_quad(other, self)
        return Quad(self.r0 + o.r0, self.r1 + o.r1, self.d, self.root)

    def __sub__(self, other: "Quad") -> "Quad":
        o = _as_quad(other, self)
        return Quad(self.r0 - o.r0, self.r1 - o.r1, self.d, self.root)

    def __neg__(self) -> "Quad":
        return Quad(-self.r0, -self.r1, self.d, self.root)

    def __mul__(self, other: "Quad") -> "Quad":
        o = _as_quad(other, self)
        r0 = self.r0 * o.r0 + self.d * self.r1 * o.r1
        r1 = self.r0 * o.r1 + self.r1 * o.r0
        return Quad(r0, r1, self.d, self.root)

    def inv(self) -> "Quad":
        a, b = self.r0, self.r1
        denom = a * a - self.d * b * b
        if denom == 0:
            raise ZeroDivisionError("二次域元素为零，无逆元")
        return Quad(a / denom, -b / denom, self.d, self.root)

    def __truediv__(self, other: "Quad") -> "Quad":
        return self * other.inv()

    # ------------------------------------------------------------------ #
    # 精确符号判定（代数数平方比较，不用浮点）
    # ------------------------------------------------------------------ #
    def is_nonneg(self) -> bool:
        """``r0 + r1√d ≥ 0`` 的精确判定。"""
        a, b, d = self.r0, self.r1, self.d
        if b == 0:
            return a >= 0
        if a >= 0 and b >= 0:
            return True
        if a < 0 and b < 0:
            return False
        # 一正一负：比较 |a| 与 |b|√d，两边平方（d>0）
        return b * b * d >= a * a if b > 0 else a * a >= b * b * d

    def as_rational(self) -> sp.Rational | None:
        return self.r0 if self.is_rational else None

    # ------------------------------------------------------------------ #
    # LaTeX
    # ------------------------------------------------------------------ #
    def latex(self) -> str:
        if self.r1 == 0:
            return sp.latex(self.r0)

        def root_term(coef: sp.Rational) -> str:
            if abs(coef) == 1:
                return f"\\sqrt{{{self.d}}}"
            return f"{sp.latex(abs(coef))}\\sqrt{{{self.d}}}"

        if self.r0 == 0:
            return f"-{root_term(self.r1)}" if self.r1 < 0 else root_term(self.r1)
        sign = "+" if self.r1 > 0 else "-"
        return f"{sp.latex(self.r0)} {sign} {root_term(self.r1)}"

    def __repr__(self) -> str:
        return f"Quad({self.r0}, {self.r1}, d={self.d})"


def _as_quad(other: "Quad", ref: Quad) -> Quad:
    if isinstance(other, Quad):
        return other
    return Quad(sp.Rational(other), 0, ref.d, ref.root)
