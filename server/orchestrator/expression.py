"""复合不等式的轻量表达式识别（骨架版）。

只做确定性的结构识别，不做任何算术与符号化简：
- 叶子：有理数、带系数的 pi/e、e^q、ln q、sin/cos/sinh/cosh q、sin/cos(πq)；
- 组合：乘积（A·B）、比值（A/B）。

识别结果交给 decompose.py 做分类与拆分；无法归约到上述结构的表达式
保持原始文本，由规划器标记为 deferred。
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from core.rational import parse_rational

_RATIONAL_RE = r"-?\d+(?:/\d+)?"

# 常量别名 -> 内部类型名（coefficient 角色）
CONST_ALIASES: dict[str, str] = {
    "π": "pi",
    "pi": "pi",
    "e": "e",
}

# 函数名 -> 内部类型名（argument 角色）
FUNC_ALIASES: dict[str, str] = {
    "ln": "ln_q",
    "sin": "sin_q",
    "cos": "cos_q",
    "sinh": "sinh_q",
    "cosh": "cosh_q",
    "tan": "tan_q",
    "cot": "cot_q",
    "tanh": "tanh_q",
    "coth": "coth_q",
    "arctan": "arctan_q",
    "arccot": "arccot_q",
    "artanh": "artanh_q",
    "arcoth": "arcoth_q",
    "arsinh": "arsinh_q",
    "asinh": "arsinh_q",
    "arcosh": "arcosh_q",
    "arccosh": "arcosh_q",
    "arcsin": "arcsin_q",
    "arccos": "arccos_q",
}

# 排版归一化时需要去掉的 LaTeX 反斜杠
_LATEX_NAMES = ["pi", "ln", "sin", "cos", "sinh", "cosh", "arsinh", "asinh",
                "arcsin", "arccos", "zeta", "psi", "ein", "li2", "erf"]


@dataclass
class Leaf:
    """一个可识别的表达式叶子。"""

    kind: str                       # rational | const | func
    type_name: str | None = None    # const/func 对应的注册表类型
    coefficient: str = "1"          # 叶子前的有理系数（const 为系数，func 多为 1）
    arg: str = ""                   # func 的第一自变量 q1；rational 的数值
    arg2: str = ""                  # 双参数类型的第二自变量 q2（单参数留空）
    latex: str = ""

    def is_rational(self) -> bool:
        return self.kind == "rational"

    def to_request(self, comparison: str, rational: str) -> dict:
        """把叶子转成基本型请求；const 用系数，func 用自变量 q1，双参类型带 power2。"""
        if self.kind == "const":
            return {"type": self.type_name, "power": self.coefficient,
                    "comparison": comparison, "rational": rational}
        req = {"type": self.type_name, "power": self.arg,
               "comparison": comparison, "rational": rational}
        if self.arg2:
            req["power2"] = self.arg2
        return req


@dataclass
class Side:
    """不等式一侧：叶子或乘积/比值组合。"""

    op: str                         # leaf | product | ratio
    parts: list[object] = field(default_factory=list)
    raw: str = ""

    def as_leaf(self) -> Leaf | None:
        return self.parts[0] if self.op == "leaf" and isinstance(self.parts[0], Leaf) else None


def _normalize_side(s: str) -> str:
    s = s.strip()
    s = s.replace("（", "(").replace("）", ")")
    s = s.replace("−", "-").replace("–", "-").replace("—", "-")
    s = s.replace("·", "·").replace("×", "·").replace("*", "·")
    s = s.replace("^{", "^ {").replace("}", " }")
    # Unicode 上标数字 -> ^N（π³ -> π^3）
    for sup, digit in {"⁰": "0", "¹": "1", "²": "2", "³": "3", "⁴": "4",
                        "⁵": "5", "⁶": "6", "⁷": "7", "⁸": "8", "⁹": "9"}.items():
        s = s.replace(sup, f"^{digit}")
    # 去掉 LaTeX 反斜杠：\pi -> pi，\ln -> ln
    for name in _LATEX_NAMES:
        s = s.replace(f"\\{name}", name)
    s = re.sub(r"\s+", "", s)
    return s


def _strip_balanced_parens(s: str) -> str:
    """反复剥除配对的最外层括号；首尾括号不配对则保留，避免误剥造成结构错乱。"""
    prev = None
    while prev != s:
        prev = s
        s = s.strip()
        if len(s) >= 2 and s[0] == "(" and s[-1] == ")":
            depth = 0
            balanced = True
            for ch in s[1:-1]:
                if ch == "(":
                    depth += 1
                elif ch == ")":
                    depth -= 1
                    if depth < 0:
                        balanced = False
                        break
            if balanced and depth == 0:
                s = s[1:-1]
    return s


def _match_rational(s: str) -> Leaf | None:
    if re.fullmatch(_RATIONAL_RE, s):
        return Leaf(kind="rational", arg=s, latex=s)
    return None


def _match_exp(s: str) -> Leaf | None:
    pat = r"e\^\s*\{?\s*(" + _RATIONAL_RE + r")\s*\}?"
    m = re.fullmatch(pat, s)
    if m:
        q = m.group(1)
        return Leaf(kind="func", type_name="e_q", arg=q,
                    latex=f"e^{{{q}}}")
    return None


def _match_exp_pi(s: str) -> Leaf | None:
    """匹配 e^{qπ}：e^π、qπ、qπ/d（即 (q/d)π）。q 为自变量。"""
    m = re.fullmatch(r"e\^\s*\{?\s*(?P<inner>[^{}]+)\s*\}?", s)
    if not m:
        return None
    inner = m.group("inner").replace("pi", "π")
    if "π" not in inner:
        return None
    left, right = inner.split("π", 1)
    left, right = left.strip(), right.strip()
    if right.startswith("/"):
        den = right[1:].strip()
        q = f"{left or '1'}/{den}"
    elif left:
        q = left
    else:
        q = right or "1"
    try:
        parse_rational(q)
    except Exception:
        return None
    latex = "e^{\\pi}" if q == "1" else f"e^{{{q}\\pi}}"
    return Leaf(kind="func", type_name="e_pi", arg=q, latex=latex)


def _match_exp_trig(s: str) -> Leaf | None:
    """匹配双参数复合叶子 e^{q1}·sin q2 / e^{q1}·cos q2（乘号可省略）。"""
    m = re.fullmatch(
        rf"e\^\{{?\s*({_RATIONAL_RE})\s*\}}?\s*·?\s*(sin|cos)\(?\s*({_RATIONAL_RE})\s*\)?",
        s,
    )
    if not m:
        return None
    q1, name, q2 = m.group(1), m.group(2), m.group(3)
    try:
        parse_rational(q1)
        parse_rational(q2)
    except Exception:
        return None
    type_name = "e_sin_q" if name == "sin" else "e_cos_q"
    latex = f"e^{{{q1}}}·{name}({q2})"
    return Leaf(kind="func", type_name=type_name, arg=q1, arg2=q2, latex=latex)


def _match_trig_pi(s: str) -> Leaf | None:
    """匹配 sin/cos(πq) 叶子：``sin(π/7)``、``cos(2π/9)``、``sin(1/7π)``，可带有理系数。

    归约到 ``sin_pi_q`` / ``cos_pi_q`` 基本型，自变量取 π 的有理因子 q。
    """
    m = re.fullmatch(
        rf"(?:({_RATIONAL_RE})\s*·?\s*)?(sin|cos)\(?\s*([^()]+?)\s*\)?",
        s,
    )
    if not m:
        return None
    coef, name, inner = m.group(1) or "1", m.group(2), m.group(3)
    inner = inner.replace("pi", "π")
    if "π" not in inner:
        return None
    left, right = inner.split("π", 1)
    left, right = left.strip().strip("·"), right.strip().strip("·")
    if right.startswith("/"):
        den = right[1:].strip()
        q = f"{left or '1'}/{den}"
        inner_latex = f"{left}π/{den}" if left else f"π/{den}"
    elif left and right:
        return None  # π 两侧都带因子，骨架不展开
    elif left:
        q = left
        inner_latex = f"{left}π"
    else:
        q = right or "1"
        inner_latex = "π" if q == "1" else f"{q}π"
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    type_name = "sin_pi_q" if name == "sin" else "cos_pi_q"
    latex = (f"{name}({inner_latex})" if coef == "1"
             else f"{coef}·{name}({inner_latex})")
    return Leaf(kind="func", type_name=type_name, coefficient=coef,
                arg=q, latex=latex)


def _match_pow_q(s: str) -> Leaf | None:
    """匹配有理幂叶子 ``(q1)^{q2}``（文章第 30 型），双参数基本型 ``pow_q``。"""
    m = re.fullmatch(
        rf"(?:\(({_RATIONAL_RE})\)|({_RATIONAL_RE}))\s*\^\{{?\s*({_RATIONAL_RE})\s*\}}?",
        s,
    )
    if not m:
        return None
    q1 = m.group(1) or m.group(2)
    q2 = m.group(3)
    try:
        parse_rational(q1)
        parse_rational(q2)
    except Exception:
        return None
    latex = f"{q1}^{{{q2}}}"
    return Leaf(kind="func", type_name="pow_q", arg=q1, arg2=q2, latex=latex)


def _match_trig_degree(s: str) -> Leaf | None:
    """匹配角度制 ``sin/cos(d°)``：度转 πq（q=d/180），归约到 sin/cos_pi_q。"""
    m = re.fullmatch(
        rf"(?:({_RATIONAL_RE})\s*·?\s*)?(sin|cos)\(?\s*({_RATIONAL_RE})\s*°\s*\)?",
        s,
    )
    if not m:
        return None
    coef, name, degree = m.group(1) or "1", m.group(2), m.group(3)
    try:
        d = parse_rational(degree)
        parse_rational(coef)
    except Exception:
        return None
    q = str(d / 180)
    type_name = "sin_pi_q" if name == "sin" else "cos_pi_q"
    latex = f"{name}({degree}°)" if coef == "1" else f"{coef}·{name}({degree}°)"
    return Leaf(kind="func", type_name=type_name, coefficient=coef,
                arg=q, latex=latex)


def _match_ln_square(s: str) -> Leaf | None:
    """匹配 ``(ln q)²`` 叶子（文章第 8 型 n=2 原型），归约到 ``ln_q_square``。

    接受 ``(ln 2)^2``、``ln(2)^2``、``ln^{2}(2)`` 等归一化写法，可带有理系数。
    """
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    # 形式 A：外层二次方，如 (ln 2)^2、ln(2)^2
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?2\}?",
        s,
    )
    # 形式 B：ln^2(q)
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?2\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^2"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_square", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_cube(s: str) -> Leaf | None:
    """匹配 ``(ln q)^3`` 叶子（文章第 8 型 n=3 原型），归约到 ``ln_q_cube``。"""
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?3\}?",
        s,
    )
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?3\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^3"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_cube", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_fourth(s: str) -> Leaf | None:
    """匹配 ``(ln q)^4`` 叶子（文章第 8 型 n=4 原型），归约到 ``ln_q_fourth``。"""
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?4\}?",
        s,
    )
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?4\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^4"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_fourth", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_fifth(s: str) -> Leaf | None:
    """匹配 ``(ln q)^5`` 叶子（文章第 8 型 n=5 原型），归约到 ``ln_q_fifth``。"""
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?5\}?",
        s,
    )
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?5\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^5"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_fifth", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_sixth(s: str) -> Leaf | None:
    """匹配 ``(ln q)^6`` 叶子（文章第 8 型 n=6 原型），归约到 ``ln_q_sixth``。"""
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?6\}?",
        s,
    )
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?6\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^6"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_sixth", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_seventh(s: str) -> Leaf | None:
    """匹配 ``(ln q)^7`` 叶子（文章第 8 型 n=7 原型），归约到 ``ln_q_seventh``。"""
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?7\}?",
        s,
    )
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?7\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^7"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_seventh", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_eighth(s: str) -> Leaf | None:
    """匹配 ``(ln q)^8`` 叶子（文章第 8 型 n=8 原型），归约到 ``ln_q_eighth``。"""
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?8\}?",
        s,
    )
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?8\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^8"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_eighth", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_ninth(s: str) -> Leaf | None:
    """匹配 ``(ln q)^9`` 叶子（文章第 8 型 n=9 原型），归约到 ``ln_q_ninth``。"""
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?9\}?",
        s,
    )
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?9\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^9"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_ninth", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_tenth(s: str) -> Leaf | None:
    """匹配 ``(ln q)^10`` 叶子（文章第 8 型 n=10 原型），归约到 ``ln_q_tenth``。"""
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?10\}?",
        s,
    )
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?10\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^10"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_tenth", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_eleventh(s: str) -> Leaf | None:
    """匹配 ``(ln q)^11`` 叶子（文章第 8 型 n=11 原型），归约到 ``ln_q_eleventh``。"""
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?11\}?",
        s,
    )
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?11\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^11"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_eleventh", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_twelfth(s: str) -> Leaf | None:
    """匹配 ``(ln q)^12`` 叶子（文章第 8 型 n=12 原型），归约到 ``ln_q_twelfth``。"""
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?12\}?",
        s,
    )
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?12\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^12"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_twelfth", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_thirteenth(s: str) -> Leaf | None:
    """匹配 ``(ln q)^13`` 叶子（文章第 8 型 n=13 原型），归约到 ``ln_q_thirteenth``。"""
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?13\}?",
        s,
    )
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?13\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^13"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_thirteenth", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_fourteenth(s: str) -> Leaf | None:
    """匹配 ``(ln q)^14`` 叶子（文章第 8 型 n=14 原型），归约到 ``ln_q_fourteenth``。"""
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?14\}?",
        s,
    )
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?14\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^14"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_fourteenth", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_fifteenth(s: str) -> Leaf | None:
    """匹配 ``(ln q)^15`` 叶子（文章第 8 型 n=15 原型），归约到 ``ln_q_fifteenth``。"""
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?15\}?",
        s,
    )
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?15\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^15"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_fifteenth", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_sixteenth(s: str) -> Leaf | None:
    """匹配 ``(ln q)^16`` 叶子（文章第 8 型 n=16 原型），归约到 ``ln_q_sixteenth``。"""
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?16\}?",
        s,
    )
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?16\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^16"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_sixteenth", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_seventeenth(s: str) -> Leaf | None:
    """匹配 ``(ln q)^17`` 叶子（文章第 8 型 n=17 原型），归约到 ``ln_q_seventeenth``。"""
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?17\}?",
        s,
    )
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?17\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^17"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_seventeenth", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_eighteenth(s: str) -> Leaf | None:
    """匹配 ``(ln q)^18`` 叶子（文章第 8 型 n=18 原型），归约到 ``ln_q_eighteenth``。"""
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?18\}?",
        s,
    )
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?18\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^18"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_eighteenth", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_nineteenth(s: str) -> Leaf | None:
    """匹配 ``(ln q)^19`` 叶子（文章第 8 型 n=19 原型），归约到 ``ln_q_nineteenth``。"""
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?19\}?",
        s,
    )
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?19\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^19"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_nineteenth", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_twentieth(s: str) -> Leaf | None:
    """匹配 ``(ln q)^20`` 叶子（文章第 8 型 n=20 原型），归约到 ``ln_q_twentieth``。"""
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?20\}?",
        s,
    )
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?20\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^20"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_twentieth", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_twentyfirst(s: str) -> Leaf | None:
    """匹配 ``(ln q)^21`` 叶子（文章第 8 型 n=21 原型），归约到 ``ln_q_twentyfirst``。"""
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?21\}?",
        s,
    )
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?21\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^21"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_twentyfirst", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_twentysecond(s: str) -> Leaf | None:
    """匹配 ``(ln q)^22`` 叶子（文章第 8 型 n=22 原型），归约到 ``ln_q_twentysecond``。"""
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?22\}?",
        s,
    )
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?22\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^22"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_twentysecond", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_twentythird(s: str) -> Leaf | None:
    """匹配 ``(ln q)^23`` 叶子（文章第 8 型 n=23 原型），归约到 ``ln_q_twentythird``。"""
    coef_pat = rf"(?:({_RATIONAL_RE})\s*·?\s*)?"
    m = re.fullmatch(
        coef_pat + r"\(?\s*ln\s*\(?\s*(" + _RATIONAL_RE + r")\s*\)?\)?\s*\^\{?23\}?",
        s,
    )
    if m is None:
        m = re.fullmatch(
            coef_pat + r"ln\^\{?23\}?\s*\(\s*(" + _RATIONAL_RE + r")\s*\)?",
            s,
        )
    if m is None:
        return None
    coef, q = m.group(1) or "1", m.group(2)
    try:
        parse_rational(coef)
        parse_rational(q)
    except Exception:
        return None
    body = f"(\\ln {q})^23"
    latex = body if coef == "1" else f"{coef}·{body}"
    return Leaf(kind="func", type_name="ln_q_twentythird", coefficient=coef,
                arg=q, latex=latex)


def _match_ln_pi(s: str) -> Leaf | None:
    """匹配 ``ln π`` / ``ln(pi)`` 复合叶子，归约到 ``ln_pi`` 链式类型。"""
    m = re.fullmatch(r"ln\s*\(?\s*(π|pi)\s*\)?", s)
    if m is None:
        return None
    return Leaf(kind="const", type_name="ln_pi", coefficient="1",
                latex="\\ln \\pi")


def _match_zp2(s: str) -> Leaf | None:
    """匹配 ζ′(2) 与商基准 ζ′(2)/ζ(2)（递延原子，不在 SUPPORTED_TYPES 内）。

    叶子类型 ``zeta_prime2`` / ``zp2_over_z2`` 仅用于结构化递延与链规划标记，
    不进求解核心；核心可加性 Div 原子支持见 test_div_atom.py。
    """
    if re.fullmatch(r"(?:ζ|zeta)['′]\(2\)\s*/\s*(?:ζ|zeta)\(2\)", s):
        return Leaf(kind="const", type_name="zp2_over_z2", coefficient="1",
                    latex=r"\zeta'(2)/\zeta(2)")
    if re.fullmatch(r"(?:ζ|zeta)['′]\(2\)", s):
        return Leaf(kind="const", type_name="zeta_prime2", coefficient="1",
                    latex=r"\zeta'(2)")
    return None


def _match_func(s: str) -> Leaf | None:
    m = re.fullmatch(
        rf"(?:({_RATIONAL_RE})\s*)?(arctan|arccot|artanh|arcoth|arcosh|arccosh|arsinh|asinh|arcsin|arccos|ln|sinh|cosh|tanh|coth|sin|cos|tan|cot)\(?\s*({_RATIONAL_RE})\s*\)?",
        s,
    )
    if m:
        coef, name, q = m.group(1) or "1", m.group(2), m.group(3)
        return Leaf(kind="func", type_name=FUNC_ALIASES[name], coefficient=coef,
                    arg=q, latex=f"{name}({q})" if coef == "1" else f"{coef}·{name}({q})")
    return None


def _match_gamma(s: str) -> Leaf | None:
    """欧拉常数 γ：γ / gamma / 欧拉常数 / Euler 写法。"""
    if s in ("γ", "gamma", "GAMMA", "Euler", "欧拉常数", "欧拉常数γ"):
        return Leaf(kind="const", type_name="gamma", coefficient="1",
                    latex="\\gamma")
    return None


def _match_golden(s: str) -> Leaf | None:
    """黄金分割率 φ=(1+√5)/2：φ / phi / golden / 黄金分割 写法。"""
    if s in ("φ", "ϕ", "phi", "Phi", "PHI", "golden", "Golden",
             "黄金分割", "黄金分割率"):
        return Leaf(kind="const", type_name="golden", coefficient="1",
                    latex="\\phi")
    return None


def _match_varpi(s: str) -> Leaf | None:
    """双纽线周率 ϖ=2.622…：ϖ / varpi / 双纽线周率 / 双纽线常数 写法。"""
    if s in ("ϖ", "varpi", "Varpi", "VARPI", "lemniscate", "Lemniscate",
             "双纽线周率", "双纽线常数", "双纽线常数ϖ"):
        return Leaf(kind="const", type_name="lemniscate", coefficient="1",
                    latex="\\varpi")
    return None


def _match_ein(s: str) -> Leaf | None:
    """Ein(q) 指数积分：Ein/ein/EIN/Eintegral/指数积分，带有理自变量 q。

    统一归到主类型 ``ein_q``（下界核）；``Ein(q)<r`` 的上界方向由
    ``decompose._leaf_request`` 路由到 ``ein_q_upper``。
    """
    m = re.fullmatch(
        rf"(?:({_RATIONAL_RE})\s*)?(?:eintegral|ein|指数积分)\s*\(?\s*"
        rf"({_RATIONAL_RE})\s*\)?",
        s, flags=re.IGNORECASE,
    )
    if m:
        coef, q = m.group(1) or "1", m.group(2)
        latex = f"Ein({q})" if coef == "1" else f"{coef}·Ein({q})"
        return Leaf(kind="func", type_name="ein_q", coefficient=coef, arg=q,
                    latex=latex)
    return None


def _match_li2(s: str) -> Leaf | None:
    """Li₂(q) 二重对数：Li2/Li₂/Li_2/二重对数/双对数，带有理自变量 q。

    统一归到主类型 ``li2_q``（下界核）；``Li₂(q)<r`` 的上界方向由
    ``decompose._leaf_request`` 路由到 ``li2_q_upper``。
    """
    m = re.fullmatch(
        rf"(?:({_RATIONAL_RE})\s*)?"
        rf"(?:li₂|li_2|li2|二重对数函数|二重对数|双对数函数|双对数)\s*\(?\s*"
        rf"({_RATIONAL_RE})\s*\)?",
        s, flags=re.IGNORECASE,
    )
    if m:
        coef, q = m.group(1) or "1", m.group(2)
        latex = f"Li₂({q})" if coef == "1" else f"{coef}·Li₂({q})"
        return Leaf(kind="func", type_name="li2_q", coefficient=coef, arg=q,
                    latex=latex)
    return None


def _match_si(s: str) -> Leaf | None:
    """Si(q) 正弦积分：Si/si/正弦积分（函数），带有理自变量 q。

    统一归到主类型 ``si_q``（下界核）；``Si(q)<r`` 的上界方向由
    ``decompose._leaf_request`` 路由到 ``si_q_upper``。注意与普通 ``sin(q)``
    区分：``si`` 后必须紧跟自变量，``sin(...)`` 因多出的 ``n`` 不会命中本匹配。
    """
    m = re.fullmatch(
        rf"(?:({_RATIONAL_RE})\s*)?"
        rf"(?:正弦积分函数|正弦积分|si)\s*\(?\s*"
        rf"({_RATIONAL_RE})\s*\)?",
        s, flags=re.IGNORECASE,
    )
    if m:
        coef, q = m.group(1) or "1", m.group(2)
        latex = f"Si({q})" if coef == "1" else f"{coef}·Si({q})"
        return Leaf(kind="func", type_name="si_q", coefficient=coef, arg=q,
                    latex=latex)
    return None


def _match_cin(s: str) -> Leaf | None:
    """Cin(q) 余弦积分：Cin/cin/余弦积分（函数），带有理自变量 q。

    统一归到主类型 ``cin_q``（下界核）；``Cin(q)<r`` 的上界方向由
    ``decompose._leaf_request`` 路由到 ``cin_q_upper``。注意与普通 ``sin(q)``
    区分：``cin`` 后必须紧跟自变量，``sin(...)`` 因首字母与多出的 n 不会命中。
    """
    m = re.fullmatch(
        rf"(?:({_RATIONAL_RE})\s*)?"
        rf"(?:余弦积分函数|余弦积分|cin)\s*\(?\s*"
        rf"({_RATIONAL_RE})\s*\)?",
        s, flags=re.IGNORECASE,
    )
    if m:
        coef, q = m.group(1) or "1", m.group(2)
        latex = f"Cin({q})" if coef == "1" else f"{coef}·Cin({q})"
        return Leaf(kind="func", type_name="cin_q", coefficient=coef, arg=q,
                    latex=latex)
    return None


def _match_ci(s: str) -> Leaf | None:
    """Ci(q) 余弦积分（第二定义）：Ci/ci 带自变量 q，归约到链式叶子 ``ci_q``。

    Ci(q)=γ+ln q−Cin(q)（文章 1128 行），由 ``decompose._ci_plan`` 走
    “γ 包络 + ln q + Cin”加法链，不注册独立 spec、不占类型计数（同 arccos_q/
    ln_pi 链叶子）。必须在 ``_match_cin`` 之后注册：Cin 先被截获；这里用
    负向前瞻 ``(?!n)`` 确保 ``ci`` 不是 ``cin`` 的前缀。中文“余弦积分”已被
    Cin 占用，Ci 只认拉丁 Ci/ci，避免歧义。
    """
    m = re.fullmatch(
        rf"(?:({_RATIONAL_RE})\s*)?"
        rf"(?:ci)(?!n)\s*\(?\s*"
        rf"({_RATIONAL_RE})\s*\)?",
        s, flags=re.IGNORECASE,
    )
    if m:
        coef, q = m.group(1) or "1", m.group(2)
        latex = f"Ci({q})" if coef == "1" else f"{coef}·Ci({q})"
        return Leaf(kind="func", type_name="ci_q", coefficient=coef, arg=q,
                    latex=latex)
    return None


def _match_e1(s: str) -> Leaf | None:
    """E1(q) 一阶指数积分：E1/e1/e_1/e₁ 带正有理自变量 q，归约到链叶子 ``e1_q``。

    E1(q)=Ein(q)−ln q−γ（文章 1146 行，q>0），由 ``decompose._e1ei_plan`` 走
    “Ein + ln q + γ 包络”三原子带权链，不注册独立 spec、不占类型计数（同 ci_q/
    arccos_q 链叶子）。与 ``ein`` 首段不同（e-1 vs e-i），互不命中；须在通用
    ``_match_func`` 之前注册。
    """
    m = re.fullmatch(
        rf"(?:({_RATIONAL_RE})\s*)?"
        rf"(?:e1|e_1|e₁)\s*\(?\s*"
        rf"({_RATIONAL_RE})\s*\)?",
        s, flags=re.IGNORECASE,
    )
    if m:
        coef, q = m.group(1) or "1", m.group(2)
        latex = f"E_1({q})" if coef == "1" else f"{coef}·E_1({q})"
        return Leaf(kind="func", type_name="e1_q", coefficient=coef, arg=q,
                    latex=latex)
    return None


def _match_ei(s: str) -> Leaf | None:
    """Ei(q) 指数积分主值：Ei/ei 带负有理自变量 q，归约到链叶子 ``ei_q``。

    Ei(q)=−E1(−q)=−Ein(−q)+ln(−q)+γ（文章 1148 行，当前仅支持 q<0）。用负向前瞻
    ``(?!n)`` 确保 ``ei`` 不是 ``ein`` 的前缀；``_match_ein`` 已先注册截获 Ein。
    """
    m = re.fullmatch(
        rf"(?:({_RATIONAL_RE})\s*)?"
        rf"(?:ei)(?!n)\s*\(?\s*"
        rf"({_RATIONAL_RE})\s*\)?",
        s, flags=re.IGNORECASE,
    )
    if m:
        coef, q = m.group(1) or "1", m.group(2)
        latex = f"Ei({q})" if coef == "1" else f"{coef}·Ei({q})"
        return Leaf(kind="func", type_name="ei_q", coefficient=coef, arg=q,
                    latex=latex)
    return None


def _match_erf(s: str) -> Leaf | None:
    """erf(q) 误差函数：erf/Erf/ERF/误差函数，带有理正自变量 q，归约到链叶子 ``erf_q``。

    erf(q)=ERFPI(q)/√π（ERFPI=√π·erf，高斯积分原子），由
    ``decompose._erf_plan`` 走“ERFPI 下界 + π 上界”平方有理链，不注册独立
    erf 规格、不占链叶子之外的类型计数（erfpi_q 是注册基本型）。须在通用
    ``_match_func`` 之前注册（erf 不在 FUNC_ALIASES，此处显式识别）。
    """
    m = re.fullmatch(
        rf"(?:({_RATIONAL_RE})\s*)?"
        rf"(?:erf|误差函数)\s*\(?\s*"
        rf"({_RATIONAL_RE})\s*\)?",
        s, flags=re.IGNORECASE,
    )
    if m:
        coef, q = m.group(1) or "1", m.group(2)
        latex = f"erf({q})" if coef == "1" else f"{coef}·erf({q})"
        return Leaf(kind="func", type_name="erf_q", coefficient=coef, arg=q,
                    latex=latex)
    return None


def _match_gauss(s: str) -> Leaf | None:
    """高斯常数 G=ϖ/π=0.8346…：G / gauss / 高斯常数 写法。

    叶子在 ``parse_side`` 中改写为比值 ϖ/π，交比值规划交叉相乘归 pair。
    """
    if s in ("G", "gauss", "Gauss", "GAUSS", "高斯常数", "高斯常数G",
             "GaussConstant"):
        return Leaf(kind="const", type_name="gauss", coefficient="1",
                    latex="G")
    return None


def _match_special(s: str) -> Leaf | None:
    """特殊常数叶子：奇 ζ ζ(3)…ζ(735)（按 SUPPORTED_TYPES 动态校验）、Catalan C、π 的幂 π^N。

    - ``zeta3``…``zeta735``/``catalan`` 为常数角色（const），系数恒 1；
    - ``pi_n`` 的幂次 N 放入自变量位（func.arg），与规格 ``power_role="argument"`` 对齐。
    """
    mz = re.fullmatch(r"(?:ζ|zeta)\(?(\d+)\)?", s)
    if mz:
        n = int(mz.group(1))
        tname = f"zeta{n}"
        # 奇 ζ 工厂续挂后无需再改正则；仅放行已注册类型（排除 ζ(2) 等偶次/未注册值）
        from orchestrator.schema import SUPPORTED_TYPES
        if n >= 3 and n % 2 == 1 and tname in SUPPORTED_TYPES:
            return Leaf(kind="const", type_name=tname, coefficient="1",
                        latex=f"ζ({n})")
    if re.fullmatch(r"(?:catalan|Catalan|卡塔兰常数|卡塔兰|C)", s):
        return Leaf(kind="const", type_name="catalan", coefficient="1", latex="C")
    m = re.fullmatch(r"(?:π|pi)\^\{?(\d+)\}?", s)
    if m and int(m.group(1)) >= 2:
        n = m.group(1)
        return Leaf(kind="func", type_name="pi_n", arg=n, latex=f"π^{{{n}}}")
    mpsi = re.fullmatch(r"(?:ψ|psi)['′]\(?\s*(1/2|1/3|1/4|3/4)\s*\)?", s)
    if mpsi:
        frac = mpsi.group(1)
        tag = {"1/2": "psi12", "1/3": "psi13", "1/4": "psi14",
               "3/4": "psi34"}[frac]
        return Leaf(kind="const", type_name=tag, coefficient="1",
                    latex=f"ψ′({frac})")
    return None


def _match_const(s: str) -> Leaf | None:
    m = re.fullmatch(rf"(?:({_RATIONAL_RE})\s*)?(π|pi|e)", s)
    if m:
        coef, name = m.group(1) or "1", m.group(2)
        return Leaf(kind="const", type_name=CONST_ALIASES[name], coefficient=coef,
                    latex=name if coef == "1" else f"{coef}·{name}")
    return None


def _match_leaf(s: str) -> Leaf | None:
    # 剥除外层包裹括号，如 ((π·e))、(sin 1/2)
    stripped = _strip_balanced_parens(s)
    return (_match_rational(stripped) or _match_exp_trig(stripped)
            or _match_exp_pi(stripped) or _match_exp(stripped)
            or _match_pow_q(stripped) or _match_trig_degree(stripped)
            or _match_ln_square(stripped) or _match_ln_cube(stripped)
            or _match_ln_fourth(stripped) or _match_ln_fifth(stripped)
            or _match_ln_sixth(stripped) or _match_ln_seventh(stripped)
            or _match_ln_eighth(stripped) or _match_ln_ninth(stripped)
            or _match_ln_tenth(stripped) or _match_ln_eleventh(stripped)
            or _match_ln_twelfth(stripped) or _match_ln_thirteenth(stripped)
            or _match_ln_fourteenth(stripped) or _match_ln_fifteenth(stripped)
            or _match_ln_sixteenth(stripped)
            or _match_ln_seventeenth(stripped)
            or _match_ln_eighteenth(stripped)
            or _match_ln_nineteenth(stripped)
            or _match_ln_twentieth(stripped)
            or _match_ln_twentyfirst(stripped)
            or _match_ln_twentysecond(stripped)
            or _match_ln_twentythird(stripped)
            or _match_trig_pi(stripped) or _match_ln_pi(stripped)
            or _match_zp2(stripped)
            or _match_ein(stripped)
            or _match_li2(stripped)
            or _match_si(stripped)
            or _match_cin(stripped)
            or _match_ci(stripped)
            or _match_e1(stripped)
            or _match_ei(stripped)
            or _match_erf(stripped)
            or _match_func(stripped)
            or _match_gamma(stripped) or _match_golden(stripped)
            or _match_varpi(stripped) or _match_gauss(stripped)
            or _match_special(stripped) or _match_const(stripped))


def _split_operator(s: str, op: str) -> list[str] | None:
    """按顶层 op 切分；忽略括号内与花括号内的符号。"""
    depth = 0
    pieces, start = [], 0
    for i, ch in enumerate(s):
        if ch in "({":
            depth += 1
        elif ch in ")}":
            depth -= 1
        elif depth == 0 and ch == op:
            pieces.append(s[start:i])
            start = i + 1
    pieces.append(s[start:])
    if len(pieces) < 2:
        return None
    return [p for p in pieces if p]


def parse_side(text: str) -> Side:
    """解析不等式一侧。识别不了时退化为仅带原文的 leaf 占位。"""
    s = _normalize_side(text)
    if not s:
        return Side(op="leaf", parts=[Leaf(kind="rational", arg="", latex="")], raw=text)

    # 剥除最外层包裹括号，再对内层做结构识别
    core = _strip_balanced_parens(s)

    # 叶子优先（含负有理数），避免被差式/乘积算子拆散
    leaf = _match_leaf(core)
    if leaf is not None:
        # 高斯常数 G = ϖ/π：改写为比值侧，交比值规划交叉相乘归 pair。
        if leaf.type_name == "gauss":
            varpi_leaf = Leaf(kind="const", type_name="lemniscate",
                              coefficient="1", latex=r"\varpi")
            pi_leaf = Leaf(kind="const", type_name="pi", coefficient="1",
                           latex="π")
            return Side(op="ratio",
                        parts=[Side(op="leaf", parts=[varpi_leaf]),
                               Side(op="leaf", parts=[pi_leaf])],
                        raw=text)
        return Side(op="leaf", parts=[leaf], raw=text)

    # 比值：左右至少一侧不是纯有理数（纯分数 79/91 留在 rational）
    slash = _split_operator(core, "/")
    if slash and len(slash) == 2:
        num, den = slash
        if not (re.fullmatch(_RATIONAL_RE, num) and re.fullmatch(_RATIONAL_RE, den)):
            return Side(op="ratio",
                        parts=[parse_side(num), parse_side(den)], raw=text)

    # 差式 A - r：减号优先级低于乘除，先于乘积识别，避免被 · 吞进因子
    minus = _split_operator(core, "-")
    if minus and len(minus) == 2 and minus[0]:
        return Side(op="difference", parts=[parse_side(minus[0]), parse_side(minus[1])], raw=text)

    # 乘积
    dot = _split_operator(core, "·")
    if dot and len(dot) >= 2:
        parts = [parse_side(p) for p in dot]
        rational_parts = [pp.parts[0] for pp in parts
                          if pp.op == "leaf" and isinstance(pp.parts[0], Leaf)
                          and pp.parts[0].kind == "rational"]
        if len(rational_parts) == len(parts):
            val = parse_rational(rational_parts[0].arg)
            for lf in rational_parts[1:]:
                val *= parse_rational(lf.arg)
            return Side(op="leaf",
                        parts=[Leaf(kind="rational", arg=str(val), latex=core)],
                        raw=text)
        return Side(op="product", parts=parts, raw=text)

    # 幂次 A^B（e^{q} 已在上方叶子匹配中处理）
    hat = _split_operator(core, "^")
    if hat and len(hat) == 2:
        return Side(op="power", parts=[parse_side(hat[0]), parse_side(hat[1])], raw=text)

    # 未识别：占位叶子，decompose 会标 deferred
    return Side(op="leaf", parts=[Leaf(kind="unknown", latex=s)], raw=text)
