"""确定性文本解析兜底：把简单的自然语言不等式解析成结构化请求。

只处理基本型：`<系数?>常数 <不等号> 有理数` 或其左右互换形式。
比值、乘积、指数、对数嵌套等复合形式不在本解析器范围内：`_detect_composite`
抛出 ParseError，由编排层 agent.py 捕获后改走 decompose 分解规划。
"""

from __future__ import annotations

import re
from fractions import Fraction

from .schema import CONSTANT_ALIASES, ParsedRequest


class ParseError(Exception):
    def __init__(self, message: str):
        super().__init__(message)
        self.code = "bad_argument"
        self.message = message


# 基本型右端/系数允许：整数（3）、小数（2.63、0.5）、整数分数（27/10）。
# 小数在解析后立即经 Fraction 规范化为精确分数字符串，下游一律走有理运算。
_RATIONAL = r"(?:\d+(?:\.\d+)?|\d+/\d+)"
_FILLERS = ["试证明", "证明", "求证", "试证", "注意到", "证一下", "请", "试"]


def _normalize(text: str) -> str:
    s = text.strip()
    for w in _FILLERS:
        s = s.replace(w, "")
    s = s.replace("＞", ">").replace("＜", "<").replace("≥", ">=").replace("≤", "<=")
    return s.strip()


def _split_side(side: str) -> tuple[str | None, str]:
    """从一侧文本里提取 (常数别名, 系数)。未出现常数返回 (None, '')。"""
    side = side.strip()
    for alias in sorted(CONSTANT_ALIASES, key=len, reverse=True):
        pat = rf"({_RATIONAL})\s*{re.escape(alias)}\b"
        m = re.search(pat, side)
        if m:
            return alias, m.group(1)
        # 常量必须是独立 token：两侧都不能紧贴字母或数字。否则 E1/Ei/Ein 等函数名
        # 的首字母 E/e 会被误当成欧拉常数 e（E 后紧跟数字 1 时旧边界只排除字母）。
        if re.search(rf"(?<![A-Za-z0-9]){re.escape(alias)}(?![A-Za-z0-9])", side):
            return alias, "1"
    return None, ""


_COMPOSITE_MARKERS = ["^", "×", "*", "ln", "sin", "cos", "tan", "cot",
                      "arctan", "arccot", "sinh", "cosh", "tanh", "coth",
                      "arsinh", "arcosh", "artanh", "arcoth"]


def _detect_composite(s: str) -> None:
    # 多个基本常数同时出现（如 e/π、π·e）；边界同样排除紧贴字母/数字的函数名
    # （E1/Ei/Ein 等的首字母 E/e 不算欧拉常数）。
    found = [a for a in CONSTANT_ALIASES
             if re.search(rf"(?<![A-Za-z0-9]){re.escape(a)}(?![A-Za-z0-9])", s)]
    if len(found) > 1:
        raise ParseError("含多个常数，属于复合形式，需先分解")
    # 复合运算标记
    for marker in _COMPOSITE_MARKERS:
        if marker in s:
            raise ParseError(f"含复合运算标记 '{marker}'，需先分解")
    # 常数参与的除法（如 e/3、π/22、e/π）；纯有理数分数不算
    alias_alt = "|".join(map(re.escape, CONSTANT_ALIASES))
    if re.search(rf"(?:{alias_alt})\s*/\s*(?:{_RATIONAL}|{alias_alt})", s) or re.search(rf"(?:{_RATIONAL})\s*/\s*(?:{alias_alt})", s):
        raise ParseError("含除法结构，属于复合形式，需先分解")


def parse_text(text: str) -> ParsedRequest:
    s = _normalize(text)
    if not s:
        raise ParseError("输入为空")

    _detect_composite(s)

    if "大于" in s:
        op, left, right = ">", *s.split("大于", 1)
    elif "小于" in s:
        op, left, right = "<", *s.split("小于", 1)
    elif ">" in s:
        op, left, right = ">", *s.split(">", 1)
    elif "<" in s:
        op, left, right = "<", *s.split("<", 1)
    else:
        raise ParseError(f"未能识别不等号: {text}")

    left, right = left.strip(), right.strip()
    left_alias, left_coeff = _split_side(left)
    right_alias, right_coeff = _split_side(right)

    if left_alias and not right_alias:
        constant, coeff, rational_side = left_alias, left_coeff, right
        comparison = op
    elif right_alias and not left_alias:
        constant, coeff, rational_side = right_alias, right_coeff, left
        # 常数在右侧：常数与有理数的方向需要翻转
        comparison = "<" if op == ">" else ">"
    else:
        raise ParseError("只能解析单侧含基本常数的基本型不等式")

    rm = re.fullmatch(_RATIONAL, rational_side)
    if not rm:
        raise ParseError(f"右端有理数格式非法: {rational_side}")
    # 小数/分数统一规范化为精确分数字符串（"2.63"→"263/100"、"3.0"→"3"），
    # 避免下游 parse_rational 与系数归一化各自处理浮点写法。
    try:
        rational_side = str(Fraction(rational_side))
    except (ValueError, ZeroDivisionError):
        raise ParseError(f"右端有理数格式非法: {rational_side}")

    req_type = CONSTANT_ALIASES[constant]
    req_power = coeff
    req_comparison = comparison

    # ϖ 比较归一化：c·ϖ ? r（c>0）等价 ϖ ? r/c，系数统一归到有理界一侧、
    # power 归 1。下界型 lemniscate 核只能证 ϖ>r/c；上界 ϖ<r/c 改走 π/ϖ
    # 双基准辅助核 pi_over_varpi——π/ϖ > π/(r/c) 等价 ϖ<r/c。裸 ϖ（c=1）
    # 与旧行为完全一致；带系数（如 2ϖ<6 ⇔ ϖ<3）在此一并覆盖。
    if req_type == "lemniscate":
        try:
            c = Fraction(coeff)
            r = Fraction(rational_side)
        except (ValueError, ZeroDivisionError):
            c = None
        if c is not None and c > 0 and r > 0:
            rational_side = str(r / c)
            req_power = "1"
            if comparison == "<":
                req_type = "pi_over_varpi"
                req_comparison = ">"
            else:
                req_type = "lemniscate"
                req_comparison = ">"

    return ParsedRequest(
        type=req_type,
        power=req_power,
        comparison=req_comparison,
        rational=rational_side,
        raw=text,
    )
