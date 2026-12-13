"""编排层的数据契约：解析结果结构、类型枚举与工具参数 JSON Schema。

LLM 在函数调用时应当按本 Schema 填充结构化请求；parser.py 提供一个
确定性的文本解析兜底，用于演示和简单输入。
"""

from __future__ import annotations

from dataclasses import dataclass, asdict

# 本地核心已接入的基本类型（与 specs/registry 保持一致）
SUPPORTED_TYPES = [
    "pi", "e",
    "e_q", "e_pi", "e_sin_q", "e_cos_q", "ln_q", "ln_q_square", "ln_q_cube",
    "ln_q_fourth",
    "ln_q_fifth",
    "ln_q_sixth",
    "ln_q_seventh",
    "ln_q_eighth",
    "ln_q_ninth",
    "ln_q_tenth",
    "ln_q_eleventh",
    "ln_q_twelfth",
    "ln_q_thirteenth",
    "ln_q_fourteenth",
    "ln_q_fifteenth",
    "ln_q_sixteenth",
    "sin_q", "cos_q", "cos_pi_q", "sin_pi_q", "sinh_q", "cosh_q",
    "tan_q", "cot_q", "tanh_q", "coth_q",
    "arctan_q", "arccot_q",
    "artanh_q", "arcoth_q",
    "arsinh_q",
    "arcosh_q",
    "arcsin_q",
    "zeta3",
    "zeta5",
    "zeta7",
    "zeta9",
    "zeta11",
    "zeta13",
    "zeta15",
    "zeta17",
    "zeta19",
    "zeta21",
    "zeta23",
    "zeta25",
    "zeta27",
    "zeta29",
    "zeta31",
    "zeta33",
    "zeta35",
    "zeta37",
    "zeta39",
    "zeta41",
    "zeta43",
    "zeta45",
    "zeta47",
    "zeta49",
    "zeta51",
    "zeta53",
    "zeta55",
    "zeta57",
    "zeta59",
    "zeta61",
    "zeta63",
    "zeta65",
    "zeta67",
    "zeta69",
    "zeta71",
    "zeta73",
    "zeta75",
    "zeta77",
    "zeta79",
    "zeta81",
    "zeta83",
    "zeta85",
    "zeta87",
    "zeta89",
    "zeta91",
    "zeta93",
    "zeta95",
    "zeta97",
    "zeta99",
    "zeta101",
    "zeta103",
    "zeta105",
    "zeta107",
    "zeta109",
    "zeta111",
    "zeta113",
    "zeta115",
    "zeta117",
    "zeta119",
    "zeta121",
    "zeta123",
    "zeta125",
    "catalan",
    "pi_n",
    "psi13",
    "pow_q",
    "gamma",
    "golden",
    "lemniscate",
    "pi_over_varpi",
    "ein_q",
    "ein_q_upper",
    "li2_q",
    "li2_q_upper",
    "si_q",
    "si_q_upper",
    "cin_q",
    "cin_q_upper",
    "erfpi_q",
]

# 文本里出现的常数写法 -> 内部类型名（自然语言解析目前仅覆盖 pi/e）
CONSTANT_ALIASES: dict[str, str] = {
    "π": "pi",
    "pi": "pi",
    "PI": "pi",
    "ϖ": "lemniscate",
    "varpi": "lemniscate",
    "e": "e",
    "E": "e",
}

TYPE_DESCRIPTIONS: dict[str, str] = {
    "pi": "圆周率 π（可带有理系数）与有理数比较",
    "e": "自然对数底 e（可带有理系数）与有理数比较",
    "e_q": "指数 e^q（q 为有理数）与有理数比较",
    "e_pi": "指数 e^{qπ}（q 为有理数，q=1 即 e^π）与有理数比较",
    "e_sin_q": "e^{q1}·sin q2（q1、q2 为有理数，双参数）与有理数比较",
    "e_cos_q": "e^{q1}·cos q2（q1、q2 为有理数，双参数）与有理数比较",
    "ln_q": "对数 ln q（q 为大于 1 的有理数）与有理数比较",
    "ln_q_square": "(ln q)²（q 为大于 1 的有理数，n=2 原型）与有理数比较",
    "ln_q_cube": "(ln q)³（q 为大于 1 的有理数，n=3 原型）与有理数比较",
    "ln_q_fourth": "(ln q)⁴（q 为大于 1 的有理数，n=4 原型）与有理数比较",
    "ln_q_fifth": "(ln q)⁵（q 为大于 1 的有理数，n=5 原型）与有理数比较",
    "ln_q_sixth": "(ln q)⁶（q 为大于 1 的有理数，n=6 原型）与有理数比较",
    "ln_q_seventh": "(ln q)⁷（q 为大于 1 的有理数，n=7 原型）与有理数比较",
    "ln_q_eighth": "(ln q)⁸（q 为大于 1 的有理数，n=8 原型）与有理数比较",
    "ln_q_ninth": "(ln q)⁹（q 为大于 1 的有理数，n=9 原型）与有理数比较",
    "ln_q_tenth": "(ln q)¹⁰（q 为大于 1 的有理数，n=10 原型）与有理数比较",
    "ln_q_eleventh": "(ln q)¹¹（q 为大于 1 的有理数，n=11 原型）与有理数比较",
    "ln_q_twelfth": "(ln q)¹²（q 为大于 1 的有理数，n=12 原型）与有理数比较",
    "ln_q_thirteenth": "(ln q)¹³（q 为大于 1 的有理数，n=13 原型）与有理数比较",
    "ln_q_fourteenth": "(ln q)¹⁴（q 为大于 1 的有理数，n=14 原型）与有理数比较",
    "ln_q_fifteenth": "(ln q)¹⁵（q 为大于 1 的有理数，n=15 原型）与有理数比较",
    "ln_q_sixteenth": "(ln q)¹⁶（q 为大于 1 的有理数，n=16 原型）与有理数比较",
    "sin_q": "正弦 sin q（q 为有理数）与有理数比较",
    "cos_q": "余弦 cos q（q 为有理数）与有理数比较",
    "cos_pi_q": "余弦 cos(πq)（0<q<1/2 有理数，核区间 [0,π/2]）与有理数比较",
    "sin_pi_q": "正弦 sin(πq)（0<q<1/2 有理数，核区间 [0,π/2]）与有理数比较",
    "sinh_q": "双曲正弦 sinh q（q 为有理数）与有理数比较",
    "cosh_q": "双曲余弦 cosh q（q 为有理数）与有理数比较",
    "tan_q": "正切 tan q（q 为有理数，要求 cos q>0）与有理数比较",
    "cot_q": "余切 cot q（q 为有理数）与有理数比较",
    "tanh_q": "双曲正切 tanh q（q 为有理数）与有理数比较",
    "coth_q": "双曲余切 coth q（q 为有理数）与有理数比较",
    "arctan_q": "反正切 arctan q（q 为有理数）与有理数比较",
    "arccot_q": "反余切 arccot q（q 为正有理数）与有理数比较",
    "artanh_q": "反双曲正切 artanh q（−1<q<1）与有理数比较",
    "arcoth_q": "反双曲余切 arcoth q（q>1）与有理数比较",
    "arsinh_q": "反双曲正弦 arsinh q（q>0）与有理数比较",
    "arcosh_q": "反双曲余弦 arcosh q（q>1，系数域 Q(√(q²−1))）与有理数比较",
    "arcsin_q": "反正弦 arcsin q（0<q<1）与有理数比较",
    "zeta3": "阿培里常数 ζ(3) 与有理数比较（ln²x/(1+x²) 核）",
    "zeta5": "黎曼 ζ(5) 与有理数比较（ln⁴x/(1+x²) 核）",
    "zeta7": "黎曼 ζ(7) 与有理数比较（ln⁶x/(1+x²) 核）",
    "zeta9": "黎曼 ζ(9) 与有理数比较（ln⁸x/(1+x²) 核）",
    "zeta11": "黎曼 ζ(11) 与有理数比较（ln¹⁰x/(1+x²) 核）",
    "zeta13": "黎曼 ζ(13) 与有理数比较（ln¹²x/(1+x²) 核）",
    "zeta15": "黎曼 ζ(15) 与有理数比较（ln¹⁴x/(1+x²) 核）",
    "zeta17": "黎曼 ζ(17) 与有理数比较（ln¹⁶x/(1+x²) 核）",
    "zeta19": "黎曼 ζ(19) 与有理数比较（ln¹⁸x/(1+x²) 核）",
    "zeta21": "黎曼 ζ(21) 与有理数比较（ln²⁰x/(1+x²) 核）",
    "zeta23": "黎曼 ζ(23) 与有理数比较（ln²²x/(1+x²) 核）",
    "zeta25": "黎曼 ζ(25) 与有理数比较（ln²⁴x/(1+x²) 核）",
    "zeta27": "黎曼 ζ(27) 与有理数比较（ln²⁶x/(1+x²) 核）",
    "zeta29": "黎曼 ζ(29) 与有理数比较（ln²⁸x/(1+x²) 核）",
    "zeta31": "黎曼 ζ(31) 与有理数比较（ln³⁰x/(1+x²) 核）",
    "zeta33": "黎曼 ζ(33) 与有理数比较（ln³²x/(1+x²) 核）",
    "zeta35": "黎曼 ζ(35) 与有理数比较（ln³⁴x/(1+x²) 核）",
    "zeta37": "黎曼 ζ(37) 与有理数比较（ln³⁶x/(1+x²) 核）",
    "zeta39": "黎曼 ζ(39) 与有理数比较（ln³⁸x/(1+x²) 核）",
    "zeta41": "黎曼 ζ(41) 与有理数比较（ln⁴⁰x/(1+x²) 核）",
    "zeta43": "黎曼 ζ(43) 与有理数比较（ln⁴²x/(1+x²) 核）",
    "zeta45": "黎曼 ζ(45) 与有理数比较（ln⁴⁴x/(1+x²) 核）",
    "zeta47": "黎曼 ζ(47) 与有理数比较（ln⁴⁶x/(1+x²) 核）",
    "zeta49": "黎曼 ζ(49) 与有理数比较（ln⁴⁸x/(1+x²) 核）",
    "zeta51": "黎曼 ζ(51) 与有理数比较（ln⁵⁰x/(1+x²) 核）",
    "zeta53": "黎曼 ζ(53) 与有理数比较（ln⁵²x/(1+x²) 核）",
    "zeta55": "黎曼 ζ(55) 与有理数比较（ln⁵⁴x/(1+x²) 核）",
    "zeta57": "黎曼 ζ(57) 与有理数比较（ln⁵⁶x/(1+x²) 核）",
    "zeta59": "黎曼 ζ(59) 与有理数比较（ln⁵⁸x/(1+x²) 核）",
    "zeta61": "黎曼 ζ(61) 与有理数比较（ln⁶⁰x/(1+x²) 核）",
    "zeta63": "黎曼 ζ(63) 与有理数比较（ln⁶²x/(1+x²) 核）",
    "zeta65": "黎曼 ζ(65) 与有理数比较（ln⁶⁴x/(1+x²) 核）",
    "zeta67": "黎曼 ζ(67) 与有理数比较（ln⁶⁶x/(1+x²) 核）",
    "zeta69": "黎曼 ζ(69) 与有理数比较（ln⁶⁸x/(1+x²) 核）",
    "zeta71": "黎曼 ζ(71) 与有理数比较（ln⁷⁰x/(1+x²) 核）",
    "zeta73": "黎曼 ζ(73) 与有理数比较（ln⁷²x/(1+x²) 核）",
    "zeta75": "黎曼 ζ(75) 与有理数比较（ln⁷⁴x/(1+x²) 核）",
    "zeta77": "黎曼 ζ(77) 与有理数比较（ln⁷⁶x/(1+x²) 核）",
    "zeta79": "黎曼 ζ(79) 与有理数比较（ln⁷⁸x/(1+x²) 核）",
    "zeta81": "黎曼 ζ(81) 与有理数比较（ln⁸⁰x/(1+x²) 核）",
    "zeta83": "黎曼 ζ(83) 与有理数比较（ln⁸²x/(1+x²) 核）",
    "zeta85": "黎曼 ζ(85) 与有理数比较（ln⁸⁴x/(1+x²) 核）",
    "zeta87": "黎曼 ζ(87) 与有理数比较（ln⁸⁶x/(1+x²) 核）",
    "zeta89": "黎曼 ζ(89) 与有理数比较（ln⁸⁸x/(1+x²) 核）",
    "zeta91": "黎曼 ζ(91) 与有理数比较（ln⁹⁰x/(1+x²) 核）",
    "zeta93": "黎曼 ζ(93) 与有理数比较（ln⁹²x/(1+x²) 核）",
    "zeta95": "黎曼 ζ(95) 与有理数比较（ln⁹⁴x/(1+x²) 核）",
    "zeta97": "黎曼 ζ(97) 与有理数比较（ln⁹⁶x/(1+x²) 核）",
    "zeta99": "黎曼 ζ(99) 与有理数比较（ln⁹⁸x/(1+x²) 核）",
    "zeta101": "黎曼 ζ(101) 与有理数比较（ln¹⁰⁰x/(1+x²) 核）",
    "zeta103": "黎曼 ζ(103) 与有理数比较（ln¹⁰²x/(1+x²) 核）",
    "zeta105": "黎曼 ζ(105) 与有理数比较（ln¹⁰⁴x/(1+x²) 核）",
    "zeta107": "黎曼 ζ(107) 与有理数比较（ln¹⁰⁶x/(1+x²) 核）",
    "zeta109": "黎曼 ζ(109) 与有理数比较（ln¹⁰⁸x/(1+x²) 核）",
    "zeta111": "黎曼 ζ(111) 与有理数比较（ln¹¹⁰x/(1+x²) 核）",
    "zeta113": "黎曼 ζ(113) 与有理数比较（ln¹¹²x/(1+x²) 核）",
    "zeta115": "黎曼 ζ(115) 与有理数比较（ln¹¹⁴x/(1+x²) 核）",
    "zeta117": "黎曼 ζ(117) 与有理数比较（ln¹¹⁶x/(1+x²) 核）",
    "zeta119": "黎曼 ζ(119) 与有理数比较（ln¹¹⁸x/(1+x²) 核）",
    "zeta121": "黎曼 ζ(121) 与有理数比较（ln¹²⁰x/(1+x²) 核）",
    "zeta123": "黎曼 ζ(123) 与有理数比较（ln¹²²x/(1+x²) 核）",
    "zeta125": "黎曼 ζ(125) 与有理数比较（ln¹²⁴x/(1+x²) 核）",
    "catalan": "卡塔兰常数 C 与有理数比较（ln(1/x)/(1+x²) 核）",
    "pi_n": "π 的幂 π^N（N 为整数≥2，ln^{N−1}(1/x)/(1+x²) 核）与有理数比较",
    "psi13": "三对数 ψ′(1/3)（ln(1/x)/(1+x+x²) 核，辅助基准 π²）与有理数比较",
    "pow_q": "有理幂 q1^{q2}（q1>1、q2>0 有理数，双参数）与有理数比较",
    "gamma": "欧拉常数 γ（1/ln x + 1/(1−x) 奇性核；矩闭式，多阶包络 ln 残留链式界已接入）与有理数比较",
    "golden": "黄金分割率 φ=(1+√5)/2 与有理数比较（√(4+x) 核）",
    "lemniscate": "双纽线周率 ϖ=2.622… 与有理数比较（1/√(1−x⁴) Beta 核，下界型）",
    "pi_over_varpi": "π/ϖ 双基准辅助核（residue 1/2 矩），π/ϖ>π/r 等价 ϖ<r，补 ϖ 上界；闭式引导可直出 ϖ<2.63（m=125）等高 m 紧界，右端支持小数",
    "ein_q": "Ein(q) 指数积分（q>0，∫₀¹(1−e^{−qx})/x dx，下界核）与有理数比较",
    "ein_q_upper": "Ein(q) 上界辅助核（qx−1+e^{−qx}，其 1/x 矩为 q−Ein(q)）；Ein(q)<r 由 decompose 路由到此",
    "li2_q": "Li₂(q) 二重对数（0<q<1，∫₀¹−ln(1−qx)/x dx，下界核 ln(1/(1−qx))）与有理数比较",
    "li2_q_upper": "Li₂(q) 上界辅助核（qx/(1−qx)+ln(1−qx)，其 1/x 矩为 −Li₂(q)−ln(1−q)）；Li₂(q)<r 由 decompose 路由到此",
    "si_q": "Si(q) 正弦积分（q>0，∫₀¹ sin(qx)/x dx，下界核 sin(qx)）与有理数比较",
    "si_q_upper": "Si(q) 上界辅助核（qx−sin(qx)，其 1/x 矩为 q−Si(q)）；Si(q)<r 由 decompose 路由到此",
    "cin_q": "Cin(q) 余弦积分（q>0，∫₀¹(1−cos(qx))/x dx，下界核 1−cos(qx)）与有理数比较",
    "cin_q_upper": "Cin(q) 上界辅助核（q²x²/2−1+cos(qx)，其 1/x 矩为 q²/4−Cin(q)）；Cin(q)<r 由 decompose 路由到此",
    "erfpi_q": "√π·erf(q) 高斯核（q>0，∫₀¹ x^n(1−x)^n(a+bx+cx²)e^{−q²x²}dx，下界核）与有理数比较；erf(q) 经 π 上界平方链由 decompose 路由",
}

# 工具参数 JSON Schema（function-calling 风格）
REQUEST_SCHEMA = {
    "type": "object",
    "properties": {
        "type": {
            "type": "string",
            "enum": SUPPORTED_TYPES,
            "description": "不等式所属的基本类型，见 SUPPORTED_TYPES",
        },
        "power": {
            "type": "string",
            "description": "常数前的系数（或第一自变量 q1），整数或分数，如 1、8、3/2；无系数时填 1",
        },
        "power2": {
            "type": "string",
            "description": "第二自变量 q2（双参数类型用，如 e^{q1}·sin q2）；单参数类型省略",
        },
        "comparison": {
            "type": "string",
            "enum": [">", "<"],
            "description": "不等号方向：> 表示左边大于右边，< 表示左边小于右边",
        },
        "rational": {
            "type": "string",
            "description": "右端有理数，整数或分数，如 3、25、19/7",
        },
    },
    "required": ["type", "power", "comparison", "rational"],
    "additionalProperties": False,
}


# 分解工具参数 Schema：对一条复合不等式做结构分类与拆分规划
DECOMPOSE_SCHEMA = {
    "type": "object",
    "properties": {
        "expression": {
            "type": "string",
            "description": "待分解的不等式文本，如 'e/π < 79/91'、'π·e > 22'、'π > e'",
        },
    },
    "required": ["expression"],
    "additionalProperties": False,
}

# 计划执行工具参数 Schema：逐条求解分解出的基本型子目标
EXECUTE_PLAN_SCHEMA = {
    "type": "object",
    "properties": {
        "goals": {
            "type": "array",
            "description": "分解计划返回的 sub_goals 列表",
            "items": {
                "type": "object",
                "properties": {
                    "request": {"type": "object"},
                    "note": {"type": "string"},
                    "intermediate": {"type": "boolean"},
                },
                "required": ["request"],
            },
        },
    },
    "required": ["goals"],
    "additionalProperties": False,
}


@dataclass
class ParsedRequest:
    """结构化的基本型不等式请求。"""

    type: str
    power: str
    comparison: str
    rational: str
    power2: str | None = None
    raw: str = ""

    def validate(self) -> None:
        if self.type not in SUPPORTED_TYPES:
            raise ValueError(f"不支持的类型: {self.type}")
        if self.comparison not in (">", "<"):
            raise ValueError(f"不等号方向非法: {self.comparison}")

    def to_dict(self) -> dict:
        return asdict(self)
