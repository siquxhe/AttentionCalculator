"""复合不等式自动分解规划器（骨架版）。

依据公开原理文章的拆分技巧，把一条复合不等式分类为：

- ``basic``：本身就是已接入的基本型，直接交求解核心；
- ``pair``：两个叶子常数/函数比较，取中间有理数 c 拆成两条基本型；
- ``ratio``：比值 A/B ? r，在分母为正的前提下等价变形为 A ? r·B，再按 pair 拆分；
- ``product``：乘积 A·B ? r，选有理界 p1·p2=r，拆成 A ? p1、B ? p2；
- ``deferred``：结构超出骨架范围，返回原因与后续建议。

本模块只做结构分类与子目标编排，不做算术、符号积分与非负判定；子目标
是否可解仍由求解核心逐条验收。
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

import sympy as sp

from core.rational import parse_rational
from .bounds import middle_rational, rational_in_interval, split_product_n
from .expression import Leaf, Side, parse_side
from .schema import SUPPORTED_TYPES

_RATIONAL_RE = r"-?\d+(?:/\d+)?"

# 乘积复合：e^q1 · sin/cos q2 归约到双参数类型叶子
_DUAL_PRODUCT_PAIR = {
    ("e_q", "sin_q"): "e_sin_q",
    ("e_q", "cos_q"): "e_cos_q",
}

# 各类型在常见取值区间内的符号说明（仅用于生成假设提示，不做严格证明）
_POSITIVE_HINT: dict[str, str] = {
    "pi": "π > 0",
    "e": "e > 0",
    "e_q": "e^q > 0",
    "ln_q": "ln q > 0（要求 q > 1）",
    "ln_q_square": "(ln q)² > 0（要求 q > 1）",
    "golden": "φ > 0",
    "cosh_q": "cosh q > 0",
    "sinh_q": "sinh q > 0（要求 q > 0）",
    "arsinh_q": "arsinh q > 0（要求 q > 0）",
    "arcosh_q": "arcosh q > 0（要求 q > 1）",
    "sin_q": "sin q > 0（要求 0 < q < π）",
    "cos_q": "cos q > 0（要求 0 < q < π/2）",
}


@dataclass
class SubGoal:
    """分解出的一条基本型子目标。"""

    request: dict
    note: str = ""
    intermediate: bool = False   # rational 为待选中间值占位符
    weight: str | None = None    # 合并到单条积分时的有理权重（缺省 1）
    analytic: bool = False       # 包络矩解析中间步：非求解子目标，按文章包络非负成立

    def to_dict(self) -> dict:
        return {"request": self.request, "note": self.note,
                "intermediate": self.intermediate, "weight": self.weight,
                "analytic": self.analytic}


@dataclass
class Plan:
    status: str                      # basic | decomposed | deferred
    kind: str                        # basic | pair | ratio | product | deferred
    raw: str
    sub_goals: list[SubGoal] = field(default_factory=list)
    assumptions: list[str] = field(default_factory=list)
    inference: str = ""
    reason: str | None = None
    children: list[dict] = field(default_factory=list)
    transform: str | None = None      # 结构化变形提示（如幂次取对数）
    promoted: bool = False            # 是否已从子计划提升可执行子目标
    chain: dict | None = None         # 链式合并元数据（family/方向/原子权重关系）
    pair_search: dict | None = None    # pair/ratio 共享中间界候选集（执行器失败时换界重试）

    def to_dict(self) -> dict:
        return {
            "status": self.status,
            "kind": self.kind,
            "raw": self.raw,
            "sub_goals": [g.to_dict() for g in self.sub_goals],
            "assumptions": self.assumptions,
            "inference": self.inference,
            "reason": self.reason,
            "children": self.children,
            "transform": self.transform,
            "promoted": self.promoted,
            "chain": self.chain,
            "pair_search": self.pair_search,
        }


def _normalize(text: str) -> str:
    s = text.strip()
    for w in ["试证明", "证明", "求证", "试证", "注意到", "证一下", "请", "试"]:
        s = s.replace(w, "")
    s = s.replace("＞", ">").replace("＜", "<").replace("≥", ">").replace("≤", "<")
    return s.strip()


def _split_comparison(text: str) -> tuple[str, str, str] | None:
    s = _normalize(text)
    for word, op in (("大于", ">"), ("小于", "<")):
        if word in s:
            left, right = s.split(word, 1)
            return op, left.strip(), right.strip()
    for op in (">", "<"):
        if op in s:
            left, right = s.split(op, 1)
            return op, left.strip(), right.strip()
    return None


def _is_basic_leaf(leaf: Leaf | None) -> bool:
    return leaf is not None and leaf.kind in ("const", "func") \
        and leaf.type_name in SUPPORTED_TYPES


def _rational_value(leaf: Leaf) -> str:
    return leaf.arg


def _scale(leaf: Leaf, k: str) -> tuple[Leaf, str | None]:
    """把叶子乘以有理数 k。const 可合并系数；func 带系数当前求解器不支持。"""
    if leaf.kind == "const":
        coef = parse_rational(leaf.coefficient) * parse_rational(k)
        scaled = Leaf(kind="const", type_name=leaf.type_name,
                      coefficient=str(coef), latex=leaf.latex)
        return scaled, None
    coef = parse_rational(leaf.coefficient) * parse_rational(k)
    if coef == 1:
        scaled = Leaf(kind="func", type_name=leaf.type_name, coefficient="1",
                      arg=leaf.arg, latex=leaf.latex)
        return scaled, None
    scaled = Leaf(kind="func", type_name=leaf.type_name, coefficient=str(coef),
                  arg=leaf.arg, latex=leaf.latex)
    return scaled, "自变量型函数带有理系数比较：当前求解器仅支持与有理数直接比较，待扩展"


def _positivity(leaf: Leaf) -> str:
    if leaf.kind == "rational":
        v = parse_rational(leaf.arg)
        return f"{leaf.arg} > 0" if v > 0 else f"{leaf.arg} < 0"
    hint = _POSITIVE_HINT.get(leaf.type_name or "", "")
    return hint or f"需先验证 {leaf.latex} 的符号"


def _leaf_request(leaf: Leaf, comparison: str, rational: str,
                  intermediate: bool = False, note: str = "") -> SubGoal:
    # 裸 ϖ 的上界目标 ϖ<r：下界型 lemniscate 核只能证 ϖ>r，改发 π/ϖ 双基准核
    # pi_over_varpi（π/ϖ>π/r ⇔ ϖ<r）。集中在此处，pair/product/ratio 等所有经
    # _leaf_request 构造的 ϖ 上界子目标（含 G=ϖ/π 交叉相乘后的 ϖ 侧）一并覆盖。
    if (leaf.kind == "const" and leaf.type_name == "lemniscate"
            and leaf.coefficient == "1" and comparison == "<"):
        req = {"type": "pi_over_varpi", "power": "1",
               "comparison": ">", "rational": rational}
        if not note:
            note = "ϖ 上界：等价 π/ϖ>π/r，走 π/ϖ 双基准上界核"
        return SubGoal(request=req, note=note, intermediate=intermediate)

    # Ein(q) 上界目标 Ein(q)<r：下界型 ein_q 核只能证 Ein(q)>r，改发上界核
    # ein_q_upper（qx−1+e^{−qx}，其 1/x 矩为 q−Ein(q)，目标 r−Ein(q)）。
    # func 叶子的有理系数已由 _normalize_func_coef 折进 rational，故此处不看
    # leaf.coefficient；power 必须保留自变量 q（ϖ 是常数才固定为 "1"）。
    if (leaf.kind == "func" and leaf.type_name == "ein_q"
            and comparison == "<"):
        req = {"type": "ein_q_upper", "power": leaf.arg,
               "comparison": "<", "rational": rational}
        if not note:
            note = "Ein 上界：走 1/x 指数上界核（qx−1+e^{−qx}）"
        return SubGoal(request=req, note=note, intermediate=intermediate)

    # Li₂(q) 上界目标 Li₂(q)<r：下界型 li2_q 核只能证 Li₂(q)>r，改发上界核
    # li2_q_upper（qx/(1−qx)+ln(1−qx)，其 1/x 矩为 −Li₂(q)−ln(1−q)，目标 r−Li₂(q)）。
    # 同 Ein：func 系数已折进 rational，power 保留自变量 q，不翻转比较符。
    if (leaf.kind == "func" and leaf.type_name == "li2_q"
            and comparison == "<"):
        req = {"type": "li2_q_upper", "power": leaf.arg,
               "comparison": "<", "rational": rational}
        if not note:
            note = "Li₂ 上界：走 1/x 二重对数上界核（qx/(1−qx)+ln(1−qx)）"
        return SubGoal(request=req, note=note, intermediate=intermediate)

    # Si(q) 上界目标 Si(q)<r：下界型 si_q 核只能证 Si(q)>r，改发上界核
    # si_q_upper（qx−sin(qx)，其 1/x 矩为 q−Si(q)，目标 r−Si(q)）。
    # 同 Ein/Li₂：func 系数已折进 rational，power 保留自变量 q，不翻转比较符。
    if (leaf.kind == "func" and leaf.type_name == "si_q"
            and comparison == "<"):
        req = {"type": "si_q_upper", "power": leaf.arg,
               "comparison": "<", "rational": rational}
        if not note:
            note = "Si 上界：走 1/x 正弦上界核（qx−sin(qx)）"
        return SubGoal(request=req, note=note, intermediate=intermediate)

    # Cin(q) 上界目标 Cin(q)<r：下界型 cin_q 核只能证 Cin(q)>r，改发上界核
    # cin_q_upper（q²x²/2−1+cos(qx)，其 1/x 矩为 q²/4−Cin(q)，目标 r−Cin(q)）。
    if (leaf.kind == "func" and leaf.type_name == "cin_q"
            and comparison == "<"):
        req = {"type": "cin_q_upper", "power": leaf.arg,
               "comparison": "<", "rational": rational}
        if not note:
            note = "Cin 上界：走 1/x 余弦上界核（q²x²/2−1+cos(qx)）"
        return SubGoal(request=req, note=note, intermediate=intermediate)

    return SubGoal(request=leaf.to_request(comparison, rational),
                   note=note, intermediate=intermediate)


def _normalize_func_coef(leaf: Leaf, op: str, rational: str):
    """函数叶子带非 1 有理系数时，把系数归约到有理界一侧：

    ``k·f(q) ? r`` ⟺ ``f(q) ? r/k``（k>0）；k<0 时翻转不等号。返回 ``(op, rational)``；
    系数为 0 返回 None。const 叶子由系数角色直接处理，不在此归约。
    """
    if leaf.kind != "func":
        return op, rational
    coef = parse_rational(leaf.coefficient)
    if coef == 1:
        return op, rational
    if coef == 0:
        return None
    r = parse_rational(rational)
    if coef < 0:
        op = _flip(op)
    return op, str(r / coef)


def _goal_from_leaf(leaf: Leaf, op: str, rational: str,
                    intermediate: bool = False, note: str = "") -> SubGoal | None:
    """按叶子构造基本型子目标；函数系数先归约到有理界一侧。"""
    adj = _normalize_func_coef(leaf, op, rational)
    if adj is None:
        return None
    op2, rat2 = adj
    return _leaf_request(leaf, op2, rat2, intermediate=intermediate, note=note)


def _flip(op: str) -> str:
    return "<" if op == ">" else ">"


def _varpi_upper_subgoal(lf: Leaf | None, rf: Leaf | None,
                         op: str) -> SubGoal | None:
    """ϖ 上界拦截：``ϖ < r`` 或 ``r > ϖ`` 等价 ``π/ϖ > π/r``。

    下界型 lemniscate 核只能证 ϖ>r；上界改走 π/ϖ 双基准辅助核
    （``pi_over_varpi``，residue 1/2 矩），其目标差式 π/ϖ−π/r>0 即 ϖ<r。
    仅处理裸 ϖ 叶子（系数 1）与有理数直接比较；带系数/复合结构留待后续。
    """
    if lf is not None and lf.type_name == "lemniscate" \
            and lf.coefficient == "1" and rf is not None \
            and rf.is_rational() and op == "<":
        r = rf.arg
    elif rf is not None and rf.type_name == "lemniscate" \
            and rf.coefficient == "1" and lf is not None \
            and lf.is_rational() and op == ">":
        r = lf.arg
    else:
        return None
    return SubGoal(
        request={"type": "pi_over_varpi", "power": "1",
                 "comparison": ">", "rational": r},
        note=f"ϖ < {r} 等价 π/ϖ > π/{r}，走 π/ϖ 双基准上界核")


def _rational_side_factor(side: Side):
    """Side 整体为有理数（有理叶子 / 纯有理乘积 / 有理比值）时返回其有理值，否则 None。"""
    leaf = side.as_leaf()
    if leaf is not None:
        return parse_rational(leaf.arg) if leaf.is_rational() else None
    if side.op == "product":
        val = None
        for part in side.parts:
            f = _rational_side_factor(part)
            if f is None:
                return None
            val = f if val is None else val * f
        return val
    if side.op == "ratio" and len(side.parts) == 2:
        n = _rational_side_factor(side.parts[0])
        d = _rational_side_factor(side.parts[1])
        if n is not None and d is not None and d != 0:
            return n / d
    return None


def _const_side_factor(side: Side, type_name: str):
    """Side 整体为 ``k·<type_name>``（常数叶子带系数，或该常数与纯有理因子的乘积）
    时返回系数 k；同一常数出现多次或含其他非常数结构时返回 None。"""
    leaf = side.as_leaf()
    if leaf is not None:
        return parse_rational(leaf.coefficient) if leaf.type_name == type_name else None
    if side.op == "product":
        coef = None
        found = False
        for part in side.parts:
            pf = _const_side_factor(part, type_name)
            if pf is not None:
                if found:
                    return None
                found, coef = True, pf
                continue
            rf = _rational_side_factor(part)
            if rf is None:
                return None
            coef = rf if coef is None else coef * rf
        return coef if found else None
    return None


def _pi_side_factor(side: Side):
    """Side 整体为 ``c·π``（π 叶子带系数、π 与有理因子乘积、或 π/r 比值）时返回 c。"""
    leaf = side.as_leaf()
    if leaf is not None:
        return parse_rational(leaf.coefficient) if leaf.type_name == "pi" else None
    if side.op == "ratio" and len(side.parts) == 2:
        n = _const_side_factor(side.parts[0], "pi")
        d = _rational_side_factor(side.parts[1])
        if n is not None and d is not None and d != 0:
            return n / d
        return None
    if side.op == "product":
        return _const_side_factor(side, "pi")
    return None


def _pi_over_varpi_ratio(side: Side):
    """识别 ``a·π / (b·ϖ)`` 比值侧，返回 (a, b)；否则 None。

    严格要求分子为 π、分母为 ϖ；``ϖ/π``（高斯常数 G）不匹配，仍走通用比值 pair。
    """
    if side.op != "ratio" or len(side.parts) != 2:
        return None
    a = _const_side_factor(side.parts[0], "pi")
    b = _const_side_factor(side.parts[1], "lemniscate")
    if a is not None and b is not None and a > 0 and b > 0:
        return a, b
    return None


def _pi_over_varpi_plan(L: Side, R: Side, op: str, raw: str) -> Plan | None:
    """显式 ``π/ϖ ? c·π`` 比值文本拦截（含右侧翻转方向）。

    设比值侧为 ``(a/b)·π/ϖ``、另一侧为 ``c·π``（a,b,c>0），两边除以 π 再乘 bϖ：
    ``a ? b c ϖ``，即 ``ϖ ? a/(bc)``。``>`` 归 pi_over_varpi 上界核（ϖ<r），
    ``<`` 归 lemniscate 下界核（ϖ>r）。仅当另一侧确实带匹配的 π 因子时拦截；
    纯有理右端（如 π/ϖ<1）与 ϖ/π（G）仍走通用比值 pair。
    """
    lr = _pi_over_varpi_ratio(L)
    rr = _pi_over_varpi_ratio(R)
    if lr is not None and _pi_side_factor(R) is not None:
        a, b = lr
        c = _pi_side_factor(R)
        use_op = op
    elif rr is not None and _pi_side_factor(L) is not None:
        a, b = rr
        c = _pi_side_factor(L)
        use_op = _flip(op)
    else:
        return None
    if c is None or c <= 0 or a <= 0 or b <= 0:
        return None
    r = a / (b * c)
    r_str = str(r)
    if use_op == ">":
        req = {"type": "pi_over_varpi", "power": "1",
               "comparison": ">", "rational": r_str}
        note = f"π/ϖ 比值文本：约去 π 后等价 ϖ < {r_str}，走 π/ϖ 双基准上界核"
        inference = (f"π/ϖ ? c·π 交叉约去 π 后等价 ϖ < {r_str}，"
                     "交 π/ϖ 双基准上界核。")
    else:
        req = {"type": "lemniscate", "power": "1",
               "comparison": ">", "rational": r_str}
        note = f"π/ϖ 比值文本：约去 π 后等价 ϖ > {r_str}，走 lemniscate 下界核"
        inference = (f"π/ϖ ? c·π 交叉约去 π 后等价 ϖ > {r_str}，"
                     "交 lemniscate 下界核。")
    return Plan(status="basic", kind="basic", raw=raw,
                sub_goals=[SubGoal(request=req, note=note)], inference=inference)


def _deferred(raw: str, reason: str, children: list[dict] | None = None,
              inference: str = "", transform: str | None = None) -> Plan:
    return Plan(status="deferred", kind="deferred", raw=raw, reason=reason,
                children=children or [], inference=inference, transform=transform)


def _child_plan(side: Side, registry: dict | None) -> dict:
    """递归对子结构做分解，挂到父计划 children 下。"""
    return decompose(side.raw, registry).to_dict()


def _collect_basic_leaves(side: Side, acc: list[Leaf]) -> None:
    """递归收集一侧内全部可识别基本型叶子（跳过有理数与未接入类型）。"""
    lf = side.as_leaf()
    if lf is not None:
        if _is_basic_leaf(lf):
            acc.append(lf)
        return
    for part in side.parts:
        _collect_basic_leaves(part, acc)


def _iter_child_goals(child: dict):
    """产出子计划的基本型子目标；子计划在自身 decompose 中已递归提升过
    后代目标，故只读顶层 sub_goals，避免与 children 中的原始计划重复。"""
    yield from child.get("sub_goals", [])


def _lift_child_goals(plan: Plan) -> None:
    """把子计划树（含嵌套层级）里的基本型子目标提升到父计划 ``sub_goals``；
    占位符仍保持 intermediate。"""
    lifted = 0
    for child in plan.children:
        for g in _iter_child_goals(child):
            note = ("(子结构) " + g.get("note", "")).strip()
            plan.sub_goals.append(SubGoal(
                request=g["request"], note=note,
                intermediate=g.get("intermediate", False)))
            lifted += 1
    if lifted:
        plan.promoted = True


def _difference_goal(side: Side, op: str) -> SubGoal | None:
    """识别差式 A − r：抽出叶子 A，返回与有理数 r 比较的基本型子目标。"""
    if side.op != "difference":
        return None
    d, rr = side.parts
    dlf, rrf = d.as_leaf(), rr.as_leaf()
    if dlf is not None and _is_basic_leaf(dlf) and rrf is not None and rrf.is_rational():
        return _goal_from_leaf(dlf, op, rrf.arg)
    return None


def _leaf_numeric(leaf: Leaf, registry: dict | None) -> float | None:
    """选界阶段的数值逼近（仅用于挑有理界，不进入非负证明判定）。"""
    if leaf.kind == "rational":
        return float(parse_rational(leaf.arg))
    if registry is None or leaf.type_name not in registry:
        return None
    spec = registry[leaf.type_name]
    try:
        q = parse_rational(leaf.arg) if leaf.arg else sp.Rational(1)
        if getattr(spec, "dual_param", False):
            q2 = parse_rational(leaf.arg2) if leaf.arg2 else None
            val = sp.N(spec.constant(q, q2))
        else:
            val = sp.N(spec.constant(q))
        if spec.power_role == "coefficient":
            val = val * sp.N(parse_rational(leaf.coefficient))
        return float(val)
    except Exception:
        return None


def _product_numeric(prod: Side, registry: dict | None) -> float | None:
    """乘积因子数值估计之积（仅选界用，不进入证明判定）。"""
    val = 1.0
    for part in prod.parts:
        v = _leaf_numeric(part.as_leaf(), registry)
        if v is None:
            return None
        val *= v
    return val


def _fill_pair(goals: list[SubGoal], l: Leaf, r: Leaf,
               registry: dict | None) -> tuple[sp.Rational | None, float | None, float | None]:
    """估算两侧数值，用 Stern–Brocot 选中间有理数 c 回填；填不出则保留占位符。

    返回 ``(c, vl, vr)`` 供 :func:`_pair_plan` 记录候选界区间；填不出时 c 为 None。
    """
    vl, vr = _leaf_numeric(l, registry), _leaf_numeric(r, registry)
    if vl is None or vr is None or vl == vr:
        return None, vl, vr
    c = middle_rational(min(vl, vr), max(vl, vr))
    if c is None:
        return None, vl, vr
    for g in goals:
        g.request["rational"] = str(c)
        g.intermediate = False
    return c, vl, vr


def _build_pair_search(lo: float, hi: float, first_c: str) -> dict | None:
    """为 pair/ratio 共享中间界构造一组候选有理数（仅选界用，不参与证明判定）。

    首候选为最简中间值；其后在区间下端、中部、上端各取一个小分母有理数。紧界
    pair（如 G=ϖ/π>4/5）两侧核的证明难度不对称：靠近下端的 c 让“下界型”常数
    （ϖ）更易证，靠近上端的 c 让“上界型”常数更易证，故两端都备候选，交执行器
    在首遍失败时逐个换界并提升幂次重试。浮点区间只用于挑候选，最终是否成立由
    求解核心在有理数精确运算下独立验收。
    """
    if hi <= lo:
        return None
    width = hi - lo
    candidates: list[str] = []

    def add(value) -> None:
        if value is None:
            return
        s = str(value)
        if s not in candidates:
            candidates.append(s)

    add(sp.Rational(first_c))
    for a, b in (
        (lo, lo + 0.30 * width),
        (lo + 0.05 * width, lo + 0.22 * width),
        (lo + 0.35 * width, lo + 0.65 * width),
        (hi - 0.22 * width, hi - 0.05 * width),
        (hi - 0.30 * width, hi),
    ):
        add(rational_in_interval(a, b, 1000))
    if len(candidates) <= 1:
        return None
    return {"lo": lo, "hi": hi, "candidates": candidates}


def _pair_plan(l: Leaf, r: Leaf, op: str, raw: str,
               registry: dict | None = None) -> Plan:
    """两个叶子比较：取中间有理数 c 拆成两条同向不等式。"""
    if op == ">":
        goals = [
            _leaf_request(l, ">", "c", intermediate=True),
            _leaf_request(r, "<", "c", intermediate=True,
                          note="与上一条共享同一中间值 c"),
        ]
        inference = f"取中间有理数 c：先证 {l.latex} > c，再证 c > {r.latex}，同向传递即得 {l.latex} > {r.latex}。"
    else:
        goals = [
            _leaf_request(l, "<", "c", intermediate=True),
            _leaf_request(r, ">", "c", intermediate=True,
                          note="与上一条共享同一中间值 c"),
        ]
        inference = f"取中间有理数 c：先证 {l.latex} < c，再证 c < {r.latex}，同向传递即得 {l.latex} < {r.latex}。"
    c, vl, vr = _fill_pair(goals, l, r, registry)
    pair_search = None
    if c is not None and vl is not None and vr is not None:
        pair_search = _build_pair_search(min(vl, vr), max(vl, vr), str(c))
    return Plan(status="decomposed", kind="pair", raw=raw, sub_goals=goals,
                assumptions=[], inference=inference, pair_search=pair_search)


def _ratio_plan(ratio: Side, r_side: Side, op: str, raw: str,
                registry: dict | None = None) -> Plan:
    num, den = ratio.parts

    # 比值套比值：(N1/N2)/(D1/D2) ? r ⟺ N1·D2 ? r·N2·D1（各因子为正），
    # 两侧均为乘积；先交叉相乘记录变换，再遍历四侧因子把可识别基本叶子提升为
    # 占位子目标（界待选），无法归约的复合因子保留在 children 供递归排查。
    if num.op == "ratio" or den.op == "ratio":
        n1, n2 = (num.parts if num.op == "ratio"
                  else (num, Side(op="leaf", parts=[Leaf(kind="rational", arg="1")])))
        d1, d2 = (den.parts if den.op == "ratio"
                  else (den, Side(op="leaf", parts=[Leaf(kind="rational", arg="1")])))
        rl = r_side.as_leaf()
        lhs = f"{n1.raw}·{d2.raw}"
        if rl is not None and rl.is_rational():
            rhs = f"{rl.arg}·{n2.raw}·{d1.raw}"
        else:
            rhs = f"{r_side.raw}·{n2.raw}·{d1.raw}"
        plan = _deferred(
            raw,
            "比值套比值：交叉相乘为 N1·D2 ? r·N2·D1；两侧均为乘积，因子有理界需进一步拆分。",
            transform="product: N1·D2 ? r·N2·D1",
        )
        plan.children.append(decompose(f"{lhs} {op} {rhs}", registry).to_dict())
        for factor in (n1, n2, d1, d2):
            plan.children.append(_child_plan(factor, registry))
            leaves: list[Leaf] = []
            _collect_basic_leaves(factor, leaves)
            for lf in leaves:
                plan.sub_goals.append(_leaf_request(
                    lf, op, "p", intermediate=True,
                    note="比值套比值因子，界待选后回填"))
        if plan.sub_goals:
            plan.promoted = True
        return plan

    num_leaf, den_leaf = num.as_leaf(), den.as_leaf()
    if num_leaf is None or den_leaf is None:
        plan = _deferred(
            raw,
            "比值的分子/分母含复合结构：归约为分子 ? r·分母 后在上下文中递归拆分。",
        )
        rl = r_side.as_leaf()
        if rl is not None:
            if rl.is_rational() and parse_rational(rl.arg) == 1:
                rhs = den.raw
            else:
                rhs = f"{rl.arg if rl.is_rational() else rl.latex}·{den.raw}"
            ctx = decompose(f"{num.raw} {op} {rhs}", registry)
            plan.children.append(ctx.to_dict())
        _lift_child_goals(plan)
        return plan
    if not _is_basic_leaf(num_leaf) or not _is_basic_leaf(den_leaf):
        plan = _deferred(
            raw,
            "比值中含未接入的叶子类型，需先扩展基本类型表。",
            children=[_child_plan(num, registry), _child_plan(den, registry)],
        )
        _lift_child_goals(plan)
        return plan

    r_leaf = r_side.as_leaf()
    # 右端为基本叶子：交叉相乘归约为乘积比较，再在上下文中递归拆分
    if r_leaf is not None and _is_basic_leaf(r_leaf):
        plan = _deferred(
            raw,
            "比值两侧为基本叶子：交叉相乘归约为乘积比较后递归拆分。",
        )
        ctx = decompose(f"{num_leaf.latex} {op} {r_leaf.latex}·{den_leaf.latex}", registry)
        plan.children.append(ctx.to_dict())
        _lift_child_goals(plan)
        return plan
    if r_leaf is None or not r_leaf.is_rational():
        return _deferred(raw, "比值右端不是有理数；骨架版暂不处理，可先交叉相乘归约为成对比较。")

    assumptions = [_positivity(den_leaf), "分母为正时，乘分母不改变不等号方向"]
    scaled, warn = _scale(den_leaf, r_leaf.arg)
    if warn:
        return _deferred(
            raw,
            warn,
            children=[_child_plan(num, registry), _child_plan(den, registry)],
        )

    # num/den ? r  ⟺  num ? r·den（den > 0）
    pair = _pair_plan(num_leaf, scaled, op, raw, registry)
    pair.kind = "ratio"
    pair.assumptions = assumptions
    pair.inference = (f"设分母 {den_leaf.latex} > 0，则 {num_leaf.latex}/{den_leaf.latex} "
                      f"{op} {r_leaf.arg} 等价于 {num_leaf.latex} {op} {r_leaf.arg}·{den_leaf.latex}；"
                      f"再取中间有理数拆分。")
    return pair


def _product_vs_leaf_plan(prod: Side, leaf: Leaf, op: str, raw: str,
                          registry: dict | None) -> Plan:
    """乘积与基本叶子比较：取中间有理数 c，拆成「叶子 ? c」与「乘积 ? c」；
    乘积一侧翻转不等号后交乘积计划按因子有理界拆分。"""
    vp = _product_numeric(prod, registry)
    vl = _leaf_numeric(leaf, registry)
    c = None
    if vp is not None and vl is not None and vp != vl:
        c = middle_rational(min(vl, vp), max(vl, vp))
    if c is None:
        return _deferred(raw, "两侧数值界均无法估计，乘积对叶子暂不能选中间有理数。")
    c_str = str(c)

    goals: list[SubGoal] = []
    g = _goal_from_leaf(leaf, _flip(op), c_str, intermediate=c is None,
                        note="与乘积侧共享中间值 c")
    if g is not None:
        goals.append(g)

    # 乘积 ? c：交乘积计划按因子界拆分
    rside = Side(op="leaf", parts=[Leaf(kind="rational", arg=c_str)])
    sub = _product_plan(prod, rside, op, raw, registry)
    goals.extend(sub.sub_goals)
    assumptions = list(sub.assumptions)

    if op == "<":
        inference = (f"取中间有理数 c：先证 {leaf.latex} > c，再证 {prod.raw} < c，"
                     "同向传递并按因子界拆分即得原式。")
    else:
        inference = (f"取中间有理数 c：先证 {leaf.latex} < c，再证 {prod.raw} > c，"
                     "同向传递并按因子界拆分即得原式。")
    return Plan(status="decomposed", kind="product", raw=raw, sub_goals=goals,
                assumptions=assumptions, inference=inference)


def _merge_dual_product(leaves: list[Leaf]) -> Leaf | None:
    """乘积恰好为 e^q1 与 sin/cos q2 两个因子时，合并成双参数复合叶子。"""
    if len(leaves) != 2 or any(lf.kind != "func" for lf in leaves):
        return None
    key = (leaves[0].type_name, leaves[1].type_name)
    rev = (leaves[1].type_name, leaves[0].type_name)
    pair = key if key in _DUAL_PRODUCT_PAIR else rev
    if pair not in _DUAL_PRODUCT_PAIR:
        return None
    e_leaf = leaves[0] if pair[0] == leaves[0].type_name else leaves[1]
    t_leaf = leaves[1] if pair[1] == leaves[1].type_name else leaves[0]
    return Leaf(kind="func", type_name=_DUAL_PRODUCT_PAIR[pair],
                arg=e_leaf.arg, arg2=t_leaf.arg,
                latex=f"{e_leaf.latex}·{t_leaf.latex}")


def _dual_product_plan(merged: Leaf, r_side: Side, op: str, raw: str,
                       registry: dict | None = None) -> Plan:
    """双参数复合叶子与有理数/基本叶子比较：归约为基本型或成对放缩。"""
    r_leaf = r_side.as_leaf()
    if r_leaf is not None and r_leaf.is_rational():
        goal = _goal_from_leaf(merged, op, r_leaf.arg)
        if goal is not None:
            return Plan(status="basic", kind="product", raw=raw,
                        sub_goals=[goal],
                        inference=f"乘积复合 {merged.latex} 归约为双参数型 "
                                  f"{merged.type_name}（q1={merged.arg}，q2={merged.arg2}），直接交求解核心。")
    if r_leaf is not None and _is_basic_leaf(r_leaf):
        pair = _pair_plan(merged, r_leaf, op, raw, registry)
        pair.kind = "product"
        return pair
    return _deferred(raw, "双参数复合乘积的右端不是有理数或基本叶子，骨架版暂不处理。")


def _product_plan(prod: Side, r_side: Side, op: str, raw: str,
                  registry: dict | None = None) -> Plan:
    leaves = [p.as_leaf() for p in prod.parts]
    if any(lf is None for lf in leaves):
        plan = _deferred(
            raw,
            "乘积项含复合结构：在比较上下文中递归拆分各因子，并提升可执行子目标。",
        )
        rl = r_side.as_leaf()
        if rl is not None and rl.is_rational() and parse_rational(rl.arg) > 0:
            bounds = split_product_n(parse_rational(rl.arg), len(prod.parts))
            for part, bound in zip(prod.parts, bounds):
                ctx = decompose(f"{part.raw} {op} {bound}", registry)
                plan.children.append(ctx.to_dict())
        _lift_child_goals(plan)
        return plan
    leaves = [lf for lf in leaves if lf is not None]
    merged = _merge_dual_product(leaves)
    if merged is not None:
        return _dual_product_plan(merged, r_side, op, raw, registry)
    unknown = [lf for lf in leaves
               if not _is_basic_leaf(lf) and lf.kind != "rational"]
    if unknown:
        return _deferred(raw, "乘积中含未接入的叶子类型，需先扩展基本类型表。")
    r_leaf = r_side.as_leaf()
    if r_leaf is not None and _is_basic_leaf(r_leaf):
        return _product_vs_leaf_plan(prod, r_leaf, op, raw, registry)
    if r_leaf is None or not r_leaf.is_rational():
        return _deferred(raw, "乘积右端不是有理数；骨架版暂不处理，可先取对数归约为和差比较。")

    # 有理系数因子先归约到右端界一侧：crat·N ? r ⟺ N ? r/crat（crat<0 翻转不等号）
    rat_leaves = [lf for lf in leaves if lf.kind == "rational"]
    nonrat = [lf for lf in leaves if lf.kind != "rational"]
    k = len(nonrat)
    if k == 0:
        return _deferred(raw, "乘积全部为有理因子，属算术核验，不生成基本型子目标。")
    crat = sp.Rational(1)
    for lf in rat_leaves:
        crat *= parse_rational(lf.arg)
    if crat == 0:
        return _deferred(raw, "乘积含零有理因子，属算术核验。")

    r = parse_rational(r_leaf.arg)
    op2 = op
    if crat < 0:
        op2 = _flip(op)
    r_eff = r / crat
    if r_eff > 0:
        bounds = split_product_n(r_eff, k)
        filled = True
    else:
        bounds = ["p"] * k
        filled = False
    assumptions = [_positivity(lf) for lf in nonrat]
    if rat_leaves:
        assumptions.append(f"把有理系数 {crat} 归约到界一侧：各非有理因子界之积为 {r_eff}")
    assumptions.append(f"选取正有理数 p1·…·p{k} = {r_eff}")

    goals: list[SubGoal] = []
    for i, (lf, bound) in enumerate(zip(nonrat, bounds)):
        g = _goal_from_leaf(lf, op2, bound, intermediate=not filled,
                            note=f"待选有理界 p{i + 1}")
        if g is not None:
            goals.append(g)

    if op == ">":
        inference = "分别证各因子大于对应有理界，乘积放缩后即得原式。"
    else:
        inference = "在各项为正时分别证各因子小于对应有理界，同向相乘得原式。"
    return Plan(status="decomposed", kind="product", raw=raw, sub_goals=goals,
                assumptions=assumptions, inference=inference)


def _arccos_plan(leaf: Leaf, op: str, r_str: str, raw: str,
                  registry: dict | None) -> Plan:
    """arccos q 链式界：arccos q = π/2 − arcsin q。

    - ``arccos q < r``：拆成 ``arcsin q > a`` 与 ``π < b``（b 权重 1/2），
      约束 ``b/2 − a = r``；
    - ``arccos q > r``：拆成 ``arcsin q < a`` 与 ``π > b``（b 权重 1/2），
      约束 ``a − b/2 = r``。

    界 a、b 先留占位符；数值估计可行时回填有理数（仅选界用，不参与证明判定）。
    """
    q = leaf.arg
    r = parse_rational(r_str)
    arcsin_val = _leaf_numeric(Leaf(kind="func", type_name="arcsin_q", arg=q), registry)
    pi_val = _leaf_numeric(Leaf(kind="const", type_name="pi", coefficient="1"), registry)

    if op == "<":
        g1 = SubGoal(request={"type": "arcsin_q", "power": q, "comparison": ">",
                              "rational": "a"},
                     note="arccos=π/2−arcsin 的 arcsin 下界", intermediate=True)
        g2 = SubGoal(request={"type": "pi", "power": "1", "comparison": "<",
                              "rational": "b"},
                     weight="1/2", note="π 上界，合并权重 1/2", intermediate=True)
        if pi_val is not None:
            b = middle_rational(pi_val, pi_val * 1.0005)
            if b is not None:
                a = b / 2 - r
                if arcsin_val is None or float(a) < arcsin_val:
                    g1.request["rational"] = str(a)
                    g1.intermediate = False
                    g2.request["rational"] = str(b)
                    g2.intermediate = False
        inference = ("由 arccos q = π/2 − arcsin q：取 π 上界 b 与 arcsin 下界 a"
                     "（满足 b/2 − a = r），则 r − arccos q = "
                     "(arcsin q − a) + (b − π)/2 ≥ 0。")
    else:
        g1 = SubGoal(request={"type": "arcsin_q", "power": q, "comparison": "<",
                              "rational": "a"},
                     note="arccos=π/2−arcsin 的 arcsin 上界", intermediate=True)
        g2 = SubGoal(request={"type": "pi", "power": "1", "comparison": ">",
                              "rational": "b"},
                     weight="1/2", note="π 下界，合并权重 1/2", intermediate=True)
        if pi_val is not None:
            b = middle_rational(pi_val * 0.9995, pi_val)
            if b is not None:
                a = r + b / 2
                if arcsin_val is None or float(a) > arcsin_val:
                    g1.request["rational"] = str(a)
                    g1.intermediate = False
                    g2.request["rational"] = str(b)
                    g2.intermediate = False
        inference = ("由 arccos q = π/2 − arcsin q：取 π 下界 b 与 arcsin 上界 a"
                     "（满足 a − b/2 = r），则 arccos q − r = "
                     "(a − arcsin q) + (π − b)/2 ≥ 0。")

    relation = "b/2 - a = r" if op == "<" else "a - b/2 = r"
    chain = {
        "family": "arccos",
        "op": op,
        "r": str(r),
        "target_latex": f"\\arccos({q})",
        "terms": [{"goal": 0, "atom": "arcsin", "weight": "1"},
                  {"goal": 1, "atom": "pi", "weight": "1/2"}],
        "relation": relation,
    }
    return Plan(status="decomposed", kind="chain", raw=raw,
                sub_goals=[g1, g2], inference=inference, chain=chain)


def _psi14_34_plan(leaf: Leaf, op: str, r_str: str, raw: str,
                   registry: dict | None) -> Plan:
    """ψ′(1/4)=π²+8C、ψ′(3/4)=π²−8C 的 π²—C 双基准链式界。

    两条辅助基本型：``pi_n``（N=2，π²）与 ``catalan``（C），按 ±8 权重合并到目标。
    界 b1（π² 侧）、b2（C 侧）先留占位符；数值估计可行时回填有理数。
    """
    tag = leaf.type_name
    r = parse_rational(r_str)
    sign = 1 if tag == "psi14" else -1
    sign_txt = "+" if sign == 1 else "−"

    pi2_val = cat_val = None
    if registry is not None:
        try:
            pi2_val = float(sp.N(registry["pi_n"].constant(sp.Rational(2))))
            cat_val = float(sp.N(registry["catalan"].constant(1)))
        except Exception:
            pi2_val = cat_val = None

    # 方向：按目标不等号与 C 项符号决定 π²、C 各取上界还是下界
    if op == "<":
        pi_cmp = "<"
        c_cmp = "<" if sign == 1 else ">"
    else:
        pi_cmp = ">"
        c_cmp = ">" if sign == 1 else "<"

    g_pi = SubGoal(request={"type": "pi_n", "power": "2", "comparison": pi_cmp,
                            "rational": "b1"},
                   note="π² 有理界（链式合并权重 1）")
    g_c = SubGoal(request={"type": "catalan", "power": "3", "comparison": c_cmp,
                           "rational": "b2"},
                  weight=str(8 * sign), note="Catalan C 有理界（链式合并权重 ±8）")

    filled = False
    if pi2_val is not None and cat_val is not None:
        b1 = b2 = None
        if op == "<" and sign == 1:
            b1 = middle_rational(pi2_val, pi2_val * 1.01)
            if b1 is not None:
                b2 = (r - b1) / 8
                ok = float(b2) > cat_val
        elif op == "<" and sign == -1:
            b2 = middle_rational(cat_val * 0.99, cat_val)
            if b2 is not None:
                b1 = r + 8 * b2
                ok = float(b1) > pi2_val
        elif op == ">" and sign == 1:
            b1 = middle_rational(pi2_val * 0.99, pi2_val)
            if b1 is not None:
                b2 = (r - b1) / 8
                ok = float(b2) < cat_val
        else:
            b2 = middle_rational(cat_val, cat_val * 1.01)
            if b2 is not None:
                b1 = r + 8 * b2
                ok = float(b1) < pi2_val
        if b1 is not None and b2 is not None and ok:
            g_pi.request["rational"] = str(b1)
            g_c.request["rational"] = str(b2)
            g_pi.intermediate = g_c.intermediate = False
            filled = True

    relation = "b1 + 8 b2 = r" if sign == 1 else "b1 − 8 b2 = r"
    frac = "1/4" if sign == 1 else "3/4"
    combo = "π²+8C" if sign == 1 else "π²−8C"
    inference = (f"由 ψ′({frac})={combo}："
                 f"取 π² 界 b1 与 C 界 b2（满足 {relation}），线性合并即得 {leaf.latex} {op} {r_str}。")
    chain = {
        "family": tag,
        "op": op,
        "r": str(r),
        "target_latex": leaf.latex,
        "terms": [{"goal": 0, "atom": "pi2", "weight": "1"},
                  {"goal": 1, "atom": "C", "weight": str(8 * sign)}],
        "relation": relation,
    }
    return Plan(status="decomposed", kind="chain", raw=raw,
                sub_goals=[g_pi, g_c], inference=inference, chain=chain)


def _psi12_plan(leaf: Leaf, op: str, r_str: str, raw: str,
                registry: dict | None) -> Plan:
    """ψ′(1/2)=π²/2 的 π² 链式界。

    ``ψ′(1/2) ? r`` ⟺ ``π² ? 2r``：取 pi_n（N=2）有理界 2r，按 1/2 权重回代。
    """
    r = parse_rational(r_str)
    bound = 2 * r

    pi2_val = None
    if registry is not None:
        try:
            pi2_val = float(sp.N(registry["pi_n"].constant(sp.Rational(2))))
        except Exception:
            pi2_val = None

    if pi2_val is not None:
        half = pi2_val / 2
        if op == "<" and not (r > half):
            return _deferred(raw, f"有理界 {r_str} 不落在 ψ′(1/2) 一侧，链式不可行。")
        if op == ">" and not (r < half):
            return _deferred(raw, f"有理界 {r_str} 不落在 ψ′(1/2) 一侧，链式不可行。")

    g_pi = SubGoal(
        request={"type": "pi_n", "power": "2", "comparison": op,
                 "rational": str(bound)},
        note="π² 有理界，链式合并权重 1/2")
    relation = f"π²/2 {op} {r_str}"
    inference = (f"由 ψ′(1/2)=π²/2：取 π² {op} {bound}，"
                 f"按 1/2 权重回代即得 {leaf.latex} {op} {r_str}。")
    chain = {
        "family": "psi12",
        "op": op,
        "r": str(r),
        "target_latex": leaf.latex,
        "terms": [{"goal": 0, "atom": "pi2", "weight": "1/2"}],
        "relation": relation,
    }
    return Plan(status="decomposed", kind="chain", raw=raw,
                sub_goals=[g_pi], inference=inference, chain=chain)


def _psi13_plan(leaf: Leaf, op: str, r_str: str, raw: str,
                registry: dict | None) -> Plan:
    """ψ′(1/3) 的 π² 链式界（文章第 39 型 n=2 三向核路线）。

    三向积分闭式为 ``ψ′(1/3)、π²、有理数`` 的线性组合；配合 π² 有理界子目标
    两段相加消去 π²，回代到 ψ′(1/3) 与有理数的比较。

    上界（证 ψ′(1/3) < r）：取 π² 上界 r；三向目标差式
    ``−ψ′(1/3) + π²/2 + r/2 ≥ 0``，两段相加得 ``r − ψ′(1/3) ≥ 0``。
    下界（证 ψ′(1/3) > r）：取 π² 下界 r；三向目标差式
    ``ψ′(1/3) − π²/2 − r/2 ≥ 0``，两段相加得 ``ψ′(1/3) − r ≥ 0``。
    """
    r = parse_rational(r_str)
    u = r / 2

    pi2_val = psi13_val = None
    if registry is not None:
        try:
            pi2_val = float(sp.N(registry["pi_n"].constant(sp.Rational(2))))
            psi13_val = float(sp.N(registry["psi13"].constant(sp.Rational(1))))
        except Exception:
            pi2_val = psi13_val = None

    # 数值可达性预检：界须落在真实值一侧，且 π² 子目标界方向可行
    if pi2_val is not None and psi13_val is not None:
        if op == "<" and not (r > psi13_val and r > pi2_val):
            return _deferred(raw, f"有理界 {r_str} 不落在 ψ′(1/3) 或 π² 一侧，链式不可行。")
        if op == ">" and not (r < psi13_val and r < pi2_val):
            return _deferred(raw, f"有理界 {r_str} 不落在 ψ′(1/3) 或 π² 一侧，链式不可行。")

    if op == "<":
        g_pi = SubGoal(
            request={"type": "pi_n", "power": "2", "comparison": "<",
                     "rational": str(r)},
            note="π² 上界，链式合并权重 1/2")
        g_psi = SubGoal(
            request={"type": "psi13", "power": "1", "comparison": ">",
                     "rational": str(u),
                     "target": {"main": "-1", "basis": ["1/2"], "const": str(u)}},
            note=f"三向核闭式：−ψ′(1/3)+π²/2+{u} ≥ 0")
        relation = "(r − π²)/2 + (−ψ′(1/3)+π²/2+r/2) = r − ψ′(1/3) ≥ 0"
        inference = ("由三向核闭式给出 −ψ′(1/3)+π²/2+r/2 ≥ 0，再证 π² < r；"
                     "两段相加消去 π²，即得 ψ′(1/3) < r。")
    else:
        g_pi = SubGoal(
            request={"type": "pi_n", "power": "2", "comparison": ">",
                     "rational": str(r)},
            note="π² 下界，链式合并权重 1/2")
        g_psi = SubGoal(
            request={"type": "psi13", "power": "1", "comparison": ">",
                     "rational": str(u),
                     "target": {"main": "1", "basis": ["-1/2"], "const": str(-u)}},
            note=f"三向核闭式：ψ′(1/3)−π²/2−{u} ≥ 0")
        relation = "(π² − r)/2 + (ψ′(1/3)−π²/2−r/2) = ψ′(1/3) − r ≥ 0"
        inference = ("由三向核闭式给出 ψ′(1/3)−π²/2−r/2 ≥ 0，再证 π² > r；"
                     "两段相加消去 π²，即得 ψ′(1/3) > r。")

    chain = {
        "family": "psi13",
        "op": op,
        "r": str(r),
        "target_latex": leaf.latex,
        "terms": [{"goal": 0, "atom": "pi2", "weight": "1/2"},
                  {"goal": 1, "atom": "psi13", "weight": "1"}],
        "relation": relation,
    }
    return Plan(status="decomposed", kind="chain", raw=raw,
                sub_goals=[g_pi, g_psi], inference=inference, chain=chain)


def _gamma_R(k: int, envelope: str) -> sp.Rational:
    """包络矩闭式中的有理常数 R：下界矩 γ+ln(k+1)−R，上界矩 R−ln(k+1)−γ。"""
    H = sum(sp.Rational(1, j) for j in range(1, k + 1))
    if envelope == "lower":
        return H + sp.Rational(1, 2 * (k + 1))
    return H + sp.Rational(1, k + 1) - sp.Rational(1, 2 * (k + 2))


def _gamma_plan(leaf: Leaf, op: str, r_str: str, raw: str,
                registry: dict | None) -> Plan:
    """γ 链式界：包络矩给出 γ 与 ln(k+1) 的中间不等式，再由 ln_q 子目标消去残差对数。

    下界（证 γ > r）：第 k 阶下界包络矩 γ+ln(k+1)−R_k ≥ 0 ⟹ γ > R_k−ln(k+1)；
    上界（证 γ < r）：第 k 阶上界包络矩 R̄_k−ln(k+1)−γ ≥ 0 ⟹ γ < R̄_k−ln(k+1)。
    包络矩一步按文章包络线非负解析成立（analytic），ln(k+1) 界交 ln_q 求解核心出证。

    候选阶：下界 k=1,2,3（矩闭式均与文章一致，按紧度从高到低试）；上界 k=1,3
    （文章 k=2 上界行与包络矩公式不符，排除）。
    """
    r = parse_rational(r_str)
    if op == ">":
        ks, envelope = [3, 2, 1], "lower"
    else:
        ks, envelope = [3, 1], "upper"

    ln_val: dict[int, float | None] = {}
    if registry is not None:
        for k in ks:
            try:
                ln_val[k] = float(sp.N(
                    registry["ln_q"].constant(sp.Rational(k + 1))))
            except Exception:
                ln_val[k] = None

    chosen = None
    for k in ks:
        R = _gamma_R(k, envelope)
        lv = ln_val.get(k)
        if lv is None:
            chosen = k
            break
        feasible = lv < float(R - r) if op == ">" else lv > float(R - r)
        if feasible:
            chosen = k
            break

    if chosen is None:
        return _deferred(
            raw, f"有理界 {r_str} 超出各阶包络矩可达范围，需提高包络阶数或扩辅助积分。")

    k = chosen
    R = _gamma_R(k, envelope)
    qk = str(k + 1)
    bound = R - r
    ln_name = f"ln{k + 1}"

    if op == ">":
        main = SubGoal(
            request={"type": "gamma", "power": "1", "comparison": ">",
                     "rational": "0"},
            note=f"下界包络矩：∫₀¹(1/ln x+1/(1−x)−1/2)x^{k} dx "
                 f"= γ+ln{k + 1}−{sp.latex(R)} ≥ 0（包络非负）",
            analytic=True)
        g_ln = SubGoal(
            request={"type": "ln_q", "power": qk, "comparison": "<",
                     "rational": str(bound)},
            note=f"{ln_name} 上界，链式消去残差 {ln_name}")
        relation = f"γ > {sp.latex(R)} − {ln_name} > r"
        inference = (f"下界包络矩给出 γ > {sp.latex(R)}−{ln_name}；"
                     f"再证 {ln_name} < {sp.latex(R)}−r，传递即得 γ > r。")
    else:
        main = SubGoal(
            request={"type": "gamma", "power": "1", "comparison": "<",
                     "rational": "0"},
            note=f"上界包络矩：∫₀¹((2−x)/2−1/ln x−1/(1−x))x^{k} dx "
                 f"= {sp.latex(R)}−ln{k + 1}−γ ≥ 0（包络非负）",
            analytic=True)
        g_ln = SubGoal(
            request={"type": "ln_q", "power": qk, "comparison": ">",
                     "rational": str(bound)},
            note=f"{ln_name} 下界，链式消去残差 {ln_name}")
        relation = f"γ < {sp.latex(R)} − {ln_name} < r"
        inference = (f"上界包络矩给出 γ < {sp.latex(R)}−{ln_name}；"
                     f"再证 {ln_name} > {sp.latex(R)}−r，传递即得 γ < r。")

    chain = {
        "family": "gamma",
        "op": op,
        "r": str(r),
        "target_latex": "\\gamma",
        "R": str(R),
        "ln_arg": qk,
        "terms": [{"goal": 0, "atom": "gamma", "weight": "1", "analytic": True},
                  {"goal": 1, "atom": ln_name, "weight": "-1"}],
        "relation": relation,
    }
    return Plan(status="decomposed", kind="chain", raw=raw,
                sub_goals=[main, g_ln], inference=inference, chain=chain)


def _ln_pi_plan(leaf: Leaf, op: str, r_str: str, raw: str,
                registry: dict | None) -> Plan:
    """ln π 单调链（Route ①）：ln 严格递增，内层 π 先给有理端点界 a/b，
    再经单调传递到端点对数，归 ln_q 子目标链式合并。

    - 下界（证 ln π > r）：取有理数 a 满足 e^r < a < π；证 π > a 与 ln a > r，
      由单调性 ln π > ln a > r。
    - 上界（证 ln π < r）：取有理数 b 满足 π < b < e^r；证 π < b 与 ln b < r，
      由单调性 ln π < ln b < r。
    """
    r = parse_rational(r_str)
    pi_val = lnpi_val = None
    if registry is not None:
        try:
            pi_val = float(sp.N(registry["pi"].constant(1)))
            lnpi_val = float(sp.log(pi_val))
        except Exception:
            pi_val = lnpi_val = None

    if lnpi_val is not None:
        if op == ">" and not (r < lnpi_val):
            return _deferred(raw, f"有理界 {r_str} 不落在 ln π 一侧，单调链不可行。")
        if op == "<" and not (r > lnpi_val):
            return _deferred(raw, f"有理界 {r_str} 不落在 ln π 一侧，单调链不可行。")

    e_r = float(sp.exp(r))

    if op == ">":
        a = middle_rational(e_r, pi_val) if pi_val is not None else None
        if a is None:
            return _deferred(raw, "选不出 π 下界端点有理数，单调链不可行。")
        g_pi = SubGoal(
            request={"type": "pi", "power": "1", "comparison": ">",
                     "rational": str(a)},
            note=f"π 下界 a={a}：ln 单调，π>a ⟹ ln π>ln a")
        g_ln = SubGoal(
            request={"type": "ln_q", "power": str(a), "comparison": ">",
                     "rational": r_str},
            note=f"ln a 下界：ln {a} > {r_str}")
        relation = f"π > {a} ⟹ ln π > ln {a} > {r_str}"
        inference = ("ln 严格递增：先证 π > a，再证 ln a > r；由单调性 "
                     "ln π > ln a > r。")
    else:
        b = middle_rational(pi_val, e_r) if pi_val is not None else None
        if b is None:
            return _deferred(raw, "选不出 π 上界端点有理数，单调链不可行。")
        g_pi = SubGoal(
            request={"type": "pi", "power": "1", "comparison": "<",
                     "rational": str(b)},
            note=f"π 上界 b={b}：ln 单调，π<b ⟹ ln π<ln b")
        g_ln = SubGoal(
            request={"type": "ln_q", "power": str(b), "comparison": "<",
                     "rational": r_str},
            note=f"ln b 上界：ln {b} < {r_str}")
        relation = f"π < {b} ⟹ ln π < ln {b} < {r_str}"
        inference = ("ln 严格递增：先证 π < b，再证 ln b < r；由单调性 "
                     "ln π < ln b < r。")

    chain = {
        "family": "ln_pi",
        "op": op,
        "r": str(r),
        "target_latex": "\\ln \\pi",
        "terms": [{"goal": 0, "atom": "pi", "weight": "1"},
                  {"goal": 1, "atom": "lnq", "weight": "1"}],
        "relation": relation,
    }
    return Plan(status="decomposed", kind="chain", raw=raw,
                sub_goals=[g_pi, g_ln], inference=inference, chain=chain)


def _ci_numeric(q: str, registry: dict | None):
    """Ci 链选界用数值 ``(γ, ln q, Cin(q))``。

    Cin 是自定义 ``CIN`` 原子、无符号数值求值，故用 mpmath 数值积分；仅用于
    挑有理界，不进入证明判定（证明仍由 cin_q/cin_q_upper 求解核心出证）。
    """
    try:
        import mpmath as mp
        qq = float(parse_rational(q))
        g = float(sp.N(registry["gamma"].constant(sp.Rational(1))))
        lq = float(sp.N(registry["ln_q"].constant(sp.Rational(q))))
        cin = float(mp.quad(
            lambda x: (1 - mp.cos(mp.mpf(qq) * x)) / x, [0, 1]))
        return g, lq, cin
    except Exception:
        return None


def _ci_plan(leaf: Leaf, op: str, r_str: str, raw: str,
             registry: dict | None) -> Plan:
    """Ci(q)=γ+ln q−Cin(q) 三原子加法链（文章 1128 行）。

    γ 有理界不走未覆盖的 gamma 直接求解器（其 solver 路径对紧界抛 TypeError/
    无证书），而复用 ``_gamma_plan`` 的包络矩：下界包络
    ``γ+ln(k+1)−R_k≥0 ⟹ γ>R_k−ln(k+1)``，再以 ln_q 上界 ``ln(k+1)<B``
    得 ``γ>R_k−B``；上界对称（``R̄_k−ln(k+1)−γ≥0``，``ln(k+1)>B``）。

    - 证 Ci(q)>r：γ 下界 g、ln q 下界 L、Cin 上界 C（cin_q_upper），合并 g+L−C；
    - 证 Ci(q)<r：γ 上界 g、ln q 上界 L、Cin 下界 C（cin_q），合并 g+L−C。

    选界：先按相对窗口取 L、C 的有理界，令 ``g=r−L+C`` 使合并界恰为 r，再按
    包络阶 k 搜索可由 ln(k+1) 界实现的 γ 界；数值不可行则 deferred。
    """
    q = leaf.arg
    r = parse_rational(r_str)
    nums = _ci_numeric(q, registry) if registry is not None else None
    if nums is None:
        return _deferred(raw, "Ci 链选界数值估计失败（γ/ln q/Cin）。")
    g0, l0, c0 = nums
    ci0 = g0 + l0 - c0
    if op == ">" and not (float(r) < ci0):
        return _deferred(raw, f"有理界 {r_str} 不落在 Ci(q) 下界一侧（Ci(q)≈{ci0:.6f}）。")
    if op == "<" and not (float(r) > ci0):
        return _deferred(raw, f"有理界 {r_str} 不落在 Ci(q) 上界一侧（Ci(q)≈{ci0:.6f}）。")

    q_is_one = parse_rational(q) == 1
    if op == ">":
        ks, envelope, cin_type = [3, 2, 1], "lower", "cin_q_upper"
        # 下界：ln q 下界与 Cin 上界取贴近真值的窗口（ln_q/cin 上界求解快）
        windows = [(0.005, 0.015), (0.01, 0.03), (0.02, 0.05)]
    else:
        ks, envelope, cin_type = [3, 1], "upper", "cin_q"
        # 上界：Cin 下界对余量敏感（贴真值的紧下界搜索慢/超时），强制至少 e_c
        # 相对余量，故 Cin 取 c0*(1-2e_c)~c0*(1-e_c) 的安全侧区间。
        windows = [(0.01, 0.02), (0.02, 0.04), (0.04, 0.08), (0.08, 0.14)]

    chosen = None
    for e_l, e_c in windows:
        if q_is_one:
            Lb = sp.Integer(0)  # ln 1 = 0 恒等，不发 ln q 子目标
        elif op == ">":
            Lb = middle_rational(l0 * (1 - e_l), l0)
        else:
            Lb = middle_rational(l0, l0 * (1 + e_l))
        if op == ">":
            Cb = middle_rational(c0, c0 * (1 + e_c))
        else:
            Cb = middle_rational(c0 * (1 - 2 * e_c), c0 * (1 - e_c))
        if Lb is None or Cb is None:
            continue
        # 令 g + Lb − Cb = r，反推所需 γ 界 g
        g = r - Lb + Cb
        if op == ">" and not (float(g) < g0 - 1e-9):
            continue
        if op == "<" and not (float(g) > g0 + 1e-9):
            continue
        for k in ks:
            R = _gamma_R(k, envelope)
            B = R - g  # 包络残差 ln(k+1) 的有理界
            ln_k1 = float(sp.log(k + 1))
            if op == ">":
                # 需 ln(k+1) < B（上界），B 严格在 ln(k+1) 上方
                if float(B) <= ln_k1 + 1e-9:
                    continue
            else:
                # 需 ln(k+1) > B（下界），B 严格在 ln(k+1) 下方
                if float(B) >= ln_k1 - 1e-9:
                    continue
            chosen = (k, R, B, Lb, Cb, g)
            break
        if chosen is not None:
            break

    if chosen is None:
        return _deferred(raw, "Ci 链选不出可由 γ 包络 + ln q + Cin 同时实现的有理界。")

    k, R, B, Lb, Cb, g = chosen
    qk = str(k + 1)
    qstr = str(q)
    if q_is_one:
        ln_clause = f"ln {qstr}=0"
        ln_infer = "ln q=0（恒等），"
    elif op == ">":
        ln_clause = f"ln {qstr}>{Lb}"
        ln_infer = f"再取 ln q 下界 {Lb} 与 "
    else:
        ln_clause = f"ln {qstr}<{Lb}"
        ln_infer = f"再取 ln q 上界 {Lb} 与 "

    if op == ">":
        g_env = SubGoal(
            request={"type": "gamma", "power": "1", "comparison": ">",
                     "rational": "0"},
            note=f"下界包络矩 γ+ln{k + 1}−{sp.latex(R)}≥0（包络非负，解析成立）",
            analytic=True)
        g_ln_k = SubGoal(
            request={"type": "ln_q", "power": qk, "comparison": "<",
                     "rational": str(B)},
            weight="1",
            note=f"ln{k + 1} 上界 {B}，使 γ>{sp.latex(R)}−ln{k + 1}>{sp.latex(g)}")
        g_ln_q = None if q_is_one else SubGoal(
            request={"type": "ln_q", "power": qstr, "comparison": ">",
                     "rational": str(Lb)},
            weight="1", note=f"ln {qstr} 下界 {Lb}")
        g_cin = SubGoal(
            request={"type": cin_type, "power": qstr, "comparison": "<",
                     "rational": str(Cb)},
            weight="-1", note=f"Cin({qstr}) 上界 {Cb}（Ci 中为负项，需上界）")
        relation = (f"γ>{sp.latex(g)}，{ln_clause}，Cin({qstr})<{Cb} "
                    f"⟹ Ci({qstr})>{sp.latex(g + Lb - Cb)}={r}")
        inference = ("由 Ci(q)=γ+ln q−Cin(q)：γ 经第 k 阶下界包络矩与 ln(k+1) 上界"
                     f"得到 γ>{sp.latex(g)}；{ln_infer}Cin(q) 上界 {Cb}，"
                     "加权合并（Cin 权重 −1）得 Ci(q)>r。")
    else:
        g_env = SubGoal(
            request={"type": "gamma", "power": "1", "comparison": "<",
                     "rational": "0"},
            note=f"上界包络矩 {sp.latex(R)}−ln{k + 1}−γ≥0（包络非负，解析成立）",
            analytic=True)
        g_ln_k = SubGoal(
            request={"type": "ln_q", "power": qk, "comparison": ">",
                     "rational": str(B)},
            weight="1",
            note=f"ln{k + 1} 下界 {B}，使 γ<{sp.latex(R)}−ln{k + 1}<{sp.latex(g)}")
        g_ln_q = None if q_is_one else SubGoal(
            request={"type": "ln_q", "power": qstr, "comparison": "<",
                     "rational": str(Lb)},
            weight="1", note=f"ln {qstr} 上界 {Lb}")
        g_cin = SubGoal(
            request={"type": cin_type, "power": qstr, "comparison": ">",
                     "rational": str(Cb)},
            weight="-1", note=f"Cin({qstr}) 下界 {Cb}（Ci 中为负项，需下界）")
        relation = (f"γ<{sp.latex(g)}，{ln_clause}，Cin({qstr})>{Cb} "
                    f"⟹ Ci({qstr})<{sp.latex(g + Lb - Cb)}={r}")
        inference = ("由 Ci(q)=γ+ln q−Cin(q)：γ 经第 k 阶上界包络矩与 ln(k+1) 下界"
                     f"得到 γ<{sp.latex(g)}；{ln_infer}Cin(q) 下界 {Cb}，"
                     "加权合并（Cin 权重 −1）得 Ci(q)<r。")

    goals = [g_env, g_ln_k]
    terms = [
        {"goal": 0, "atom": "gamma_envelope", "weight": "1", "analytic": True},
        {"goal": 1, "atom": "ln_q", "power": qk, "weight": "1"},
    ]
    if g_ln_q is not None:
        goals.append(g_ln_q)
        terms.append({"goal": len(goals) - 1, "atom": "ln_q",
                      "power": qstr, "weight": "1"})
    goals.append(g_cin)
    terms.append({"goal": len(goals) - 1, "atom": "cin_q", "weight": "-1"})
    chain = {
        "family": "ci",
        "op": op,
        "r": str(r),
        "q": qstr,
        "k": k,
        "envelope": envelope,
        "R": str(R),
        "target_latex": f"Ci({qstr})",
        "terms": terms,
        "relation": relation,
    }
    return Plan(status="decomposed", kind="chain", raw=raw,
                sub_goals=goals, inference=inference, chain=chain)


def _e1ei_numeric(qpos: str, registry: dict | None):
    """E1/Ei 链选界用数值 ``(γ, ln Q, Ein(Q))``，Q 为正有理（Ei 时 Q=−q）。

    Ein 是自定义 EIN 原子、无符号数值求值，故用 mpmath 数值积分；仅用于挑有理界，
    不进入证明判定（证明由 ein_q/ein_q_upper 求解核心出证）。
    """
    try:
        import mpmath as mp
        qq = float(parse_rational(qpos))
        g = float(sp.N(registry["gamma"].constant(sp.Rational(1))))
        lq = float(sp.N(registry["ln_q"].constant(sp.Rational(qpos))))
        ein = float(mp.quad(
            lambda x: (1 - mp.exp(-mp.mpf(qq) * x)) / x, [0, 1]))
        return g, lq, ein
    except Exception:
        return None


def _e1ei_plan(leaf: Leaf, op: str, r_str: str, raw: str,
               registry: dict | None) -> Plan:
    """E1(q)/Ei(q) 三原子带权加法链（文章 1146/1148 行）。

    恒等式（Q 为正自变量）：

    - E1(q)=Ein(q)−ln q−γ（q>0），系数 (sE,sL,sG)=(+1,−1,−1)，Q=q；
    - Ei(q)=−Ein(−q)+ln(−q)+γ（q<0），系数 (−1,+1,+1)，Q=−q。

    方向规则：op=">" 时正系数原子需下界、负系数需上界；op="<" 相反。γ 复用
    ``_gamma_plan`` 的包络矩（下界 R_k−ln(k+1)、上界 R̄_k−ln(k+1)），ln Q 与
    Ein 走各自求解子目标。Ein 下界核 ein_q 对余量敏感（紧界需高 max_order），
    故 E 需下界时用较宽安全窗；上界核 ein_q_upper 与 ln_q 求解快，用窄窗。
    """
    q = leaf.arg
    r = parse_rational(r_str)
    if leaf.type_name == "e1_q":
        kind = "e1"
        if parse_rational(q) <= 0:
            return _deferred(raw, "E1(q) 链当前仅支持 q>0（文章 1146 行）；q≤0 请改用 Ei。")
        qpos = str(parse_rational(q))
        sE, sL, sG = 1, -1, -1
        target = f"E_1({q})"
        identity = f"E1({q})=Ein({qpos})−ln {qpos}−γ"
    else:
        kind = "ei"
        if parse_rational(q) >= 0:
            return _deferred(raw, "Ei(q) 链当前仅支持 q<0（文章 1148 行，负自变量主值）；q≥0 请改用 E1。")
        qpos = str(-parse_rational(q))
        sE, sL, sG = -1, 1, 1
        target = f"Ei({q})"
        identity = f"Ei({q})=−Ein({qpos})+ln {qpos}+γ"

    nums = _e1ei_numeric(qpos, registry)
    if nums is None:
        return _deferred(raw, "E1/Ei 链选界数值估计失败（γ/ln Q/Ein）。")
    g0, l0, e0 = nums
    x0 = sE * e0 + sL * l0 + sG * g0
    if op == ">" and not (float(r) < x0):
        return _deferred(raw, f"有理界 {r_str} 不落在 {target} 下界一侧（{target}≈{x0:.6f}）。")
    if op == "<" and not (float(r) > x0):
        return _deferred(raw, f"有理界 {r_str} 不落在 {target} 上界一侧（{target}≈{x0:.6f}）。")

    q_is_one = parse_rational(qpos) == 1
    lower_sign = 1 if op == ">" else -1
    e_lower = sE == lower_sign
    l_lower = sL == lower_sign
    g_lower = sG == lower_sign

    # E 下界核 ein_q 紧界需高阶，用宽安全窗；E 上界核与 ln_q 快，用窄窗。
    if e_lower:
        e_fracs = [0.05, 0.08, 0.12, 0.18]
    else:
        e_fracs = [0.004, 0.01, 0.02]
    l_fracs = [0.004, 0.01, 0.02]
    if g_lower:
        ks, envelope = [3, 2, 1], "lower"
    else:
        ks, envelope = [3, 1], "upper"

    def safe_bound(v0: float, lower: bool, e: float) -> sp.Rational | None:
        # 符号无关的安全侧有理界：下界落在 [v0−2e|v0|, v0−e|v0|]，上界落在
        # [v0+e|v0|, v0+2e|v0|]，保证与真值至少 e 相对余量（对负 ln Q 也成立）。
        d = abs(v0)
        if lower:
            return middle_rational(v0 - 2 * e * d, v0 - e * d)
        return middle_rational(v0 + e * d, v0 + 2 * e * d)

    chosen = None
    for eE in e_fracs:
        for eL in l_fracs:
            Eb = safe_bound(e0, e_lower, eE)
            Lb = sp.Integer(0) if q_is_one else safe_bound(l0, l_lower, eL)
            if Eb is None or Lb is None:
                continue
            # 令 r = sE·Eb + sL·Lb + sG·g，反推所需 γ 界 g。
            g = sG * (r - sE * Eb - sL * Lb)
            if g_lower and not (float(g) < g0 - 1e-9):
                continue
            if (not g_lower) and not (float(g) > g0 + 1e-9):
                continue
            for k in ks:
                R = _gamma_R(k, envelope)
                B = R - g  # 包络残差 ln(k+1) 的有理界
                ln_k1 = float(sp.log(k + 1))
                if g_lower:
                    if float(B) <= ln_k1 + 1e-9:
                        continue  # 需 ln(k+1) < B（上界）
                else:
                    if float(B) >= ln_k1 - 1e-9:
                        continue  # 需 ln(k+1) > B（下界）
                chosen = (k, R, B, Eb, Lb, g)
                break
            if chosen is not None:
                break
        if chosen is not None:
            break

    if chosen is None:
        return _deferred(
            raw,
            "E1/Ei 链选不出可由 γ 包络 + ln Q + Ein 同时实现的有理界"
            "（可放宽 r；若需要 Ein 下界方向，ein_q 紧界需提高 max_order）。")

    k, R, B, Eb, Lb, g = chosen
    qk = str(k + 1)
    qstr = str(qpos)
    e_cmp = ">" if e_lower else "<"
    l_cmp = ">" if l_lower else "<"
    g_cmp = ">" if g_lower else "<"

    # 1) γ 包络解析中间步
    g_env = SubGoal(
        request={"type": "gamma", "power": "1",
                 "comparison": ">" if g_lower else "<", "rational": "0"},
        note=(f"下界包络矩 γ+ln{k + 1}−{sp.latex(R)}≥0（包络非负，解析成立）"
              if g_lower else
              f"上界包络矩 {sp.latex(R)}−ln{k + 1}−γ≥0（包络非负，解析成立）"),
        analytic=True, weight=str(sG))
    # 2) 残差 ln(k+1) 界（方向由 γ 上下界决定）
    g_ln_k = SubGoal(
        request={"type": "ln_q", "power": qk,
                 "comparison": "<" if g_lower else ">", "rational": str(B)},
        weight=str(sG),
        note=(f"ln{k + 1} 上界 {B}，使 γ>{sp.latex(R)}−ln{k + 1}>{sp.latex(g)}"
              if g_lower else
              f"ln{k + 1} 下界 {B}，使 γ<{sp.latex(R)}−ln{k + 1}<{sp.latex(g)}"))
    goals = [g_env, g_ln_k]
    terms = [
        {"goal": 0, "atom": "gamma_envelope", "weight": str(sG), "analytic": True},
        {"goal": 1, "atom": "ln_q", "power": qk, "weight": str(sG)},
    ]
    # 3) 恒等式中的 ln Q（Q=1 时 ln1=0 恒等，省略）
    if not q_is_one:
        g_ln_q = SubGoal(
            request={"type": "ln_q", "power": qstr, "comparison": l_cmp,
                     "rational": str(Lb)},
            weight=str(sL), note=f"ln {qstr} {l_cmp} {Lb}")
        goals.append(g_ln_q)
        terms.append({"goal": len(goals) - 1, "atom": "ln_q",
                      "power": qstr, "weight": str(sL)})
    # 4) Ein 界（下界核/上界核按方向选择）
    ein_type = "ein_q" if e_lower else "ein_q_upper"
    g_ein = SubGoal(
        request={"type": ein_type, "power": qstr, "comparison": e_cmp,
                 "rational": str(Eb)},
        weight=str(sE),
        note=f"Ein({qstr}) {e_cmp} {Eb}（恒等式中 Ein 系数 {sE:+d}）")
    goals.append(g_ein)
    terms.append({"goal": len(goals) - 1, "atom": "ein_q",
                  "power": qstr, "weight": str(sE)})

    l_clause = f"ln {qstr}=0（恒等）" if q_is_one else f"ln {qstr}{l_cmp}{Lb}"
    relation = (
        f"{identity}；γ{g_cmp}{sp.latex(g)}，{l_clause}，"
        f"Ein({qstr}){e_cmp}{Eb} ⟹ {target} {op} "
        f"{sp.latex(sE * Eb + sL * Lb + sG * g)}={r}")
    inference = (
        f"由 {identity}：γ 经第 {k} 阶{'下' if g_lower else '上'}界包络矩与 "
        f"ln{k + 1} {'上' if g_lower else '下'}界 {B} 得 γ{g_cmp}{sp.latex(g)}；"
        f"{l_clause}；Ein({qstr}) 取{'下' if e_lower else '上'}界 {Eb}；"
        f"按系数 ({sE:+d},{sL:+d},{sG:+d}) 加权合并得 {target} {op} {r}。")

    chain = {
        "family": kind,
        "op": op,
        "r": str(r),
        "q": q,
        "qpos": qstr,
        "sE": sE, "sL": sL, "sG": sG,
        "k": k,
        "envelope": envelope,
        "R": str(R),
        "target_latex": target,
        "terms": terms,
        "relation": relation,
    }
    return Plan(status="decomposed", kind="chain", raw=raw,
                sub_goals=goals, inference=inference, chain=chain)


# erf 链的 π 有理上界：采用文档 4.4 勘误指定的经典证书
# ∫₀¹ x⁴(1−x)⁴/(1+x²) dx = 22/7 − π（pi 规格 order=6 即出证）。
# 贴近 erf(q) 真值的紧 r 若 22/7 余量不足，规划器诚实 deferred；后续可在此追加
# 更紧的 π 收敛分数（333/106、355/113）并由 pi 规格 + 链级升阶出证。
_ERF_PI_UPPER_LADDER = ("22/7",)


def _erf_numeric(qpos: str, registry: dict | None):
    """erf 链选界数值 ``(E0=√π·erf(q), π)``，仅用于挑有理界，不进入证明判定。"""
    try:
        import mpmath as mp
        qq = float(parse_rational(qpos))
        e0 = float(mp.sqrt(mp.pi) * mp.erf(mp.mpf(qq)))
        if registry is not None:
            pi0 = float(sp.N(registry["pi"].constant(sp.Rational(1))))
        else:
            pi0 = float(mp.pi)
        return e0, pi0
    except Exception:
        return None


def _erf_plan(leaf: Leaf, op: str, r_str: str, raw: str,
              registry: dict | None) -> Plan:
    """erf(q) 平方有理链（型 45）：``erf(q)=ERFPI(q)/√π``，``ERFPI=√π·erf``。

    仅支持下界 ``erf(q)>r``（q>0、r>0）：先由 erfpi_q 高斯核证 ``ERFPI(q)>A``，
    再由 pi 规格证 ``π<P``；两正数相除并平方去根号，``A²>r²·P`` 即得
    ``erf(q)>A/√P>r``。上界方向 ``erf(q)<r`` 需带 −ERFPI 矩的互补高斯核，
    本期诚实 deferred（同文档 4.3 第 5 条）。
    """
    # 函数叶子带非 1 有理系数：k·erf(q) ? r ⟺ erf(q) ? r/k（k>0）；k<0 翻号。
    adj = _normalize_func_coef(leaf, op, r_str)
    if adj is None:
        return _deferred(raw, "erf 叶子系数为 0，不等式退化。")
    op, r_str = adj

    q = leaf.arg
    if parse_rational(q) <= 0:
        return _deferred(raw, "erf 链当前仅支持 q>0（q≤0 时 ERFPI 与 erf 符号翻转，待扩展）。")
    if op != ">":
        return _deferred(raw, "erf(q)<r 上界方向需带 −ERFPI 矩的互补高斯核，当前仅落地下界 erf(q)>r。")
    r = parse_rational(r_str)
    if r <= 0:
        return _deferred(raw, "erf 链当前仅支持正有理右端 r>0（r≤0 可由 erf(q)>0 直接得到，待补平凡路径）。")

    nums = _erf_numeric(q, registry)
    if nums is None:
        return _deferred(raw, "erf 链选界数值估计失败（ERFPI/π）。")
    E0, pi0 = nums
    erf0 = E0 / (pi0 ** 0.5)
    if not (float(r) < erf0):
        return _deferred(raw, f"有理界 {r_str} 不落在 erf({q}) 下界一侧（erf({q})≈{erf0:.6f}）。")

    # 选 P（π 上界，宽松→紧）与 A（ERFPI 下界）。A 取在链阈值 r√P 之上、真值
    # E0 之下的安全窗内；浮点仅用于选窗，merge_chain 再用精确有理 A²>r²P 复核。
    chosen = None
    for P_str in _ERF_PI_UPPER_LADDER:
        P = parse_rational(P_str)
        if not (float(P) > pi0 + 1e-12):
            continue  # 必须是 π 的真上界
        threshold = float(r) * (float(P) ** 0.5)
        # (链侧余量 δ, ERFPI 真值侧余量 ε)：先试紧窗（覆盖更接近真值的 r），
        # 再放宽（erfpi 求解更易）。
        for delta, eps in ((0.005, 0.01), (0.01, 0.02),
                           (0.02, 0.04), (0.03, 0.06)):
            lo = threshold * (1 + delta)
            hi = E0 * (1 - eps)
            if lo >= hi:
                continue
            A = middle_rational(lo, hi)
            if A is None or float(A) <= 0 or float(A) >= E0:
                continue
            if A ** 2 <= r ** 2 * P:
                continue  # 精确有理复核：链充分条件必须成立
            chosen = (P_str, P, A)
            break
        if chosen is not None:
            break

    if chosen is None:
        return _deferred(
            raw,
            "选不出同时满足 ERFPI(q)>A、π<P 且 A²>r²P 的有理界"
            "（可放宽 r；贴近 erf(q) 的紧 r 需更紧 π 上界与更高 max_order）。")

    P_str, P, A = chosen
    qstr = str(parse_rational(q))
    g_erf = SubGoal(
        request={"type": "erfpi_q", "power": qstr, "comparison": ">",
                 "rational": str(A)},
        note=f"ERFPI({qstr})=√π·erf({qstr}) 下界 {A}（高斯核积分）")
    g_pi = SubGoal(
        request={"type": "pi", "power": "1", "comparison": "<",
                 "rational": P_str},
        note=f"π 上界 {P_str}（既有 pi 规格），故 √π<√{P_str}")
    goals = [g_erf, g_pi]

    relation = (
        f"ERFPI({qstr})>{sp.latex(A)}，π<{P_str} ⟹ "
        f"erf({qstr})=ERFPI/√π>{sp.latex(A)}/√{P_str}；"
        f"A²={sp.latex(A ** 2)} > r²·{P_str}={sp.latex(r ** 2 * P)}，"
        f"故 erf({qstr})>{r_str}")
    inference = (
        f"由高斯核积分证 ERFPI({qstr})>{sp.latex(A)}，由 pi 规格证 π<{P_str}；"
        f"两正数相除并平方去根号，A²>r²·{P_str} 给出 erf({qstr})>{r_str}。")

    chain = {
        "family": "erf",
        "op": op,
        "r": str(r),
        "q": qstr,
        "A": str(A),
        "P": P_str,
        "target_latex": f"\\operatorname{{erf}}({qstr})",
        "terms": [{"goal": 0, "atom": "erfpi_q", "power": qstr, "weight": "1"},
                  {"goal": 1, "atom": "pi", "power": "1", "weight": "1"}],
        "relation": relation,
    }
    return Plan(status="decomposed", kind="chain", raw=raw,
                sub_goals=goals, inference=inference, chain=chain)


def _ln_a_plan(raw: str, registry: dict | None) -> Plan:
    """ln A / ζ′(2)/ζ(2) 递延链规划（结构已结构化，端到端仍阻塞在上游矩空间）。

    函数方程 ``ln A = [ln(2π)+γ−ζ′(2)/ζ(2)]/12``：
    - γ、ln(2π) 两项可达（γ 包络矩链、ln π 单调链 + ln 2）；
    - 商基准 ζ′(2)/ζ(2) 为阻塞原子：ζ′(2) 矩空间结构不可达（S 锁定 + 不可约
      ln/γ 头项），商本身无初等矩表示；ln A 矩退到 log Γ / Barnes G 非初等对象。

    核心可加性 Div 原子支持已落地（test_div_atom.py）；本计划只做结构化递延与
    项级可达性标注，不向求解核心提交未注册类型。
    """
    reason = (
        "ln A 核 1/ln(1/x) 矩非初等；函数方程 ln A=[ln(2π)+γ−ζ′(2)/ζ(2)]/12 中，"
        "γ 与 ln(2π) 可达，阻塞原子为 ζ′(2)/ζ(2)：ζ′(2) 矩与 ζ(2)/γζ(2) 被同一 "
        "S=Σc_p 锁定，且残留不可约 ln n 与 γ·有理头项，standalone ζ′(2) 界在本矩空间"
        "不可达；商本身无初等矩表示。ln A 直接矩为 log Γ / Barnes G / ζ′(−k) 非初等对象。"
    )
    transform = (
        "zeta'(-1): ln A=1/12−ζ′(−1)；函数方程 ζ′(−1)→ζ′(2)/ζ(2)+ln(2π)+γ；"
        "核心可加性 Div 原子已支持；剩余前置：ζ′(2)（或商）矩可达，当前结构阻塞。"
    )
    chain = {
        "family": "ln_a",
        "target_latex": "\\ln A",
        "equation": "\\ln A = [\\ln(2\\pi)+\\gamma-\\zeta'(2)/\\zeta(2)]/12",
        "terms": [
            {"atom": "gamma", "weight": "1", "reachable": True},
            {"atom": "ln_2pi", "weight": "1", "reachable": True},
            {"atom": "zp2_over_z2", "weight": "-1", "reachable": False},
        ],
        "blocker": "ζ′(2)/ζ(2) 矩空间不可达（S 锁定 + 不可约 ln/γ 头项）；ln A 矩为 log Γ/Barnes G 非初等对象。",
    }
    plan = _deferred(raw, reason, transform=transform)
    plan.chain = chain
    return plan


def decompose(text: str, registry: dict | None = None) -> Plan:
    """对一条不等式做结构分类，返回分解计划；registry 用于选界阶段数值逼近。"""
    split = _split_comparison(text)
    if split is None:
        return Plan(status="deferred", kind="deferred", raw=text,
                    reason="未识别不等号（>、<、大于、小于）。")
    op, left, right = split
    L, R = parse_side(left), parse_side(right)
    lf, rf = L.as_leaf(), R.as_leaf()

    # arccos 链式界：arccos q = π/2 − arcsin q，拆成 π 与 arcsin 两条加权子目标
    if lf is not None and lf.type_name == "arccos_q" \
            and rf is not None and rf.is_rational():
        return _arccos_plan(lf, op, rf.arg, text, registry)
    if rf is not None and rf.type_name == "arccos_q" \
            and lf is not None and lf.is_rational():
        return _arccos_plan(rf, _flip(op), lf.arg, text, registry)

    # ψ′(1/4)/ψ′(3/4)：π²—C 双基准链式界
    if lf is not None and lf.type_name in ("psi14", "psi34") \
            and rf is not None and rf.is_rational():
        return _psi14_34_plan(lf, op, rf.arg, text, registry)
    if rf is not None and rf.type_name in ("psi14", "psi34") \
            and lf is not None and lf.is_rational():
        return _psi14_34_plan(rf, _flip(op), lf.arg, text, registry)

    # ψ′(1/2)=π²/2：π² 链式界（权重 1/2）
    if lf is not None and lf.type_name == "psi12" \
            and rf is not None and rf.is_rational():
        return _psi12_plan(lf, op, rf.arg, text, registry)
    if rf is not None and rf.type_name == "psi12" \
            and lf is not None and lf.is_rational():
        return _psi12_plan(rf, _flip(op), lf.arg, text, registry)

    # ψ′(1/3)：三向核闭式 + π² 链式界
    if lf is not None and lf.type_name == "psi13" \
            and rf is not None and rf.is_rational():
        return _psi13_plan(lf, op, rf.arg, text, registry)
    if rf is not None and rf.type_name == "psi13" \
            and lf is not None and lf.is_rational():
        return _psi13_plan(rf, _flip(op), lf.arg, text, registry)

    # γ：包络矩 + ln_q 链式界
    if lf is not None and lf.type_name == "gamma" \
            and rf is not None and rf.is_rational():
        return _gamma_plan(lf, op, rf.arg, text, registry)
    if rf is not None and rf.type_name == "gamma" \
            and lf is not None and lf.is_rational():
        return _gamma_plan(rf, _flip(op), lf.arg, text, registry)

    # ln π：ln 单调链（内层 π 端点界 + 端点对数 ln_q 子目标）
    if lf is not None and lf.type_name == "ln_pi" \
            and rf is not None and rf.is_rational():
        return _ln_pi_plan(lf, op, rf.arg, text, registry)
    if rf is not None and rf.type_name == "ln_pi" \
            and lf is not None and lf.is_rational():
        return _ln_pi_plan(rf, _flip(op), lf.arg, text, registry)

    # Ci 加法链：Ci q = γ + ln q − Cin q（γ 走包络链，ln q/Cin 为求解子目标）
    if lf is not None and lf.type_name == "ci_q" \
            and rf is not None and rf.is_rational():
        return _ci_plan(lf, op, rf.arg, text, registry)
    if rf is not None and rf.type_name == "ci_q" \
            and lf is not None and lf.is_rational():
        return _ci_plan(rf, _flip(op), lf.arg, text, registry)

    # E1/Ei 加法链：E1=Ein−ln q−γ（q>0）；Ei=−Ein(−q)+ln(−q)+γ（q<0）
    if lf is not None and lf.type_name in ("e1_q", "ei_q") \
            and rf is not None and rf.is_rational():
        return _e1ei_plan(lf, op, rf.arg, text, registry)
    if rf is not None and rf.type_name in ("e1_q", "ei_q") \
            and lf is not None and lf.is_rational():
        return _e1ei_plan(rf, _flip(op), lf.arg, text, registry)

    # erf 平方有理链：erf(q)=ERFPI(q)/√π（ERFPI 高斯核下界 + π 上界），仅下界
    if lf is not None and lf.type_name == "erf_q" \
            and rf is not None and rf.is_rational():
        return _erf_plan(lf, op, rf.arg, text, registry)
    if rf is not None and rf.type_name == "erf_q" \
            and lf is not None and lf.is_rational():
        return _erf_plan(rf, _flip(op), lf.arg, text, registry)

    # ϖ 上界：ϖ < r / r > ϖ → π/ϖ 双基准核（须在通用 lemniscate basic 之前拦截）
    varpi_upper = _varpi_upper_subgoal(lf, rf, op)
    if varpi_upper is not None:
        return Plan(status="basic", kind="basic", raw=text,
                    sub_goals=[varpi_upper],
                    inference=f"ϖ 上界：{text} 等价 π/ϖ > π/r，交 π/ϖ 双基准核。")

    # 显式 π/ϖ 比值文本：π/ϖ ? c·π 约去 π 后归到 ϖ 上/下界核（须在通用比值 pair 前）
    pi_ratio_plan = _pi_over_varpi_plan(L, R, op, text)
    if pi_ratio_plan is not None:
        return pi_ratio_plan

    # 基本型：一侧可识别叶子，另一侧有理数
    if lf is not None and _is_basic_leaf(lf) and rf is not None and rf.is_rational():
        goal = _goal_from_leaf(lf, op, rf.arg)
        if goal is not None:
            return Plan(status="basic", kind="basic", raw=text, sub_goals=[goal],
                        inference=f"基本型：{lf.latex} {op} {rf.arg}，直接交求解核心。")
    if rf is not None and _is_basic_leaf(rf) and lf is not None and lf.is_rational():
        # 叶子在右侧：方向翻转
        flipped = "<" if op == ">" else ">"
        goal = _goal_from_leaf(rf, flipped, lf.arg)
        if goal is not None:
            return Plan(status="basic", kind="basic", raw=text, sub_goals=[goal],
                        inference=f"基本型：{lf.arg} {op} {rf.latex}，方向整理后交求解核心。")

    # 幂次嵌套 A^B：取对数转化为 B·ln A ? ln r（#13 骨架识别）
    if L.op == "power" or R.op == "power":
        base, exp = (L.parts if L.op == "power" else R.parts)
        plan = _deferred(
            text,
            "幂次嵌套：两边取对数等价于 B·ln A ? ln r；当前 ln 自变量须为有理数，待扩展。",
            children=[_child_plan(base, registry), _child_plan(exp, registry)],
            transform="log: B·ln A ? ln r",
        )
        _lift_child_goals(plan)
        return plan

    # 差式 A − r：抽出叶子按基本型方向整理；另一侧须为有理数，否则递延
    diff_goal, other_ok = None, True
    diff_side: Side | None = None
    if L.op == "difference":
        diff_goal = _difference_goal(L, op)
        diff_side = L
        other_ok = rf is not None and rf.is_rational()
    elif R.op == "difference":
        diff_goal = _difference_goal(R, _flip(op))
        diff_side = R
        other_ok = lf is not None and lf.is_rational()
    if diff_goal is not None and other_ok:
        return Plan(status="basic", kind="basic", raw=text, sub_goals=[diff_goal],
                    inference="差式整理为叶子与有理数的基本型比较，交求解核心。")
    if diff_side is not None:
        d, rr = diff_side.parts
        plan = _deferred(
            text,
            "差式一侧为复合结构：在比较上下文中递归拆分复合因子，并提升可执行子目标。",
        )
        rrl = rr.as_leaf()
        if diff_side is L and rrl is not None and rrl.is_rational() \
                and rf is not None and rf.is_rational():
            # A − r ? s ⟺ A ? s + r（两侧常数先算术合并）
            b = parse_rational(rf.arg) + parse_rational(rrl.arg)
            ctx = decompose(f"{d.raw} {op} {b}", registry)
            plan.children.append(ctx.to_dict())
        elif diff_side is R and rrl is not None and rrl.is_rational() \
                and lf is not None and lf.is_rational():
            # L ? A − r ⟺ A ? L + r（方向翻转，两侧常数合并）
            b = parse_rational(lf.arg) + parse_rational(rrl.arg)
            ctx = decompose(f"{d.raw} {_flip(op)} {b}", registry)
            plan.children.append(ctx.to_dict())
        _lift_child_goals(plan)
        return plan

    # 比值
    if L.op == "ratio":
        return _ratio_plan(L, R, op, text, registry)
    if R.op == "ratio":
        # 右端比值：翻转不等号后按左端比值复用拆分（A ? B/C ⟺ B/C ? A）
        return _ratio_plan(R, L, _flip(op), text, registry)

    # 乘积
    if L.op == "product":
        return _product_plan(L, R, op, text, registry)
    if R.op == "product":
        # 右端乘积：翻转不等号后按左端乘积复用拆分（A ? B·C ⟺ B·C ? A）
        return _product_plan(R, L, _flip(op), text, registry)

    # 两个叶子比较（pair）
    if lf is not None and rf is not None and _is_basic_leaf(lf) and _is_basic_leaf(rf):
        return _pair_plan(lf, rf, op, text, registry)

    # ζ′(2) / ζ′(2)/ζ(2) 递延原子：并入 ln A 结构化递延链（阻塞在上游矩空间）。
    if (lf is not None and lf.type_name in ("zp2_over_z2", "zeta_prime2")) or \
       (rf is not None and rf.type_name in ("zp2_over_z2", "zeta_prime2")):
        return _ln_a_plan(text, registry)

    # ln A（葛莱佘-金可林常数对数）：核含 1/ln(1/x)，结果跨 ln A/ln π/ln q，
    # 系数需 ζ′(−1) 恒等式归约；当前骨架不具备该路线，明确递延。
    if re.search(r"ln\s*\(?\s*A\)?|Glaisher|葛莱佘|金可林", text):
        return _ln_a_plan(text, registry)

    # 伽马分数 Γ(1/4), Γ(3/4), Γ(1/3), Γ(2/3)：平方/立方 Gamma 原子 + 链式界。
    if re.search(r"Γ\s*\(\s*(1/4|3/4|1/3|2/3)\)|Gamma\s*\(\s*(1/4|3/4|1/3|2/3)\)|伽马", text):
        return _deferred(
            text,
            "Γ(1/4)/Γ(3/4) 积分给出 (Γ(1/4))²/√(2π)=2ϖ 或其倒数（平方 Gamma 原子），"
            "Γ(1/3)/Γ(2/3) 矩经三次 Beta 核 (1/3)B((p+1)/3,1/2)，混第六类 Γ(5/6)/Γ(7/6) 因子。"
            "目标是 Γ 本身，需对 ϖ·π^{1/2} 等乘积开平方/立方；余元公式 Γ(1/4)Γ(3/4)=π√2、"
            "Γ(1/3)Γ(2/3)=2π/√3 只给乘积，加法链式合并无法拆出单个 Γ。有理系数线性矩框架内不可达。",
            transform="需先扩框架：注册分数 Gamma NumberSymbol、把矩分解扩到乘法/根提取基原子；"
                      "当前可借 ϖ/π 有理界给乘积或平方/立方原子的界，不能回代到 Γ 本身；"
                      "Γ(1/2)=√π 受 √π 半次幂基准原子缺失所阻，亦不可走 π 有理界路线。",
        )

    # ln π（第 9 型）：1/ln(1/x) 非初等核，sympy 现场积分留 NonElementaryIntegral；
    # 闭式跨 ln π、ln q，需 ln q 子目标链式给界，当前骨架不具备矩闭式路线。
    if re.search(r"ln\s*\(?\s*π\)?|ln\s*\(?\s*pi\)?", text, re.IGNORECASE):
        return _deferred(
            text,
            "lnπ（ln π）核 ∫₀¹ x^n(1−x)^n(a+bx)/((1+x)ln(1/x)) dx 结果为 ln π、ln q 的有理线性组合；"
            "1/ln(1/x) 矩为非初等积分（复测 p=0/1/2 单项式矩 4.7/17.3/40.3s 后仍留 Integral），"
            "现场 sympy 无法归约。ζ′(0) 路线 ln π=−2ζ′(0)−ln2、ζ′(0)=−½ln(2π)，"
            "在 s=0 处级数发散、函数方程碰 ζ(1) 极点，[0,1] 多项式矩到不了 ζ′(0)。",
            transform="monotonic（单调链 Route ①）: ln 严格递增，内层 π 先按 pi 基本型给有理端点界 a/b，"
                      "再经 ln 单调传给 ln a/ln b，端点对数归 ln_q 子目标链式合并（11/10<lnπ<7/6 已数值核对）；"
                      "前置：先补基础 ln_q denom 换元矩助手，再新增 ln π 复合叶子与 ln_pi 链规划/合并。"
                      "后备 Route ②：ln Γ Raabe 积分 ∫₀¹lnΓ(x)dx=½ln(2π)，需新特殊函数核与新基原子；"
                      "ζ′ 路线需另立 s=0 导数矩助手，当前级数空间不覆盖",
        )

    # 未识别叶子（如 ln 套非常数自变量）：明确提示需单调变换或扩展类型
    if (lf is not None and lf.kind == "unknown") or (rf is not None and rf.kind == "unknown"):
        unknown = lf.latex if lf is not None and lf.kind == "unknown" else rf.latex
        return _deferred(
            text,
            f"含未识别的嵌套形式「{unknown}」（如对数/指数套非常数自变量），需先做单调变换或扩展基本类型。",
            transform="monotonic: 内层先归约为基本型叶子；对数取指数、指数取对数作单调反函数",
        )

    return _deferred(
        text,
        "表达式结构超出骨架范围（嵌套、幂次、未接入类型或右侧为差式），需人工拆分或扩展求解器。",
    )
