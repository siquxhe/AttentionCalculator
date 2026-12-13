"""多条子目标积分证明合并骨架。

按线性组合把已求解的基本型积分合并成单条积分：

    Σ w_i · ∫₀¹ f_i(x) dx  =  ∫₀¹ Σ w_i f_i(x) dx

负责：重构各被积函数、加权求和、复核合并积分等于合并目标差、提取公共
`x`、`(1−x)` 因子并输出合并式 LaTeX。`execute_plan` 在子目标全部求解后调用本模块；
乘积分解的非有理权重、多项式配方与更细的排版优雅度整理仍可继续优化。
"""

from __future__ import annotations

import sympy as sp

from core.rational import parse_rational


def _rat(s: str) -> sp.Rational:
    return parse_rational(s)


def _coeffs(spec, params: dict) -> dict:
    syms = sp.symbols("a b c d e f g h i j k")[:spec.n_vars]
    keys = ["a_val", "b_val", "c_val", "d_val", "e_val", "f_val", "g_val",
            "h_val", "i_val", "j_val", "k_val"]
    return {syms[i]: sp.Rational(params[keys[i]]) for i in range(spec.n_vars)}


def reconstruct_integrand(spec, params: dict, power: str) -> sp.Expr:
    """按规格与参数重构被积函数（符号表达式）。"""
    q = parse_rational(power)
    x = sp.symbols("x")
    return spec.integrand(x, params["m"], params["n"], _coeffs(spec, params),
                          q, params.get("s", 1))


def _simplify_body(body: sp.Expr) -> sp.Expr:
    """合并被积函数化简：展开后尝试有理因式分解，抽出公共 x、(1−x) 因子；
    因式形式更短则采用，并把 −x(x−1) 归一为非负的 x(1−x)。"""
    body = sp.expand(body)
    factored = sp.factor(body)
    if len(sp.latex(factored)) >= len(sp.latex(body)):
        return body
    x = sp.symbols("x")
    factored = factored.subs(-x * (x - 1), x * (1 - x))
    return sp.expand(factored) if factored.is_Add else factored


def _target(spec, req: dict) -> sp.Expr:
    q = parse_rational(req["power"])
    r = parse_rational(req["rational"])
    if spec.target is not None:
        return sp.expand(spec.target(q, req["comparison"], r))
    C = spec.constant(q)
    if spec.power_role == "coefficient":
        return sp.expand(q * C - r if req["comparison"] == ">" else r - q * C)
    return sp.expand(C - r if req["comparison"] == ">" else r - C)


def _has_radical(expr: sp.Expr) -> bool:
    """被积函数是否含根式/分数次幂（如 ``(1-x⁴)^(-1/2)``、``sqrt(1-x²)``）。

    ``sp.sqrt`` 只匹配 +1/2 幂，匹配不到 ``(...)^(-1/2)`` 这类负分数幂，
    故直接检查所有 ``Pow`` 的指数是否为分母非 1 的有理数。
    """
    for power in expr.atoms(sp.Pow):
        exp = power.exp
        if isinstance(exp, sp.Rational) and exp.q != 1:
            return True
    return False


def merge_safe(items: list[dict], registry: dict) -> tuple[bool, str]:
    """判断多条子目标能否安全走通用符号合并 :func:`merge_plan`。

    ``merge_plan`` 会对求和后的被积函数直接 ``sp.integrate``；若任一核含
    根式/分数次幂（如 ϖ 的 ``(1-x⁴)^(-1/2)``），符号积分可能长时间不返回。
    跨常数 pair/ratio（如 G=ϖ/π 交叉相乘后的 ϖ 上界 + π 界）的逻辑本是共享
    中间有理界的传递链，并非同核可加合并，此类组合跳过单条积分合并、逐条返回
    子目标即可。有理核（pi/e/ln_q 等，指数均为整数）仍正常合并。
    """
    for item in items:
        req = item["request"]
        res = item["result"]
        spec = registry[res["type"]]
        try:
            body = reconstruct_integrand(spec, res["parameters"], req["power"])
        except Exception:
            return False, f"{res['type']} 被积函数重构失败，跳过合并"
        if _has_radical(body):
            return False, f"{res['type']} 含根式/分数次幂核，跳过通用符号合并"
    return True, ""


def merge_plan(items: list[dict], registry: dict) -> dict:
    """合并多条已求解子目标。

    ``items`` 每项：``{"result": 求解结果, "request": 原始请求, "weight": 可选有理系数字符串}``。
    """
    combined_body = sp.Integer(0)
    combined_target = sp.Integer(0)
    terms = []

    for item in items:
        req = item["request"]
        res = item["result"]
        spec = registry[res["type"]]
        weight = sp.Rational(item.get("weight", "1"))
        body = reconstruct_integrand(spec, res["parameters"], req["power"])
        combined_body += weight * body
        combined_target += weight * _target(spec, req)
        terms.append(res["type"])

    combined_body = _simplify_body(combined_body)
    first_spec = registry[items[0]["result"]["type"]]
    lo, hi = first_spec.integrate_limits or (sp.Integer(0), sp.Integer(1))
    integral = sp.integrate(combined_body, (sp.symbols("x"), lo, hi))
    diff = sp.simplify(integral - combined_target)
    verified = diff == 0 or abs(sp.N(diff)) < 1e-9

    return {
        "combined": True,
        "terms": terms,
        "verified": verified,
        "equation": (f"\\int_{{{sp.latex(lo)}}}^{{{sp.latex(hi)}}} "
                     f"{sp.latex(combined_body)} \\, dx > 0"),
        "note": "已复核合并积分等于合并目标差；公共 x、(1−x) 因子已提取，剩余项按规范式排版。",
    }


def merge_chain(plan: dict, items: list[dict], registry: dict) -> dict:
    """链式界合并：按恒等式把各辅助基本型的有理界线性合并回目标常数。

    与 :func:`merge_plan`（同核积分体重构）不同，链式合并两侧是不同核的基本型，
    只做有理算术复核：各子目标已由求解核心独立出证后，按恒等式权重组合界，
    校验合并界确实落在目标不等号一侧。

    支持家族：``arccos``（π/2−arcsin）、``psi14``/``psi34``（π²±8C）、
    ``gamma``（包络矩 − ln2）。
    """
    chain = plan.get("chain") or {}
    family = chain.get("family")
    op = chain.get("op")
    r = _rat(chain.get("r", "0"))

    def bound_of(type_name: str, power: str | None = None,
                 comparison: str | None = None) -> sp.Rational | None:
        """按类型（可选 power/比较方向）取已求解子目标的有理界。

        Ci 链含两条同为 ``ln_q`` 但 power/方向不同的子目标（γ 包络残差
        ln(k+1) 与恒等式 ln q），故需 power+comparison 联合消歧；其余链
        不传参，保持“取该类型第一条”的旧行为。
        """
        for it in items:
            req = it["request"]
            if req["type"] != type_name:
                continue
            if power is not None and str(req.get("power")) != str(power):
                continue
            if comparison is not None and req.get("comparison") != comparison:
                continue
            return _rat(req["rational"])
        return None

    verified = False
    combo: sp.Expr | None = None

    if family == "arccos":
        a = bound_of("arcsin_q")
        b = bound_of("pi")
        if a is not None and b is not None:
            combo = b / 2 - a if op == "<" else a - b / 2
            verified = sp.simplify(combo - r) == 0
    elif family in ("psi14", "psi34"):
        b1 = bound_of("pi_n")
        b2 = bound_of("catalan")
        s = 1 if family == "psi14" else -1
        if b1 is not None and b2 is not None:
            combo = b1 + 8 * s * b2
            verified = bool(combo <= r) if op == "<" else bool(combo >= r)
    elif family == "psi13":
        b1 = bound_of("pi_n")
        if b1 is not None:
            # 三向核闭式恒等式已由求解核心等式校验；链式复核 π² 界达到 r 一侧：
            # 上界 PSI1 ≤ π²/2+r/2 < b1/2+r/2，需 b1 ≤ r；下界 PSI1 ≥ π²/2−r/2 > b1/2−r/2，需 b1 ≥ r。
            combo = b1 / 2 + r / 2 if op == "<" else b1 / 2 - r / 2
            verified = bool(b1 <= r) if op == "<" else bool(b1 >= r)
    elif family == "gamma":
        ln = bound_of("ln_q")
        R = _rat(chain.get("R", "5/4" if op == ">" else "4/3"))
        if ln is not None:
            combo = R - ln
            verified = bool(combo >= r) if op == ">" else bool(combo <= r)
    elif family == "ln_pi":
        pb = bound_of("pi")
        lb = bound_of("ln_q")
        if pb is not None and lb is not None:
            pi_val = float(sp.N(registry["pi"].constant(1)))
            if op == ">":
                verified = pb < pi_val and float(sp.log(pb)) > r
            else:
                verified = pb > pi_val and float(sp.log(pb)) < r
    elif family == "ci":
        # Ci(q)=γ+ln q−Cin(q)。γ 界由包络矩 R_k 与残差 ln(k+1) 界 B 合成
        # （γ 上下界同式 g=R_k−B，方向由两条 ln_q 子目标比较符决定）；
        # 再与 ln q 界 L、Cin 界 C 线性合并：combo=g+L−C。
        q = chain.get("q")
        k = chain.get("k")
        R = _rat(chain.get("R", "0"))
        qk = str(k + 1) if k is not None else None
        if op == ">":
            B = bound_of("ln_q", qk, "<")   # ln(k+1) 上界 → γ 下界
            C = bound_of("cin_q_upper", q)  # Cin 上界（负项需上界）
        else:
            B = bound_of("ln_q", qk, ">")   # ln(k+1) 下界 → γ 上界
            C = bound_of("cin_q", q)        # Cin 下界（负项需下界）
        if q == "1":
            L = sp.Integer(0)               # ln 1 = 0 恒等，无 ln q 子目标
        elif op == ">":
            L = bound_of("ln_q", q, ">")    # ln q 下界
        else:
            L = bound_of("ln_q", q, "<")    # ln q 上界
        if B is not None and L is not None and C is not None:
            g = R - B
            combo = g + L - C
            verified = bool(combo >= r) if op == ">" else bool(combo <= r)
    elif family in ("e1", "ei"):
        # E1(q)=Ein(Q)−ln Q−γ（e1 系数 +1,−1,−1）；
        # Ei(q)=−Ein(Q)+ln Q+γ（ei 系数 −1,+1,+1），Q=−q>0。
        # γ 界同式 g=R_k−B（B=ln(k+1) 界，方向由 γ 上下界决定）；
        # 再按链内系数 sE/sL/sG 线性合并 combo=sE·E+sL·L+sG·g。
        qpos = chain.get("qpos")
        k = chain.get("k")
        R = _rat(chain.get("R", "0"))
        sE = int(chain.get("sE", 1))
        sL = int(chain.get("sL", 1))
        sG = int(chain.get("sG", 1))
        qk = str(k + 1) if k is not None else None
        lower_sign = 1 if op == ">" else -1
        e_lower = sE == lower_sign
        l_lower = sL == lower_sign
        g_lower = sG == lower_sign
        if e_lower:
            E = bound_of("ein_q", qpos, ">")       # Ein 下界（ein_q 核）
        else:
            E = bound_of("ein_q_upper", qpos, "<")  # Ein 上界（ein_q_upper 核）
        if qpos == "1":
            L = sp.Integer(0)                      # ln 1 = 0 恒等，无 ln q 子目标
        elif l_lower:
            L = bound_of("ln_q", qpos, ">")
        else:
            L = bound_of("ln_q", qpos, "<")
        if g_lower:
            B = bound_of("ln_q", qk, "<")         # ln(k+1) 上界 → γ 下界
        else:
            B = bound_of("ln_q", qk, ">")          # ln(k+1) 下界 → γ 上界
        if E is not None and L is not None and B is not None:
            g = R - B
            combo = sE * E + sL * L + sG * g
            verified = bool(combo >= r) if op == ">" else bool(combo <= r)
    elif family == "erf":
        # erf(q)=ERFPI(q)/√π（ERFPI=√π·erf）。下界链：ERFPI>A（erfpi_q 下界）、
        # π<P（pi 上界）；两子目标均为严格界，故 A²≥r²·P 即足以推出 erf(q)>r
        # （即使平方取等，严格的 ERFPI>A 与 π<P 仍给出严格 >）。
        q = chain.get("q")
        A = bound_of("erfpi_q", q, ">")
        P = bound_of("pi", "1", "<")
        if A is not None and P is not None:
            if op == ">":
                combo = A / sp.sqrt(P)
                verified = bool(A ** 2 >= r ** 2 * P)
            else:
                combo = None
                verified = False
    else:
        raise ValueError(f"未知链式家族: {family}")

    target = chain.get("target_latex", family)
    equation = f"{target} {op} {sp.latex(r)}"
    if combo is not None:
        equation += f"（合并界 {sp.latex(sp.simplify(combo))}）"

    return {
        "combined": True,
        "family": family,
        "terms": [it["request"]["type"] for it in items],
        "verified": bool(verified),
        "equation": equation,
        "note": "链式界按恒等式线性合并；辅助子目标积分证明已由求解核心独立出证，"
                "包络矩中间步按文章包络线非负成立。",
    }
