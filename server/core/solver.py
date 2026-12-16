"""通用求解流水线：模板积分 -> 基准项匹配 -> 解线性方程组 -> 非负校验 -> 升幂重试。

本模块只做确定性计算：符号积分、有理数求解、非负判定均不依赖 LLM。
模板形式与判定规则来自公开原理文章；闭式结果现场积分，不预置系数表。

扩展点：
- ``target``：目标差式可声明为多个基准项带理数系数的线性组合（如 tan 类的
  ``sin q − p·cos q``），不再要求次要基准项系数消 0；
- ``denom_powers``：分母幂次 s 可作为搜索维度（如 ln_q 的 ``(1+(q−1)x)^s``）。
"""

from __future__ import annotations

import time
from dataclasses import dataclass
from typing import Callable

import sympy as sp

from .rational import parse_rational


class SolverError(Exception):
    def __init__(self, code: str, message: str):
        super().__init__(message)
        self.code = code
        self.message = message


@dataclass
class TypeSpec:
    name: str
    n_vars: int                                   # 待定系数个数（一次 2 … 十次 11）
    constant: Callable[[sp.Rational], sp.Expr]    # 主常数（q 为自变量型模板的参数）
    basis: Callable[[sp.Rational], list[sp.Expr]] # 辅助基准项
    integrand: Callable                           # (x, m, n, coeffs, q, s) -> Expr
    nonnegative: Callable                          # (coeffs: dict) -> bool
    render_integrand: Callable                    # (m, n, coeffs, q, s) -> LaTeX str
    power_role: str = "coefficient"               # "coefficient"：power 是系数；"argument"：power 是自变量 q
    constant_latex: Callable[[sp.Rational], str] | None = None  # 主常数的自定义 LaTeX
    target: Callable[[sp.Rational, str, sp.Rational], sp.Expr] | None = None
    """目标差式构造：(q, comparison, r) -> 待表示为非负积分的表达式。
    缺省时按「主常数 × 系数 − 有理数」或「主常数 − 有理数」构造。"""
    target_latex: Callable[[sp.Rational, str, sp.Rational], str] | None = None
    """目标差式的 LaTeX 渲染（多基准项组合时使用）。"""
    denom_powers: tuple[int, ...] = (1,)
    """分母幂次搜索维度 s；integrand 与 render 按 s 取分母形式。"""
    postprocess: Callable[[sp.Expr, sp.Rational], sp.Expr] | None = None
    """积分结果后处理钩子（如 arctan 模板用 simplify 把复对数收敛为 atan 基准项）。"""
    integrate_options: dict | None = None
    """透传给 ``sp.integrate`` 的选项（如平方根核模板用 ``manual=True`` 提速）。"""
    integrate_limits: tuple[sp.Expr, sp.Expr] | None = None
    """积分区间 ``(lo, hi)``，缺省 ``(0, 1)``；非 [0,1] 区间（如 [0,π]、[0,π/2]）
    由各类型规格显式给出，缓存键与积分式上下限随之配置。"""
    search_timeout: float | None = None
    """该类型符号积分/幂次搜索的时限覆盖（秒）；缺省沿用调用方传入的超时。"""
    max_order: int | None = None
    """该类型 m/n 幂次搜索上限覆盖；缺省沿用调用方传入的 max_order。"""
    dual_param: bool = False
    """双参数类型：integrand/constant/basis/render 额外接收第二自变量 q2；
    缺省 False，按单参数 q 调用。"""
    integral_assistant: Callable | None = None
    """闭式积分助手：``(x, expr, lo, hi, q, q2, s) -> Expr | None``；
    返回不含 ``Integral`` 的闭式表达式，返回 ``None`` 回退 sympy 通用积分。"""
    guided_certificate: Callable | None = None
    """闭式引导直出证书钩子：``(spec, q, comparison, r, target, basis, max_order)
    -> (m, n, s, coeff_values) | None``。暴力 m/n 搜索前先尝试；返回的候选仍须通过
    与搜索完全相同的非负 + 严格等式校验，不过则回退常规搜索。用于闭式矩可直接构造
    系数、但暴力搜索随 m 二次膨胀的核（如 π/ϖ 双基准核的高 m 紧上界）。"""


# 积分闭式缓存：同一 (类型, m, n, q, s, 系数形态) 不重复符号积分
_INTEGRAL_CACHE: dict[tuple, sp.Expr] = {}


def _cached_integral(spec: TypeSpec, m: int, n: int, q: sp.Rational,
                     s: int, label: str, coeffs: dict,
                     q2: sp.Rational | None = None) -> sp.Expr:
    coeff_key = tuple(sorted((str(k), str(v)) for k, v in coeffs.items()))
    lo, hi = spec.integrate_limits or (sp.Integer(0), sp.Integer(1))
    key = (spec.name, m, n, str(q), str(q2), s, label, coeff_key, str(lo), str(hi))
    if key not in _INTEGRAL_CACHE:
        x = sp.symbols("x")
        if spec.dual_param:
            expr = spec.integrand(x, m, n, coeffs, q, q2, s)
        else:
            expr = spec.integrand(x, m, n, coeffs, q, s)
        integral = None
        if spec.integral_assistant is not None:
            try:
                integral = spec.integral_assistant(x, expr, lo, hi, q, q2, s)
            except Exception:
                integral = None
        if integral is None or integral.has(sp.Integral):
            integral = sp.integrate(expr, (x, lo, hi), **(spec.integrate_options or {}))
        if spec.postprocess is not None:
            integral = spec.postprocess(integral, q)
        # 闭式助手结果已是基准原子的线性组合；不再外层 expand，避免 expand 把
        # ln(有理数) 重新拆成分子/分母对数，破坏基准原子匹配。
        _INTEGRAL_CACHE[key] = (sp.expand(integral)
                                if integral.has(sp.Integral) else integral)
    return _INTEGRAL_CACHE[key]


def _sqrt_atom(expr: sp.Expr) -> sp.Pow | None:
    """提取表达式中的平方根因子（允许外层有理系数），返回该 Pow；否则 None。"""
    if expr.is_Pow and expr.exp == sp.Rational(1, 2):
        return expr
    if expr.is_Mul:
        for f in expr.args:
            if f.is_Pow and f.exp == sp.Rational(1, 2):
                return f
    return None


_TRANSCENDENTAL = (
    sp.sin, sp.cos, sp.tan, sp.cot, sp.asin, sp.acos, sp.atan,
    sp.sinh, sp.cosh, sp.tanh, sp.coth, sp.asinh, sp.acosh, sp.atanh,
    sp.log, sp.exp, sp.zeta,
)


def _scalar(ratio: sp.Expr) -> bool:
    """比值是否为纯域标量（ℚ 或二次域 K 内代数数），不含自由符号与超越原子。

    放宽 ``is_rational`` 是为接纳 K=Q(√d) 内的无理代数系数；但仍须排除
    含 asinh/π/log/ζ 等超越常数或函数的比值——那不是合法待定系数。
    """
    if getattr(ratio, "free_symbols", set()):
        return False
    # 任何 NumberSymbol（π、E、EulerGamma、Catalan、自定义 ϖ 等）都是超越/专用
    # 常数原子，不能作为待定系数域内的标量；比逐一枚举更稳，覆盖自定义常数。
    if ratio.has(sp.NumberSymbol):
        return False
    if any(ratio.has(fn) for fn in _TRANSCENDENTAL):
        return False
    return True


def _ratio_coef(rest: sp.Expr, bb: sp.Expr) -> sp.Expr:
    """按代数比值提取基准项系数；coeff 对 Mul 型原子（有理幂、根式乘积）失效时回退。

    若 rest 中存在与 bb 只差一个标量倍数（有理数或二次域 K 内代数数）的项，
    返回该倍数；否则 0。
    """
    if bb.is_rational:
        return sp.simplify(rest.coeff(bb))
    terms = rest.args if rest.is_Add else (rest,)
    for t in terms:
        if t.is_rational:
            continue
        ratio = sp.simplify(t / bb)
        if _scalar(ratio):
            return sp.simplify(ratio)
    return sp.Integer(0)


def _decompose(expr: sp.Expr, basis: list[sp.Expr]):
    """把表达式拆成 各基准项系数 + 常数项。返回 (coefs, const)。

    根号类基准项在积分结果中可能差一个有理倍数（如 √10 与 √10/3），
    按根号底数匹配并换算有理倍数，不要求符号完全相等；Mul 型有理幂原子
    走代数比值回退，不依赖 Mul 结构逐项匹配。
    """
    rest = expr
    coefs = []
    for bb in basis:
        cf = sp.simplify(rest.coeff(bb))
        bb_atom = _sqrt_atom(bb)
        if cf == 0 and bb_atom is not None:
            bb_base = bb_atom.base
            # 在 rest 中找同底数（差有理平方倍数）的根号项，换算到基准项
            for atom in rest.atoms(sp.Pow):
                if not (atom.is_Pow and atom.exp == sp.Rational(1, 2)):
                    continue
                base_ratio = sp.simplify(atom.base / bb_base)
                if _scalar(base_ratio) and base_ratio > 0:
                    ratio = sp.simplify(atom / bb)
                    if _scalar(ratio):
                        cf = sp.simplify(rest.coeff(atom) * ratio)
                        break
        if cf == 0:
            cf = _ratio_coef(rest, bb)
        coefs.append(cf)
        rest = rest - cf * bb
    return coefs, rest


def _build_target(spec: TypeSpec, q: sp.Rational, comparison: str,
                  r: sp.Rational, q2: sp.Rational | None = None) -> sp.Expr:
    if spec.target is not None:
        return sp.expand(spec.target(q, comparison, r))
    if spec.dual_param:
        C = spec.constant(q, q2)
    else:
        C = spec.constant(q)
    if spec.power_role == "coefficient":
        return q * C - r if comparison == ">" else r - q * C
    return C - r if comparison == ">" else r - C


def _validate_guided(spec: TypeSpec, m: int, n: int, s: int, coeffs: dict,
                      comparison: str, q: sp.Rational, r: sp.Rational,
                      power: str | None, rational: str | None,
                      q2: sp.Rational | None, target: sp.Expr) -> dict | None:
    """校验闭式引导候选：用构造好的系数直接积分一次，过非负 + 严格等式后渲染。

    把关与暴力搜索循环内一致（未求值积分跳过、``spec.nonnegative``、
    ``simplify(I_full - target) == 0``）；任何一关不过都返回 ``None``，由调用方
    回退常规 m/n 搜索，绝不返回未通过校验的证书。
    """
    try:
        I_full = _cached_integral(spec, m, n, q, s, "guided", coeffs, q2)
    except Exception:
        return None
    if I_full.has(sp.Integral):
        return None
    if not spec.nonnegative(coeffs):
        return None
    if sp.simplify(I_full - target) != 0:
        return None
    return _render(spec, m, n, s, coeffs, comparison, q, r,
                   power, rational, q2)


def _solve_one(spec: TypeSpec, power: str, comparison: str,
               rational: str, max_order: int = 6, timeout: float = 20.0,
               q2: sp.Rational | None = None,
               target: dict | None = None) -> dict:
    q = parse_rational(power)
    r = parse_rational(rational)
    if spec.dual_param:
        C = spec.constant(q, q2)
        basis = [C] + spec.basis(q, q2)
    else:
        C = spec.constant(q)
        basis = [C] + spec.basis(q)
    # 标准角自变量可能让主常数自动求值为有理数（如 sin(π/6)=1/2、cos(π/3)=1/2）。
    # 有理“基准原子”不携带超越信息，应折叠进常数项；否则 _decompose 会把它当
    # 自由基准列，线性系统退化（q=1/6 的角度制 sin30° 即此情形）。
    basis = [b for b in basis if not getattr(b, "is_Rational", False)]
    if target is not None:
        # 链式子目标：显式多基准目标差式（主常数 + 各辅助基准 + 常数项）。
        # 系数可为有理数或二次域 K 内代数数（Route A），不强制 Rational。
        expr = sp.sympify(target.get("main", 1)) * C
        for bi, ci in zip(spec.basis(q), target.get("basis", [])):
            expr += sp.sympify(ci) * bi
        expr += sp.sympify(target.get("const", 0))
        target = sp.expand(expr)
    else:
        target = _build_target(spec, q, comparison, r, q2)

    # 严格不等号在两端恰好相等时不成立（典型：标准角 sin30°=1/2 与右端 r=1/2）。
    # 目标差式恒为 0 时不存在严格正的积分证明，直接判无解，避免返回 0=0>0 的退化
    # 证书；solve_request 仍会按既有逻辑尝试反向（反向同样为 0，最终如实报错）。
    if sp.simplify(target) == 0:
        raise SolverError("no_nonnegative_polynomial",
                          "目标差式为 0：严格不等式两端相等，无严格正证明")

    if comparison not in (">", "<"):
        raise SolverError("bad_argument", f"不等号方向非法: {comparison}")

    syms = sp.symbols("a b c d e f g h i j k l m n o p q r s t u v w x y z")[:spec.n_vars]
    tgt_coef, tgt_const = _decompose(target, basis)

    # 闭式引导直出：部分核可由闭式矩直接构造最优 (m,n,系数)，免去 O(m·n) 暴力
    # 搜索（π/ϖ 双基准核的高 m 紧上界即此类）。候选仍经 _validate_guided 做与
    # 搜索完全相同的非负 + 严格等式校验；失败则原样落入下方搜索，不改变既有结果。
    if spec.guided_certificate is not None:
        try:
            cand = spec.guided_certificate(
                spec, q, comparison, r, target, basis, max_order)
        except Exception:
            cand = None
        if cand is not None:
            gm, gn, gs, gvals = cand
            gcoeffs: dict = {}
            for i, v in enumerate(syms):
                val = gvals[i]
                gcoeffs[v] = (sp.Rational(val)
                              if getattr(val, "is_rational", False) else val)
            rendered = _validate_guided(
                spec, gm, gn, gs, gcoeffs, comparison, q, r,
                power, rational, q2, target)
            if rendered is not None:
                return rendered

    eff_timeout = spec.search_timeout if spec.search_timeout is not None else timeout
    deadline = time.monotonic() + eff_timeout
    for s in spec.denom_powers:
        for m in range(1, max_order + 1):
            for n in range(0, max_order + 1):
                if time.monotonic() > deadline:
                    raise SolverError("solver_timeout", "符号积分/幂次搜索超时")
                zero = {v: 0 for v in syms}
                try:
                    I0 = _cached_integral(spec, m, n, q, s, "0", zero, q2)
                    Iparts = []
                    for i, v in enumerate(syms):
                        cm = dict(zero)
                        cm[v] = 1
                        Ii = _cached_integral(spec, m, n, q, s, str(i), cm, q2)
                        Iparts.append(Ii)
                except SolverError:
                    raise
                except Exception as exc:
                    raise SolverError("solver_timeout", f"符号积分失败: {exc}")

                # 若积分未被求值，跳过该幂次
                if any(I.has(sp.Integral) for I in [I0, *Iparts]):
                    continue

                d0_c, d0_k = _decompose(I0, basis)
                di = [_decompose(Ii, basis) for Ii in Iparts]

                A, y = [], []
                for j in range(len(basis)):
                    A.append([di[i][0][j] for i in range(len(syms))])
                    y.append(sp.simplify(tgt_coef[j] - d0_c[j]))
                A.append([di[i][1] for i in range(len(syms))])
                y.append(sp.simplify(tgt_const - d0_k))

                try:
                    sol = sp.linsolve((sp.Matrix(A), sp.Matrix(y)), syms)
                except Exception:
                    continue
                if not sol:
                    continue
                sol_list = list(sol)
                if len(sol_list) != 1:
                    continue
                sol_vals = sol_list[0]
                if len(sol_vals) != len(syms):
                    continue
                # 欠定系统（典型：标准角使主常数 C 自动求值为有理数、有理基准列
                # 已在上方折叠，方程数少于待定系数数）：linsolve 返回含自由符号的
                # 参数解。取自由变量为 0 的一个基本特解，再交给非负判定与严格等式
                # 校验把关；不满足则继续尝试下一组 (m,n)。定解系统仍走唯一解路径。
                free = set()
                for v in sol_vals:
                    free |= v.free_symbols
                if free:
                    if not free.issubset(set(syms)):
                        continue
                    sol_vals = tuple(
                        sp.simplify(v.subs({f: 0 for f in free}))
                        for v in sol_vals
                    )
                # 解为纯标量即可：有理数（既有类型）或二次域 K 内代数数（Route A）。
                coeffs: dict = {}
                scalar_ok = True
                for i, v in enumerate(syms):
                    val = sp.simplify(sol_vals[i])
                    if val.free_symbols:
                        scalar_ok = False
                        break
                    coeffs[v] = sp.Rational(val) if val.is_rational else val
                if not scalar_ok:
                    continue

                if not spec.nonnegative(coeffs):
                    continue

                # 等式校验：积分结果必须严格等于目标差
                I_full = I0 + sum(coeffs[v] * Ii for v, Ii in zip(syms, Iparts))
                if sp.simplify(I_full - target) != 0:
                    continue

                return _render(spec, m, n, s, coeffs, comparison, q, r,
                               power, rational, q2)

    raise SolverError("no_nonnegative_polynomial",
                      f"在幂次上限 {max_order} 内未找到恒非负多项式")


def _render(spec: TypeSpec, m: int, n: int, s: int, coeffs: dict,
            comparison: str, q: sp.Rational, r: sp.Rational,
            power: str | None, rational: str | None,
            q2: sp.Rational | None = None) -> dict:
    syms = sp.symbols("a b c d e f g h i j k l m n o p q r s t u v w x y z")[:spec.n_vars]
    param_names = ["a_val", "b_val", "c_val", "d_val", "e_val", "f_val",
                   "g_val", "h_val", "i_val", "j_val", "k_val", "l_val",
                   "m_val", "n_val", "o_val", "p_val", "q_val", "r_val",
                   "s_val", "t_val", "u_val", "v_val", "w_val",
                   "x_val", "y_val", "z_val"]
    parameters = {"m": m, "n": n, "s": s}
    for i, v in enumerate(syms):
        parameters[param_names[i]] = str(coeffs[v])

    if spec.dual_param:
        integ_latex = spec.render_integrand(m, n, coeffs, q, q2, s)
    else:
        integ_latex = spec.render_integrand(m, n, coeffs, q, s)

    if spec.target_latex is not None:
        target_latex = spec.target_latex(q, comparison, r)
    else:
        C = spec.constant(q, q2) if spec.dual_param else spec.constant(q)
        if spec.constant_latex is not None:
            const_part = spec.constant_latex(q, q2) if spec.dual_param else spec.constant_latex(q)
        elif spec.power_role == "coefficient":
            const_part = sp.latex(q * C)
        else:
            const_part = sp.latex(C)
        rat_part = sp.latex(r)
        target_latex = f"{const_part} - {rat_part}" if comparison == ">" else f"{rat_part} - {const_part}"

    lo, hi = spec.integrate_limits or (sp.Integer(0), sp.Integer(1))
    equation = (f"{target_latex} = \\int_{{{sp.latex(lo)}}}^{{{sp.latex(hi)}}} "
                f"{integ_latex} \\, dx > 0")

    return {
        "success": True,
        "type": spec.name,
        "comparison": comparison,
        "parameters": parameters,
        "equation": equation,
    }


def solve_request(registry: dict, type_name: str, power: str,
                  comparison: str, rational: str, max_order: int = 6,
                  timeout: float = 20.0, power2: str | None = None,
                  target: dict | None = None) -> dict:
    """对外入口：先按原方向求解；失败则翻转不等号重试一次。

    ``power2`` 为双参数类型的第二自变量 q2，单参数类型省略；
    ``target`` 为链式子目标的显式多基准目标差式（main/basis/const 系数）。
    """
    if type_name not in registry:
        raise SolverError("unsupported_type", f"不支持的类型: {type_name}")
    spec = registry[type_name]
    q2 = parse_rational(power2) if power2 else None
    order = spec.max_order if spec.max_order is not None else max_order

    try:
        return _solve_one(spec, power, comparison, rational, order, timeout,
                           q2, target)
    except SolverError as exc:
        if exc.code != "no_nonnegative_polynomial":
            raise
        flipped = "<" if comparison == ">" else ">"
        result = _solve_one(spec, power, flipped, rational, order, timeout,
                            q2, target)
        result["reversed"] = True
        result["note"] = "你输入的不等号方向可能反了。原式暂未找到证明，但反向不等式可以生成积分证明。"
        return result
