---
name: attention-calculator
description: 本地「注意力计算器」求解核心（仓库 server/ 目录）的技能入口。当用户要求证明常数、函数与有理数之间的积分不等式——包括 π、e、π^q、e^q、ln q、sin/cos/tan 及其双曲与反函数、奇次 ζ(s)、Catalan 常数、欧拉常数 γ、黄金分割 φ、双纽线周率 ϖ、高斯常数 G 等——时，调用本地 server/ 的 CLI 或编排层函数工具，生成恒非负定积分证明（LaTeX）。技能只负责参数收集、调用与结果呈现，不手算积分、不编造系数或证明。
metadata:
  display-name: 注意力计算器（本地核心）
  short-description: 本地求解核心：498 类积分不等式证明
---

# 注意力计算器（本地求解核心）

本技能驱动仓库内的本地确定性求解核心 `server/`：输入一条「常数/函数 vs 有理数」的不等式，核心输出一个恒非负定积分的 LaTeX 证明。当前注册表共 **498 个基本型**，另有 **9 个链式叶子**与**复合不等式分解**能力。

> 本文件与 `references/API.md` 描述的是仓库内**本地 `server/` 核心**的契约（498 类）。`scripts/remote_client.py` 是旧 29 类词表的**本地兼容客户端**：保留旧 CLI 形状与 `$$…$$` 输出，但进程内调用本仓核心、不含 HTTP 代码、不访问 `zhuyidao.net`；旧词表到规范键的逐键映射与覆盖审计见 `references/API.md` 附录 A。

## 运行环境与调用入口

- Python 3.13，依赖 `sympy`（另用 `mpmath`）；在**仓库根目录**运行。
- 推荐设置 `PYTHONPATH=server`（PowerShell：`$env:PYTHONPATH='server'`；bash：`export PYTHONPATH=server`）。直接运行 `python server/cli.py` 时脚本目录会自动加入 `sys.path`，但用 `python -m` 或在外部导入 `orchestrator` 包时必须设置。

三种入口（按优先级）：

1. **编排层函数工具（LLM 首选）**：`orchestrator.tools`（或 `orchestrator.agent.dispatch_tool`）暴露 4 个工具：
   - `solve_basic_inequality(type, power, comparison, rational, power2=None, target=None, max_order=6)`
   - `list_supported_types()`
   - `decompose_inequality(expression)`
   - `execute_plan(goals, plan=None, max_order=6)`（pair/ratio 共享界首遍未解时按 `pair_search` 候选换界并提升 order 重试，返回新增 `pair_retry`）
2. **编排层 CLI（自然语言 / 结构化 JSON）**：

   ```text
   python server/orchestrator/agent.py --text "证明 π > 3"
   python server/orchestrator/agent.py --json '{"type":"e","power":"9","comparison":"<","rational":"25"}'
   ```

3. **单条基本型 CLI**：

   ```text
   python server/cli.py --type pi --power 1 --comparison ">" --rational 3
   ```

   注意：`cli.py` 目前**没有 `--power2` 参数**；双参数类型（`e_sin_q` / `e_cos_q` / `pow_q`）请用入口 1 或入口 2 的 JSON（带 `power2` 字段）。

4. **旧词表兼容客户端**（`scripts/remote_client.py`）：保留上游旧 CLI 形状（`--type/--power/--comparison/--rational`，另加 `--power2/--max-order`），进程内调本地核心并输出 `$$…$$`；无网络请求、无 `--base-url`。旧 29 类全部可路由，映射见下文「旧 29 类词表 → 本地 498 类兼容映射」。

完整字段、响应结构与错误码见 `references/API.md`。

## 支持的类型

### 498 个基本型（结构化 `type` 枚举）

以下枚举与 `server/orchestrator/schema.py::SUPPORTED_TYPES`、`server/specs/registry.py::REGISTRY` 完全一致（机器核对：两者均为 498 项、集合相等、无重复）。结构化请求的 `type` 必须取自此表：

```text
pi, e, e_q, e_pi, e_sin_q, e_cos_q,
ln_q, ln_q_square, ln_q_cube, ln_q_fourth, ln_q_fifth, ln_q_sixth,
ln_q_seventh, ln_q_eighth, ln_q_ninth, ln_q_tenth, ln_q_eleventh,
ln_q_twelfth, ln_q_thirteenth, ln_q_fourteenth, ln_q_fifteenth,
ln_q_sixteenth,
ln_q_seventeenth,
ln_q_eighteenth,
ln_q_nineteenth,
ln_q_twentieth,
ln_q_twentyfirst,
ln_q_twentysecond,
ln_q_twentythird,
sin_q, cos_q, cos_pi_q, sin_pi_q, sinh_q, cosh_q,
tan_q, cot_q, tanh_q, coth_q,
arctan_q, arccot_q, artanh_q, arcoth_q, arsinh_q, arcosh_q, arcsin_q,
zeta3, zeta5, zeta7, zeta9, zeta11, zeta13, zeta15, zeta17, zeta19,
zeta21, zeta23, zeta25, zeta27, zeta29, zeta31, zeta33, zeta35, zeta37,
zeta39, zeta41, zeta43, zeta45, zeta47, zeta49, zeta51, zeta53, zeta55,
zeta57, zeta59, zeta61, zeta63, zeta65, zeta67, zeta69, zeta71, zeta73,
zeta75, zeta77, zeta79, zeta81, zeta83, zeta85, zeta87, zeta89, zeta91,
zeta93, zeta95, zeta97, zeta99, zeta101, zeta103, zeta105, zeta107,
zeta109, zeta111, zeta113, zeta115, zeta117, zeta119, zeta121, zeta123, zeta125, zeta127, zeta129, zeta131, zeta133, zeta135, zeta137, zeta139, zeta141, zeta143, zeta145, zeta147, zeta149, zeta151, zeta153, zeta155, zeta157, zeta159, zeta161, zeta163, zeta165, zeta167, zeta169, zeta171, zeta173, zeta175, zeta177, zeta179, zeta181, zeta183, zeta185, zeta187, zeta189, zeta191, zeta193, zeta195, zeta197, zeta199, zeta201, zeta203, zeta205, zeta207, zeta209, zeta211, zeta213, zeta215, zeta217, zeta219, zeta221, zeta223, zeta225, zeta227, zeta229, zeta231,
zeta233, zeta235, zeta237, zeta239,
zeta241, zeta243, zeta245, zeta247,
zeta249, zeta251, zeta253, zeta255,
zeta257, zeta259, zeta261, zeta263,
zeta265, zeta267, zeta269, zeta271,
zeta273, zeta275, zeta277, zeta279,
zeta281, zeta283, zeta285, zeta287,
zeta289, zeta291, zeta293, zeta295,
zeta297, zeta299, zeta301, zeta303,
zeta305, zeta307, zeta309, zeta311,
zeta313, zeta315, zeta317, zeta319,
zeta321, zeta323, zeta325, zeta327,
zeta329, zeta331, zeta333, zeta335,
zeta337, zeta339, zeta341, zeta343,
zeta345, zeta347, zeta349, zeta351,
zeta353, zeta355, zeta357, zeta359,
zeta361, zeta363, zeta365, zeta367,
zeta369, zeta371, zeta373, zeta375,
zeta377, zeta379, zeta381, zeta383,
zeta385, zeta387, zeta389, zeta391,
zeta393, zeta395, zeta397, zeta399,
zeta401, zeta403, zeta405, zeta407,
zeta409, zeta411, zeta413, zeta415,
zeta417, zeta419, zeta421, zeta423,
zeta425, zeta427, zeta429, zeta431,
zeta433, zeta435, zeta437, zeta439,
zeta441, zeta443, zeta445, zeta447,
zeta449, zeta451, zeta453, zeta455,
zeta457, zeta459, zeta461, zeta463,
zeta465, zeta467, zeta469, zeta471,
zeta473, zeta475, zeta477, zeta479,
zeta481, zeta483, zeta485, zeta487,
zeta489, zeta491, zeta493, zeta495,
zeta497, zeta499, zeta501, zeta503,
zeta505, zeta507, zeta509, zeta511,
zeta513, zeta515, zeta517, zeta519,
zeta521, zeta523, zeta525, zeta527,
zeta529, zeta531, zeta533, zeta535,
zeta537, zeta539, zeta541, zeta543,
zeta545, zeta547, zeta549, zeta551,
zeta553, zeta555, zeta557, zeta559,
zeta561, zeta563, zeta565, zeta567,
zeta569, zeta571, zeta573, zeta575,
zeta577, zeta579, zeta581, zeta583,
zeta585, zeta587, zeta589, zeta591,
zeta593, zeta595, zeta597, zeta599,
zeta601, zeta603, zeta605, zeta607,
zeta609, zeta611, zeta613, zeta615,
zeta617, zeta619, zeta621, zeta623,
zeta625, zeta627, zeta629, zeta631,
zeta633, zeta635, zeta637, zeta639,
zeta641, zeta643, zeta645, zeta647,
zeta649, zeta651, zeta653, zeta655,
zeta657, zeta659, zeta661, zeta663,
zeta665, zeta667, zeta669, zeta671,
zeta673, zeta675, zeta677, zeta679,
zeta681, zeta683, zeta685, zeta687,
zeta689, zeta691, zeta693, zeta695,
zeta697, zeta699, zeta701, zeta703,
zeta705, zeta707, zeta709, zeta711,
zeta713, zeta715, zeta717, zeta719,
zeta721, zeta723, zeta725, zeta727,
zeta729, zeta731, zeta733, zeta735,
zeta737, zeta739, zeta741, zeta743,
zeta745, zeta747, zeta749, zeta751,
zeta753, zeta755, zeta757, zeta759,
zeta761, zeta763, zeta765, zeta767,
zeta769, zeta771, zeta773, zeta775,
zeta777, zeta779, zeta781, zeta783,
zeta785, zeta787, zeta789, zeta791,
zeta793, zeta795, zeta797, zeta799,
zeta801, zeta803, zeta805, zeta807,
zeta809, zeta811, zeta813, zeta815,
zeta817, zeta819, zeta821, zeta823,
zeta825, zeta827, zeta829, zeta831,
zeta833, zeta835, zeta837, zeta839,
zeta841, zeta843, zeta845, zeta847,
zeta849, zeta851, zeta853, zeta855,
zeta857, zeta859, zeta861, zeta863,
zeta865, zeta867, zeta869, zeta871,
catalan, pi_n, psi13, pow_q, gamma, golden, lemniscate, pi_over_varpi,
ein_q, ein_q_upper, li2_q, li2_q_upper, si_q, si_q_upper, cin_q, cin_q_upper, erfpi_q
```

按家族计数（合计 498，互不重叠）：

| 家族 | 数量 | 覆盖 |
| --- | --- | --- |
| π/e 基础与幂 | 3 | `pi`、`e`、`pi_n`（π^N） |
| 指数族 | 4 | `e_q`、`e_pi`、`e_sin_q`、`e_cos_q`（后两者双参数） |
| 对数族 | 23 | `ln_q` 与 `(ln q)^2 … (ln q)^23`（`ln_q_square`…`ln_q_twentythird`） |
| 三角 / 双曲 / 反三角 | 17 | `sin/cos/tan/cot`、`sinh/cosh/tanh/coth`、`arctan/arccot/artanh/arcoth/arsinh/arcosh/arcsin`、`sin_pi_q/cos_pi_q` |
| 奇次 ζ 族 | 435 | `zeta3, zeta5, …, zeta871`（ζ(3)、ζ(5)、…、ζ(871)，奇次工厂可续挂） |
| 特殊常数与有理幂 | 7 | `catalan`、`gamma`、`golden`、`psi13`、`lemniscate`、`pi_over_varpi`、`pow_q`（双参数） |
| 指数积分族 | 2 | `ein_q`、`ein_q_upper`（Ein(q) 下界核 + 上界辅助核，`<` 方向自动路由） |
| 二重对数族 | 2 | `li2_q`、`li2_q_upper`（Li₂(q)，0<q<1，下界核 ln(1/(1−qx)) + 上界辅助核 qx/(1−qx)+ln(1−qx)，`<` 方向自动路由） |
| 正弦积分族 | 2 | `si_q`、`si_q_upper`（Si(q)，q>0，下界核 sin(qx) + 上界辅助核 qx−sin(qx)，`<` 方向自动路由；q<0 由奇性处理） |
| 余弦积分族 | 2 | `cin_q`、`cin_q_upper`（Cin(q)，q>0，下界核 1−cos(qx) + 上界辅助核 q²x²/2−1+cos(qx)，`<` 方向自动路由；q<0 由偶性处理；Ci 已由 γ+ln q−Cin 加法链落地，见下） |
| 高斯误差函数族 | 1 | `erfpi_q`（ERFPI=√π·erf(q) 高斯核下界，q>0，只证 ERFPI(q)>A；用户态 `erf(q)` 经 `erf_q` 链叶子走 ERFPI 下界 + π 上界平方有理链，见下） |

各类型的中文含义、`power`/`power2` 角色与取值域见 `references/API.md` 第 2 节。

### 9 个链式叶子（不是结构化 `type`）

`arccos_q`、`psi12`、`psi14`、`psi34`、`ln_pi`、`ci_q`、`e1_q`/`ei_q`、`erf_q` 不进注册表，而是经恒等式 / 单调链拆成上述基本型子目标后合并出证：

- `arccos_q`：`arccos q = π/2 − arcsin q`，拆成 `arcsin_q` 与 `pi` 加权子目标；
- `psi12`：`ψ′(1/2) = π²/2`，归约为 `pi_n`（π²）子目标；
- `psi14` / `psi34`：`ψ′(1/4) = π² + 8C`、`ψ′(3/4) = π² − 8C`，拆成 `pi_n` 与 `catalan` 加权子目标；
- `ln_pi`：`ln π` 单调链，把 π 的端点界经 `ln` 单调性传给 `ln_q`。
- `ci_q`：`Ci(q) = γ + ln q − Cin(q)`（q>0）。γ 有理界复用包络矩链（analytic 包络步 + `ln(k+1)` 子目标），再与 `ln q`、`cin_q`/`cin_q_upper` 加权合并（Cin 权重 −1）；q=1 时 `ln 1=0`，省略 `ln q` 子目标。
- `e1_q` / `ei_q`：`E1(q) = Ein(q) − ln q − γ`（q>0，系数 +1,−1,−1）；`Ei(q) = −Ein(−q) + ln(−q) + γ`（q<0，系数 −1,+1,+1，令 Q=−q>0）。γ 同样走包络矩链，再与 `ln Q`、`ein_q`/`ein_q_upper` 按链内系数 ±1 加权合并；Q=1 时省略 `ln Q`。`ein_q` 下界核紧界需高 `max_order`（n≈19），`execute_plan` 对链上失败子目标自动升阶到 20 重试一次；q=2 的 Ein 下界方向受 γ 包络余量限制当前选不出界（诚实 deferred，勿伪造）。
- `erf_q`：`erf(q) = ERFPI(q)/√π`（`ERFPI(q)=√π·erf(q)`，高斯核基本型 `erfpi_q`）。仅支持下界 `erf(q)>r`（q>0、r>0）：拆成 `ERFPI(q)>A`（高斯矩积分）与 `π<P`（经典 22/7 证书）两子目标，按全有理充分条件 `A²>r²·P` 平方复核（`merge_chain` 的 `erf` 家族）；支持右侧翻转与 `k·erf` 系数归约。上界 `erf(q)<r`（需 −ERFPI 互补高斯核）、q≤0、贴真值的紧 r 诚实 deferred。

它们只能通过自然语言（`agent.py --text`）或 `decompose_inequality` / `execute_plan` 调用；直接作为结构化 `type` 传给 `solve_basic_inequality` 会返回 `unsupported_type`。

### 复合不等式

`pair`（两个叶子比较，如 `π > e`）、`ratio`（比值，如 `e/π < 79/91`）、`product`（乘积，如 `π·e > 22`）、差式等：先 `decompose_inequality` 得到 `sub_goals`，再 `execute_plan` 逐条求解并合并；也可直接用 `agent.py --text` 一步完成。超出骨架范围时返回 `needs_decomposition` 与原因。

### 旧 29 类词表 → 本地 498 类兼容映射

`scripts/remote_client.py` 接受上游旧客户端的全部 29 个 `type` 并在进程内路由到本地核心；但结构化 `type`（`REQUEST_SCHEMA` / `solve_basic_inequality`）只认 498 个规范键，**不要把旧键直接当作本地 `type`**，旧键统一走兼容客户端或按下表归一化。

- **25 个同名直连**（旧键即本地规范键，`power`/`comparison`/`rational` 语义不变）：`pi, e, pi_n, e_q, ln_q, ln_q_square, sin_q, cos_q, tan_q, cot_q, sin_pi_q, cos_pi_q, arctan_q, arccot_q, sinh_q, cosh_q, tanh_q, coth_q, artanh_q, arcoth_q, gamma, golden, catalan, zeta3, e_pi`。
- **4 个别名在客户端内归一化**：

| 旧 `type` | 本地路由 |
| --- | --- |
| `varpi`（双纽线周率 ϖ） | 经 `parse_text` 归一化：`>` 走 `lemniscate`（ϖ 下界核，证 ϖ>r）；`<`（ϖ 上界）自动改发 `pi_over_varpi` 并把方向转为 `>`，由该核 `_dual_target` 换算成 π/ϖ−π/r（等价 ϖ<r）；支持任意正有理系数，`c·ϖ ? r` 先归约为 `ϖ ? r/c`（`power` 归 1、右端除以 c）再按方向选核（如 `2ϖ<6` ⇔ `ϖ<3`），显式 `π/ϖ > π/r` 比值文本由 `decompose._pi_over_varpi_plan` 约去 π 后直接归到同一对核；右端接受小数（`ϖ<2.63`/`--rational 2.63` 精确转分数），紧上界由闭式引导直出（`ϖ<2.63` m=125、`ϖ<2.625` m=335，秒级，不受搜索 `max_order=20` 限制，候选仍过非负+等式校验） |
| `sin_q_degree` / `cos_q_degree` | `q = Fraction(power)/180`，转 `sin_pi_q` / `cos_pi_q`（30°→q=`1/6`，40°→q=`2/9`） |
| `gauss`（高斯常数 G = ϖ/π） | 无独立基本型；`decompose` 识别为 ratio 叶子，`execute_plan` 拆 ϖ、π 两条子目标；紧界（如 `G>4/5`）由 `pair_search` 候选界重试并提升 order 到 12 |

覆盖审计（2026-12-12）：旧 29 类的标准请求（裸常数 `power=1`）在本地 498 类核心上**全部可解**——25 个同名键直连，4 个别名均有本地路由（`varpi` 已支持任意正有理系数归一化与显式 `π/ϖ>π/r` 比值文本）；其中「标准角有理常数」（如 `sin30°=1/2` 的欠定系统）与「`G>4/5` 紧中间界」两个请求级缺口已分别在 `core/solver.py`（有理基准列折叠 + 自由变量取基本特解 + 严格相等守卫）与 `orchestrator/tools.py`（候选界换界重试）补齐。`arsinh_q`、`arcosh_q`、`zeta5`、`lemniscate`、`pi_over_varpi` 等旧后端不支持的键本地亦支持。逐键清单见 `references/API.md` 附录 A。

## Workflow

1. **判断类型**：先识别不等式属于 498 个基本型、9 个链式叶子，还是复合不等式。若都不属于，**不要调用求解器**，用中文回复：

   ```text
   这个不等式目前不在注意力计算器本地核心支持的 498 个基本型（另有 9 个链式叶子与复合不等式分解）之列。
   基本类型有：pi, e, e_q, e_pi, e_sin_q, e_cos_q, ln_q, ln_q_square, ln_q_cube, ln_q_fourth, ln_q_fifth, ln_q_sixth, ln_q_seventh, ln_q_eighth, ln_q_ninth, ln_q_tenth, ln_q_eleventh, ln_q_twelfth, ln_q_thirteenth, ln_q_fourteenth, ln_q_fifteenth, ln_q_sixteenth, ln_q_seventeenth, ln_q_eighteenth, ln_q_nineteenth, ln_q_twentieth, ln_q_twentyfirst, ln_q_twentysecond, ln_q_twentythird, sin_q, cos_q, cos_pi_q, sin_pi_q, sinh_q, cosh_q, tan_q, cot_q, tanh_q, coth_q, arctan_q, arccot_q, artanh_q, arcoth_q, arsinh_q, arcosh_q, arcsin_q, zeta3, zeta5, zeta7, zeta9, zeta11, zeta13, zeta15, zeta17, zeta19, zeta21, zeta23, zeta25, zeta27, zeta29, zeta31, zeta33, zeta35, zeta37, zeta39, zeta41, zeta43, zeta45, zeta47, zeta49, zeta51, zeta53, zeta55, zeta57, zeta59, zeta61, zeta63, zeta65, zeta67, zeta69, zeta71, zeta73, zeta75, zeta77, zeta79, zeta81, zeta83, zeta85, zeta87, zeta89, zeta91, zeta93, zeta95, zeta97, zeta99, zeta101, zeta103, zeta105, zeta107, zeta109, zeta111, zeta113, zeta115, zeta117, zeta119, zeta121, zeta123, zeta125, zeta127, zeta129, zeta131, zeta133, zeta135, zeta137, zeta139, zeta141, zeta143, zeta145, zeta147, zeta149, zeta151, zeta153, zeta155, zeta157, zeta159, zeta161, zeta163, zeta165, zeta167, zeta169, zeta171, zeta173, zeta175, zeta177, zeta179, zeta181, zeta183, zeta185, zeta187, zeta189, zeta191, zeta193, zeta195, zeta197, zeta199, zeta201, zeta203, zeta205, zeta207, zeta209, zeta211, zeta213, zeta215, zeta217, zeta219, zeta221, zeta223, zeta225, zeta227, zeta229, zeta231, zeta233, zeta235, zeta237, zeta239, zeta241, zeta243, zeta245, zeta247, zeta249, zeta251, zeta253, zeta255, zeta257, zeta259, zeta261, zeta263, zeta265, zeta267, zeta269, zeta271, zeta273, zeta275, zeta277, zeta279, zeta281, zeta283, zeta285, zeta287, zeta289, zeta291, zeta293, zeta295, zeta297, zeta299, zeta301, zeta303, catalan, pi_n, psi13, pow_q, gamma, golden, lemniscate, pi_over_varpi, ein_q, ein_q_upper, li2_q, li2_q_upper, si_q, si_q_upper, cin_q, cin_q_upper, erfpi_q。
   链式叶子：arccos_q, psi12, psi14, psi34, ln_pi, ci_q, e1_q, ei_q, erf_q。
   ```

2. **收集参数**：
   - `type`：基本型键（取自上表）；
   - `power`：`pi`/`e`/常数型为有理系数（无系数填 `1`），其余多为自变量 `q`（整数或分数）；`pi_n` 为幂次 `N`；
   - `power2`：仅双参数类型需要（`e_sin_q`/`e_cos_q` 的第二自变量 `q2`，`pow_q` 的指数 `q2`）；
   - `comparison`：`>` 或 `<`；
   - `rational`：右端有理数（整数或分数，如 `3`、`22/7`、`19/7`）。
3. **调用本地核心**：单条基本型用 `solve_basic_inequality` / `agent.py --json` / `cli.py`；链式叶子或复合不等式先 `decompose_inequality`，再 `execute_plan`（或直接 `agent.py --text`）。
4. **方向反了的处理**：本地核心在原方向找不到恒非负多项式时会**自动翻转不等号重试一次**，成功响应带 `"reversed": true` 与 `note`。若返回 `reversed`，用中文提示用户并展示反向不等式及其证明：

   ```text
   你输入的不等号方向可能反了。原式暂未找到证明，但反向不等式可以生成积分证明。
   ```

   不要在技能侧自行做数值判断或重算；方向判定与重试都由本地核心完成。
5. **展示证明**：成功后把返回的 `equation`（LaTeX 字符串）直接作为 Markdown 数学块展示，使用 `$$` 分隔符，**不要放进代码块**；并用一句话说明该积分恒非负，因此证明了不等式。
6. **失败处理**：若返回 `success:false`，简要展示 `error` 与 `message`（如 `unsupported_type`、`bad_argument`、`no_nonnegative_polynomial`、`solver_timeout`、`needs_decomposition`），请用户核对类型、整数/分数格式与不等号方向；`needs_decomposition` 时引导走分解规划或人工选定中间有理界。
7. **复合计划结果**：`execute_plan` 返回 `results`（逐条子目标）与可选的 `merged`（合并证明）；pair/ratio 触发候选界重试时另带 `pair_retry`（`chosen`/`order`/`candidates`）。有 `merged` 时展示合并后的 `equation`；否则逐条展示子目标证明，并说明 pair/ratio 按共享中间有理界传递、不做单条积分合并；若发生过换界重试，可一句话说明最终采用的中间界与阶数。
8. **不要**调用浏览器、截图、渲染或图片生成工作流；只输出本地核心返回的 LaTeX。

详细字段、响应示例与错误码见 `references/API.md`。

## 边界与正确性

- 符号积分、系数求解、非负判定、链式/多目标合并都在本地 `server/` 内确定性完成；技能是编排与呈现层，**不得手算积分、编造系数表或虚构证明**，也不要在技能里重新实现求解器逻辑。
- 必须调用上述本地入口并原样返回其 `equation`。若本地环境不可用（缺少 `sympy`、解释器路径不对、`server/` 缺失），明确报告「本地注意力计算器核心不可用」，不要伪造证明，也不要回退到外部 `zhuyidao.net` 旧 29 类服务去冒充 498 类能力。
- 仓库内已无任何 HTTP 客户端：`scripts/remote_client.py` 是进程内本地兼容客户端，不要重新引入 `urllib`/`requests`/`--base-url`，也不要重建 `/calculate`、`/get_integral_image` 远程调用；旧 29 类词表统一经该客户端或上文映射走本地核心。外部旧服务仅作历史对照，本仓不调用、不复制其私有系数表或搜索表。

## Response Style

返回：

- 用户请求的规范化不等式；
- 本地核心生成的积分证明，作为 Markdown 数学块，例如：

  ```text
  $$
  \pi - 3 = \int_{0}^{1} 2\frac{x(1-x)^{0}(1 - 2x + x^{2})}{1+x^{2}} \, dx > 0
  $$
  ```

- 一句简短说明：证明由本地注意力计算器核心（`server/`）生成。

永远不要声称技能自身内置了系数表或求解算法。
