# 注意力计算器本地求解核心 API（`server/`）

本文件描述仓库内**本地确定性求解核心** `server/` 的对外契约：输入一条「常数/函数 vs 有理数」的不等式，返回恒非负定积分证明的 LaTeX。核心**没有 HTTP 服务**，通过 Python 函数工具、编排层 CLI 或求解器 CLI 调用。

> `scripts/remote_client.py` 是旧 29 类词表的**本地兼容客户端**：保留旧 CLI 形状与 `$$…$$` 输出，但进程内调用本仓 `server/` 498 类核心，不含 HTTP 代码、不访问 `zhuyidao.net`。旧 29 类到本地 498 类的逐键映射与覆盖审计见[附录 A](#附录-a旧-29-类词表到本地-498-类的兼容映射与覆盖审计)。

---

## 1. 运行环境

- Python 3.13，依赖 `sympy`（另用 `mpmath`）。
- 在仓库根目录运行；建议设置 `PYTHONPATH=server`：

  ```powershell
  # PowerShell
  $env:PYTHONPATH='server'
  ```

  ```bash
  # bash
  export PYTHONPATH=server
  ```

- 直接运行 `python server/cli.py` 时脚本目录会自动加入 `sys.path`；在外部导入 `orchestrator`/`specs` 包或用 `python -m` 时必须设置 `PYTHONPATH`。

---

## 2. 支持的类型

### 2.1 498 个基本型（结构化 `type` 枚举）

权威来源：`server/orchestrator/schema.py::SUPPORTED_TYPES` 与 `server/specs/registry.py::REGISTRY`。二者机器核对均为 **498 项、集合相等、无重复**。结构化请求的 `type` 必须取自下表（顺序即 `SUPPORTED_TYPES` 顺序）：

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

### 2.2 类型含义与 `power` / `power2` 角色

`power` 对 `pi`/`e`/常数型是**有理系数**（无系数填 `"1"`），对自变量型是**自变量 `q`**；双参数类型另用 `power2`。

| 家族 | 类型 | 含义与参数域 |
| --- | --- | --- |
| π/e 基础与幂 | `pi` | π（可带有理系数）与有理数比较；`power`=系数 |
|  | `e` | e（可带有理系数）与有理数比较；`power`=系数 |
|  | `pi_n` | π^N（N 为整数 ≥2，`ln^{N−1}(1/x)/(1+x²)` 核）；`power`=幂次 N |
| 指数族 | `e_q` | e^q（q 为有理数）；`power`=q |
|  | `e_pi` | e^{qπ}（q 有理，q=1 即 e^π；核区间 [0,π]）；`power`=q |
|  | `e_sin_q` | e^{q1}·sin q2（双参数）；`power`=q1，`power2`=q2 |
|  | `e_cos_q` | e^{q1}·cos q2（双参数）；`power`=q1，`power2`=q2 |
| 对数族 | `ln_q` | ln q（q>1 有理）；`power`=q |
|  | `ln_q_square` … `ln_q_twentythird` | (ln q)^n，n=2…23（q>1 有理）；`power`=q |
| 三角 / 双曲 / 反三角 | `sin_q` / `cos_q` | sin q / cos q（q 有理）；`power`=q |
|  | `sin_pi_q` / `cos_pi_q` | sin(πq) / cos(πq)（0<q<1/2，核区间 [0,π/2]）；`power`=q |
|  | `tan_q` / `cot_q` | tan q（要求 cos q>0）/ cot q；`power`=q |
|  | `sinh_q` / `cosh_q` | sinh q / cosh q；`power`=q |
|  | `tanh_q` / `coth_q` | tanh q / coth q；`power`=q |
|  | `arctan_q` / `arccot_q` | arctan q / arccot q（q>0）；`power`=q |
|  | `artanh_q` / `arcoth_q` | artanh q（−1<q<1）/ arcoth q（q>1）；`power`=q |
|  | `arsinh_q` | arsinh q（q>0，平方根核）；`power`=q |
|  | `arcosh_q` | arcosh q（q>1，系数域 Q(√(q²−1))）；`power`=q |
|  | `arcsin_q` | arcsin q（0<q<1，平方根核）；`power`=q |
| 奇次 ζ 族 | `zeta3` … `zeta871` | 黎曼 ζ(s)，s=3,5,…,871（共 435 个）；`ln^{s−1}x/(1+x²)` 核；常数型，`power` 通常为 "1" |
| 特殊常数与有理幂 | `catalan` | 卡塔兰常数 C（`ln(1/x)/(1+x²)` 核）；常数型 |
|  | `gamma` | 欧拉常数 γ（奇性核 + 多阶包络矩链式界）；常数型 |
|  | `golden` | 黄金分割率 φ=(1+√5)/2（`√(4+x)` 核）；常数型 |
|  | `psi13` | 三对数 ψ′(1/3)（`ln(1/x)/(1+x+x²)` 核，辅助基准 π²）；常数型 |
|  | `lemniscate` | 双纽线周率 ϖ=2.622…（`1/√(1−x⁴)` Beta 核，下界型）；`power`=系数 |
|  | `pi_over_varpi` | π/ϖ 双基准辅助核（residue 1/2 矩），补 ϖ 上界；`power`=`"1"`。闭式引导直出高 m 紧界（`ϖ<2.63` m=125、`ϖ<2.625` m=335，秒级，不受搜索 `max_order=20` 限制，引导上限 500）；右端支持小数（`2.63`→`263/100`） |
| 指数积分族 | `ein_q` / `ein_q_upper` | Ein(q)=∫₀¹(1−e^{−qx})/x dx（q>0）。`ein_q` 为下界核 `1−e^{−qx}`（1/x 矩 +Ein，证 `Ein(q)>r`）；`ein_q_upper` 为上界辅助核 `qx−1+e^{−qx}`（1/x 矩 q−Ein，证 `Ein(q)<r`，decompose 自动路由，`power`=q）。E1(q)=Ein(q)−ln q−γ（q>0）、Ei(q)=−Ein(−q)+ln(−q)+γ（q<0）走加法链（见 2.3 `e1_q`/`ei_q`） |
| 二重对数族 | `li2_q` / `li2_q_upper` | Li₂(q)=∫₀¹−ln(1−qx)/x dx=Σ q^k/k²（0<q<1）。`li2_q` 为下界核 `ln(1/(1−qx))`（1/x 矩 +Li₂，证 `Li₂(q)>r`）；`li2_q_upper` 为上界辅助核 `qx/(1−qx)+ln(1−qx)`（1/x 矩 −Li₂−ln(1−q)，证 `Li₂(q)<r`，decompose 自动路由，`power`=q；上界核散文曾误写 `−ln`，以 worked example 的 `+ln` 为准） |
| 正弦积分族 | `si_q` / `si_q_upper` | Si(q)=∫₀¹ sin(qx)/x dx（q>0；q<0 由奇性 Si(−q)=−Si(q) 翻转）。`si_q` 为下界核 `sin(qx)`（1/x 矩 +Si，证 `Si(q)>r`）；`si_q_upper` 为上界辅助核 `qx−sin(qx)`（1/x 矩 q−Si，证 `Si(q)<r`，decompose 自动路由，`power`=q；n_vars=4，u 槽固定 1，三次分子非负） |
| 余弦积分族 | `cin_q` / `cin_q_upper` | Cin(q)=∫₀¹(1−cos(qx))/x dx（q>0；q<0 由偶性 Cin(−q)=Cin(q)）。`cin_q` 为下界核 `1−cos(qx)`（1/x 矩 +Cin，证 `Cin(q)>r`）；`cin_q_upper` 为上界辅助核 `q²x²/2−1+cos(qx)`（1/x 矩 q²/4−Cin，证 `Cin(q)<r`，decompose 自动路由，`power`=q；n_vars=4，u 槽固定 1，三次分子非负）。Ci(q)=γ+ln q−Cin(q) 走加法链（见 2.3 `ci_q`） |
| 高斯误差函数族 | `erfpi_q` | ERFPI(q)=√π·erf(q)=2q∫₀¹e^{−q²x²}dx（q>0）。高斯矩 J_k 只张成 {ERFPI(q), e^{−q²}, 1}，n_vars=3（a/b/c 二次多项式，`check_quadratic` 非负）；`erfpi_q` 为下界核，证 `ERFPI(q)>r`，`power`=q。用户态 `erf(q)` 走 `erf_q` 链叶子平方有理链（见 2.3）；上界方向待补 |
|  | `pow_q` | 有理幂 q1^{q2}（q1>1、q2>0，双参数）；`power`=q1，`power2`=q2 |

> 各类型逐条中文说明另见 `server/orchestrator/schema.py::TYPE_DESCRIPTIONS`；架构与已接入清单见 `server/README.md`。

### 2.3 九个链式叶子（不进注册表枚举）

下列叶子**不是** `SUPPORTED_TYPES` 成员，不能作为结构化 `type` 直接调用 `solve_basic_inequality`（否则 `unsupported_type`）；它们由自由文本识别 + 分解规划拆成基本型子目标，再经链式合并出证：

| 链式叶子 | 归约 / 恒等式 | 子目标 |
| --- | --- | --- |
| `arccos_q` | arccos q = π/2 − arcsin q | `arcsin_q` 与 `pi`（π 侧权重 1/2） |
| `psi12` | ψ′(1/2) = π²/2 | `pi_n`（π²，权重 1/2） |
| `psi14` | ψ′(1/4) = π² + 8C | `pi_n`（π²）+ `catalan`（C，权重 +8） |
| `psi34` | ψ′(3/4) = π² − 8C | `pi_n`（π²）+ `catalan`（C，权重 −8） |
| `ln_pi` | ln 严格递增，π 端点界经 ln 单调传递 | `ln_q` 子目标（如 11/10 < ln π < 7/6） |
| `ci_q` | Ci(q) = γ + ln q − Cin(q)（q>0） | γ 包络矩（analytic 包络步 + `ln(k+1)` 残差）+ `ln_q`（q=1 时 ln1=0 省略）+ `cin_q`/`cin_q_upper`（Cin 权重 −1） |
| `e1_q` / `ei_q` | E1(q) = Ein(q) − ln q − γ（q>0，系数 +1,−1,−1）；Ei(q) = −Ein(−q) + ln(−q) + γ（q<0，系数 −1,+1,+1，令 Q=−q>0） | γ 包络矩（analytic 包络步 + `ln(k+1)` 残差）+ `ln_q`（Q=1 时 ln1=0 省略）+ `ein_q`/`ein_q_upper`（按链内系数 ±1 加权）；`ein_q` 下界核紧界需高 `max_order`（n≈19），`execute_plan` 对链上失败子目标自动升阶到 20 重试一次 |
| `erf_q` | erf(q)=ERFPI(q)/√π（ERFPI=√π·erf），仅下界 erf(q)>r（q>0、r>0） | `erfpi_q`（ERFPI>A）+ `pi`（π<P，经典 22/7 证书）；全有理充分条件 A²>r²·P，`merge_chain` 的 `erf` 家族平方复核；支持右翻与 k·erf 系数归约。上界 erf(q)<r（需 −ERFPI 互补高斯核）、q≤0、贴真值紧 r 诚实 deferred |

调用方式：`agent.py --text "..."`，或 `decompose_inequality` 后 `execute_plan`。注意 `psi13` 是**已注册基本型**（可直接求解），不在此列。

### 2.4 复合不等式分解

`decompose_inequality(expression)` 把复合不等式分类为（`Plan.kind`）：

- `basic`：本身是基本型，直接交求解核心；
- `pair`：两个叶子比较（如 `π > e`），取中间有理数 `c` 拆成两条同向基本型；
- `ratio`：比值 `A/B ? r`（分母为正）交叉相乘为 `A ? r·B`，再按 pair 拆；
- `product`：乘积 `A·B ? r`，选正有理界 `p1·p2 = r` 拆成 `A ? p1`、`B ? p2`；
- `deferred`：超出骨架范围（幂次嵌套、对数/指数套非有理自变量、比值套比值等），返回 `reason`。

`Plan.status` 取值为 `basic` / `decomposed` / `deferred`。计划对象字段（`Plan.to_dict()`）：

```text
status, kind, raw, sub_goals, assumptions, inference,
reason, children, transform, promoted, chain, pair_search
```

`pair_search`（仅 `pair`/`ratio` 且存在共享中间有理界时）记录可行区间 `lo`/`hi` 与一组候选中间有理数 `candidates`（首项为 Stern–Brocot 最简值，另在下端/中部/上端取小分母候选），供 `execute_plan` 在首遍界解不出时换界重试；其余计划为 `null`。

每个 `sub_goals[]` 元素（`SubGoal.to_dict()`）：

```text
request      # 可直接传给 solve_basic_inequality 的请求 dict
note         # 说明
intermediate # true 表示 rational 是待选中间值占位符，需先选定再求解
weight       # 合并到单条积分时的有理权重（缺省 "1"）
analytic     # true 表示包络矩解析中间步，不交积分求解
```

### 2.5 旧 29 类词表 → 本地 498 类兼容映射

`scripts/remote_client.py` 接受上游旧客户端的全部 29 个 `type` 并在进程内路由到本地核心；结构化 `type`（`REQUEST_SCHEMA`）仍只认 498 个规范键。覆盖审计（2026-12-12，机器核对 `SUPPORTED_TYPES`=109 与旧 29 类清单）结论：旧 29 类的标准请求（裸常数 `power=1`）在本地核心上**全部可解**，其中 25 个为同名精确键，4 个为别名；带非 1 系数的 `varpi` 比较（如 `2ϖ<6` ⇔ `ϖ<3`）也已在 parser 统一归一化（`c·ϖ ? r` ⇔ `ϖ ? r/c`，`power` 归 1、右端除以 c），不再返回 `unsupported_type`。（2026-12-13 新增 `ein_q`/`ein_q_upper` 双规格后规范键为 111，同日再增 `li2_q`/`li2_q_upper` 后为 113，再增 `si_q`/`si_q_upper` 后为 115，再增 `cin_q`/`cin_q_upper` 后为 117，再增 `erfpi_q` 后为 118，再增 `zeta127` 后为 119，再增 `zeta129`/`zeta131`/`zeta133`/`zeta135` 后为 123，再增 `zeta137`/`zeta139`/`zeta141`/`zeta143` 后为 127，再增 `ln_q_seventeenth` 后为 128，再增 `zeta145`/`zeta147`/`zeta149`/`zeta151` 后为 132，再增 `zeta153`/`zeta155`/`zeta157`/`zeta159` 后为 136，再增 `zeta161`/`zeta163`/`zeta165`/`zeta167` 后为 140，再增 `ln_q_eighteenth` 后为 141，再增 `zeta169`/`zeta171`/`zeta173`/`zeta175` 后为 145，再增 `zeta177`/`zeta179`/`zeta181`/`zeta183` 后为 149，再增 `ln_q_nineteenth` 后为 150，再增 `zeta185`/`zeta187`/`zeta189`/`zeta191` 后为 154，再增 `zeta193`/`zeta195`/`zeta197`/`zeta199` 后为 158，再增 `zeta201`/`zeta203`/`zeta205`/`zeta207` 后为 162，再增 `zeta209`/`zeta211`/`zeta213`/`zeta215` 后为 166，再增 `ln_q_twentieth` 后为 167，再增 `zeta217`/`zeta219`/`zeta221`/`zeta223` 后为 171，再增 `ln_q_twentyfirst` 后为 172，再增 `zeta225`/`zeta227`/`zeta229`/`zeta231` 后为 176，再增 `zeta233`/`zeta235`/`zeta237`/`zeta239` 后为 180，再增 `zeta241`/`zeta243`/`zeta245`/`zeta247` 后为 184，再增 `zeta249`/`zeta251`/`zeta253`/`zeta255` 后为 188，再增 `ln_q_twentysecond` 后为 189，再增 `zeta257`/`zeta259`/`zeta261`/`zeta263` 后为 193，再增 `zeta265`/`zeta267`/`zeta269`/`zeta271` 后为 197，再增 `zeta273`/`zeta275`/`zeta277`/`zeta279` 后为 201，再增 `ln_q_twentythird` 后为 202，再增 `zeta281`/`zeta283`/`zeta285`/`zeta287` 后为 206，再增 `zeta289`/`zeta291`/`zeta293`/`zeta295` 后为 210，再增 `zeta297`/`zeta299`/`zeta301`/`zeta303` 后为 214，再增 `zeta305`/`zeta307`/`zeta309`/`zeta311` 后为 218，再增 `zeta313`/`zeta315`/`zeta317`/`zeta319` 后为 222，再增 `zeta321`/`zeta323`/`zeta325`/`zeta327` 后为 226，再增 `zeta329`/`zeta331`/`zeta333`/`zeta335` 后为 230，再增 `zeta337`/`zeta339`/`zeta341`/`zeta343` 后为 234，再增 `zeta345`/`zeta347`/`zeta349`/`zeta351` 后为 238，再增 `zeta353`/`zeta355`/`zeta357`/`zeta359` 后为 242，再增 `zeta361`/`zeta363`/`zeta365`/`zeta367` 后为 246，再增 `zeta369`/`zeta371`/`zeta373`/`zeta375` 后为 250，再增 `zeta377`/`zeta379`/`zeta381`/`zeta383` 后为 254，再增 `zeta385`/`zeta387`/`zeta389`/`zeta391` 后为 258，再增 `zeta393`/`zeta395`/`zeta397`/`zeta399` 后为 262，再增 `zeta401`/`zeta403`/`zeta405`/`zeta407` 后为 266，再增 `zeta409`/`zeta411`/`zeta413`/`zeta415` 后为 270，再增 `zeta417`/`zeta419`/`zeta421`/`zeta423` 后为 274，再增 `zeta425`/`zeta427`/`zeta429`/`zeta431` 后为 278，再增 `zeta433`/`zeta435`/`zeta437`/`zeta439` 后为 282，再增 `zeta441`/`zeta443`/`zeta445`/`zeta447` 后为 286，再增 `zeta449`/`zeta451`/`zeta453`/`zeta455` 后为 290，再增 `zeta457`/`zeta459`/`zeta461`/`zeta463` 后为 294，再增 `zeta465`/`zeta467`/`zeta469`/`zeta471` 后为 298，再增 `zeta473`/`zeta475`/`zeta477`/`zeta479` 后为 302，再增 `zeta481`/`zeta483`/`zeta485`/`zeta487` 后为 306，再增 `zeta489`/`zeta491`/`zeta493`/`zeta495` 后为 310，再增 `zeta497`/`zeta499`/`zeta501`/`zeta503` 后为 314，再增 `zeta505`/`zeta507`/`zeta509`/`zeta511` 后为 318，再增 `zeta513`/`zeta515`/`zeta517`/`zeta519` 后为 322，再增 `zeta521`/`zeta523`/`zeta525`/`zeta527` 后为 326，再增 `zeta529`/`zeta531`/`zeta533`/`zeta535` 后为 330，再增 `zeta537`/`zeta539`/`zeta541`/`zeta543` 后为 334，再增 `zeta545`/`zeta547`/`zeta549`/`zeta551` 后为 338，再增 `zeta553`/`zeta555`/`zeta557`/`zeta559` 后为 342，再增 `zeta561`/`zeta563`/`zeta565`/`zeta567` 后为 346，再增 `zeta569`/`zeta571`/`zeta573`/`zeta575` 后为 350，再增 `zeta577`/`zeta579`/`zeta581`/`zeta583` 后为 354，再增 `zeta585`/`zeta587`/`zeta589`/`zeta591` 后为 358，再增 `zeta593`/`zeta595`/`zeta597`/`zeta599` 后为 362，再增 `zeta601`/`zeta603`/`zeta605`/`zeta607` 后为 366，再增 `zeta609`/`zeta611`/`zeta613`/`zeta615` 后为 370，再增 `zeta617`/`zeta619`/`zeta621`/`zeta623` 后为 374，再增 `zeta625`/`zeta627`/`zeta629`/`zeta631` 后为 378，再增 `zeta633`/`zeta635`/`zeta637`/`zeta639` 后为 382，再增 `zeta641`/`zeta643`/`zeta645`/`zeta647` 后为 386，再增 `zeta649`/`zeta651`/`zeta653`/`zeta655` 后为 390，再增 `zeta657`/`zeta659`/`zeta661`/`zeta663` 后为 394，再增 `zeta665`/`zeta667`/`zeta669`/`zeta671` 后为 398，再增 `zeta673`/`zeta675`/`zeta677`/`zeta679` 后为 402，再增 `zeta681`/`zeta683`/`zeta685`/`zeta687` 后为 406，再增 `zeta689`/`zeta691`/`zeta693`/`zeta695` 后为 410，再增 `zeta697`/`zeta699`/`zeta701`/`zeta703` 后为 414，再增 `zeta705`/`zeta707`/`zeta709`/`zeta711` 后为 418，再增 `zeta713`/`zeta715`/`zeta717`/`zeta719` 后为 422，再增 `zeta721`/`zeta723`/`zeta725`/`zeta727` 后为 426，再增 `zeta729`/`zeta731`/`zeta733`/`zeta735` 后为 430，再增 `zeta737`/`zeta739`/`zeta741`/`zeta743` 后为 434，再增 `zeta745`/`zeta747`/`zeta749`/`zeta751` 后为 438，再增 `zeta753`/`zeta755`/`zeta757`/`zeta759` 后为 442，再增 `zeta761`/`zeta763`/`zeta765`/`zeta767` 后为 446，再增 `zeta769`/`zeta771`/`zeta773`/`zeta775` 后为 450，再增 `zeta777`/`zeta779`/`zeta781`/`zeta783` 后为 454，再增 `zeta785`/`zeta787`/`zeta789`/`zeta791` 后为 458，再增 `zeta793`/`zeta795`/`zeta797`/`zeta799` 后为 462，再增 `zeta801`/`zeta803`/`zeta805`/`zeta807` 后为 466，再增 `zeta809`/`zeta811`/`zeta813`/`zeta815` 后为 470，再增 `zeta817`/`zeta819`/`zeta821`/`zeta823` 后为 474，再增 `zeta825`/`zeta827`/`zeta829`/`zeta831` 后为 478，再增 `zeta833`/`zeta835`/`zeta837`/`zeta839` 后为 482，再增 `zeta841`/`zeta843`/`zeta845`/`zeta847` 后为 486，再增 `zeta849`/`zeta851`/`zeta853`/`zeta855` 后为 490，再增 `zeta857`/`zeta859`/`zeta861`/`zeta863` 后为 494，再增 `zeta865`/`zeta867`/`zeta869`/`zeta871` 后为 498；上句 `SUPPORTED_TYPES`=109 为 2026-12-12 审计当时的机器核对值。）

**25 个同名直连键**（旧键即本地规范键，参数语义不变）：

```text
pi, e, pi_n, e_q, ln_q, ln_q_square, sin_q, cos_q, tan_q, cot_q,
sin_pi_q, cos_pi_q, arctan_q, arccot_q, sinh_q, cosh_q, tanh_q, coth_q,
artanh_q, arcoth_q, gamma, golden, catalan, zeta3, e_pi
```

**4 个别名的本地路由**：

| 旧 `type` | 本地路由 |
| --- | --- |
| `varpi` | 经 `orchestrator.parser.parse_text` 归一化：`varpi > r`（ϖ 下界）走 `lemniscate`；`varpi < r`（ϖ 上界）自动改发 `pi_over_varpi` 并把方向转为 `>`，由该核 `_dual_target` 换算为 π/ϖ−π/r（等价 ϖ<r）；支持任意正有理系数，`c·ϖ ? r` 先归约为 `ϖ ? r/c`（`power` 归 1、右端除以 c）再选核（如 `--power 2 --comparison < --rational 6` 即 `2ϖ<6` ⇔ `ϖ<3`）；右端接受小数（`--rational 2.63` 精确转 `263/100`），紧上界经闭式引导直出（`ϖ<2.63` m=125，秒级） |
| `sin_q_degree` / `cos_q_degree` | 客户端把 `power=d` 转成 `q=Fraction(d)/180`，分别调 `sin_pi_q` / `cos_pi_q`（30°→q=1/6，40°→q=2/9） |
| `gauss`（G=ϖ/π） | 无独立基本型；`decompose_inequality` 识别为 `ratio` 叶子，`execute_plan` 拆成 ϖ、π 两条子目标；紧界（如 `G>4/5`）由 `pair_search` 候选界换界重试并把阶数提升到 12 |

两个请求级缺口已在本轮补齐（旧服务可成功、但本地核心原先失败的紧请求）：

1. **标准角有理常数**：`sin_q_degree 30 < 1`（q=1/6，主常数 sin(π/6)=1/2 为有理数）原先因有理基准列被当作待求列、欠定系统被拒而失败。`core/solver.py::_solve_one` 现过滤有理基准原子、对欠定系统取自由变量为 0 的基本特解，并对目标差式恒为 0 的严格相等请求抛 `no_nonnegative_polynomial`（不返回退化的 `0=0>0` 证书）。
2. **`gauss 1 > 4/5` 紧下界**：规划器默认选最简中间界 13/5=2.6，ϖ 侧下界核在 order≤12 不可证。`orchestrator/decompose.py` 记录 `pair_search` 候选区间，`orchestrator/tools.py::execute_plan` 在 pair/ratio 共享界首遍未全解时按候选逐个换界、提升 `max_order` 到 12 重试，成功后返回 `pair_retry`。

> 旧后端不支持而本地支持的键（`arsinh_q`、`arcosh_q`、`arcsin_q`、`zeta5`、`lemniscate`、`pi_over_varpi`、`e_sin_q`、`e_cos_q`、`ln_q_cube`…`ln_q_twentythird`、`psi13`、`pow_q` 等）不在旧 29 类词表内，直接用本地规范键即可。

---

## 3. 请求契约（`REQUEST_SCHEMA`）

`server/orchestrator/schema.py::REQUEST_SCHEMA`（`additionalProperties: false`）：

| 字段 | 类型 | 必填 | 说明 |
| --- | --- | --- | --- |
| `type` | string（enum = 498 个基本型） | 是 | 见 2.1；链式叶子与复合式不走此字段 |
| `power` | string | 是 | 系数或第一自变量 `q1`，整数或分数（如 `"1"`、`"8"`、`"3/2"`）；无系数填 `"1"` |
| `power2` | string | 否 | 第二自变量 `q2`，仅双参数类型 `e_sin_q`/`e_cos_q`/`pow_q` 使用 |
| `comparison` | string（`">"` / `"<"`） | 是 | 不等号方向 |
| `rational` | string | 是 | 右端有理数，整数或分数（如 `"3"`、`"25"`、`"19/7"`） |

`power` 与 `rational` 经 `core/rational.py::parse_rational` 精确解析（支持整数与 `a/b` 分数）。

---

## 4. 调用方式

### 4.1 编排层函数工具（LLM 首选）

`server/orchestrator/tools.py` 导出 `TOOL_FUNCTIONS`（可直接挂到 LLM `tools` 字段的 OpenAI 风格 schema）与 `TOOL_REGISTRY`（按名分发）。也可用 `server/orchestrator/agent.py::dispatch_tool(name, arguments)` 统一分发。

| 工具 | 参数 | 返回 |
| --- | --- | --- |
| `solve_basic_inequality` | `type, power, comparison, rational, power2=None, target=None, max_order=6` | 单条求解结果 dict（见 5.1）；`target` 为链式子目标内部多基准目标，通常由 `execute_plan` 传入；`max_order` 为幂次暴力搜索上限（`pi_over_varpi` 的闭式引导证书不受此限，可直出 m≤500 的高 m 紧上界，候选仍过非负+等式校验） |
| `list_supported_types` | 无 | `{"supported": [{"type": str, "description": str}, …]}`（498 项，含中文说明） |
| `decompose_inequality` | `expression: str` | `Plan.to_dict()`（见 2.4） |
| `execute_plan` | `goals: list[dict], plan: dict \| None = None, max_order=6` | 见 5.4；pair/ratio 候选界重试时返回 `pair_retry` |

### 4.2 编排层 CLI（自然语言 / JSON）

```text
python server/orchestrator/agent.py --text "证明 π > 3"
python server/orchestrator/agent.py --json '{"type":"e","power":"9","comparison":"<","rational":"25"}'
```

- 输出 JSON 到 stdout；`success:true` 退出码 0，否则退出码 1。
- `--text` 处理流程（`handle_text`）：先 `parse_text` 解析基本型并直接求解；失败则 `decompose`：
  - `status=basic`：求解唯一子目标；
  - `status=decomposed`：返回 `stage:"decomposition"` 与计划，交 `execute_plan`；
  - `status=deferred` 且有已提升 `sub_goals`：返回分解阶段计划与提示；无 `sub_goals`：返回 `success:false, error:"needs_decomposition"`。
- `--json` 走 `handle_request`，校验必填字段与有理数后调用 `solve_basic_inequality`，**支持 `power2`**。

### 4.3 求解器 CLI（单条基本型）

```text
python server/cli.py --type pi --power 1 --comparison ">" --rational 3
python server/cli.py --type e --power 9 --comparison "<" --rational 25 --max-order 6
```

| 参数 | 必填 | 默认 | 说明 |
| --- | --- | --- | --- |
| `--type` | 是 | — | 498 个基本型之一 |
| `--power` | 是 | — | 系数或自变量 `q` |
| `--comparison` | 是 | — | `>` 或 `<` |
| `--rational` | 是 | — | 右端有理数 |
| `--max-order` | 否 | `6` | 幂次搜索上限 `m,n` |

> `cli.py` **没有 `--power2`**；双参数类型请用 4.1 工具或 4.2 的 `--json`。
> 成功打印结果 JSON 并退出 0；`SolverError` 打印 `{"success":false,"error":...,"message":...}` 并退出 1。

### 4.4 旧词表兼容客户端（`scripts/remote_client.py`）

保留上游旧客户端的命令行形状，进程内调用本地核心，输出 `$$…$$` 包裹的 LaTeX；**无任何网络请求**（无 `urllib`/`requests`、无 `--base-url`）。

```text
python scripts/remote_client.py --type pi --power 1 --comparison ">" --rational 3
python scripts/remote_client.py --type varpi --power 1 --comparison "<" --rational 3
python scripts/remote_client.py --type varpi --power 2 --comparison "<" --rational 6   # 2ϖ<6 ⇔ ϖ<3
python scripts/remote_client.py --type sin_q_degree --power 30 --comparison "<" --rational 1
python scripts/remote_client.py --type gauss --power 1 --comparison ">" --rational 4/5
```

| 参数 | 必填 | 默认 | 说明 |
| --- | --- | --- | --- |
| `--type` | 是 | — | 498 个规范键之一，或旧 29 类键（见 2.5 映射） |
| `--power` | 是 | — | 系数 / 自变量 `q` / 角度制度数 `d` |
| `--comparison` | 是 | — | `>` 或 `<` |
| `--rational` | 是 | — | 右端有理数 |
| `--power2` | 否 | — | 双参数类型的第二自变量 |
| `--max-order` | 否 | `6` | 透传 `solve_request`；gauss 候选界重试内部提升到 12 |

- 单条基本型成功打印 `$$…$$` 证明并退出 0；`varpi`/`gauss` 等复合计划逐条打印 `equation` 与 `note`。
- 求解失败打印结果 JSON（`success:false`）并退出 1；argparse 参数错误退出 2。
- 方向翻转由核心统一完成（见 5.2），客户端不再做二次翻转。

---

## 5. 响应结构

### 5.1 单条基本型成功响应

`solve_request` 成功时返回（`core/solver.py::_render`）：

```json
{
  "success": true,
  "type": "pi",
  "comparison": ">",
  "parameters": {
    "m": 1,
    "n": 0,
    "s": 1,
    "a_val": "2",
    "b_val": "-4",
    "c_val": "2"
  },
  "equation": "\\pi - 3 = \\int_{0}^{1} 2\\frac{x(1-x)^{0}(1 - 2x + x^{2})}{1+x^{2}} \\, dx > 0"
}
```

- `equation` 是可直接用 `$$ … $$` 包裹展示的 LaTeX 字符串（**无需**再调用第二个渲染接口）。
- `parameters` 含搜索维度 `m`、`n`、分母幂次 `s` 与待定系数 `a_val…p_val`（按类型 `n_vars` 数量出现）。

### 5.2 自动反向（`reversed`）

原方向在幂次上限内找不到恒非负多项式时，核心自动翻转 `comparison` 重试一次；翻转成功的响应额外带 `reversed:true` 与 `note`，且 `comparison` 为翻转后的方向：

```json
{
  "success": true,
  "type": "pi",
  "comparison": ">",
  "parameters": { "m": 1, "n": 0, "s": 1, "a_val": "2", "b_val": "-4", "c_val": "2" },
  "equation": "\\pi - 3 = \\int_{0}^{1} 2\\frac{x(1-x)^{0}(1 - 2x + x^{2})}{1+x^{2}} \\, dx > 0",
  "reversed": true,
  "note": "你输入的不等号方向可能反了。原式暂未找到证明，但反向不等式可以生成积分证明。"
}
```

### 5.3 失败响应与错误码

失败统一为：

```json
{ "success": false, "error": "<code>", "message": "<中文说明>" }
```

| `error` | 触发位置 / 含义 |
| --- | --- |
| `unsupported_type` | `type` 不在 498 注册表（含把链式叶子当结构化 `type` 传入） |
| `bad_argument` | 缺必填字段、`power`/`rational` 不可解析、`comparison` 非法 |
| `no_nonnegative_polynomial` | 幂次上限内未找到恒非负多项式；原方向会先自动翻转重试，翻转仍失败才抛出 |
| `solver_timeout` | 符号积分 / 幂次搜索超时，或符号积分失败 |
| `needs_decomposition` | 复合形式超出自动分解骨架，需人工选中间有理界或扩展求解器 |
| `unknown_tool` | `dispatch_tool` 收到未注册工具名 |

### 5.4 `execute_plan` 响应

```json
{
  "success": true,
  "combined": false,
  "merged": null,
  "merge_skipped_reason": null,
  "note": "逐条求解子目标；含占位符、未解出子目标或仅一条基本型时不合并证明。",
  "results": [
    { "request": { "...": "..." }, "solved": true, "result": { "...": "单条求解结果" } }
  ]
}
```

- `results[]`：逐条子目标，`solved` 标记成败；`intermediate=true` 的占位符目标 `solved:false` 并跳过；`analytic=true` 的包络矩中间步标记 `analytic:true`。
- `merged`：全部子目标成功且可合并时为合并证明结果（`merge_plan` 同核积分体 / `merge_chain` 恒等式链），否则为 `null`；`combined` 表示是否已合并。
- `merge_skipped_reason`：如异核根式核混合求和跳过单条积分合并的原因；此时 pair/ratio 按共享中间有理界传递，仍可逐条展示。
- `pair_retry`（仅 pair/ratio 触发候选界换界重试时出现）：`{"chosen": "<最终采用的中间有理界>", "order": <实际阶数>, "candidates": ["<候选界>", …]}`；未触发时为 `null`/缺省。重试把 `max_order` 提升到 `max(入参, 12)`，成功后 `note` 追加换界说明。

---

## 6. 错误处理与反向重试（本地行为）

- 反向重试**内置于** `solve_request`：仅当原方向抛出 `no_nonnegative_polynomial` 时翻转一次重试；`unsupported_type`、`bad_argument`、`solver_timeout` 等不触发翻转。
- 因此调用方（含 `scripts/remote_client.py`）**不需要**自行做二次方向翻转；以响应中的 `reversed` / `note` 为准即可。旧远程 `/calculate` 时代的客户端二次翻转逻辑已随 HTTP 客户端一并删除。
- 复合计划中单子目标失败不会中断整条计划：`execute_plan` 记录该子目标 `solved:false` 并继续，最后在 `note`/`results` 中体现；pair/ratio 共享界首遍失败时会先按 `pair_search` 候选换界重试（见 5.4），仍失败才在 `results` 中标记。

---

## 附录 A：旧 29 类词表到本地 498 类的兼容映射与覆盖审计

上游旧版客户端（`scripts/remote_client.py` 的前身）是调用 `http://zhuyidao.net`（现 308 跳转 `https://`）的 HTTP 瘦客户端，线上首页标题为「共 29 种类型」。2026-12-12 起，本仓把该脚本**整体改写为进程内调用本地 `server/` 498 类核心的兼容客户端**：全部 `urllib`/HTTP/`--base-url`/客户端翻转逻辑已删除。外部旧服务端不在本仓、也无法由本仓删除，但其旧词表在本地核心上已全部覆盖，故按「本地已覆盖即删除旧 HTTP 路径与远程专属文档、未覆盖的请求级缺口在核心补齐」的原则处理。

旧远程 29 类权威清单（线上激活的 `data-value`，含 `varpi`/`gauss`/角度制）：

```text
pi, e, pi_n, e_q, ln_q, ln_q_square,
sin_q, cos_q, tan_q, cot_q,
sin_q_degree, cos_q_degree,
sin_pi_q, cos_pi_q,
arctan_q, arccot_q,
sinh_q, cosh_q, tanh_q, coth_q,
artanh_q, arcoth_q,
gamma, golden, catalan, zeta3, e_pi, varpi, gauss
```

覆盖审计结论（机器核对 `SUPPORTED_TYPES`=109 与上述 29 项）：

- **25 个同名精确键**：`pi, e, pi_n, e_q, ln_q, ln_q_square, sin_q, cos_q, tan_q, cot_q, sin_pi_q, cos_pi_q, arctan_q, arccot_q, sinh_q, cosh_q, tanh_q, coth_q, artanh_q, arcoth_q, gamma, golden, catalan, zeta3, e_pi`，在本地注册表中直接存在，`remote_client.py` 透传。
- **4 个别名**：`sin_q_degree` / `cos_q_degree`（度数→`sin_pi_q` / `cos_pi_q`，`q=d/180`）、`varpi`（`>`→`lemniscate`，`<`→`pi_over_varpi` 并转方向；支持任意正有理系数 `c·ϖ?r ⇔ ϖ?r/c`）、`gauss`（`decompose` ratio + `execute_plan` 双目标），路由见 2.5。显式 `π/ϖ>π/r` 比值文本由 `decompose._pi_over_varpi_plan` 约去 π 后归到同一对核。
- **请求级缺口已补齐**：`sin_q_degree 30 < 1`（有理主常数欠定系统）与 `gauss 1 > 4/5`（紧中间界）两个旧服务可成功、本地原先失败的请求，分别由 `core/solver.py` 与 `orchestrator/tools.py` 的修复覆盖，并由 `server/tests/test_sin_pi.py::test_standard_angle_rational_constant`、`server/tests/test_lemniscate.py::test_gauss_ratio_tight_lower_execute` 锁定。
- 线上旧后端实测拒绝的 `arsinh_q`、`arcosh_q`、`zeta5`、`lemniscate`、`pi_over_varpi` 等键，本地 498 类核心均支持；这些不是旧 29 类词表成员，直接用规范键。

合规说明：本仓**不调用** `zhuyidao.net` 等外部旧服务，也不逆向、抓取或复制其服务端私有系数表 / 搜索表 / 求解代码；所有模板与系数来自公开教程，符号积分在本地现场计算。外部服务是否继续运行与本仓无关；若将来要把本地 498 类通过 HTTP 暴露，需在 `server/` 之外另写适配层并部署（当前仓库无任何 Flask/FastAPI/`http.server` 服务）。

---

## 附录 B：测试与进一步阅读

- 测试：`server/tests/` 下共 **58 个** `test_*.py`（另有辅助模块 `_integral.py`，不计入；#169–#175 陆续增 `test_ein`/`test_li2`/`test_si`/`test_cin`/`test_ci`/`test_e1_ei`/`test_erf`）。设置 `PYTHONPATH=server` 后运行，例如：

  ```powershell
  $env:PYTHONPATH='server'
  python server/tests/test_basic.py
  python server/tests/test_decompose.py
  ```

  运行时需使用装有 `sympy`（1.14）与 `mpmath`（1.3）的 Python 3.13 解释器；若系统默认 `python` 缺少 `sympy`，请改用项目已验证的解释器。
- 架构、类型表、错误码与施工现状：`server/README.md`；类型逐条说明：`server/orchestrator/schema.py::TYPE_DESCRIPTIONS`；注册表：`server/specs/registry.py`。
