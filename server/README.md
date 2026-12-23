# 本地注意力计算器（server）

基于公开原理文章独立重写的本地求解核心：输入一条"常数 vs 有理数"的不等式，输出恒非负的定积分证明（LaTeX）。本目录不依赖远程服务，符号积分、系数求解、非负判定均在本地完成。

## 运行环境

- Python 3.13，依赖 `sympy`（`pip install sympy`）

## 求解核心命令行

```text
python server/cli.py --type pi --power 1 --comparison ">" --rational 3
python server/cli.py --type e --power 1 --comparison "<" --rational 3
python server/cli.py --type e --power 9 --comparison "<" --rational 25
```

参数：

| 参数 | 含义 | 示例 |
|---|---|---|
| `--type` | 不等式类型，见下方支持列表 | `pi` / `sin_q` |
| `--power` | `pi`/`e` 为有理系数；其余类型为自变量 `q`（有理数） | `1`、`8`、`3/5` |
| `--comparison` | 不等号 | `>` / `<` |
| `--rational` | 右端有理数，整数或分数 | `3`、`25`、`19/7` |
| `--max-order` | 幂次搜索上限（默认 6） | `6` |

已接入类型：

| 类型 | 含义 | power 角色 |
|---|---|---|
| `pi` / `e` | π、e 与有理数比较 | 系数 |
| `e_q` | `e^q` 与有理数比较 | 自变量 q |
| `ln_q` | `ln q`（q>1）与有理数比较 | 自变量 q |
| `ln_q_square` | `(ln q)²`（q>1，n=2 原型）与有理数比较 | 自变量 q |
| `ln_q_cube` | `(ln q)³`（q>1，n=3 原型）与有理数比较 | 自变量 q |
| `ln_q_fourth` | `(ln q)⁴`（q>1，n=4 原型）与有理数比较 | 自变量 q |
| `ln_q_fifth` | `(ln q)⁵`（q>1，n=5 原型）与有理数比较 | 自变量 q |
| `ln_q_sixth` | `(ln q)⁶`（q>1，n=6 原型）与有理数比较 | 自变量 q |
| `ln_q_seventh` | `(ln q)⁷`（q>1，n=7 原型）与有理数比较 | 自变量 q |
| `ln_q_eighth` | `(ln q)⁸`（q>1，n=8 原型）与有理数比较 | 自变量 q |
| `ln_q_ninth` | `(ln q)⁹`（q>1，n=9 原型）与有理数比较 | 自变量 q |
| `ln_q_tenth` | `(ln q)¹⁰`（q>1，n=10 原型）与有理数比较 | 自变量 q |
| `ln_q_eleventh` | `(ln q)¹¹`（q>1，n=11 原型）与有理数比较 | 自变量 q |
| `sin_q` / `cos_q` | `sin q` / `cos q` 与有理数比较 | 自变量 q |
| `sinh_q` / `cosh_q` | `sinh q` / `cosh q` 与有理数比较 | 自变量 q |
| `tan_q` / `cot_q` | `tan q` / `cot q` 与有理数比较（双基准线性组合目标式） | 自变量 q |
| `tanh_q` / `coth_q` | `tanh q` / `coth q` 与有理数比较 | 自变量 q |
| `arctan_q` / `arccot_q` | `arctan q` / `arccot q` 与有理数比较 | 自变量 q |
| `artanh_q` / `arcoth_q` | `artanh q` / `arcoth q`（对数变换归约到 `ln q̃`）与有理数比较 | 自变量 q |
| `arsinh_q` | `arsinh q`（q>0，平方根核）与有理数比较 | 自变量 q |
| `arcosh_q` | `arcosh q`（q>1，系数域 Q(√(q²−1))，平方根核）与有理数比较 | 自变量 q |
| `arcsin_q` | `arcsin q`（0<q<1，平方根核）与有理数比较 | 自变量 q |
| `e_pi` | `e^{qπ}`（q 为有理数，q=1 即 e^π；核区间 [0,π]）与有理数比较 | 自变量 q |
| `cos_pi_q` | `cos(πq)`（0<q<1/2；核区间 [0,π/2]）与有理数比较 | 自变量 q |
| `e_sin_q` / `e_cos_q` | `e^{q1}·sin q2` / `e^{q1}·cos q2`（双参数：`power`=q1，`power2`=q2）与有理数比较 | 自变量 q1、q2 |
| `zeta3` | 阿培里常数 `ζ(3)`（`ln²x/(1+x²)` 核）与有理数比较 | 常数 |
| `zeta5` | 黎曼 `ζ(5)`（`ln⁴x/(1+x²)` 核）与有理数比较 | 常数 |
| `zeta7` | 黎曼 `ζ(7)`（`ln⁶x/(1+x²)` 核）与有理数比较 | 常数 |
| `zeta9` | 黎曼 `ζ(9)`（`ln⁸x/(1+x²)` 核）与有理数比较 | 常数 |
| `zeta11` | 黎曼 `ζ(11)`（`ln¹⁰x/(1+x²)` 核）与有理数比较 | 常数 |
| `zeta13`/`zeta15`/`zeta17`/`zeta19`/`zeta21`/`zeta23`/`zeta25`/`zeta27`/`zeta29`/`zeta31`/`zeta33`/`zeta35`/`zeta37`/`zeta39`/`zeta41`/`zeta43`/`zeta45`/`zeta47`/`zeta49`/`zeta51`/`zeta53`/`zeta55`/`zeta57`/`zeta59`/`zeta61`/`zeta63`/`zeta65`/`zeta67`/`zeta69`/`zeta71`/`zeta73`/`zeta75`/`zeta77`/`zeta79`/`zeta81`/`zeta83`/`zeta85`/`zeta87`/`zeta89`/`zeta91`/`zeta93`/`zeta95`/`zeta97`/`zeta99`/`zeta101`/`zeta103`/`zeta105`/`zeta107`/`zeta109`/`zeta111`/`zeta113`/`zeta115`/`zeta117`/`zeta119`/`zeta121`/`zeta123`/`zeta125`/`zeta127`/`zeta129`/`zeta131`/`zeta133`/`zeta135`/`zeta137`/`zeta139`/`zeta141`/`zeta143`/`zeta145`/`zeta147`/`zeta149`/`zeta151`/`zeta153`/`zeta155`/`zeta157`/`zeta159`/`zeta161`/`zeta163`/`zeta165`/`zeta167`/`zeta169`/`zeta171`/`zeta173`/`zeta175`/`zeta177`/`zeta179`/`zeta181`/`zeta183`/`zeta185`/`zeta187`/`zeta189`/`zeta191`/`zeta193`/`zeta195`/`zeta197`/`zeta199`/`zeta201`/`zeta203`/`zeta205`/`zeta207`/`zeta209`/`zeta211`/`zeta213`/`zeta215`/`zeta217`/`zeta219`/`zeta221`/`zeta223`/`zeta225`/`zeta227`/`zeta229`/`zeta231`/`zeta233`/`zeta235`/`zeta237`/`zeta239`/`zeta241`/`zeta243`/`zeta245`/`zeta247`/`zeta249`/`zeta251`/`zeta253`/`zeta255`/`zeta257`/`zeta259`/`zeta261`/`zeta263`/`zeta265`/`zeta267`/`zeta269`/`zeta271`/`zeta273`/`zeta275`/`zeta277`/`zeta279`/`zeta281`/`zeta283`/`zeta285`/`zeta287`/`zeta289`/`zeta291`/`zeta293`/`zeta295`/`zeta297`/`zeta299`/`zeta301`/`zeta303`/`zeta305`/`zeta307`/`zeta309`/`zeta311`/`zeta313`/`zeta315`/`zeta317`/`zeta319`/`zeta321`/`zeta323`/`zeta325`/`zeta327`/`zeta329`/`zeta331`/`zeta333`/`zeta335`/`zeta337`/`zeta339`/`zeta341`/`zeta343`/`zeta345`/`zeta347`/`zeta349`/`zeta351`/`zeta353`/`zeta355`/`zeta357`/`zeta359`/`zeta361`/`zeta363`/`zeta365`/`zeta367`/`zeta369`/`zeta371`/`zeta373`/`zeta375`/`zeta377`/`zeta379`/`zeta381`/`zeta383`/`zeta385`/`zeta387`/`zeta389`/`zeta391`/`zeta393`/`zeta395`/`zeta397`/`zeta399`/`zeta401`/`zeta403`/`zeta405`/`zeta407`/`zeta409`/`zeta411`/`zeta413`/`zeta415`/`zeta417`/`zeta419`/`zeta421`/`zeta423`/`zeta425`/`zeta427`/`zeta429`/`zeta431`/`zeta433`/`zeta435`/`zeta437`/`zeta439`/`zeta441`/`zeta443`/`zeta445`/`zeta447`/`zeta449`/`zeta451`/`zeta453`/`zeta455`/`zeta457`/`zeta459`/`zeta461`/`zeta463`/`zeta465`/`zeta467`/`zeta469`/`zeta471`/`zeta473`/`zeta475`/`zeta477`/`zeta479`/`zeta481`/`zeta483`/`zeta485`/`zeta487`/`zeta489`/`zeta491`/`zeta493`/`zeta495`/`zeta497`/`zeta499`/`zeta501`/`zeta503`/`zeta505`/`zeta507`/`zeta509`/`zeta511`/`zeta513`/`zeta515`/`zeta517`/`zeta519`/`zeta521`/`zeta523`/`zeta525`/`zeta527`/`zeta529`/`zeta531`/`zeta533`/`zeta535`/`zeta537`/`zeta539`/`zeta541`/`zeta543`/`zeta545`/`zeta547`/`zeta549`/`zeta551`/`zeta553`/`zeta555`/`zeta557`/`zeta559`/`zeta561`/`zeta563`/`zeta565`/`zeta567`/`zeta569`/`zeta571`/`zeta573`/`zeta575`/`zeta577`/`zeta579`/`zeta581`/`zeta583`/`zeta585`/`zeta587`/`zeta589`/`zeta591`/`zeta593`/`zeta595`/`zeta597`/`zeta599`/`zeta601`/`zeta603`/`zeta605`/`zeta607`/`zeta609`/`zeta611`/`zeta613`/`zeta615`/`zeta617`/`zeta619`/`zeta621`/`zeta623`/`zeta625`/`zeta627`/`zeta629`/`zeta631`/`zeta633`/`zeta635`/`zeta637`/`zeta639`/`zeta641`/`zeta643`/`zeta645`/`zeta647`/`zeta649`/`zeta651`/`zeta653`/`zeta655`/`zeta657`/`zeta659`/`zeta661`/`zeta663`/`zeta665`/`zeta667`/`zeta669`/`zeta671`/`zeta673`/`zeta675`/`zeta677`/`zeta679`/`zeta681`/`zeta683`/`zeta685`/`zeta687`/`zeta689`/`zeta691`/`zeta693`/`zeta695`/`zeta697`/`zeta699`/`zeta701`/`zeta703`/`zeta705`/`zeta707`/`zeta709`/`zeta711`/`zeta713`/`zeta715`/`zeta717`/`zeta719`/`zeta721`/`zeta723`/`zeta725`/`zeta727`/`zeta729`/`zeta731`/`zeta733`/`zeta735`/`zeta737`/`zeta739`/`zeta741`/`zeta743`/`zeta745`/`zeta747`/`zeta749`/`zeta751`/`zeta753`/`zeta755`/`zeta757`/`zeta759`/`zeta761`/`zeta763`/`zeta765`/`zeta767`/`zeta769`/`zeta771`/`zeta773`/`zeta775`/`zeta777`/`zeta779`/`zeta781`/`zeta783`/`zeta785`/`zeta787`/`zeta789`/`zeta791`/`zeta793`/`zeta795`/`zeta797`/`zeta799`/`zeta801`/`zeta803`/`zeta805`/`zeta807`/`zeta809`/`zeta811`/`zeta813`/`zeta815`/`zeta817`/`zeta819`/`zeta821`/`zeta823`/`zeta825`/`zeta827`/`zeta829`/`zeta831`/`zeta833`/`zeta835`/`zeta837`/`zeta839`/`zeta841`/`zeta843`/`zeta845`/`zeta847`/`zeta849`/`zeta851`/`zeta853`/`zeta855`/`zeta857`/`zeta859`/`zeta861`/`zeta863`/`zeta865`/`zeta867`/`zeta869`/`zeta871` | 黎曼 `ζ(13…871)`（`ln^{s−1}x/(1+x²)` 核，奇次工厂可续挂）与有理数比较 | 常数 |
| `catalan` | 卡塔兰常数 `C`（`ln(1/x)/(1+x²)` 核）与有理数比较 | 常数 |
| `pi_n` | π 的幂 `π^N`（N 为整数≥2，`ln^{N−1}(1/x)/(1+x²)` 核）与有理数比较 | 幂次 N |
| `psi13` | 三对数 `ψ′(1/3)`（`ln(1/x)/(1+x+x²)` 核，辅助基准 π²；π² 两段相加链上下界端到端出证）与有理数比较 | 常数 |
| `pow_q` | 有理幂 `q1^{q2}`（q1>1、q2>0 有理数，双参数：`power`=q1，`power2`=q2）与有理数比较 | 自变量 q1、q2 |
| `gamma` | 欧拉常数 `γ`（`1/ln x + 1/(1−x)` 奇性核；k=1,2,3 多阶包络矩 + ln(k+1) 残差链式界端到端出证）与有理数比较 | 常数 |

> `arcosh q` 经 Route A 二次数域系数升级后接入：求解器系数域从 ℚ 扩到
> `K=Q(√(q²−1))`，目标差式的无理系数 `1/√(q²−1)` 落在 K 内，规格见
> `specs/inv_hypersqrt.py`，K 元素层见 `core/quadratic.py`。

成功响应：

```json
{
  "success": true,
  "type": "e",
  "comparison": "<",
  "parameters": {"m": 1, "n": 1, "a_val": "3", "b_val": "-2", "c_val": "0"},
  "equation": "25 - 9 e = \\int_0^1 x(1-x)(3 - 2x)e^{x} \\, dx > 0"
}
```

若原方向无解，会自动翻转不等号重试一次，并在响应中带 `reversed: true` 与提示文案。

## 编排层（LLM 接入）

编排层把自然语言或结构化请求路由到求解核心，供本地 LLM 以函数调用方式使用。

### 直接调用

```text
# 自然语言
python server/orchestrator/agent.py --text "证明 π > 3"
python server/orchestrator/agent.py --text "25 > 9e"

# 结构化 JSON
python server/orchestrator/agent.py --json '{"type":"e","power":"9","comparison":"<","rational":"25"}'
```

### 工具接口

`orchestrator/tools.py` 导出可直接挂到 LLM function-calling 的定义与分发表：

- `solve_basic_inequality(type, power, comparison, rational)`：求解一条基本型不等式；
- `list_supported_types()`：列出当前支持的类型；
- `decompose_inequality(expression)`：对复合不等式做结构分类，返回拆分计划；
- `execute_plan(goals)`：逐条求解子目标；全部成功后自动合并为单条积分证明并复核等式。

基本型参数契约见 `orchestrator/schema.py` 中的 `REQUEST_SCHEMA`：

| 字段 | 说明 |
|---|---|
| `type` | 见上方已接入类型列表 |
| `power` | `pi`/`e` 为系数；其余类型为自变量 `q`，整数或分数 |
| `comparison` | `>` / `<` |
| `rational` | 右端有理数，整数或分数 |

Python 内部分发：

```python
from orchestrator.agent import dispatch_tool
result = dispatch_tool("solve_basic_inequality",
                       {"type": "pi", "power": "1", "comparison": ">", "rational": "3"})
```

### 复合不等式分解骨架

`orchestrator/decompose.py` 按文章的拆分技巧把不等式分成四类：

| 计划类型 | 识别形式 | 拆分方式 |
|---|---|---|
| `basic` | 叶子 vs 有理数 | 直接交求解核心 |
| `pair` | 两个叶子比较（如 `π > e`） | 取中间有理数 `c`，拆成两条同向基本型 |
| `ratio` | 比值 `A/B ? r`（如 `e/π < 79/91`） | 分母为正时交叉相乘为 `A ? r·B`，再按 pair 拆分 |
| `product` | 乘积 `A·B ? r`（如 `π·e > 22`） | 选正有理界 `p1·p2 = r`，拆成 `A ? p1`、`B ? p2` |

计划结构：`sub_goals`（基本型子目标）、`assumptions`（符号/正值假设）、`inference`（推导链）、
`children`（递归挂接的子结构分解计划）、`transform`（结构化变形提示，如幂次取对数）。
选界阶段用数值逼近估算两侧叶子，Stern–Brocot 自动把中间值 `c`、乘积界 `p1·p2=r` 回填为具体有理数；
估算失败或搜不到小分母有理数时回退保留占位符（`c`、`p1`、`p2`），`execute_plan` 会跳过这类占位子目标。
括号包裹的复合项会先剥离配对的最外层括号再识别；纯有理数乘积自动折叠为有理数叶子。比值/乘积含复合结构时，
在比较上下文中递归拆分（乘积因子各自对界、比值归约为 `分子 ? r·分母`），嵌套子计划中可执行的基本型子目标
逐层提升到父计划 `sub_goals`（标记 `promoted`），可直接交 `execute_plan` 逐条求解；纯有理因子的比较
属算术核验，不生成基本型子目标。
超出骨架范围（幂次嵌套、对数/指数套非有理数自变量、比值套比值）返回
`needs_decomposition` 与原因。

## 错误码

| 错误码 | 含义 |
|---|---|
| `unsupported_type` | 类型不在本地支持列表 |
| `bad_argument` | 系数/有理数格式非法 |
| `no_nonnegative_polynomial` | 幂次上限内未找到恒非负多项式 |
| `solver_timeout` | 符号积分失败 |
| `needs_decomposition` | 复合形式，需先分解为基本型（编排层） |

## 代码结构

```
server/
├── cli.py                     # 求解核心命令行入口
├── core/
│   ├── solver.py              # 通用流水线：积分→匹配→求解→校验→搜索
│   ├── nonnegative.py         # 一次/二次多项式非负判定
│   ├── rational.py            # 有理数解析（全程精确运算）
│   ├── quadratic.py           # 二次数域 K=Q(√d) 元素层（Route A 系数域升级）
│   └── latex.py               # 积分式排版化简（公分母、因子规范化）
├── specs/
│   ├── registry.py            # 类型注册表
│   ├── pi.py / e.py           # π、e 基础模板
│   ├── exp_log.py             # e_q、ln_q 模板
│   ├── hyper_trig.py         # sin/cos/sinh/cosh 模板工厂
│   ├── quotient.py            # tan/cot/tanh/coth 双基准组合模板
│   ├── arc_tan.py             # arctan/arccot 模板（simplify 后处理收敛复对数）
│   ├── inv_hyper.py           # artanh/arcoth 模板（对数变换归约到 ln q̃）
│   └── inv_hypersqrt.py       # arsinh / arcosh 平方根核模板（arcosh 走 K=Q(√d) 系数域）
├── orchestrator/
│   ├── schema.py              # 类型枚举、参数 JSON Schema、请求结构
│   ├── parser.py              # 确定性文本解析兜底（pi/e 基本型）
│   ├── expression.py          # 表达式识别：叶子/乘积/比值/幂次/差式节点
│   ├── decompose.py           # 分解规划：basic/pair/ratio/product/deferred
│   ├── bounds.py              # Stern–Brocot 有理界与乘积界拆分
│   ├── merge.py               # 多条子目标积分线性合并骨架
│   ├── tools.py               # LLM 工具定义与分发表
│   └── agent.py               # 编排入口：校验→路由→求解/分解
└── tests/
    ├── test_basic.py          # pi/e 验收用例
    ├── test_batch_b.py        # 批次 B 类型验收用例
    ├── test_quotient.py       # 商类双基准组合验收用例
    ├── test_bounds.py          # 有理界选取用例
    ├── test_merge.py           # 积分合并骨架用例
    ├── test_orchestrator.py   # 编排层解析与分发用例
    ├── test_decompose.py      # 分解骨架分类与计划执行用例
    ├── test_arctan.py         # arctan/arccot 文章示例验收用例
    ├── test_inv_hyper.py      # artanh/arcoth 文章示例验收用例
    ├── test_inv_hypersqrt.py  # arsinh / arcosh 平方根核文章示例验收用例
    └── test_quadratic.py       # 二次数域 K=Q(√d) 元素层单元用例
```

## 求解原理

1. 按类型选择积分模板，被积函数拆成"天然非负因子 × 待定多项式"；
2. SymPy 符号积分，结果整理为目标常数、辅助基准项（如 ln2）与有理数的线性组合；
3. 对比系数列线性方程组，解出待定有理数系数；
4. 按区间端点 / 对称轴规则判定多项式在 `[0,1]` 恒非负；
5. 不满足则增大幂次 `m,n` 重试；通过后拼装 LaTeX 积分式。

排版化简：因子统一写成 `(1-x)`，多项式按升幂排列，公分母提到积分式外，常数项为 1 时省略，`a=0` 时提出公因子 `x`。

## 当前限制

已接入 498 类：`pi`、`e`、`e_q`、`e_pi`、`e_sin_q`、`e_cos_q`、`ln_q`、`ln_q_square`、`ln_q_cube`、`ln_q_fourth`、`ln_q_fifth`、`ln_q_sixth`、`ln_q_seventh`、`ln_q_eighth`、`ln_q_ninth`、`ln_q_tenth`、`ln_q_eleventh`、`ln_q_twelfth`、`ln_q_thirteenth`、`ln_q_fourteenth`、`ln_q_fifteenth`、`ln_q_sixteenth`、`ln_q_seventeenth`、`ln_q_eighteenth`、`ln_q_nineteenth`、`ln_q_twentieth`、`ln_q_twentyfirst`、`ln_q_twentysecond`、`ln_q_twentythird`、`sin_q`、`cos_q`、`cos_pi_q`、`sin_pi_q`、`sinh_q`、`cosh_q`、
`tan_q`、`cot_q`、`tanh_q`、`coth_q`、`arctan_q`、`arccot_q`、`artanh_q`、`arcoth_q`、
`arsinh_q`、`arcosh_q`、`arcsin_q`、`zeta3`、`zeta5`、`zeta7`、`zeta9`、`zeta11`、`zeta13`、`zeta15`、`zeta17`、`zeta19`、`zeta21`、`zeta23`、`zeta25`、`zeta27`、`zeta29`、`zeta31`、`zeta33`、`zeta35`、`zeta37`、`zeta39`、`zeta41`、`zeta43`、`zeta45`、`zeta47`、`zeta49`、`zeta51`、`zeta53`、`zeta55`、`zeta57`、`zeta59`、`zeta61`、`zeta63`、`zeta65`、`zeta67`、`zeta69`、`zeta71`、`zeta73`、`zeta75`、`zeta77`、`zeta79`、`zeta81`、`zeta83`、`zeta85`、`zeta87`、`zeta89`、`zeta91`、`zeta93`、`zeta95`、`zeta97`、`zeta99`、`zeta101`、`zeta103`、`zeta105`、`zeta107`、`zeta109`、`zeta111`、`zeta113`、`zeta115`、`zeta117`、`zeta119`、`zeta121`、`zeta123`、`zeta125`、`zeta127`、`zeta129`、`zeta131`、`zeta133`、`zeta135`、`zeta137`、`zeta139`、`zeta141`、`zeta143`、`zeta145`、`zeta147`、`zeta149`、`zeta151`、`zeta153`、`zeta155`、`zeta157`、`zeta159`、`zeta161`、`zeta163`、`zeta165`、`zeta167`、`zeta169`、`zeta171`、`zeta173`、`zeta175`、`zeta177`、`zeta179`、`zeta181`、`zeta183`、`zeta185`、`zeta187`、`zeta189`、`zeta191`、`zeta193`、`zeta195`、`zeta197`、`zeta199`、`zeta201`、`zeta203`、`zeta205`、`zeta207`、`zeta209`、`zeta211`、`zeta213`、`zeta215`、`zeta217`、`zeta219`、`zeta221`、`zeta223`、`zeta225`、`zeta227`、`zeta229`、`zeta231`、`zeta233`、`zeta235`、`zeta237`、`zeta239`、`zeta241`、`zeta243`、`zeta245`、`zeta247`、`zeta249`、`zeta251`、`zeta253`、`zeta255`、`zeta257`、`zeta259`、`zeta261`、`zeta263`、`zeta265`、`zeta267`、`zeta269`、`zeta271`、`zeta273`、`zeta275`、`zeta277`、`zeta279`、`zeta281`、`zeta283`、`zeta285`、`zeta287`、`zeta289`、`zeta291`、`zeta293`、`zeta295`、`zeta297`、`zeta299`、`zeta301`、`zeta303`、`zeta305`、`zeta307`、`zeta309`、`zeta311`、`zeta313`、`zeta315`、`zeta317`、`zeta319`、`zeta321`、`zeta323`、`zeta325`、`zeta327`、`zeta329`、`zeta331`、`zeta333`、`zeta335`、`zeta337`、`zeta339`、`zeta341`、`zeta343`、`zeta345`、`zeta347`、`zeta349`、`zeta351`、`zeta353`、`zeta355`、`zeta357`、`zeta359`、`zeta361`、`zeta363`、`zeta365`、`zeta367`、`zeta369`、`zeta371`、`zeta373`、`zeta375`、`zeta377`、`zeta379`、`zeta381`、`zeta383`、`zeta385`、`zeta387`、`zeta389`、`zeta391`、`zeta393`、`zeta395`、`zeta397`、`zeta399`、`zeta401`、`zeta403`、`zeta405`、`zeta407`、`zeta409`、`zeta411`、`zeta413`、`zeta415`、`zeta417`、`zeta419`、`zeta421`、`zeta423`、`zeta425`、`zeta427`、`zeta429`、`zeta431`、`zeta433`、`zeta435`、`zeta437`、`zeta439`、`zeta441`、`zeta443`、`zeta445`、`zeta447`、`zeta449`、`zeta451`、`zeta453`、`zeta455`、`zeta457`、`zeta459`、`zeta461`、`zeta463`、`zeta465`、`zeta467`、`zeta469`、`zeta471`、`zeta473`、`zeta475`、`zeta477`、`zeta479`、`zeta481`、`zeta483`、`zeta485`、`zeta487`、`zeta489`、`zeta491`、`zeta493`、`zeta495`、`zeta497`、`zeta499`、`zeta501`、`zeta503`、`zeta505`、`zeta507`、`zeta509`、`zeta511`、`zeta513`、`zeta515`、`zeta517`、`zeta519`、`zeta521`、`zeta523`、`zeta525`、`zeta527`、`zeta529`、`zeta531`、`zeta533`、`zeta535`、`zeta537`、`zeta539`、`zeta541`、`zeta543`、`zeta545`、`zeta547`、`zeta549`、`zeta551`、`zeta553`、`zeta555`、`zeta557`、`zeta559`、`zeta561`、`zeta563`、`zeta565`、`zeta567`、`zeta569`、`zeta571`、`zeta573`、`zeta575`、`zeta577`、`zeta579`、`zeta581`、`zeta583`、`zeta585`、`zeta587`、`zeta589`、`zeta591`、`zeta593`、`zeta595`、`zeta597`、`zeta599`、`zeta601`、`zeta603`、`zeta605`、`zeta607`、`zeta609`、`zeta611`、`zeta613`、`zeta615`、`zeta617`、`zeta619`、`zeta621`、`zeta623`、`zeta625`、`zeta627`、`zeta629`、`zeta631`、`zeta633`、`zeta635`、`zeta637`、`zeta639`、`zeta641`、`zeta643`、`zeta645`、`zeta647`、`zeta649`、`zeta651`、`zeta653`、`zeta655`、`zeta657`、`zeta659`、`zeta661`、`zeta663`、`zeta665`、`zeta667`、`zeta669`、`zeta671`、`zeta673`、`zeta675`、`zeta677`、`zeta679`、`zeta681`、`zeta683`、`zeta685`、`zeta687`、`zeta689`、`zeta691`、`zeta693`、`zeta695`、`zeta697`、`zeta699`、`zeta701`、`zeta703`、`zeta705`、`zeta707`、`zeta709`、`zeta711`、`zeta713`、`zeta715`、`zeta717`、`zeta719`、`zeta721`、`zeta723`、`zeta725`、`zeta727`、`zeta729`、`zeta731`、`zeta733`、`zeta735`、`zeta737`、`zeta739`、`zeta741`、`zeta743`、`zeta745`、`zeta747`、`zeta749`、`zeta751`、`zeta753`、`zeta755`、`zeta757`、`zeta759`、`zeta761`、`zeta763`、`zeta765`、`zeta767`、`zeta769`、`zeta771`、`zeta773`、`zeta775`、`zeta777`、`zeta779`、`zeta781`、`zeta783`、`zeta785`、`zeta787`、`zeta789`、`zeta791`、`zeta793`、`zeta795`、`zeta797`、`zeta799`、`zeta801`、`zeta803`、`zeta805`、`zeta807`、`zeta809`、`zeta811`、`zeta813`、`zeta815`、`zeta817`、`zeta819`、`zeta821`、`zeta823`、`zeta825`、`zeta827`、`zeta829`、`zeta831`、`zeta833`、`zeta835`、`zeta837`、`zeta839`、`zeta841`、`zeta843`、`zeta845`、`zeta847`、`zeta849`、`zeta851`、`zeta853`、`zeta855`、`zeta857`、`zeta859`、`zeta861`、`zeta863`、`zeta865`、`zeta867`、`zeta869`、`zeta871`（奇次工厂可续挂）、`catalan`、`pi_n`、`psi13`、`pow_q`、`gamma`、`golden`、`lemniscate`（ϖ，下界型）、`pi_over_varpi`（π/ϖ 双基准核，补 ϖ 上界；G=ϖ/π 为比值 pair，无独立规格）、`ein_q`/`ein_q_upper`（Ein(q) 指数积分下界核 + 上界辅助核，`<` 方向由 decompose 自动路由）、`li2_q`/`li2_q_upper`（Li₂(q) 二重对数，0<q<1，下界核 ln(1/(1−qx)) + 上界辅助核 qx/(1−qx)+ln(1−qx)，`<` 方向由 decompose 自动路由）、`si_q`/`si_q_upper`（Si(q) 正弦积分，q>0，下界核 sin(qx) + 上界辅助核 qx−sin(qx)，`<` 方向由 decompose 自动路由）、`cin_q`/`cin_q_upper`（Cin(q) 余弦积分，q>0，下界核 1−cos(qx) + 上界辅助核 q²x²/2−1+cos(qx)，`<` 方向由 decompose 自动路由；Ci 已由 γ+ln q−Cin 加法链落地，见下）、`erfpi_q`（ERFPI=√π·erf(q)=2q∫₀¹e^{−q²x²}dx 高斯核下界，q>0，n_vars=3 二次多项式非负，只证 ERFPI(q)>r；用户态 `erf(q)` 走 `erf_q` 链叶子平方有理链，见下；上界方向待补）。
另有 `arccos_q`、`psi12`、`psi14`、`psi34`、`ln_pi`、`ci_q`、`e1_q`、`ei_q`、`erf_q` 九个链式叶子（不进注册表基本型，经恒等式/单调链拆成上述基本型子目标合并出证）。

求解器已支持：多基准项带理数系数的线性组合目标式、积分闭式缓存、墙钟超时保护、
多项式系数公因子提取、`ln_q` 分母幂次 `s` 升幂搜索、积分结果后处理钩子（arctan 类用
`simplify` 把复对数收敛回 `atan` 基准项）、按规格配置积分区间（缺省 `[0,1]`，`e_pi` 用
`[0,π]`，`cos_pi_q` 用 `[0,π/2]`）、双参数类型（`power`=q1、`power2`=q2，见 `e_sin_q`/`e_cos_q`）。

尚未接入（按施工计划后续推进）：

- `ln_q_square`（(ln q)²）至 `ln_q_sixteenth`（(ln q)¹⁶，n=2…16）与 `golden`（φ）已落地；n=16 三界 `>1/353`、`<1/352`、`>1/354` 均在 m=1,n=36 出证（`max_order=40`，矩助手新增 `_M_CACHE` 单单项式缓存剪枝，冷启动首条约 78s）；n=17 同型落地 `ln_q_seventeenth`（(ln q)¹⁷，n=2…17），q=2 三界 `>1/509`、`<1/508`、`>1/510` 均在 m=1,n=39 出证（`max_order=43`，冷启动首条约 82s、预热后约 28s，系数约 100 位）；n=18 同型落地 `ln_q_eighteenth`（(ln q)¹⁸，n=2…18），q=2 三界 `>1/734`、`<1/733`、`>1/735` 均在 m=1,n=41 出证（`max_order=45`，冷启动首条约 172s、缓存预热后约 75s/58s，系数约 224–230 位）；n=19 同型落地 `ln_q_nineteenth`（(ln q)¹⁹，n=2…19），q=2 三界 `>1/1058`、`<1/1057`、`>1/1059` 均在 m=1,n=44 出证（`max_order=48`，可行性探针冷启动首条约 214s、缓存预热后约 94s/105s，系数约 240–244 位）；n=20 同型落地 `ln_q_twentieth`（(ln q)²⁰，n=2…20），q=2 三界 `>1/1526`、`<1/1525`、`>1/1600` 均在 m=1,n=47 出证（`max_order=56`，探针冷启动首条约 259s、缓存预热后约 118–135s，系数约 264–266 位）；n=21 同型落地 `ln_q_twentyfirst`（(ln q)²¹，n=2…21），q=2 三界 `>1/2202`、`<1/2201`、`>1/4000` 均在 m=1,n=50 出证（`max_order=64`，探针冷启动首条约 304s、缓存预热后约 122–131s，系数约 281–287 位）；n=22 同型落地 `ln_q_twentysecond`（(ln q)²²，n=2…22），q=2 三界 `>1/3176`、`<1/3175`、`>1/4000` 均在 m=1,n=53 出证（`max_order=68`，探针冷启动首条约 328s、缓存预热后约 152–174s，系数约 307–311 位）；n=23 同型落地 `ln_q_twentythird`（(ln q)²³，n=2…23），q=2 三界 `>1/4582`、`<1/4581`、`>1/6000` 均在 m=1,n=56 出证（`max_order=71`，界值探针七候选含近紧/紧界均 n=56，单候选约 192–394s，系数约 317–324 位）；`lemniscate`（ϖ）下界型与 `pi_over_varpi`（π/ϖ 双基准核，补 ϖ 上界 `ϖ<r`）均已端到端出证，G=ϖ/π 走比值 pair 路由，ϖ 上界子目标已由 `_leaf_request` 改发 `pi_over_varpi`（下界仍 lemniscate），根式核混合 pair 由 `merge_safe` 守卫跳过单条积分合并、逐条出证后传递，`ϖ/π<1` 端到端通过；2026-12-12 再补带系数 ϖ（`c·ϖ?r ⇔ ϖ?r/c`，parser 归一化、客户端透传）与显式 `π/ϖ>π/r` 比值文本（`decompose._pi_over_varpi_plan` 约去 π 归核）路由，`ϖ/π`（G）仍走 pair；同日增闭式引导直出高 m 紧上界（`ϖ<2.63` m=125、`ϖ<2.625` m=335，秒级，绕过暴力搜索 `max_order=20` 硬顶，候选仍过非负+严格等式校验，假上界如实拒绝）并支持小数右端（`ϖ<2.63`、CLI `--rational 2.63` 精确转分数）；Γ 分数等其余特殊常数仍属批次 C；
- `gamma`（欧拉常数 γ）多阶包络矩链式界已端到端打通：k=1,2,3 包络矩闭式 + ln(k+1) 残差 ln_q 子目标，
  链式合并出 γ 的有理界（γ>1/2、γ<7/10、γ>4/7、γ<3/5）；更紧界受子目标量级限制；
- `ln A`（葛莱佘-金可林常数对数）递延：核 `x^n(1−x)^n(a+bx)/((1+x)² ln(1/x))` 结果跨
  ln A、ln π、ln q、1；`ln A=1/12−ζ′(−1)`，函数方程折到 `[ln(2π)+γ−ζ′(2)/ζ(2)]/12`。
  已解除：ln(2π)=ln2+lnπ 子链随 lnπ 链落地；混合组合内商基准（可加性 Div 原子）核心已落地
  （`_decompose`/`_solve_one` 支持 Div 主原子与「Div+其余基准」混合线性目标，`tests/test_div_atom.py` 锁定）。
  剩余硬卡点：ζ′(2) 导数原子的端到端有理界出证（几何级数矩只出未微分 ζ(k)，领头系数锁定，详见 `server/docs/剩余类型盘点.md`）；
- `ln π` 单调链已落地：ln 严格递增，π 端点界经 ln 单调传给端点对数归 `ln_q`，`11/10<lnπ<7/6` 端到端出证；直接核 `1/((1+x)ln(1/x))` 矩非初等；
- `sin_pi_q`/`cos_pi_q` 已接入：振荡闭式递推助手（助手 D，`core/integrals/oscillatory.py`）用复指数矩 +
  sin^r 傅里叶展开，端点谐波经取实部与余角/诱导公式折回单一 `sin/cos(πq)` 基准原子；叶子解析已识别
  `sin(π/7)`、`cos(2π/9)` 等 `sin/cos(πq)` 写法；文章
  `cos 40°>3/4`、`sin(π/7)<4/9` 端到端出证通过，二阶振荡核闭式约 1s 级（通用积分 >180s）。
- `arccos_q`：直接核待定系数含无理 `√(1−q²)`（同 arcosh 阻塞）；走链式界归约——`arccos q = π/2 − arcsin q`，
  规划层拆成 `arcsin_q` 与 `pi` 两条加权子目标（π 侧权重 1/2），链式合并按恒等式复核加权目标差；
  宽松界端到端出证通过；紧界受子目标现场积分量级限制。
- `e_sin_q`/`e_cos_q`：双参数规格、请求 schema 与文本叶子识别已贯通（`e^{q1}·sin/cos q2` 直接归约为双参基本型，
  乘积因子 `e^q1·sin/cos q2` 亦合并到同一叶子）。复指数闭式递推助手（助手 A）已接入核心钩子，
  闭式与 sympy 通用积分逐项差为 0；文章量级 `e³sin(3/5)>20/3` 端到端出证由 ~135s 降至约 1s。
  双曲 `sinh_q`/`cosh_q` 亦挂助手 A：由 `e^{±qx}` 两条纯指数积分组合，闭式与通用积分差为 0。
- `zeta3`/`zeta5`/`zeta7`/`zeta9`/`zeta11`/`catalan`/`pi_n` 已接入：几何级数 + Hurwitz-η / Dirichlet-β 归约助手（助手 B）已挂核心钩子，
  ζ(3) 两行、ζ(5) 四行、Catalan 一行、π²/π³/π⁴/π⁵ 八行闭式与文章表差为 0，ζ(7)…ζ(871) 高阶 ln^{s−1}x 核与数值积分一致；宽松界
  全部奇 `ζ(s)>1`、`C<1`、`π²>9`、`π³<32`、`π⁴<98`、`π⁵>300` 端到端出证通过。π 幂归约：偶次走
  η(N)→ζ(偶) 闭式，奇次走 β(N) 欧拉数闭式；助手设计见 `server/docs/积分提速助手设计.md`；
- `psi13`（ψ′(1/3)）三向分母原型已接入：助手 C 按模 3 等差级数归约到 ψ′(1/3)+π²+有理，文章 n=0,1,2 三行闭式
  差为 0；ψ′(2/3) 由反射关系 ψ′(1/3)+ψ′(2/3)=4π²/3 消去。上界 `ψ′(1/3)<21/2`、下界 `ψ′(1/3)>59/6`
  配合 π² 子目标两段相加消去 π²，链式合并端到端出证（下界取 n=0 行 `x³(6+3x)`）；
- `psi12`（ψ′(1/2)=π²/2）链式叶子已路由：比较 `ψ′(1/2) ? r` 归约为 `π² ? 2r` 的 `pi_n` 子目标，按 1/2 权重回代；
- `psi14`（ψ′(1/4)=π²+8C）、`psi34`（ψ′(3/4)=π²−8C）链式叶子已端到端打通：拆成 `pi_n`（π²）与 `catalan`（C）
  两条子目标，按 ±8 权重组合，链式合并复核 `π²±8C` 与目标有理界的方向；`gamma` n=1 包络链、`arccos` 链同走该骨架；
- `ci_q`（Ci(q)=γ+ln q−Cin(q)，q>0）加法链已端到端打通（2026-12-13，#175）：γ 有理界复用 `gamma` 多阶包络矩（analytic 包络步 + `ln(k+1)` 残差 `ln_q` 子目标，k=3 起），再与 `ln q` 界、`cin_q`/`cin_q_upper` 界加权合并（Cin 权重 −1）；`merge_chain` 新增 `ci` 家族，并按 (类型, power, 比较方向) 对两条同 power 的 `ln_q` 子目标消歧；q=1 时 `ln1=0` 省略 `ln q` 子目标。实测 `Ci(2)>2/5`、`Ci(2)<1/2`、`Ci(1)>1/4` 均 `verified`（`tests/test_ci.py`）；
- `e1_q`/`ei_q`（E1(q)=Ein(q)−ln q−γ，q>0；Ei(q)=−Ein(−q)+ln(−q)+γ，q<0）加法链已端到端打通（2026-12-13，#174）：`decompose._e1ei_plan` 按链内系数 (sE,sL,sG) 通用选界（E1=(+1,−1,−1)、Ei=(−1,+1,+1)，Ei 令 Q=−q），γ 复用包络矩、ln Q 与 `ein_q`/`ein_q_upper` 交求解核心，`merge_chain` 新增 `e1`/`ei` 家族按 `combo=sE·E+sL·L+sG·g` 复核；Q=1 省略 ln Q。实测 `E1(1)<1/4`、`E1(1)>1/10`、`E1(2)<1/10`、`Ei(-1)>-1/4`、`Ei(-1)<-1/10`、`Ei(-2)>-1/10` 均 `verified`（`tests/test_e1_ei.py`）。坑：`ein_q` 下界核紧界需高 `max_order`（`Ein(1)>3/4` 需 n=19，order12 失败；上界核秒解），`execute_plan` 对链上失败子目标自动升阶到 20 重试一次；q=2 的 Ein 下界方向受 γ 上界包络余量限制当前选不出界（planner 诚实 deferred，勿伪造）；基础解析器 `parser._split_side` 常量边界收紧为两侧非字母数字，避免 `E1` 首字母 E 被误判为欧拉常数 e；
- `erf_q`（erf(q)=ERFPI(q)/√π，ERFPI=√π·erf）平方有理链已端到端打通（2026-12-13，#173）：`core/integrals/erf.py` 高斯矩助手（J_k 递推只张成 {ERFPI(q), e^{−q²}, 1}，常数多项式也走 J0 闭式，`_extract_poly` 整体除核兼容乘积式/展开和式）+ `specs/erf.py` 的 `erfpi_q` 基本型（n_vars=3、`check_quadratic`、只证下界）；`decompose._erf_plan` 拆 `ERFPI(q)>A` 与 `π<P`（P 取经典 22/7 证书）两子目标，mpmath 选窗 + Stern–Brocot 选 A，按全有理充分条件 `A²>r²·P` 精确复核，支持右翻与 `k·erf` 系数归约；`merge_chain` 新增 `erf` 家族。默认 order=6 实测 `erf(1)>4/5`（A=10/7，隐含界 5√154/77≈0.806）、`>3/5`、`>1/2`、`erf(2)>1/2`、右翻、`2erf(1)>4/5` 均 `verified`（`tests/test_erf.py`）；紧 `ERFPI(1)>64/45` 由 n=2 证书 (38/15,28/45,−4/45) 出证（文章 n=1 二次族不可行，且文章把 45/64 误写为 64/45）。诚实边界：上界 `erf(q)<r`（需 −ERFPI 互补高斯核）、q≤0、贴真值紧 r（22/7 余量不足）planner 一律 deferred，不伪造；
- 分解骨架：幂次嵌套、对数/指数套非有理数自变量、比值套比值、函数比值右端非 1（函数带系数比较）、
  差式另一侧为跨类型复合叶子仍递延；
  右端乘积/比值已翻转不等号后复用左端计划；嵌套乘积/比值支持多层上下文递归与子目标提升，
  乘积支持多因子多界拆分，乘积中的有理系数因子归约到界一侧，函数叶子带系数在基本型/差式目标中归约，
  乘积对基本叶子取中间有理数 c 拆成「叶子 ? c」与「乘积 ? c」，乘积侧再按因子界拆分；
  右端为 1 的函数比值交叉相乘后走成对放缩；差式两侧常数可先算术合并再递归拆分复合因子；
- 合并骨架：`execute_plan` 在子目标全部求解后自动线性合并、复核等式并提取公共
  `x`、`(1−x)` 因子；同核积分体走 `merge_plan`，异核恒等式链（arccos / ψ′1/4,3/4 / γ / lnπ / Ci）
  走 `merge_chain`，按恒等式权重做有理算术复核；乘积分解的非有理权重、多项式配方与更细的排版优雅度仍可继续优化；
- 非负性与等式正确性由本地代码保证，LLM 不参与计算。

## 测试

```text
python server/tests/test_basic.py
python server/tests/test_batch_b.py
python server/tests/test_quotient.py
python server/tests/test_bounds.py
python server/tests/test_merge.py
python server/tests/test_orchestrator.py
python server/tests/test_decompose.py
python server/tests/test_arctan.py
python server/tests/test_inv_hyper.py
python server/tests/test_inv_hypersqrt.py
```

核心覆盖：`π>3`、`8π>25`、`3>e`、`25>9e`、`e>19/7`；批次 B 覆盖 `ln 3<10/9`、`e^{10/9}>3`、`sin(3/5)>1/3`、`cos 1<6/11`、`sinh(2/3)>7/10`、`cosh(5/2)>6`；商类覆盖 `tan(1/2)>1/2`、`cot(1/3)>1`、`tanh(2/3)>1/2`、`coth(2)>1`，均校验积分等式成立、多项式非负；编排层覆盖文本解析、结构化入口与工具分发；分解层覆盖基本直通、成对、比值、乘积、差式与嵌套递延。
