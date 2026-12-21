# 注意力计算器 · 积分不等式自动证明（本地 342 类核心 + 旧词表兼容客户端）

「注意力计算器」依据公开原理文章，把一条「常数/函数 vs 有理数」的不等式，自动构造成**恒非负积分**并输出可渲染的 LaTeX 证明。

本仓库 fork 自 [`lianghuatiaojiushi/AttentionCalculator`](https://github.com/lianghuatiaojiushi/AttentionCalculator)，主体是一套**独立的本地求解核心 `server/`**：

- **本地核心（当前主线，342 个基本型）**：模板 → SymPy 符号积分 → 系数匹配 → 非负校验 → 输出 LaTeX，全程本地计算、不依赖网络；另含 9 个链式叶子、复合不等式分解与 LLM 编排工具。完整契约见 [`SKILL.md`](./SKILL.md) 与 [`references/API.md`](./references/API.md)。
- **旧 29 类词表兼容客户端**：[`scripts/remote_client.py`](./scripts/remote_client.py) 保留上游旧客户端的命令行参数与 `$$…$$` 输出，但**已改为进程内调用本地 `server/` 核心**，不再访问 `zhuyidao.net`、不含任何 HTTP 代码。旧 29 类词表全部路由到本地 342 类（25 个同名直连，`varpi` / `gauss` / `sin_q_degree` / `cos_q_degree` 四个别名在客户端内归一化），映射与覆盖审计见 [`references/API.md`](./references/API.md) 附录 A。

> 本地 `server/` 没有 HTTP 服务；`scripts/remote_client.py` 是本地兼容 CLI，不是远程客户端。若要把本地 342 类通过 HTTP 对外提供，需要在 `server/` 之外另写适配层并部署。

## 快速开始（本地核心）

需要 Python 3 与 SymPy（开发验证环境：Python 3.13.18 + sympy 1.14.0 + mpmath 1.3.0）。

### 单条基本型：求解器 CLI

```powershell
python server/cli.py --type pi --power 1 --comparison ">" --rational 3
python server/cli.py --type e  --power 9 --comparison "<" --rational 25
```

成功打印 JSON（`equation` 可直接用 `$$ … $$` 包裹）并退出 0；失败打印 `{"success":false,"error":...}` 并退出 1。`--max-order` 控制幂次搜索上限（默认 6）。`cli.py` 没有 `--power2`，双参数类型请用下面的编排层。

### 自然语言 / JSON：编排层 CLI

```powershell
python server/orchestrator/agent.py --text "证明 π > 3"
python server/orchestrator/agent.py --json '{"type":"e","power":"9","comparison":"<","rational":"25"}'
```

`--text` 先解析基本型直接求解，否则进入复合分解；`--json` 走结构化请求并支持 `power2`。

### LLM 函数工具与 Skill

`server/orchestrator/tools.py` 提供四个可直接挂到 LLM `tools` 字段的工具：`solve_basic_inequality`、`list_supported_types`、`decompose_inequality`、`execute_plan`。

- [`SKILL.md`](./SKILL.md)：Skill 入口，含完整 342 类枚举、Workflow 与报错模板；
- [`references/API.md`](./references/API.md)：接口手册（枚举含义、请求 schema、响应结构、错误码、自动反向、旧 29 类到本地 342 类的兼容映射与覆盖审计）。

## 旧 29 类词表兼容客户端（本地调用）

```powershell
python scripts/remote_client.py --type pi --power 1 --comparison ">" --rational 3
python scripts/remote_client.py --type varpi --power 1 --comparison "<" --rational 3
python scripts/remote_client.py --type sin_q_degree --power 30 --comparison "<" --rational 1
python scripts/remote_client.py --type gauss --power 1 --comparison ">" --rational 4/5
```

该脚本保留上游旧客户端的 `--type/--power/--comparison/--rational` 参数与 `$$…$$` 输出，但**不再发起任何网络请求**：342 个规范键直接透传本地核心；旧 29 类中 25 个同名键直连，`varpi`（ϖ 别名与上界翻转）、`sin_q_degree` / `cos_q_degree`（度数转 `q=d/180`）、`gauss`（ϖ/π 复合比值，走分解与候选界重试）四个别名在脚本内归一化到本地路径。方向翻转由核心统一完成，脚本不再二次翻转。旧 29 类清单、逐键映射与覆盖审计见 [`references/API.md`](./references/API.md) 附录 A。

## 目录结构

```text
Attention-Calculator/
├── SKILL.md                  # Skill 入口（本地 342 类契约）
├── references/API.md          # 接口手册 / 枚举 / 错误码 / 附录
├── server/                   # 本地求解核心
│   ├── cli.py                # 单条基本型 CLI
│   ├── orchestrator/         # agent / tools / decompose / schema
│   ├── core/                 # 求解流水线、非负判定、LaTeX
│   ├── specs/                # 类型注册表与规格
│   └── tests/                # 58 个 test_*.py（另有辅助 _integral.py）
└── scripts/
    └── remote_client.py      # 旧 29 类词表兼容客户端（进程内调本地核心，无 HTTP）
```

## 测试

`server/tests/` 下共 58 个 `test_*.py`（`_integral.py` 为辅助模块，不计入；#169–#175 陆续增 `test_ein`/`test_li2`/`test_si`/`test_cin`/`test_ci`/`test_e1_ei`/`test_erf`）。测试为可直接运行的脚本，设置 `PYTHONPATH=server` 后逐个运行：

```powershell
$env:PYTHONPATH='server'
python server/tests/test_basic.py
python server/tests/test_decompose.py
# 批量跑全部：
Get-ChildItem server/tests/test_*.py | ForEach-Object { python $_.FullName }
```

运行需安装 `sympy`（1.14）与 `mpmath`（1.3）；若系统默认 `python` 缺少 `sympy`，请改用已安装依赖的解释器。

## 原理与背景文章

- 构造积分证明不等式的原理介绍：https://zhuanlan.zhihu.com/p/669285539
- 注意力计算器（zhuyidao.com / zhuyidao.net）介绍：https://zhuanlan.zhihu.com/p/20960679909
- 注意力计算器.skill 介绍：https://zhuanlan.zhihu.com/p/2035023183380746326
