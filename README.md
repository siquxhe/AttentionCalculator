# 注意力计算器 · 积分不等式自动证明（本地核心 + 线上瘦客户端）

「注意力计算器」依据公开原理文章，把一条「常数/函数 vs 有理数」的不等式，自动构造成**恒非负积分**并输出可渲染的 LaTeX 证明。

本仓库 fork 自 [`lianghuatiaojiushi/AttentionCalculator`](https://github.com/lianghuatiaojiushi/AttentionCalculator)，在原线上瘦客户端之外新增了一套**独立的本地求解核心 `server/`**：

- **本地核心（当前主线，104 个基本型）**：模板 → SymPy 符号积分 → 系数匹配 → 非负校验 → 输出 LaTeX，全程本地计算、不依赖网络；另含 5 个链式叶子、复合不等式分解与 LLM 编排工具。完整契约见 [`SKILL.md`](./SKILL.md) 与 [`references/API.md`](./references/API.md)。
- **线上旧服务（兼容保留，29 类）**：[`scripts/remote_client.py`](./scripts/remote_client.py) 调用托管服务 `http://zhuyidao.net`，仅支持上游最初开放的 29 类旧词表（含 `varpi` / `gauss` / 角度制），不支持本地核心新增的 `arsinh_q` 等键。

> 两套后端相互独立：本地 `server/` 没有 HTTP 服务，线上 `zhuyidao.net` 也不会因本仓库文档而支持 104 类。若要把本地 104 类通过 HTTP 对外提供，需要在 `server/` 之外另写适配层并部署。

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

- [`SKILL.md`](./SKILL.md)：Skill 入口，含完整 104 类枚举、Workflow 与报错模板；
- [`references/API.md`](./references/API.md)：接口手册（枚举含义、请求 schema、响应结构、错误码、自动反向、旧词表映射、线上差异附录）。

## 线上旧服务（29 类，兼容保留）

```powershell
python scripts/remote_client.py --type pi --power 1 --comparison ">" --rational 3
```

该脚本是不含证明逻辑的 HTTP 瘦客户端：`POST /calculate` 提交参数，方向反了会在客户端自动翻转重试一次，再 `GET /get_integral_image` 取 LaTeX。它面向线上旧后端的 29 类词表；传入 `arsinh_q`、`arcosh_q`、`zeta5`、`lemniscate`、`pi_over_varpi` 等新键会被服务端以 `400 无效的证明类型` 拒绝。旧 29 类清单与实测差异见 [`references/API.md`](./references/API.md) 附录 A。

## 目录结构

```text
Attention-Calculator/
├── SKILL.md                  # Skill 入口（本地 104 类契约）
├── references/API.md          # 接口手册 / 枚举 / 错误码 / 附录
├── server/                   # 本地求解核心
│   ├── cli.py                # 单条基本型 CLI
│   ├── orchestrator/         # agent / tools / decompose / schema
│   ├── core/                 # 求解流水线、非负判定、LaTeX
│   ├── specs/                # 类型注册表与规格
│   └── tests/                # 44 个 test_*.py（另有辅助 _integral.py）
└── scripts/
    └── remote_client.py      # 线上旧服务（29 类）瘦客户端
```

## 测试

`server/tests/` 下共 44 个 `test_*.py`（`_integral.py` 为辅助模块，不计入）。测试为可直接运行的脚本，设置 `PYTHONPATH=server` 后逐个运行：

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
