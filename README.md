# 01 · Vibration 趋势分类与起点估计（$20，截止 2026-12-06 22:00 北京时间）

任务页：https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08

官方 kit：`../kits/vibration/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08-kit/`
（只读参考，不改动；评分规则见 kit 内 `RULES.txt`，checker 在
`examples/reference/checker/main.ts`）

## 文件

| 文件 | 说明 |
|---|---|
| `main.py` | 评分入口：读 `MAKEFUN_INPUT_DIR`（默认 `/input`）下每个 `.in`，写同名 `.out` 到 `MAKEFUN_OUTPUT_DIR`（默认 `/output`） |
| `analyze.py` | 分类器本体（纯 Python 3.13 标准库，无第三方依赖、无网络） |

## 官方格式

- 输入：JSON 文件 `{"timestamps": [...], "values": [...]}`，时间是严格递增的
  经过天数（[0, 3650]），值是有限正振幅（≤ 1e6），4–30000 个点。
- 输出：且仅是 `{"label": ..., "onset_time": ...}`。变化类标签的
  `onset_time` 必须是输入时间范围内的有限数，否则为 `null`。
- 标签（仅 5 个）：`sustained_rise`（持续上升）、`step_stable`（跳变后稳定）、
  `spike_recovery`（尖峰后恢复）、`no_change`（无变化）、
  `insufficient_data`（数据不足，规则 A/B/C）。
- 每例限时 1.2 秒，1 CPU / 1024 MB。

## 方法

1. **地板过滤**：非活跃期记录的极低读数（约 0.02–0.12）用排序值的最大
   乘性间隔（比值 ≥ 1.5，且上界低于全局中位数）切除，地板簇不超过 60%。
2. **毛刺抑制**：3 点中值滤波（保留 ≥ 2 个连续高读数，杀掉孤立毛刺）。
3. **规则 A/B**：活跃读数（毛刺计入）< 15 个，或活跃跨度 < 14 天 →
   `insufficient_data`。
4. **变化检测**：前缀和 O(n) 最优二段线性分割（归一化坐标，无量纲 SSE）；
   仅当 SSE2 < 0.65 × SSE1 且峰值 − 变化前水平 > max(0.18 × 变化前水平, 5σ)
   时成立，σ 由相邻差分的中位数估计。
5. **起点**：变化前基线带上方的首个持续穿越。主阈值 = 分割前水平 60 分位数
   + 15% 裕度；副阈值 = 最早 40% 读数中位数 + 15%，只在领先分割 ≤ 18 天
   且分割前读数仍高于副阈值时才采信（捕捉两段上升的慢速第一段，排除
   已回落的运行工况）。穿越须开启持续 ≥ 2 天或 ≥ 5 个读数的升高段
   （容忍一次单点回落，采样间隔 > max(7 天, 5 × 中位间隔) 时断开），
   且升高后回落到基线带并随后再次出发的运行工况会被丢弃。
   持续上升且穿越滞后分割 > 4 天时，起点改取分割点（慢速上升的穿越滞后）。
   起点报告为 bracketing 读数的中点。
6. **形状**：以起点后段的 90 分位数（另取前 1/5 段的 90 分位数，捕捉短尖峰）
   为峰值，末段 30% 中位数为终值，中段 20–50% 中位数为中值。
   终值 − 基线 < 0.50 × (峰值 − 基线) → `spike_recovery`；
   终值 − 中值 > 0.20 × (峰值 − 基线) → `sustained_rise`；否则 `step_stable`。
7. **规则 C**：变化只在末尾、确认读数不足（< 7 个或跨度 < 14 天）→
   `insufficient_data`。无分割时另查尖峰（峰值显著且恢复、多读数多天），
   否则 `no_change`。

## 验证结果（官方 checker，`node examples/reference/checker/main.ts`）

8 个 dev 样例全部通过：

| 样例 | 参考标签 / 起点 | 本稿输出 | checker |
|---|---|---|---|
| dev-1 | sustained_rise / 42.0869 | sustained_rise / 42.0869 | 通过 |
| dev-2 | no_change / null | no_change / null | 通过 |
| dev-3 | insufficient_data / null | insufficient_data / null | 通过 |
| dev-4 | step_stable / 74.088 | step_stable / 74.088 | 通过 |
| dev-5 | no_change / null | no_change / null | 通过 |
| dev-6 | step_stable / 50.9925 | step_stable / 50.385 | 通过 |
| dev-7 | spike_recovery / 38.9931 | spike_recovery / 38.708 | 通过 |
| dev-8 | no_change / null | no_change / null | 通过 |

另有 12 个自造合成用例（规则 A/B/C、两段上升、跨间隔跳变、尖峰、
重启瞬态、缓升、带超调跳变、12% 漂移、早期跳变、30000 点性能）全部通过；
100 个随机模糊用例 85/100（见下方“已知局限”）。

性能：30000 点约 0.20 秒，远低于 1.2 秒上限。

## 已知局限（模糊测试中的失败模式，均为比官方生成器更苛刻的用例）

- 尖峰读数被地板读数/间隔删光、只剩 1 个读数、或仅 2 个读数跨 0.8 天
  （按规则应算瞬态而非尖峰）时判为 `no_change`；
- 跳变幅度（+30%）落在运行工况带（+15–30%）内时难以区分；
- 极慢上升（约 +0.2–1%/天）时起点估计滞后数天（标签正确）。

## 用法

```bash
# 单个输入（调试）
python3 analyze.py <input.json> --out <output.json>

# 评分入口（按官方环境变量）
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

## 提交前必须做

1. 在 GitHub 新建空公开仓库 `makefun-entries`（用户本人操作），把本目录
   作为参赛仓库内容推送；
2. 在 make.fun 上注册（GitHub 登录，账号 xupeng118）并按官方流程提交本仓库；
3. 不要提交 kit 目录，不要联网下载。
