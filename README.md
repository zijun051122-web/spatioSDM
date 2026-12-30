# spatioSDM

[![R-CMD-check](https://github.com/zijun051122-web/spatioSDM/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/zijun051122-web/spatioSDM/actions/workflows/R-CMD-check.yaml)

扩散约束、多时间步的物种分布建模（Species Distribution Modelling）R 包。

## 0.2.0　扩散后的定殖、持续占据和种群数量

[实测比较与结论](docs/colonisation/README.md) · [离线交互报告](docs/colonisation/report.html) ·
[方法推导和有限样本检验](docs/colonisation/proof.md) · [试验复算](docs/colonisation/reproduce.md) ·
[论文和数据署名](docs/colonisation/sources.md) · [R 使用示例](vignettes/patch-dynamics.Rmd)

在 38 个新增调查项目上，与原双尺度传播相比，新状态模型的平均 Brier 在原站未来降低 0.796%，
在整片未调查区未来降低 8.374%。主要改善来自减少对未检出地点的高估。
固定调查预算下的新增检出召回仍有损失。公开结果包括与 drmr、mrangr、geohabnet
和 TreeMig 的适用任务对照、未胜出的项目及所有评估脚本。跨研究总体优势尚未确立。

下面的三行数据代表两个已调查地点和一个未调查地点，每列为一期。
`NA` 代表没有调查。筛掉未知来源后，第三个地点仍可接收扩散输入。

```r
library(spatioSDM)
xy <- cbind(0:2, 0)
hits <- rbind(c(0, 1, 1), c(0, 0, 1), c(NA, NA, NA))
g <- patch_network(xy, 1, donors = c(TRUE, TRUE, FALSE))
h <- patch_habitat(hits, network = g)
fit <- fit_patch_dynamics(hits, g, habitat = h$habitat)
pred <- predict(fit, steps = 2)
pred$occupancy
pred$colonisation
pred$persistence
```

有多次访查时提供 `visits`。有总数或可匹配个体时分别参考
`forecast_patch_counts()` 和 `forecast_linked_census()`。用 `project_patch_community()`
比较休眠、幼体成熟和物种竞争情景。上述接口均需显式调用，原有建模流程默认值保持不变。

## 此前研究与其他用法

**跨年份与整片未调查区域的预测**　[32 项对照](docs/front-study.md) ·
[交互报告](docs/front-report.html) · [风险界](docs/front-proof.md) ·
[旧指标复核](docs/front-legacy.md) · [论文依据](docs/front-literature.md) ·
[复算入口](docs/front-run.R)

`survey_diffusion()` 让周边检出站和未检出站共同决定下一期分数。
默认使用双尺度核。`kernel = "auto"` 在历史年份内部再次划出整片区域，
比较六种传播规则与窗口指数的组合。提供 `reference` 可限制相对该参考分数的
逐格额外平方损失。独立核和组合预测分别报告。
`survey_alerts()` 按可访问站数分配预警名额，同分站按剩余名额分摊。
`survey_turnover()` 直接平滑历史上从未检出到检出的事件频率，提供两种核的探索性排序。
运行 `example(survey_diffusion)` 可查看离线示例。

**多年同站复访与连续扩散源**　[17 项实测结果](docs/relay-study.md) ·
[交互图表](docs/relay-report.html) · [有限样本证明与反例](docs/relay-proof.md) ·
[旧版误差来源](docs/relay-legacy.md) · [论文依据](docs/relay-literature.md) ·
[复算](docs/relay-run.R)

有多年同站检出与未检出记录时，可在 `run_sdm_batch()` 中为物种提供 `history`。
`fit_range_dynamics()` 按训练期复访的预测误差选择传播曲线与权重，
`range_dynamics_series()` 用连续状态推进后期预测。默认保留居民项，另可用
`retention = "auto"` 在训练期比较开关。可离线运行 `example(fit_range_dynamics)`。

新增 14 个项目同站复访的平均 MSE 比官方 megaSDM 低 32.594%。
本包额外利用逐站历史。双方共用历史和官方适宜度图后，传播方案差距收窄至 0.812%。
自动选核略逊于同样调权的窗口指数，新增检出召回下降。未知研究平均风险改善的
95% 下界未支持严格优越性。请按使用场景查看[分组结果](docs/relay-study.md)。

**多物种、多情景与官方 megaSDM 跨期验证**　[实测报告](docs/atlas-study.md) ·
[交互图表](docs/atlas-report.html) · [数学保证与边界](docs/atlas-proof.md) ·
[论文和功能差距](docs/atlas-literature.md) · [复算](docs/atlas-run.R)

`run_sdm_batch()` 每个物种拟合一次，在多条情景路径间复用相同环境层的预测，
逐期更新各自的扩散源。可按物种并行、写入 GeoTIFF 并汇总物种丰富度。
`sample_background()` 支持可达域、调查努力、缓冲区配额和环境分层。
`select_dispersal_kernel()` 只用训练距离按年向前或留组比较五种候选核。
用 `example(run_sdm_batch)` 运行离线示例。真实数据入口见[模型脚本](docs/atlas-model.R)。

**同均值单指数与有限样本形状校准**　[四个新研究站](docs/pivot-study.md) ·
[交互图表](docs/pivot-report.html) · [风险推导和反例](docs/pivot-proof.md) ·
[冻结方案](docs/pivot-design.md) · [复算](docs/pivot-run.R)

`fit_pivot_kernel()` 保留均值与零点概率，依据训练正距离的分布调整形状。
4 个多年项目共 2,113 个个体，679 个后期个体均参与两种前推评估。
相对单指数，跨年和跨年跨组的归一化 CRPS 分别降低 2.571% 和 2.396%。
相对变带宽核分别高 2.169% 和 2.005%。尚无未知总体平均风险更低的证据，默认方法不变。

**上一版稳定核的跨年与未见起源组预测**　[研究报告](docs/transferable-study.md) ·
[交互图表](docs/transferable-report.html) · [有限样本证明与共同反例](docs/transferable-proof.md) ·
[冻结方案](docs/transferable-design.md) · [复算](docs/transferable-run.R)

`fit_stable_kernel()` 在共同均值与零值概率下限制跨组或年际评分的波动。
5 项个体资料的跨年平均损失比匹配 Gamma 低 0.767%，4 项跨年跨组低 0.752%。
两项任务的平均损失仍高于同均值单指数，未知总体优势未获证明，包默认方法维持不变。

**中段局部平滑与跨年外推**　[研究报告](docs/shoulder-study.md) · [交互图表](docs/shoulder-report.html) ·
[允许簇内相关的有限样本风险分析](docs/shoulder-proof.md) · [17 项研究失分定位](docs/shoulder-gap.md) ·
[分析方案](docs/shoulder-design.md) · [复算](docs/shoulder-run.R)

`fit_shoulder_kernel()` 用双尺度近邻间距估计平滑宽度，重点处理训练 Gamma 正部第 50 至 90 百分位。
模型保持均值和零点概率，可用 `transport_crps()` 与匹配 Gamma 比较。原默认方法保持不变。

**多区间联合校准与研究等权检验**　[图文报告](docs/cohort-report.html) · [新增直接扩散资料](docs/cohort-study.md) ·
[允许簇内相关的证明](docs/cohort-proof.md) · [谱核与峰值核失分](docs/cohort-gap.md) · [分析方案](docs/cohort-design.md)

**按组估计扩散核与跨年份、跨研究风险**　[图文报告](docs/block-report.html) · [实测与限制](docs/block-study.md) ·
[有限样本证明](docs/block-proof.md) · [失分复核](docs/block-gap.md) · [方案](docs/block-design.md)

**概率校准扩散核与有限样本平均风险**　[图文报告](docs/risk-report.html) · [跨期与独立实测](docs/risk-study.md) ·
[数学证明](docs/risk-proof.md) · [旧核失分来源](docs/risk-gap.md) · [独立复核](docs/risk-review.md)

**局部变带宽核、观测设计与未知总体检验**　[图文报告](docs/population-report.html) · [独立实测](docs/population-study.md) ·
[数学证明](docs/population-proof.md) · [固定留出与反例](docs/population-test.md) · [0.51% 的来源](docs/population-gap.md)

**向 Gamma 收缩的扩散核与跨期检验**　[图文报告](docs/transfer-report.html) · [实测对比](docs/transfer-study.md) ·
[有限样本推导](docs/transfer-proof.md) · [上一版退步原因](docs/transfer-gap.md) · [英国跨期诊断](docs/transfer-uk.md)

`fit_transfer_kernel()` 保留零值概率与均值，用留出数据决定对 Gamma 的局部形状修正量。
新增 8 项、5,602 条记录，整组留出时相对同条件 Gamma 平均降低 CRPS 0.51%。
有年份的 5 项冻结预测平均降低 0.27%，但相对上一版自适应核增加 0.40%。
按实际预测目标另行验证。默认模型不变。

```r
library(spatioSDM)
# 同一时长的事件距离，按观察队列前推。year 与累计时长是两个不同的变量。
x <- c(0, 0.3, 1, 1.2, 3, 2.2, 0.3, 4)
s <- fit_transfer_kernel(x, year = rep(2017:2020, each = 2))
s$fit$cv
kernel_survival(c(0, 1, 2), s, elapsed_years = 1)
```

**保留零位移的自适应核**　[图文报告](docs/adaptive-report.html) · [新增研究与复现](docs/adaptive-study.md) ·
[一般分布下的风险界与严格优势条件](docs/adaptive-proof.md) · [原核差距与两处失利的诊断](docs/shape-gap.md)

`fit_adaptive_kernel()` 用实测正距离作平滑中心，保留样本均值和零值比例，按训练组选择带宽。
新增 9 项研究中，研究等权 CRPS 相对 Gamma 和对数正态平均降低 0.73% 和 2.68%。
相同零点处理后降幅为 0.43% 和 1.66%。在原 8 项研究上分别增加 0.26% 和 0.30%。
建议用目标地区的分组或跨期留出结果选核。保留原默认模型。

```r
library(spatioSDM)
# 一个传播事件为一个时间单位。按亲本、批次等实际独立单位分组。
s <- fit_adaptive_kernel(c(0, 0.4, 0.8, 1, 2.5, 3), group = rep(1:3, each = 2))
s$fit$cv
kernel_survival(c(0, 1, 2), s, elapsed_years = 1)
```

**扩散核的直接验证**　[综合报告与分研究图](docs/kernel-report.html) · [方法和实测对照](docs/kernel-study.md) ·
[证明](docs/kernel-proof.md) · [英国 0.44% 的来源](docs/arrival-gap.md)

`fit_speed_kernel()` 从实测距离学习若干快慢分量的权重，保持训练平均速度不变。8 项新研究共 4,028 条记录，
按研究等权，分组留出 CRPS 比同均值单指数低 3.36%，6 项改善、2 项变差。个体事件距离、跨年推进和监测站首次检出是不同目标。
已有可靠距离样本、且窗口内持续速度的假设适用时，可试用新核。首次检出仍应独立评估。现有默认核不变。

```r
library(spatioSDM)
# 仅演示接口。每条记录为观察窗口内的累计推进距离（km）。
speed <- fit_speed_kernel(c(0, 0.6, 1.2, 1.4, 2.2, 5.7), elapsed_years = 2)
kernel_survival(c(1, 2, 5), speed, elapsed_years = 3)
speed$fit  # 训练分数和优化误差界
```

**扩散方法与证据**　[数学证明与可执行示例](vignettes/dispersal-frontier.Rmd) ·
[近期研究与瑞典案例核验](docs/validation.md) · [英国蛾类空间留出检验](docs/moth-hindcast.md)

给定初始源、适宜度序列和成熟期，`dispersal_frontier()` 计算各格每期获得占据所需的最低年均扩散率。
整条轨迹共用一个未知年率时，可对其分布直接积分，消除重复抽样估计模型占据概率的误差。

**新的实测比较**　[英国蛾类误差分解](docs/moth-error-audit.md) · [模型与留出对照](docs/arrival-validation.md) ·
[核函数和风险证明](docs/arrival-theory.md) · [瑞典鸣螽跨期检验](docs/independent-check.md)

旧年度指数累计模型对中距离检出估计偏低。新选项 `shared-rate` 允许同一窗口各年共享潜在速率，
`fit_arrival()` 使用右删失记录估计首次检出概率。在英国 100 km 空间五折中，新模型的
20 年 Brier 为 0.077314，旧年度累计为 0.081657，旧单指数为 0.079030。
与同样使用物种、地形和监测史的指数模型比较，20 年改善 0.44%，10 年略差，差值区间均跨零。
现有数据支持修正过度集中的累计分布，尚未证实多年混合项能稳定改善检出预测。默认核保持不变。

`spatioSDM` 是对论文 *megaSDM: integrating dispersal and time-step analyses into
species distribution models*（Shipley et al. 2022, Ecography 2022: e05450）的
独立 R 实现和扩展。两包均支持时间推进、扩散约束与批量并行。
下面列出本包的选择，官方已有功能和仍存在的差距见[逐项比较](docs/atlas-literature.md)。

| 任务 | spatioSDM 的实现 |
|----------------|------------------|
| 扩散形状 | 指数、对数正态、Weibull、Gamma、正态、Cauchy、复合和任意混合 |
| 有效距离 | 景观阻力、各向异性和风场漂移 |
| 空间验证 | k-means、棋盘格和环境分块 |
| 环境抽样 | `env_subsample()` 返回选中点及分箱编号 |
| 拟合 | `fit_sdm()` 支持 maxnet、glm、gam、gbm 和 randomForest |
| 调参 | `tune_sdm()` 按空间分块网格搜索 |
| 不确定性 | `ensemble_project()` 输出 median、mean、sd、cv 和 ci95 图层 |
| 模型解释 | `variable_importance()` 置换重要性和 `response_curve()` 部分依赖 |
| 入侵分析 | 风险、传播速度、传播路径、生态位转移、建立概率和前沿 |
| 速率不确定性 | `dispersal_uncertainty()` 输出可达概率与范围指标区间 |
| 参数比较 | `dispersal_kernel_spec()` 以年均扩散距离参数化，支持多年卷积 |
| 诊断 | `dispersal_diagnostics()` 报告距离、到达概率分位数与饱和指数 |
| 时间推进 | `dispersal_series()` 按时间步接力扩散，支持新种群成熟期 |

## 已实现的核心函数

| 函数 | 作用 | 对应 megaSDM |
|------|------|-------------|
| `run_sdm_batch()` | 多物种多情景批处理，跨情景复用适宜度 | `MaxEntModel()`、`MaxEntProj()`、`dispersalRate()` 与丰富度叠加 |
| `sample_background()` | 随机、环境分层或混合抽样 | `BackgroundPoints()`，配额定义不同 |
| `select_dispersal_kernel()` | 训练期按年或组验证后重拟合 | 扩展 |
| `dispersal_kernel()` | 构造 8 种扩散核（指数/对数正态/Weibull/gamma/正态/cauchy/复合/任意混合） | 取代 `dispersalRate()` 的固定指数 |
| `p_dispersal()` | 评估扩散核在若干距离处的值 | — |
| `constrain_dispersal()` | 扩散约束投影 → "可侵入适宜度"（支持景观阻力/各向异性/风场漂移）；`elapsed_years>1` 时指数核按 Gamma 累计 | `dispersalRate()` |
| `dispersal_series()` | 多时间步逐代扩散推进（源逐步更新、核按间隔累计为 Gamma、`suitability_mode="binary"` 默认复刻官方二值门、输出动态统计表） | `dispersalRate()` 的时间步循环 |
| `dispersal_diagnostics()` | 尺度感知的扩散饱和诊断（候选距离、到达概率、概率和二值饱和度），支持 5 个年度核 | 新增方法 |
| `dispersal_kernel_spec()` | 以**年均扩散距离**统一参数化 exponential/gamma/weibull/log-normal/shared-rate | 新增方法 |
| `mixed_reach()` | 共享逆速率的累计推进距离超越概率 | 新增方法 |
| `fit_speed_kernel()` | 用实测距离拟合均值受约束的 Erlang 混合，可直接传给 `dispersal_series()` 和 `dispersal_frontier()` | 新增方法 |
| `fit_arrival()` | 拟合带物种收缩项和右删失的首次检出模型，`predict()` 返回各期限累计检出概率 | 新增方法 |
| `multi_year_kernel()` | 年度核 → n 年累计推进预算。优先用解析解，FFT 数值卷积附生存概率上下界 | 新增方法 |
| `dispersal_frontier()` | 临界年率、总占据与新增及消失概率、适生缺口、总占据数标准差 | 新增方法 |
| `kernel_survival()` | 统一的 `P(S_n >= d)` 查询接口（上层不再判分布公式） | 新增方法 |
| `dispersal_uncertainty_spec()` | 把年均扩散距离描述为正随机变量（fixed/samples/lognormal/truncated-normal/gamma） | 新增方法 |
| `dispersal_uncertainty()` | 扩散率不确定性传播 → 逐像元 accessibility probability、saturation probability（含 MCSE）、范围指标区间 | 新增方法 |
| `get_occurrences()` | 从 GBIF 下载并清洗分布点 | `OccurrenceCollection()` |
| `fit_adm()` | 丰度型 SDM（Poisson/负二项/Poisson GAM 计数建模） | 借鉴 `adm`（2025） |
| `fit_nested_sdm()` | 多尺度嵌套建模（coarse 预测作 fine 协变量） | 借鉴 `sabinaNSDM`（2024） |
| `env_subsample()` | 环境分层子采样（PCA 分箱） | `OccurrenceManagement()` |
| `create_time_maps()` | 多时间步分布动态图（0/1 编码） | `createTimeMaps()` |
| `spatial_block_cv()` | 空间/环境分块交叉验证（k-means / 棋盘格 / 环境分块） | 借鉴 blockCV |
| `stack_richness()` | 物种丰富度堆叠 | `createRichnessMaps()` |
| `richness_diff()` | 扩散约束 vs 无约束丰富度差 | `createRichnessMaps()` |
| **`fit_sdm()`** | **统一建模接口**（maxnet/glm/gam/gbm/randomForest） | 取代 MaxEnt Java |
| **`predict()`** | 对 `spatioSDM_fit` 对象预测到栅格/数据框 | `MaxEntProj()` |
| **`evaluate_sdm()`** | AUC + TSS + maxTSS 阈值评估 | `MaxEntModel()` |
| **`null_auc()`** | 零模型显著性检验（随机重定位重复建模，返回 p 值与百分位） | `nullAUC()` |
| **`align_env()`** | 环境层对齐到目标网格（CRS/分辨率/范围，拒绝粗化插值） | `TrainStudyEnv`/`PredictEnv` |
| **`align_scenario()`** | 未来情景层对齐到基准网格 | `PredictEnv` |
| **`tune_sdm()`** | 基于空间分块 CV 的超参数网格搜索 | 借鉴 `kuenm` |
| **`fit_ensemble()`** | 多算法/多重复（bootstrap）集成建模，支持并行 | 借鉴 `biomod2` |
| **`ensemble_project()`** | 集成预测 + 逐像元不确定性（median/mean/sd/cv/ci95） | 借鉴 `biomod2` |
| **`variable_importance()`** | 置换变量重要性 | 借鉴 `dismo` |
| **`response_curve()`** | 单变量响应曲线（部分依赖） | 借鉴 `dismo` |
| **`thresholds()`** | 九种二值化阈值（maxTSS/kappa/等敏等异/MTP/LPT/固定灵敏特异度） | 借鉴 `dismo` + ddi.70019 |
| **`fit_sdm(weight=)`** | 观测权重整合多种数据类型 | 借鉴 `intSDM`（2025） |
| **`binary_map()`** | 适宜度 → 二值分布图 | 便捷封装 |
| **`compare_models()`** | 多模型对比表（按 AUC 排序） | 便捷封装 |
| **`calibrate()`** | 概率校准（等渗回归） | 便捷封装 |
| **`introduction_pressure()`** | 引入压力面（距港口/道路/城市距离衰减） | 物种入侵 |
| **`invasion_risk()`** | 入侵风险 = 适宜度×引入压力×扩散可达性 | 物种入侵 |
| **`spread_rate()`** | 入侵传播速度（Skellam 径向 + 质心位移） | 物种入侵 |
| **`niche_shift()`** | 生态位转移检测（Schoener's D + 中心偏移） | 物种入侵 |
| **`spread_paths()`** | 最小成本传播路径/廊道 | 物种入侵 |
| **`establishment_probability()`** | 建立概率（Allee 效应 sigmoid） | 物种入侵 |
| **`invasion_front()`** | 入侵前沿边界提取 | 物种入侵 |

> `fit_ensemble()` 和 `tune_sdm()` 均支持 `parallel = TRUE`（基于
> `future.apply::future_lapply`，Windows 友好，替代 megaSDM 的 `parLapply`），
> 可通过 `future::plan(future::multisession, workers = N)` 加速。

## 依赖

- R >= 4.1.0
- **terra** >= 1.7（核心硬依赖）+ base `stats`/`methods`
- 建模后端（可选，按需加载）：`maxnet`、`gbm`、`mgcv`、`randomForest`
- 并行（可选）：`future`、`future.apply`
- 开发/测试：`testthat`、`pkgload`、`roxygen2`、`knitr`、`rmarkdown`

**不依赖** MaxEnt Java 程序 —— 建模用 R 原生算法（`maxnet` 是 MaxEnt 的 R 实现），
扩散/时间步/子采样/验证模块更可脱离建模器独立运行。

## 安装与加载

```r
# 首次使用 remotes 时先安装
# install.packages("remotes")
remotes::install_github("zijun051122-web/spatioSDM", upgrade = "never")
library(spatioSDM)
packageVersion("spatioSDM")
```

从本地仓库开发时，在项目根目录运行 `pkgload::load_all(".")`。
如需阅读安装后的教程，可在安装时设置 `build_vignettes = TRUE`，
然后运行 `vignette("patch-dynamics", package = "spatioSDM")`。

## 快速示例

```r
library(terra)

# 1) 构造一个复合扩散核（短距离 90% + 长距离 10%，长距离尺度 5 倍）
k <- dispersal_kernel("composite", rate = 1.23, mix_frac = 0.9, long_scale = 5)
k(c(0, 5, 50))   # 距离 0/5/50 km 处的扩散概率

# 2) 扩散约束投影：20x20 栅格，源在左上角，年均扩散 5 km
s <- rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20000, ymin = 0, ymax = 20000,
          crs = "EPSG:3857", vals = 0.5)
src <- rast(s); values(src) <- 0; src[1, 1] <- 1
inv <- constrain_dispersal(s, src, kernel = dispersal_kernel_spec("exponential", 5))
plot(inv)   # "可侵入适宜度"：近源高、远源低

# 3) 时间步分布图（101 = 先弃后返 / wane-wax）
m1 <- s > 0.5; m2 <- s > 0.6; m3 <- s > 0.4
tm <- create_time_maps(c(m1, m2, m3), codes = "factor")

# 4) 建模：用 glm 拟合，预测到整个栅格
m <- fit_sdm(occ, env, bg = bg, method = "glm")
suit <- predict(m, env)     # SpatRaster，值在 [0,1]
ev <- evaluate_sdm(m, occ, bg = bg)   # AUC / TSS / 阈值

# 5) 调优：基于空间分块 CV 网格搜索 gbm 超参数
res <- tune_sdm(occ, env, bg = bg, method = "gbm", k = 5)
res$best_params     # 最优超参数
suit_best <- predict(res$best_model, env)

# 6) 多算法集成 + 逐像元不确定性
ens <- fit_ensemble(occ, env, bg = bg,
                    methods = c("glm", "gbm", "maxnet", "randomForest"), nrep = 3)
proj <- ensemble_project(ens, env, metrics = c("median", "mean", "sd", "cv", "ci95"))
plot(proj)   # 一致图 + 不确定性（sd/cv/95%区间宽度）
```

## 扩散距离和新种群成熟期

假定三个相邻像元 A、B、C 的中心相距 1 km。起初仅 A 有成熟种群，第一年末 A 失去适宜性，B 被占据，C 仍为空。此时能否继续向 C 推进，取决于 B 何时开始产生繁殖体。以下合成例子让 B 在定殖满两年后获得扩散能力。

```r
library(spatioSDM)
r <- terra::rast(nrows = 1, ncols = 3, xmin = 0, xmax = 3000,
                 ymin = 0, ymax = 1000, crs = "EPSG:3857", vals = 1)
src <- r
terra::values(src) <- c(1, 0, 0)
future <- r
terra::values(future) <- c(0, 1, 1)
habitat <- c(r, future, future, future, future)

k <- dispersal_kernel_spec("exponential", annual_mean = 1.6)  # km/年
out <- dispersal_series(habitat, 2000:2004, source = src,
                        kernel = k, maturity_years = 2)
out$stats[, c("year", "NumberCells")]
# 2000–2004 年的占据像元数依次为 1、1、1、1、2。
```

在这个例子里，一年推进至少 1 km 的概率约为 0.535，至少 2 km 的概率约为 0.287。以 0.5 为阈值，A 可以到达 B。B 于 2001 年末定殖，2003 年达到成熟条件，在 2003–2004 年的扩散中首次到达 C。若将成熟期设为 0，C 在 2002 年即可被占据。模型只在输入年份更新占据状态，研究逐年接力扩散需要相应时间分辨率的适宜度图层。

比较核形状时，可将示例中的 `k` 换成 `dispersal_kernel_spec("weibull", annual_mean = 1.6, shape = 2)`，再把同一个 `k` 传给 `dispersal_diagnostics(src, future, spec = k, elapsed_years = 1)`。规格中的速率统一为 km/年。对多年窗口，指数与 Gamma 年度距离的和有解析解，Weibull 与对数正态采用数值卷积。字符串核接口继续支持原有的时间窗计算。

**解读与依据。** 这里的距离是沿扩张方向可推进的标量预算，核尾部描述从最近合格源跨越给定距离的能力。像元的成功定殖还取决于繁殖体数量、方向和建立过程。示例中的速率、成熟期和阈值均用于演示。

- Shipley 等（2022，*Ecography*）把扩散限制与逐时间步分布预测结合，作为本包递推的基线。[论文](https://doi.org/10.1111/ecog.05450)
- Engler、Hordijk 和 Guisan（2012，*Ecography*）在 MigClim 中令繁殖体产出随定殖年龄变化。本包采用简化的成熟年龄阈值。[论文](https://doi.org/10.1111/j.1600-0587.2012.07608.x)
- Bullock 等（2017，*Journal of Ecology*）比较了 168 组植物种子扩散数据，不同数据集的核拟合表现不同。对具体物种，应以相应尺度的数据约束核形状；单粒种子的移动距离与种群年扩张距离需要分别估计。[论文](https://doi.org/10.1111/1365-2745.12666)

## 不确定性下的多期扩散

沿用上面的三格示例。年率样本为演示值，所有年份共用一个年率。

```r
u <- dispersal_uncertainty_spec("samples", values = c(1, 1.6, 3),
                                evidence = "illustrative")
f <- dispersal_frontier(habitat, 2000:2004, src, k, u, maturity_years = 2)
f$stats[, c("year", "occupied_at_rate", "expected_occupied", "sd_occupied")]
terra::values(f$critical_rate)[3, ]  # C 的临界年率依次约为 2.885、2.885、2.885、1.443
vignette("dispersal-frontier", package = "spatioSDM")
```

### 何时使用共享速率和首次检出模型

如果同一条路径连续数年都偏快或偏慢，可在上例替换年度核。每个时间步用该窗口的边际分布，
跨步不跟踪潜在速率的后验。`shape` 大于 1 才有有限均值，大于 2 才有有限方差。

```r
k_mix <- dispersal_kernel_spec("shared-rate", annual_mean = 1.6, shape = 4)
kernel_survival(c(1, 5, 10), k_mix, elapsed_years = 3)
dispersal_frontier(habitat, 2000:2004, src, k_mix, maturity_years = 2)$stats
```

对于连续监测站，准备每个物种与站点组合到首次检出或停测的时长。以下仅示范输入，
距离单位为 km，时间为整年。`event = 0` 表示截至停测仍未检出。拟合的检出概率不能当作定殖概率。

```r
tr <- data.frame(distance = c(20, 30, 45, 80, 120, 140),
                 time = c(2, 3, 4, 7, 8, 10), event = c(1, 1, 0, 1, 0, 0),
                 species = rep(c("a", "b"), 3))
fit <- fit_arrival(tr, model = "mixed", annual_mean = 10, shape = 3)
predict(fit, data.frame(distance = c(50, 90), species = c("a", "a")), horizon = c(5, 10))
```

### 其他接口的适用范围

可将 `suitability_threshold` 设为训练数据选定的适生阈值。`dispersal_frontier()` 的
`reach_threshold` 对应 `dispersal_series()` 二值模式中的 `binary_threshold`。
二者默认均为 0.5。临界年率法适用于各向同性最近源及二值适生门。
含阻力、方向或连续适宜度时用 `dispersal_series()`。
旧接口 `dispersal_uncertainty()` 的多层路径保留历史源，其 `occupancy_probability`
只计当步新增。研究局地消失、重新定殖和成熟期时应选用新接口。

## 测试与覆盖率

```r
testthat::test_local(".")
covr::package_coverage()  # 可选，需另装 covr
```

构建与检查步骤见 [DEVELOPMENT.md](DEVELOPMENT.md)。

## 文档与教程

- **函数帮助**：`man/` 目录，安装后 `?dispersal_frontier`、`?fit_sdm` 等。
- **完整教程**：`vignettes/spatioSDM.Rmd` —— 用合成数据走一遍完整流程（可离线
  复现）。
- **真实数据教程**：`vignettes/real-data.Rmd` —— 同一流程改用 GBIF 分布记录与
  WorldClim 气候层，覆盖数据获取、去偏子采样、空间分块调优、扩散约束投影与
  时间步动态。各代码块为 `eval = FALSE`（需联网与栅格缓存，构建时不执行）。

## CI（GitHub Actions）

`.github/workflows/R-CMD-check.yaml` 在每次 push / PR 时自动运行 `R CMD check`
（含全部 testthat 测试 + vignette 构建）。构建状态见仓库 Actions 页。

## 目录结构

```
spatioSDM/
├── DESCRIPTION           # 包元数据（Imports: terra, stats, methods）
├── NAMESPACE             # 导出函数与 importFrom
├── LICENSE / .Rbuildignore / .gitignore / .gitattributes
├── .github/workflows/    # GitHub Actions CI
├── R/
│   ├── speed_kernel.R    # 从实测推进距离拟合持续速度分布
│   ├── arrival.R         # 共享逆速率核与首次检出模型
│   ├── frontier.R        # 临界年率递推与共享速率分布积分
│   ├── dispersal.R       # 8 种扩散核 + 约束投影 + dispersal_series
│   ├── kernel_spec.R     # 年度核规格 / 多年累计 / 生存函数
│   ├── uncertainty.R     # 扩散率不确定性采样与传播
│   ├── diagnose_dispersal.R # 尺度感知的扩散饱和诊断
│   ├── occurrence.R      # get_occurrences：GBIF 下载 + 清洗
│   ├── env_subsample.R   # 环境分层子采样（PCA 分箱）
│   ├── align_env.R       # 环境层与情景层对齐
│   ├── model.R           # fit_sdm 统一建模接口 + predict
│   ├── adm.R             # fit_adm 丰度建模
│   ├── nested.R          # fit_nested_sdm 多尺度嵌套
│   ├── ensemble.R        # 集成 + 逐像元不确定性（可并行）
│   ├── evaluate.R        # AUC / TSS 评估
│   ├── null_model.R      # null_auc 零模型 AUC
│   ├── tune.R            # 空间 CV 网格搜索调优（可并行）
│   ├── spatial_cv.R      # 空间分块交叉验证
│   ├── diagnostics.R     # 变量重要性 / 响应曲线
│   ├── time_maps.R       # 时间步分布动态（0/1 编码）
│   ├── richness.R        # 丰富度堆叠 + 差异
│   ├── invasion.R        # 入侵风险 / 速度 / 路径 / 生态位转移
│   └── util.R            # 内部工具（阈值 / 二值化 / 校准 / 对比）
├── man/                  # 帮助页，与 NAMESPACE 手工同步维护
├── tests/testthat/       # 单元测试
├── docs/                 # 文献依据、数值核验与历史检验
├── vignettes/            # 合成数据、真实数据及临界年率证明
├── DEVELOPMENT.md        # 开发约定（手工维护 NAMESPACE/Rd、构建与检查流程）
└── DESIGN.md             # 架构设计与后续路线图
```

## 与 megaSDM 的许可证说明

megaSDM 为 MIT 许可，本包借鉴其**思想与函数命名/数据流**（属 API 层面的合理
借鉴），实现为全新代码；其中"可侵入适宜度"、"时间步编码"、"环境子采样分箱"
等方法的原始出处已在各函数 roxygen 注释中标注引文（Shipley et al. 2022；Varela
et al. 2014；Castellanos et al. 2019）。请在使用/发布时同样注明出处。
