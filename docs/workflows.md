# 从数据到预测

[项目首页](../README.md) · [函数索引](functions.md) · [研究结果与复现](README.md) · [English overview](README.en.md)

如果第一次使用 spatioSDM，先跟着[出现点示例](#从出现点到适宜度)画出适宜度图，再用同一套数据做[多物种情景预测](#多物种与多情景)。有固定站点记录时，可直接阅读[复访和调查计划](#复访和调查计划)或[普查数量](#从普查到数量预测)。有距离记录时，见[选核](#用实测距离选核)和[扩散率的不确定性](#扩散率的不确定性)。

已有其他软件输出的环境预测？参阅[已有适宜度图的接入步骤](field/README.md#接入已有的适宜度图)，或用[落基山陆鸟实测例子](field/README.md)从网格数据直接开始。本文其余示例使用模拟数据。

## 安装选项

先按[首页安装说明](../README.md#安装)安装 spatioSDM。本文示例均使用模拟数据，安装后可以离线运行。`terra` 负责空间数据，R 自带的 `stats` 可拟合广义线性模型。其他依赖按任务选装。

| 如果要做这件事 | 需要安装的 R 包 |
|---|---|
| 使用 `fit_sdm()` 的默认最大熵模型 | `maxnet` |
| 用广义加性模型、梯度提升树或随机森林 | 分别为 `mgcv`、`gbm` 和 `randomForest` |
| 用负二项分布拟合丰度 | `MASS` |
| 下载 GBIF 记录和 WorldClim 气候数据 | `rgbif` 和 `geodata` |
| 并行调参、集成或分物种运行 | `future` 和 `future.apply` |
| 从源码构建随包教程 | `knitr`、`rmarkdown`、教程示例用到的包和 Pandoc |

例如，运行[真实数据教程](../vignettes/real-data.Rmd)前，可在 R 中执行 `install.packages(c("rgbif", "geodata", "gbm"))`。若要在本地 R 帮助系统阅读全部教程，可在装好 Pandoc 后运行以下命令。安装和构建需要联网获取缺少的依赖。

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("zijun051122-web/spatioSDM", dependencies = TRUE,
                        build_vignettes = TRUE, upgrade = "never")
vignette(package = "spatioSDM")
```

在 R 中输入 `?spatioSDM::fit_sdm` 查看参数。要运行包内示例，加载包后输入 `example(run_sdm_batch)`。若暂时无法构建教程，可直接阅读[教程源文件](../vignettes)。

## 整理输入

| 数据 | 最小结构 | 建模前要确认的事项 |
|---|---|---|
| 出现点 `occ` | 点状 `SpatVector` 或前两列为 x、y 的矩阵 | 点的坐标系与环境一致。经纬度按经度、纬度排列 |
| 环境 `env` | 有坐标系的 `SpatRaster`，每个变量一层 | 图层名称唯一。训练与未来环境使用相同变量、单位和网格 |
| 背景 `bg` 或缺失点 `absence` | 与出现点格式相同，按调查设计选用 | 背景描述可用环境。只有调查证据支持物种缺失时才用 `absence` |
| 复访 `hits` 与 `visits` | 行是站点，列是时期，顺序完全一致 | 检出访次不超过总访次。未调查时用 `NA` 和 0，已调查但未检出时用 0 和正访次 |
| 普查 `counts` 与匹配数 `survivors` | 站点 × 普查期，匹配数少一列 | 可匹配个体数不超过相邻两期的任一期总数 |
| 位移 `distance` | 非负千米数，附持续年数，可加结束年和组标识 | 同一个体或同一来源组的多次位移应保留共同标识 |

拿到实际项目的文件后，可用 `terra::rast("climate.tif")` 读取栅格，用 `terra::vect("records.gpkg")` 读取点。检查 `terra::crs()` 和 `terra::compareGeom()`。需要调整网格时，先区分连续变量和土地覆盖等分类变量，再看 [align_env()](../man/align_env.Rd) 和 [align_scenario()](../man/align_scenario.Rd)。

## 从出现点到适宜度

**目标是检验模型能否从西部推到东部。** 下面先模拟一片 20 × 15 km 的研究区，每格边长 1 km。气温从西向东升高，降水从南向北增加。按两个梯度抽取 55 个出现点。

```r
library(spatioSDM)
library(terra)
set.seed(42)

grid <- rast(nrows = 15, ncols = 20, xmin = 400000, xmax = 420000,
             ymin = 5000000, ymax = 5015000, crs = "EPSG:32632")
east <- init(grid, "col")
north <- 16 - init(grid, "row")
env <- c(8 + east / 4, 400 + north * 20)
names(env) <- c("temp", "rain")
gradient <- -1 + (east - 10) / 5 + (north - 8) / 3
weight <- plogis(values(gradient, mat = FALSE))
ids <- sample.int(ncell(grid), 55, prob = weight)
occ <- xyFromCell(env, ids)
```

把东侧五列完全留出。训练背景只从西部抽取，测试背景只从东部抽取。`sample_background()` 默认排除相应的出现点网格。若有可达范围或调查努力数据，可分别用 `accessible` 和 `bias` 限制候选区或改变抽样权重。

```r
train <- values(east, mat = FALSE)[ids] <= 15
occ_train <- occ[train, , drop = FALSE]
occ_test <- occ[!train, , drop = FALSE]
bg_train <- sample_background(env, occ_train, n = 100,
                              accessible = east <= 15, seed = 1)
bg_test <- sample_background(env, occ_test, n = 30,
                             accessible = east > 15, seed = 2)

fit <- fit_sdm(occ_train, env, bg = bg_train, method = "glm")
suit <- predict(fit, env)
score <- evaluate_sdm(fit, occ_test, bg = bg_test)
round(score$auc, 3)
plot(suit, main = "Habitat suitability")
points(occ_train, pch = 1)
points(occ_test, pch = 4)
```

圆圈是训练点，叉号是留出的测试点。示例的东部 AUC 约为 **0.690**，衡量模型把测试出现点排在测试背景点之前的能力。背景样本的范围与数量会影响这项指标。若要把分数理解为真实占据概率，还需要相应的观测设计与校准。

需要同时选算法、调参和评估时，在西部训练集内用 `compare_models()` 比较算法，用 `tune_sdm()` 调整单一算法，再用东部数据做一次最终评估。将阈值固定在训练阶段，避免根据最终测试结果反复修改参数。

## 多物种与多情景

**接着上节运行**，或下载[完整脚本](examples/scenarios.R)。下面改做独立的情景演示，用全部基年出现点重新拟合。我们假设这些位置已有种群，因此同时设置 `occ` 和 `source`。增加物种 B 后，分别比较气温保持不变和升高 2 °C 两种情景。降水保持不变。

```r
other <- xyFromCell(env, sample.int(ncell(env), 40))
jobs <- list(
  A = list(occ = occ, source = occ, rate_km = 1.6),
  B = list(occ = other, source = other, rate_km = 1.8, maturity_years = 2)
)
warm <- env
warm[["temp"]] <- env[["temp"]] + 2
scenarios <- list(
  unchanged = c("2021" = "base", "2022" = "base"),
  warming = c("2021" = "warm", "2022" = "warm")
)

batch <- run_sdm_batch(
  jobs, env = list(base = env, warm = warm), scenarios = scenarios,
  baseline_year = 2020, method = "glm", threshold = 0.25,
  background = list(n = 100, method = "hybrid"), seed = 3
)
batch$manifest[, c("species", "scenario", "year", "NumberCells")]
batch$richness$warming
plot(batch$richness$warming[["y2022"]])
```

`manifest` 的 12 行对应两个物种、两种情景及三个年份。`NumberCells` 统计单一物种占据的网格数。丰富度图则逐格统计同一年被预测存在的物种数，取值为 0、1 或 2。

| 2022 年预测占据的网格数 | 环境不变 | 升温 2 °C |
|---|---:|---:|
| 物种 A | 183 | 222 |
| 物种 B | 126 | 145 |

这些数字只描述当前模拟。换成自己的数据时，有四处设置尤其值得检查。

1. **区分训练位置和初始种群。** 常规任务只填 `occ` 而省略 `source` 时，模型会对基年适宜度应用阈值来推断初始分布。观察到的出现点不会自动成为唯一扩散源。
2. **为每个物种指定扩散信息。** 常规任务从 `rate_km`、`kernel` 和 `distances` 中选一项。若改用 `history` 做调查史预测，请按[接口说明](../man/run_sdm_batch.Rd)提供基年调查点和对照点，使用投影栅格，并保持情景年份一致。
3. **先定年份，再定阈值。** `base` 对应基年。只在情景中列出后续年份。`threshold` 控制常规任务的环境适宜度，`reach` 控制可达概率。默认 `"maxTSS"` 从训练点选取适宜度阈值。
4. **保存和复查输出。** `reuse = TRUE` 会在同一物种内复用重复的环境预测。`workers` 大于 1 时按物种并行。`output` 可指定尚不存在的目录保存地图和表格。若采用 `on_error = "record"` 且有物种失败，先排查失败记录，程序会暂缓输出丰富度。

## 复访和调查计划

同一站点每年只有一次检出记录时，可将每次调查整理成一行，包含 `site`、栅格编号 `cell`、`year` 和 `detected`（0 或 1）。跳过缺访年份。`fit_range_dynamics()` 利用训练期内的早期年份预测后期检出，选择空间约束。若有同一期多次复访，请使用[首页的站点示例](../README.md#复访示例)，把检出过程单独建模。

假设只能访问两个站点，A 已有记录，调查目标是发现新地点。用调查前已知的信息定义候选资格。

```r
library(spatioSDM)
p <- c(A = 0.85, B = 0.58, C = 0.41, D = 0.41)
survey_alerts(p, budget = 2, eligible = c(FALSE, TRUE, TRUE, TRUE))
```

结果为 `0, 1, 0.5, 0.5`。B 一定入选，C 和 D 并列，剩下一个名额在两者间等概率分配。返回值是各站点被抽中的概率，实际调查时还要落实抽样。比较两种方案时固定候选集合、访问预算和随访期，并查看找到的新记录数。

## 从普查到数量预测

两次普查相隔五年。A 站第一次有 12 个个体，第二次有 9 个，其中 8 个可以与第一次匹配。下面预测此后四年以及再过七年的数量。`intervals = c(4, 7)` 表示距末次普查第 4 年和第 11 年。

```r
library(spatioSDM)
xy <- cbind(x = c(0, 1, 2), y = c(0, 0, 1))
net <- patch_network(xy, scale = 2)
counts <- rbind(A = c(12, 9), B = c(2, 6), C = c(0, 1))
matches <- matrix(c(8, 2, 0), ncol = 1)
out <- forecast_linked_census(counts, matches, net,
                              elapsed = 5, intervals = c(4, 7))
round(cbind(retained = out$retained[, 1],
            added = out$recruitment[, 1],
            total = out$expected_count[, 1]), 2)
```

第一段预测中，A 站预期保留 6.77 个旧个体，新增 1.23 个，合计 8.00 个。小数来自期望值。新增可包含迁入或在本地出生并存留至普查的个体。若调查覆盖率或个体匹配率随年变化，应先评估漏记的影响。

只有总数时，可查看 [forecast_patch_counts()](../man/forecast_patch_counts.Rd)。如果每期记录的是多次访问中的检出次数，应走复访流程。[站点与群落教程](../vignettes/patch-dynamics.Rmd)还介绍了种群阶段、竞争和调查模拟。

## 用实测距离选核

扩散核描述一段时间内扩散距离的分布。下面假设每年观测 8 次独立位移，特意保留零位移。`year` 表示观测结束年，`elapsed_years` 表示每次观测跨越的年数。这里用重复的数列示范接口。

```r
library(spatioSDM)
d <- rep(c(0, 0.3, 1, 1, 3, 6, 9, 10), 4)
year <- rep(2017:2020, each = 8)
choice <- select_dispersal_kernel(d, elapsed_years = 1, year = year)
choice$selected
choice$scores
round(kernel_survival(c(1, 4, 8), choice$kernel, elapsed_years = 2), 3)
```

本例选出 `local`，两年累计距离达到 1、4、8 km 的概率约为 **0.726、0.481、0.389**。这些概率只描述距离。在地图上预测占据时，还要考虑扩散源、适宜度和定殖。

- 有年份时，`select_dispersal_kernel()` 只用较早年份预测较晚年份。存在关联记录时传入 `group`，默认把验证组的历史也从该折训练集中移除。无论用哪种方式，都要先单独留出最终评估集。
- `scores$crps` 用训练预测均值标准化连续分级概率评分，越小越好。默认规则允许在接近最优时选更简单的候选。可用验证折少于两折时，回退到保留零距离的单指数核。
- 如果实际目标是预测站点是否检出，请用调查记录验证。距离评分最低的核，未必最适合预测分布。

## 扩散率的不确定性

**先运行[首页的栅格示例](../README.md#栅格示例)**，得到 `habitat` 和 `source_map`。把参考年均距离设为 3.3 km，再用三个可能的速率演示结果对假设的敏感性。

```r
annual <- dispersal_kernel_spec("exponential", annual_mean = 3.3)
rates <- dispersal_uncertainty_spec("samples", values = c(2, 3.3, 5),
                                    evidence = "illustrative")
front <- dispersal_frontier(rep(habitat, 7), 2020:2026, source_map,
                            annual, rates, maturity_years = 2)
front$stats[, c("year", "occupied_at_rate", "expected_occupied", "sd_occupied")]
```

2026 年参考速率下有 48 格占据，三个速率等权平均为 39.33 格。`evidence = "illustrative"` 标明这组速率只供演示。`front$critical_rate` 给出达到各网格所需的临界年率。适用条件和推导见[扩散前沿教程](../vignettes/dispersal-frontier.Rmd)。

| 参数 | 数值的含义 |
|---|---|
| `dispersal_kernel_spec(annual_mean = ...)` 或批量任务中的 `rate_km` | 千米 / 年 |
| `dispersal_series(rate_per_year = ...)` 配合核名称使用 | 地图单位 / 年，经纬度栅格用千米 / 年 |
| `constrain_dispersal(rate = ...)` | 当前整个时间步的平均距离，投影栅格用地图单位，经纬度栅格用千米 |
| `patch_network(scale = ...)` | 与传入的平面坐标使用相同的距离单位 |

## 记录只有首次检出时间时

连续监测中，有些地点直到项目结束也未检出。保留这些记录，令 `event = 0`，`time` 填写已经随访的年数。对已检出的地点令 `event = 1`，填写首次检出所用年数。

```r
library(spatioSDM)
tr <- data.frame(distance = c(20, 30, 45, 80, 120, 140),
                 time = c(2, 3, 4, 7, 8, 10), event = c(1, 1, 0, 1, 0, 0),
                 species = rep(c("a", "b"), 3))
fit <- fit_arrival(tr, model = "mixed", annual_mean = 10, shape = 3)
predict(fit, data.frame(distance = c(50, 90), species = c("a", "a")),
        horizon = c(5, 10))
```

每行对应一个预测地点，每列对应一个截止年。结果表示截至该年已首次检出的累计概率。模型假定自第一年起连续监测，且给定模型变量后，随访中止不额外透露事件时间。仅凭首次检出时间，无法分辨个体到达、成功定殖和首次被观察到的日期。

## 如何安排独立验证

- **预测新年份**时，先确定截止年。训练数据只含到该年已经知道的信息，包括当时已结束的位移和已完成的调查。多步前推期间只按预定方案更新状态。
- **预测未调查区域**时，在拟合、抽背景点、估计栖息地和计算传播压力之前留出整个区域的调查记录。若已知目标站坐标，可保留这些接收点，用 `patch_network(..., donors = ...)` 限制来源。
- **按决策目标评分**。检出概率可用 Brier 分数，距离分布可用 CRPS，巡查计划看同等预算下新增检出的召回率。跨研究汇总时保留研究权重，并报告项目间差异。

可对照[真实数据的试验方案与复算步骤](colonisation/reproduce.md)和[推断条件](colonisation/proof.md)检查自己的设计。
