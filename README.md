# spatioSDM

[![R CMD check](https://github.com/zijun051122-web/spatioSDM/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/zijun051122-web/spatioSDM/actions/workflows/R-CMD-check.yaml)
[English](docs/README.en.md) · [安装](#安装) · [选择方法](#选择方法) · [数据与实操](docs/workflows.md) · [函数索引](docs/functions.md) · [研究与复现](docs/README.md)

**spatioSDM 是一个用于预测物种分布变化的 R 包。** 给定环境条件和已有种群的位置，你可以估计一个物种在未来几年能扩散到哪里。如果还有长期调查记录，你可以进一步预测它在新地点定殖的可能性、原有种群能否持续存在，以及下一次调查能否发现它。

假设一片林地里有 114 个适生网格，起初只有一格有成熟种群。如果新种群要等两年才能向外扩散，六年后的分布会有多大差别？

![同一片模拟林地。左图有 114 个适生网格，中图无成熟等待期时预测占据 88 格，右图等待两年时预测占据 48 格。黄色圆点标出相同的初始种群。](docs/figures/range-zh.svg)

在这组模拟中，新种群若能立即向外扩散，六年后将占据 **88 格**。若要等两年，则只占据 **48 格**。两种情景使用相同的环境和扩散核，改变的只有新种群的成熟时间。[运行示例](#栅格示例) · [逐格数据](docs/figures/range-cells.csv) · [绘图脚本](docs/examples/figure.R)

## 安装

需要 R ≥ 4.1.0 和 `terra` ≥ 1.7。下面的命令从 GitHub 安装本包和必需的 R 依赖。安装后，首页两个示例都能离线运行。

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("zijun051122-web/spatioSDM", upgrade = "never")
library(spatioSDM)
packageVersion("spatioSDM")
```

当前版本为 **0.2.0**。无需安装 Java 或 megaSDM。拟合环境模型时，可用 R 自带的 `method = "glm"` 起步。默认方法 `"maxnet"` 需要另装同名包。其他算法、并行计算和离线教程见[安装选项](docs/workflows.md#安装选项)。

## 选择方法

可以从已有的数据直接开始。例如，有逐年适宜度图就可以进行扩散投影。只有固定站点的复访记录，也可以直接拟合占据模型。

| 手头的数据 | 想回答的问题 | 从这里开始 |
|---|---|---|
| 物种出现点和气候、地形等环境栅格 | 哪些地方适合它生存？ | [抽背景点并拟合适宜度](docs/workflows.md#从出现点到适宜度) |
| 适宜度地图、已知种群位置和扩散距离 | 到某一年能扩散到哪些网格？ | [逐期投影](#栅格示例) |
| 固定站点的逐年调查和复访次数 | 如何区分定殖、持续占据与实际检出？ | [复访预测](#复访示例) |
| 多物种记录和多套未来环境 | 不同情景下，哪些地区的物种丰富度会改变？ | [批量运行](docs/workflows.md#多物种与多情景) |
| 普查数量或连续匹配的个体编号 | 原有个体能留下多少，又有多少新增？ | [数量预测](docs/workflows.md#从普查到数量预测) |
| 实测位移、观察时长和分组 | 哪种扩散核能更好地预测后期距离？ | [用实测距离选核](docs/workflows.md#用实测距离选核) |

## 栅格示例

下面用三个圆形区域构造适生地，每格边长 1 km。从 2020 年开始，每年更新一次分布。两种情景都使用年均推进距离为 3.3 km 的指数核。

```r
library(spatioSDM)
library(terra)

grid <- rast(nrows = 13, ncols = 21, xmin = 0, xmax = 21000,
             ymin = 0, ymax = 13000, crs = "EPSG:3857")
x <- init(grid, "col")
y <- init(grid, "row")
habitat <- (x - 5)^2 + (y - 8)^2 <= 16 |
           (x - 11)^2 + (y - 5)^2 <= 12 |
           (x - 18)^2 + (y - 8)^2 <= 9
source_map <- (x == 4) & (y == 8)

project_range <- function(wait) {
  dispersal_series(
    suitability = rep(habitat, 7), time_steps = 2020:2026,
    source = source_map, maturity_years = wait,
    kernel = dispersal_kernel_spec("exponential", annual_mean = 3.3)
  )
}
fast <- project_range(0)
slow <- project_range(2)
data.frame(year = fast$stats$year, immediate = fast$stats$NumberCells,
           wait_two_years = slow$stats$NumberCells)
```

| 新种群的成熟等待期 | 2020 | 2021 | 2022 | 2023 | 2024 | 2025 | 2026 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 年 | 1 | 21 | 48 | 59 | 74 | 85 | 88 |
| 2 年 | 1 | 21 | 21 | 21 | 48 | 48 | 48 |

第一年的结果相同，因为初始种群已经成熟。等待两年的情景中，2021 年新占据的网格到 2023 年才成熟，首次参与 2023 至 2024 年的扩散。用 `plot(slow$binary[[7]])` 可查看最后一年的地图。

这个示例按阈值判定占据。真实项目可把 `rep(habitat, 7)` 换成逐年适宜度栅格，第一层对应基年。模型只在给定的年份更新扩散源。[独立脚本](docs/examples/range.R) · [扩散率与不确定性](vignettes/dispersal-frontier.Rmd)

## 复访示例

一个站点没有检出目标物种，可能因为当地没有种群，也可能因为调查时没有发现它。若同一期内有多次访问，可以分别预测**占据概率**和**至少检出一次的概率**。

下面用四个站点的三年记录演示，坐标单位为 km。调查年份内，每站访问两次。`hits` 记录其中有几次检出了目标物种。**0 表示调查过但未检出，`NA` 表示没有调查。** D 站只有坐标。我们允许其他站点的个体扩散到 D 站，并把 D 站排除在扩散源之外。

```r
library(spatioSDM)
xy <- cbind(x = 0:3, y = c(0, 0, 1, 1))
hits <- rbind(A = c(2, 2, 1), B = c(0, 1, 0),
              C = c(0, NA, 1), D = c(NA, NA, NA))
visits <- 2 * (!is.na(hits))
net <- patch_network(xy, scale = 2, donors = rowSums(visits) > 0)
h <- patch_habitat(hits, visits, net)
fit <- fit_patch_dynamics(hits, net, visits, habitat = h$habitat)

once <- predict(fit, steps = 1, visits = 1)
twice <- predict(fit, steps = 1, visits = 2)
round(cbind(occupied = once$occupancy[, 1],
            one_visit = once$detection[, 1],
            two_visits = twice$detection[, 1]), 3)
```

| 站点 | 下一年占据概率 | 访问一次的检出概率 | 访问两次至少检出一次的概率 |
|---|---:|---:|---:|
| A | 0.832 | 0.453 | 0.640 |
| B | 0.715 | 0.381 | 0.542 |
| C | 0.745 | 0.402 | 0.570 |
| D | 0.693 | 0.381 | 0.536 |

以 D 站为例，多访问一次，预计发现目标物种的机会从 38.1% 升至 53.6%。改变的是调查计划，预测占据概率仍为 69.3%。这些数值来自演示数据。只有单次访问且没有外部检出率资料时，默认模型只能估计表观占据。

如果关心新种群能否建立，可查看 `twice$colonisation`。如果关心原有地点下一期是否仍被占据，可查看 `twice$persistence`。两者分别以此前空缺和此前占据为条件。[独立脚本](docs/examples/visits.R) · [复访、数量与群落教程](vignettes/patch-dynamics.Rmd)

## 真实数据上的表现

在 38 个多年监测项目中，我们分别考察了两种情况。一种是在有历史记录的站点连续预测未来两期，另一种是把整片区域所有年份的记录留出，预测该区未来两期的检出情况。两种方法使用相同的历史资料，预测第二期时都看不到第一期的实际结果。下表比较 0.2.0 的占据动态模型和本包原有的双尺度传播方法。每项研究权重相同。Brier 分数是预测概率与实际检出结果之间的平均平方误差，越小越好。

| 预测位置 | 原双尺度方法 | 占据动态模型 | 误差降低 | 改善的研究数 |
|---|---:|---:|---:|---:|
| 有历史记录的站点 | 0.17314 | 0.17176 | 0.80% | 19 / 38 |
| 整片未调查区域 | 0.24043 | 0.22030 | 8.37% | 25 / 38 |

留出区的改善主要来自减少对未检出地点的高估。但以发现新地点为目标时，结论会变。若只调查排名前 20% 的候选地点，留出区新增检出的召回率从 30.23% 降至 25.18%。这项指标按留出区实际新增的 129 次检出汇总。制定复查计划时，建议直接比较相同预算下能找到多少新记录。

这组数据比较了两套完整流程，不能把全部改善归因于扩散核的形状。与其他软件比较时，结果也随调查项目而变化。查看[与 drmr、mrangr、geohabnet 和 TreeMig 的对照](docs/colonisation/README.md)、[逐项目结果](docs/colonisation/tables/by-project.csv)和[统计推断的适用范围](docs/colonisation/proof.md)。

## 文档与引用

- **上手操作**　[数据格式与完整工作流](docs/workflows.md) · [联网获取 GBIF 与气候数据](vignettes/real-data.Rmd) · [全部函数](docs/functions.md)
- **核对研究**　[历次研究索引](docs/README.md) · [复算步骤](docs/colonisation/reproduce.md) · [数据来源和使用条件](docs/colonisation/sources.md)
- **开发与反馈**　[更新记录](NEWS.md) · [构建与测试](DEVELOPMENT.md) · [报告问题](https://github.com/zijun051122-web/spatioSDM/issues)。请附最小可运行示例和 `sessionInfo()`，涉及敏感物种时请使用模拟坐标。

spatioSDM 是独立开发的 R 包，沿用了 [Shipley 等（2022）](https://doi.org/10.1111/ecog.05450) 将扩散限制纳入多时间步分布预测的思路。代码采用 [MIT 许可](LICENSE)。使用本包发表研究时，运行 `citation("spatioSDM")` 或查看 [CITATION.cff](CITATION.cff) 获取软件引用，并单独引用使用的数据与方法。
