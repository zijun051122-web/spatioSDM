# spatioSDM

[![R CMD check](https://github.com/zijun051122-web/spatioSDM/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/zijun051122-web/spatioSDM/actions/workflows/R-CMD-check.yaml)
**[English](docs/README.en.md)** · [安装](#安装) · [扩散方法](#扩散方法的三个关键问题) · [软件比较](#和-megasdm-及-biomod2-如何搭配) · [实测结果](#真实数据上的表现) · [上手示例](#选择方法) · [函数索引](docs/functions.md)

**spatioSDM 是一个用于预测物种分布变化的 R 包。** 从一张适宜度地图出发，可以估计物种几年内能到达哪里。结合野外复访记录，还能预测新地点的定殖、原有地点的持续占据和下一次调查的检出概率。

你可以在**相同年均扩散距离**下对比不同的距离分布，指定新种群何时开始向外扩散，也可以用**多个站点的检出与未检出记录**预测未调查区域。

## 从西部调查预测东部鸟类分布

美国林务局在落基山北部开展了长期陆鸟监测。我们保留 1996 年西部 439 个网格的调查结果，训练时屏蔽东部所有年份的物种记录，连续预测 1998 年和 2000 年。到 2000 年，东部复访的 92 个网格中有 43 个检出了**暗眼灯草鹀**（*Junco hyemalis*）。

![落基山东部实测检出比例和三种预测。2000 年暗眼灯草鹀的均方误差分别为 megaSDM 实测起点 0.4154、模型起点 0.2532、spatioSDM 双尺度 0.2447。](docs/figures/rockies-zh.svg)

**为什么第二张图这么浅？** 把西部检出格作为唯一的初始来源时，东部站点距离已知扩散源较远，megaSDM 给出的平均分数只有 0.075。允许它用适宜度图推断起始分布后，平均分数升至 0.579。spatioSDM 利用西部检出率、多个邻站和当地环境，得到 0.506。实测比例为 0.467。图中本包的预测也比实测结果平滑，局地差异仍然难以预测。

图中每块边长 24 km，灰点表示没有测试记录。均方误差（MSE）按原始 8 km 网格计算，越低越好。地图展示检出结果与预测分数，不能用来推断单只鸟的飞行轨迹。[USFS 陆鸟监测与数据署名](docs/field/README.md) · [两种鸟的逐年结果](docs/field/rockies-errors.csv) · [绘图数据](docs/field/junco-blocks.csv)

## 安装

需要 R ≥ 4.1.0 和 `terra` ≥ 1.7。下面的命令从 GitHub 安装本包和必需的 R 依赖。安装后，下面的模拟示例均可离线运行。

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("zijun051122-web/spatioSDM", upgrade = "never")
library(spatioSDM)
packageVersion("spatioSDM")
```

当前版本为 **0.2.0**。无需安装 Java 或 megaSDM。拟合环境模型时，可用 R 自带的 `method = "glm"` 起步。默认方法 `"maxnet"` 需要另装同名包。其他算法、并行计算和离线教程见[安装选项](docs/workflows.md#安装选项)。

**运行真实案例**　[下载仓库](https://github.com/zijun051122-web/spatioSDM/archive/refs/heads/main.zip)并解压，在包含 `DESCRIPTION` 的项目根目录执行下面两行。脚本使用随仓库提供的网格数据重新计算两种鸟的预测，最后才读入东部的复访结果和官方对照分数。

```r
source("docs/examples/rockies.R", encoding = "UTF-8")
field_summary
```

[案例说明与数据来源](docs/field/README.md) · [从原始调查重建官方对照](docs/front-study.md) · [自己画出全部实测图](docs/field/figures.R)

## 扩散方法的三个关键问题

**1. 两个物种年均扩散距离相同，远距离到达的机会也一样吗？**

扩散核描述不同距离的相对可能性。spatioSDM 可以在相同均值下比较不同核形，区分每年独立推进和整个观测期的累计位移。有实测距离时，`select_dispersal_kernel()` 按年份或来源组验证五种候选核，保留零位移。只有可能的年扩散率范围时，`dispersal_frontier()` 可以反过来计算，目标网格要在指定年份被占据，至少需要多快的扩散速度。[距离选核](docs/workflows.md#用实测距离选核) · [临界年率推导](vignettes/dispersal-frontier.Rmd)

**2. 未调查区域离已知种群很远，应该给多低的分数？**

`survey_diffusion()` 让多个站点共同参与预测。双尺度核用指数项描述近距离影响，用衰减较慢的长尾项保留远处站点的信息。两个站点即使地理距离相同，环境适宜度差得越多，相互影响也越弱。未检出的调查同样参与计算。邻站信息很少时，预测更多地依靠训练区检出率和当地适宜度。新增的预测网格不会被当作实测站点。如果已有参照预测，还可用 `max_regret` 限制单次预测相对参照最多增加多少平方误差。[核函数与更新公式](docs/field/README.md#多站点如何参与预测)

**3. 到达之后，种群能否留下并继续扩散？**

用 `dispersal_series()` 设置新种群的成熟等待期，可以看到它何时成为下一轮扩散源。有重复调查时，`fit_patch_dynamics()` 分别估计空地定殖、原有地点持续占据和调查检出。有连续匹配的个体编号时，还能预测原有个体留存与新增数量。[成熟期示例](#栅格示例) · [复访示例](#复访示例) · [普查数量](docs/workflows.md#从普查到数量预测)

## 和 megaSDM 及 biomod2 如何搭配

| 研究任务 | 可以从哪里开始 | spatioSDM 在这一步提供什么 |
|---|---|---|
| 批量训练 MaxEnt，按物种年扩散率逐期限制分布 | [megaSDM](https://github.com/brshipley/megaSDM) 的 [dispersalRate()](https://github.com/brshipley/megaSDM/blob/ff0bf9a9c5a807b391e5492f551a98c8df6828aa/R/dispersalRate.R) 累加年度指数位移，生成受扩散限制的地图 | 复用适宜度图，比较同均值下的核形、成熟等待期和多站点传播。下方有官方软件实测对照 |
| 比较多种环境模型、集成预测并统计分布区增减 | [biomod2](https://github.com/biomodhub/biomod2) 提供[集成投影](https://biomodhub.github.io/biomod2/reference/BIOMOD_EnsembleForecasting.html)和[分布区变化统计](https://biomodhub.github.io/biomod2/reference/BIOMOD_RangeSize.html) | 接入按年份对齐的 0–1 适宜度栅格和基年种群，进一步估计何时可达、哪些地方可能持续占据 |
| 已有多年站点记录，希望同时预测分布和下一次调查 | 从本包的[调查与数量模型](docs/functions.md#定殖与种群动态)开始 | 根据数据区分未调查、调查未检出和检出，再按相同访问预算比较能找到多少新记录 |

接入其他软件导出的地图时，先核对预测值尺度、图层顺序、坐标系和分辨率。例如，biomod2 的部分预测按 0–1000 存储，确认后需要还原到 0–1。[如何接入已有适宜度图](docs/field/README.md#接入已有的适宜度图)

## 真实数据上的表现

### 跨年跨区域预测与官方 megaSDM 的比较

在 15 个监测项目中，每个项目选取两个物种，留出东部全部年份的调查记录，连续预测未来两期。下图列出全部项目，按复访记录数排序。两边共用官方 MaxEnt 适宜度图、年扩散尺度和时间间隔。第二期预测不读取第一期的实际检出结果。

![15 个项目共 1650 条东部测试记录。双尺度流程在 14 项上优于实测起点对照，在 15 项上优于模型起点对照。旧金山河口的实测起点对照更好。](docs/figures/transfer-zh.svg)

| 东部留出区的预测方法 | 项目等权 MSE | 双尺度流程相对该行的误差降幅 | 改善项目 |
|---|---:|---:|---:|
| 官方 megaSDM 2.0.0，西部实测起点 | 0.35752 | 31.16% | 14 / 15 |
| 官方 megaSDM 2.0.0，模型推断起点 | 0.28441 | 13.47% | 15 / 15 |
| spatioSDM 双尺度流程，西部实测起点 | 0.24611 | — | — |

**提升主要来自哪里？** 与官方实测起点相比，约 76% 的改善来自减小平均预测分数与实际检出率之间的偏差。即使去掉邻站信息，只保留训练区检出率和当地环境，误差也只有 0.24723。保留其余步骤，把双尺度核换成窗口指数核，误差为 0.24598，略低于双尺度核。上述 31.16% 衡量完整流程的差异，不能归给核形本身。旧金山河口项目中，官方实测起点预测得更好。

[逐项数据](docs/field/paired-projects.csv) · [参照方法与统计边界](docs/field/README.md#怎样比较两种起点) · [完整报告和其他对照](docs/front-study.md) · [预先指定的组合方法及风险界](docs/front-proof.md)

### 给 biomod2 的集成预测加上调查信息

我们用官方 [biomod2 4.3-4-6](https://github.com/biomodhub/biomod2/releases/tag/v4.3-4-6) 在落基山案例中重新拟合广义线性模型和随机森林，并对两者的预测取平均。以这张集成图为共同起点，再看引入调查信息和邻站传播分别带来什么变化。

![落基山的四组复访中，双尺度更新在三组上比直接使用 biomod2 集成图误差低。仅使用检出基准的平均误差最低。](docs/figures/ensemble-zh.svg)

两种鸟、两个年份等权平均，直接使用集成图的 MSE 为 **0.27195**，加入检出基准和双尺度传播后为 **0.25260**，降低 **7.11%**。仅用检出基准、不加邻站传播时为 **0.24933**。这个补充案例使用了额外的调查信息，适合判断两款软件如何配合，不能据此给软件整体精度排名。[案例设置](docs/field/README.md#在同一批鸟类记录上运行官方-biomod2) · [官方包调用脚本](docs/field/biomod.R) · [逐年结果](docs/field/biomod-errors.csv)

### 到达后的定殖和持续占据

另一组 38 个多年监测项目比较了本包的原双尺度方法和 0.2.0 的占据动态模型。两者使用相同的调查历史。Brier 分数是预测概率与实际检出结果之间的均方误差，越低越好。下图每个点代表一个项目，点落在虚线下方表示占据动态模型的误差更低。

![原站预测中 19 项改善，留出区 25 项改善。虚线下方表示占据动态模型误差较低。](docs/figures/occupancy-zh.svg)

| 预测位置 | 原双尺度方法 | 占据动态模型 | 平均误差降低 |
|---|---:|---:|---:|
| 有历史记录的站点 | 0.17314 | 0.17176 | 0.80% |
| 整片留出区域 | 0.24043 | 0.22030 | 8.37% |

如果目标是发现新地点，还要单独看召回率。只调查排名前 20% 的候选地点时，留出区新增检出的召回率从 **30.23% 降到 25.18%**。制定调查计划前，请按实际访问预算验证排序。[逐项目得分](docs/colonisation/tables/gains.csv) · [与 drmr、mrangr、geohabnet 和 TreeMig 的对照](docs/colonisation/README.md) · [推断条件](docs/colonisation/proof.md)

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

一片模拟林地有 114 个适生网格，起初只有一格有成熟种群。新种群若能立即向外扩散，六年后将占据 **88 格**。若要等两年，则只占据 **48 格**。

![同一片模拟林地。左图有 114 个适生网格，中图无成熟等待期时预测占据 88 格，右图等待两年时预测占据 48 格。黄色圆点标出相同的初始种群。](docs/figures/range-zh.svg)

[逐格数据](docs/figures/range-cells.csv) · [绘图脚本](docs/examples/figure.R)

<details>
<summary>展开模拟栅格示例和逐年结果</summary>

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

</details>

## 复访示例

一个站点没有检出目标物种，可能因为当地没有种群，也可能因为调查时没有发现它。若同一期内有多次访问，可以分别预测**占据概率**和**至少检出一次的概率**。

<details>
<summary>展开四站点示例，比较访问一次和两次的结果</summary>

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

</details>

## 文档与引用

- **上手操作**　[数据格式与完整工作流](docs/workflows.md) · [联网获取 GBIF 与气候数据](vignettes/real-data.Rmd) · [全部函数](docs/functions.md)
- **核对研究**　[历次研究索引](docs/README.md) · [复算步骤](docs/colonisation/reproduce.md) · [数据来源和使用条件](docs/colonisation/sources.md)
- **开发与反馈**　[更新记录](NEWS.md) · [构建与测试](DEVELOPMENT.md) · [报告问题](https://github.com/zijun051122-web/spatioSDM/issues)。请附最小可运行示例和 `sessionInfo()`，涉及敏感物种时请使用模拟坐标。

spatioSDM 是独立开发的 R 包，沿用了 [Shipley 等（2022）](https://doi.org/10.1111/ecog.05450) 将扩散限制纳入多时间步分布预测的思路。代码采用 [MIT 许可](LICENSE)。使用本包发表研究时，运行 `citation("spatioSDM")` 或查看 [CITATION.cff](CITATION.cff) 获取软件引用，并单独引用使用的数据与方法。
