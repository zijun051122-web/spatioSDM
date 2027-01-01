# 落基山陆鸟的跨年与跨区域预测

[中文首页](../../README.md) · [English overview](../README.en.md) · [实测数据脚本](../examples/rockies.R) · [全部研究](../README.md)

如果一个地区从未提供过物种记录，能否用西侧的鸟类监测预测东侧四年后的检出？我们从 15 个项目中选了东部测试记录最多的 **Rockies**，保留两种鸟和两次复访。首页地图展示按学名排序的第一种鸟在最后一期的结果。选择案例时没有按预测改善幅度排序。

## 先跑一次真实案例

安装 [spatioSDM](../../README.md#安装)，[下载仓库](https://github.com/zijun051122-web/spatioSDM/archive/refs/heads/main.zip)并解压。将 R 的工作目录设为包含 `DESCRIPTION` 和 `docs` 的文件夹。

```r
source("docs/examples/rockies.R", encoding = "UTF-8")
field_summary
subset(field, species == "Juncohyemalis" & year == 2000)[1:5, ]
```

这段代码只需 spatioSDM 与 terra。它使用已经拟合好的适宜度分数，重新计算两期的双尺度、窗口指数及无邻站预测，然后读入东部实测标签和官方 megaSDM 的两套已存预测。`field` 每行是一种鸟在一次复访中的记录，`field_summary` 每行汇总一种鸟在一期的均方误差。以下数值由[实际运行脚本](figures.R)与[原试验结果](../front-scores.csv)逐一核对。

| 物种 | 复访年 | 检出 / 复访格 | megaSDM 实测起点 | megaSDM 模型起点 | spatioSDM 双尺度 | 窗口指数 | 去掉邻站 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 暗眼灯草鹀 | 1998 | 45 / 88 | 0.48404 | 0.24220 | 0.24471 | 0.24614 | 0.24319 |
| 暗眼灯草鹀 | 2000 | 43 / 92 | 0.41541 | 0.25316 | 0.24474 | 0.24409 | 0.24431 |
| 松金翅雀 | 1998 | 40 / 88 | 0.41246 | 0.35995 | 0.26295 | 0.26305 | 0.25994 |
| 松金翅雀 | 2000 | 54 / 92 | 0.53234 | 0.26956 | 0.24021 | 0.24192 | 0.23910 |
| **两期和两物种等权** | | **182 / 360** | **0.46106** | **0.28122** | **0.24815** | **0.24880** | **0.24663** |

[暗眼灯草鹀](https://birdnet.cornell.edu/taxonomy/species/Junco%20hyemalis)的学名是 *Junco hyemalis*，[松金翅雀](https://birdnet.cornell.edu/taxonomy/species/Spinus%20pinus)是 *Spinus pinus*。360 条记录包含同一站点的不同年份和物种，不能当作 360 个独立样本。分数越低越好。1998 年暗眼灯草鹀以官方模型起点表现最好。四组等权平均时，去掉邻站的结果略好于双尺度。这个例子尤其说明，改善背景检出水平和改善距离权重是两个不同的问题。

![暗眼灯草鹀在 2000 年的东部复访结果、两套官方预测与双尺度预测，空间分块和色标一致。](../figures/rockies-zh.svg)

每个小方块对应 3 × 3 个原始 8 km 网格。92 个复访网格分布在 49 个有记录的图块中，每块有 1 至 4 个复访网格。左图为块内检出比例，另三幅为同一批网格的平均预测分数。灰点标出没有测试记录的块，无插值。MSE 先在每个受访网格上计算，再平均。颜色相近不保证每个站都预测正确。[逐块数值和记录数](junco-blocks.csv) · [逐年评分](rockies-errors.csv)

## 训练时能看到什么

- **站点与年份**　采用 USFS 陆鸟定点监测。以归档位置匹配站点。一个 8 km 网格若有多个可用站，基年按站点标识排序保留一个，后期只取原站的真实复访。每个站年用首次非空调查清单，清单未列目标鸟记为未检出，缺访保留为缺访。
- **地理边界**　用基年站点确定等距方位投影。对基年调查网格去重，按格心横坐标的第 75 百分位划分东西区域，边界上的网格归入东部。所有年份的东部物种标签都从训练中排除。边界没有额外缓冲带，结果不代表跨大陆迁移。
- **共同输入**　西部 439 个基年代表站中，暗眼灯草鹀检出 222 站，松金翅雀检出 199 站。环境模型使用同一套 [WorldClim 2.1](https://www.worldclim.org/data/worldclim21.html) 气候常值（BIO1、4、12、15）及两个地理坐标梯度。固定基年环境，1996 年推进至 1998 年，再推进到 2000 年。第二步看不到第一步的实测结果。气候资料含 1970 至 2000 年的长期平均，本例是固定环境的回顾性检验。
- **空间尺度**　用 1992 至 1996 年西部的相邻年调查，取新检出格距上一年最近检出格的平均距离。暗眼灯草鹀的 136 个事件给出 10.951 km/年，松金翅雀的 158 个事件给出 13.829 km/年。这个量受调查间距和漏检影响，只用作传播尺度。两种方法都能使用同一尺度。
- **回访标签**　东部共 93 个不同网格至少得到过一次后期复访。1998 年有 88 格，2000 年有 92 格。两种鸟共用相同的复访安排。比较对象是检出结果，缺少同一时期的重复观测时，无法从这些标签单独识别真实定殖、灭绝和漏检。

## 多站点如何参与预测

令 $d_{ij}$ 为预测网格与训练站点之间的距离，$H_i$ 和 $H_j$ 为当前适宜度，$v$ 为年扩散尺度，$t$ 为本步年数。相同距离下，环境差异越大，权重越低。

$$
x_{ij}=\frac{d_{ij}(1+2|H_i-H_j|)}{vt},\qquad
K(x)=\frac12 e^{-2x}+\frac{1}{2[1+(\pi x/3)^2]}.
$$

双尺度核将快速衰减的指数项和衰减较慢的长尾项各赋一半权重。对非负距离，生存函数的积分等于平均距离。两项积分分别为 $1/4$ 和 $3/4$，合计为 1，与窗口指数 $e^{-x}$ 相同。因此在统一的环境距离和时间尺度下可以单独检验形状。这个等式只保证尺度可比。

例如，两站相距 24 km，按暗眼灯草鹀的两年尺度计算。若适宜度相同，有效距离仍为 24 km。若适宜度相差 0.5，有效距离变成 48 km。下面算的是邻站权重，尚未合并各站的调查结果。

```r
v <- rates$rate_km[rates$species == "Juncohyemalis"]
x <- 24 * (1 + 2 * c(0, 0.5)) / (2 * v)
round(0.5 * exp(-2 * x) + 0.5 / (1 + (pi * x / 3)^2), 3)
```

将本地环境基准记作 $m_i$。它等于训练区基年检出率，加上当地适宜度与基年训练站平均适宜度之差的一半，再限制在 0 至 1 之间。令 $q_j$ 为上一期训练站分数。对于没有本地历史的网格，更新为

$$
q'_i=\frac12\left(m_i+\frac{m_i+\sum_j K(x_{ij})q_j}{1+\sum_j K(x_{ij})}\right).
$$

未检出站的初值为零，权重仍进入分母。若全部邻站的权重趋于零，分数就回到 $m_i$。训练站不把自身当邻站，其局地历史另行合并。每一步仅更新原调查网络上的来源分数，查询东部网格不会凭空增加调查站。[实现](../../R/survey_diffusion.R) · [完整推导](../front-proof.md)

## 怎样比较两种起点

官方 [megaSDM 2.0.0](https://github.com/brshipley/megaSDM/tree/ff0bf9a9c5a807b391e5492f551a98c8df6828aa) 的 `dispersalRate()` 把独立年度指数增量累加。我们保留官方 MaxEnt 拟合、投影和扩散函数，并报告两种起点。`mega` 将基年二值图统一为西部实测检出格。`mega_native` 保留模型根据适宜度推断的起点，此时东部也可能出现初始来源。两者都没有用东部实际检出记录拟合。[官方调用](../atlas-official.R) · [留出与核对代码](../front-evaluation.R)

15 个项目中，每个物种每期先对可用地点平均平方误差，再等权平均两期、物种、项目。相对改善为 $100(1-\bar R_{新}/\bar R_{参照})$。这些记录存在监测计划之间的关联。全部项目都列在[逐项表](paired-projects.csv)，图中三个标记的纵向错开只用于区分方法。

| 东部两期 | 项目等权 MSE | 解释 |
|---|---:|---|
| 官方实测起点 | 0.357520 | 按西侧实测种群推进 |
| 官方模型起点 | 0.284410 | 保留模型推断的基年分布 |
| 未加扩散限制的官方适宜度 | 0.265147 | 同一环境模型 |
| 只用西部检出率 | 0.247591 | 每个物种期的空间常数 |
| 无邻站 | 0.247225 | 本地环境基准 |
| 双尺度 | 0.246111 | 图中 spatioSDM 的预测 |
| 窗口指数 | 0.245984 | 保留多站点更新，只换距离权重 |
| 年度卷积 | 0.245383 | 在多站点更新内用年度指数累加 |
| 最近受访站 | 0.245236 | 只用最近的其他调查站 |
| 受限组合 | 0.286657 | 额外使用官方实测起点的预测分数 |

原实验事先指定的统计检验针对**受限组合**。其相对官方实测起点的平均 MSE 下降 19.82%。在 12 个调查簇独立、簇内允许相关且保留项目权重等假设下，平均绝对改善的单侧 95% 下界是 0.028065。给 `survey_diffusion()` 传入 `reference` 和 `max_regret = 0.04`，即使未来结果未知，输出也限制在对检出和未检出两种标签都能保证额外平方误差不超过 0.04 的范围内。这个逐次上限和前面的平均改善下界分别回答最坏情形与平均表现。首页展示的独立双尺度流程没有同样的总体优势证明。另一次 38 项占据模型检验也使用不同资料和参照，两批项目不合并计数。[原计划](../front-design.md) · [全部对照与失利情形](../front-study.md) · [风险界](../front-proof.md) · [38 项检验](../colonisation/README.md)

## 接入已有的适宜度图

对于 [biomod2 的集成预测](https://biomodhub.github.io/biomod2/reference/BIOMOD_EnsembleForecasting.html)，先用 [get_predictions()](https://biomodhub.github.io/biomod2/reference/getters.out.html) 取出一种物种、一种情景、一种集成方法的连续栅格。对 [megaSDM](https://github.com/brshipley/megaSDM)，可读取施加扩散限制前的连续适宜度图，避免同一轮预测重复施加距离约束。

1. **统一数值尺度。** 检查原模型的导出设置和实际范围。若确认使用了 [0–1000 存储](https://biomodhub.github.io/biomod2/reference/BIOMOD_Projection.html)，将图层除以 1000。已有 0–1 图层直接使用。保留无数据网格为 `NA`。
2. **统一网格和年份。** 每张图对应一个时点，按时间顺序堆叠，第一层为基年。用 `terra::compareGeom()` 检查坐标系、范围和分辨率。`survey_diffusion()` 需要已知线性单位的投影栅格。重投影后重新匹配调查点与网格编号。
3. **选定预测目标。** 仅有初始种群位置和扩散参数时，可以用 `dispersal_series()` 预测逐期占据范围。若有基年调查的检出及未检出记录，可用 `survey_diffusion()` 预测后期调查分数。需要区分真实占据和漏检时，见[复访模型](../../vignettes/patch-dynamics.Rmd)。

### 在同一批鸟类记录上运行官方 biomod2

我们用 [biomod2 4.3-4-6](https://github.com/biomodhub/biomod2/releases/tag/v4.3-4-6) 完成了一个补充示例。西部 439 个调查格拟合 GLM 和随机森林，取全训练集重拟合的两个模型做 [EMmean 等权集成](https://biomodhub.github.io/biomod2/reference/BIOMOD_EnsembleModeling.html)。两期环境固定，直接使用集成图作为静态参照。其他方法使用同一张图并再次利用西部调查信息，空间分支还读取西部早期转移估计的扩散尺度。没有在东部选择参数。

![同一张 biomod2 集成图接入调查信息后，双尺度方法在四组中的三组误差下降。无邻站方法的四组平均误差最低。](../figures/ensemble-zh.svg)

| 两物种、两期等权 | MSE | 与直接使用集成图相比 |
|---|---:|---|
| biomod2 静态集成图 | 0.27195 | 共同输入 |
| 加入检出基准，去掉邻站 | 0.24933 | 降低 8.32% |
| 加入检出基准与双尺度传播 | 0.25260 | 降低 7.11% |
| 加入检出基准与窗口指数传播 | 0.25212 | 降低 7.29% |

例如，1998 年松金翅雀的误差从 0.34278 降至 0.28423，同年暗眼灯草鹀却从 0.23390 升至 0.23924。四组平均下来，单用检出基准表现最好。这个例子说明可以沿用已拟合的环境模型，检验增加调查信息的价值。此处是已查看过历史结果后的单项目演示，不能据此判定两款软件的整体精度高低。[逐年表](biomod-errors.csv) · [逐格分数](biomod-scores.csv) · [完整代码](biomod.R)

重新拟合时需要 `biomod2`、`randomForest`、`foreach`、`terra` 和 `spatioSDM`。首次下载气候数据还需要 `geodata`。可将 `ATLAS_WC` 设为本地 WorldClim 2.1 的 `wc2.1_10m` 目录。否则由[数据读取函数](../atlas-input.R)下载并核对文件。用一个全新的输出目录运行，避免覆盖结果。

```sh
Rscript --vanilla docs/field/biomod.R rockies-biomod-output
```

脚本使用固定种子 42。biomod2 建立的一次随机划分不参与模型选择或最终计分，只用两个 `allRun` 成员。用校准 AUC 阈值 0 保留两者，集成权重相等。环境图按 0–1 输出，并检查网格与数值范围。运行环境为 R 4.6.1、biomod2 4.3-4-6、randomForest 4.7-1.2、terra 1.9-46、spatioSDM 0.2.0。不同版本的算法默认值可能不同。输出目录包括当前运行的 `session.txt`。

## 复算文件与数据署名

在仓库根目录执行以下命令即可从已归档分数和网格案例重画中英文图。输出写入 `docs/figures`，并刷新本目录的图表数据。代码先核对原试验分数，随后才制图。

```sh
Rscript --vanilla docs/examples/rockies.R
Rscript --vanilla docs/field/figures.R
```

| 文件 | 包含的信息 |
|---|---|
| [rockies-cells.csv](rockies-cells.csv) | 两种鸟的 8 km 网格编号、训练区标识、基年训练标签和共同的静态适宜度。测试格的基年标签为空。栅格由北向南逐行编号，每行 131 格 |
| [rockies-rates.csv](rockies-rates.csv) | 年扩散尺度代理值及训练转移事件数 |
| [rockies-visits.csv](rockies-visits.csv) | 两期复访检出标签及两套官方扩散预测。只有完成独立预测后才参与评分 |
| [rockies-errors.csv](rockies-errors.csv) · [junco-blocks.csv](junco-blocks.csv) | 每个物种每期的评分及首页地图的逐块平均值。`x`、`y` 为从左上开始的块编号，`n` 为有记录的格数 |
| [paired-projects.csv](paired-projects.csv) | 15 个项目在东部的两期平均 MSE，来自[逐物种逐期表](../front-scores.csv)，省略其他实验分支 |
| [38 项评分](../colonisation/tables/gains.csv) | 另一组研究的两个区域及多个模型的 Brier 分数。点图未加随机偏移，个别相近的点会重叠 |

如果要从原始记录和官方软件开始，先按[完整实验说明](../front-study.md)重建缓存，再执行 `Rscript --vanilla docs/field/extract.R FRONT_CACHE`，其中 `FRONT_CACHE` 为本地缓存目录。脚本检查实测起点、训练边界、共同适宜度和时间尺度。此过程需要原始调查档案、环境图和运行 megaSDM 所需的 Java 等依赖。仓库提供的派生表不能代替原始调查档案。

### 署名与复用

- **鸟类记录**　US Forest Service (USFS), *Landbird Monitoring Program (UMT-LBMP)*，收录于 [BioTIME 研究 217](https://biotime.st-andrews.ac.uk/selectStudy.php?study=217)，引文 115，源元数据许可 `CC-by`。本文取两种鸟、选择代表站、汇总到网格并计算预测误差，未附原始站点经纬度、站名或个体记录。
- **数据库**　Dornelas、Antão、Bates 等，[BioTIME 2.0 数据论文](https://doi.org/10.1111/geb.70003)及[2025 年 4 月 15 日版](https://doi.org/10.5281/zenodo.15222193)。引用时请保留数据库和原调查的署名。参阅[使用指引](https://biotime.st-andrews.ac.uk/usageGuidelines.php)及[开放数据库许可](https://opendatacommons.org/licenses/odbl/1-0/)。本目录源自 BioTIME 的派生数据表沿用开放数据库许可，单项内容保留原许可。
- **环境与软件**　[Fick 与 Hijmans，WorldClim 2](https://doi.org/10.1002/joc.5086) · [Shipley 等，megaSDM](https://doi.org/10.1111/ecog.05450) · [biomod2](https://github.com/biomodhub/biomod2)。本项目的 MIT 许可仅覆盖自行编写的代码。
- **其他监测项目**　详见[其余 BioTIME 项目](../front-biotime.md)、[比利时和捷克调查](../front-extra.md)及[占据模型的研究来源](../colonisation/sources.md)。汇总分数由本项目计算。

### Data credit and scope

The demonstration uses US Forest Service *Landbird Monitoring Program (UMT-LBMP)* records, BioTIME 2.0 study 217, citation 115 (CC BY). We selected one representative station per 8 km cell and exported derived detection indicators and model scores for two birds. Cite the USFS programme and the linked BioTIME paper and archive. The source terms above apply separately from the MIT software licence. The scores measure detection on return visits. They cannot identify a bird’s flight path or its true colonisation date.
