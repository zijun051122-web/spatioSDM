# 五项动物个体位移研究

本批档案共有 **1,640 条个体记录**，保留 **1,185 个观测尺度上的零值**。筛选依据是独立研究来源、可复核的端点和单位、个体去重及可用于留出的真实分组。准备数据时没有拟合或评分。五项研究的对象均不同于此前纳入的物种。本批数据的两个昆虫来源占 1,384 条，直接汇总个体会让这两项主导结果。

## 复现

在仓库根目录运行。需要 `readxl`，缺少 `tools::sha256sum` 的 R 版本还需 `digest`。数据均取自 Dryad 的 Zenodo 镜像，标注为 CC0。脚本按固定 SHA-256 核对文件，默认缓存于 `file.path(dirname(tempdir()), "spatioSDM-population-animal")`。原文件不随项目分发。

```r
source("docs/population-animal/prepare.R")
animals <- prepare_population_animal()
stopifnot(nrow(animals) == 1640L, sum(animals$distance == 0) == 1185L)
by(animals, animals$dataset, function(x) table(x$group, x$year))
support <- butterfly_support()
stopifnot(length(support) == 190L, length(butterfly_support(2013)) == 1L)
# 可选的全新目录下载复核
fresh <- tempfile()
stopifnot(identical(animals, prepare_population_animal(fresh)),
          identical(support, butterfly_support(cache_dir = fresh)))
```

`dataset` 标记研究，`series` 为物种或亚种。距离 `distance` 以千米计，`year` 为原始观测或队列年，`group` 是同一来源内必须一并留出的标识。同一个原点跨年始终采用同一组号。年份和样地同时留出时，需将测试原点在训练年份的记录一起排除。

| dataset | 建议留出单位 | 年份 | 组数 | 纳入个体 | 零值 | 均值（km） |
|---|---|---|---:|---:|---:|---:|
| teleius_butterfly | 初捕斑块 | 2012、2013 | 17 | 589 | 507 | 0.044939 |
| backswimmer | 初捕水塘 | 2016、2017 | 24 | 795 | 657 | 0.021654 |
| mount_graham_squirrel | 原始年份 | 2010–2013 | 4 | 63 | 1 | 0.689620 |
| common_buzzard | 环志队列年 | 2002、2004、2005、2007–2012 | 9 | 160 | 9 | 55.962500 |
| cane_toad | 追踪地点 | 2017 | 4 | 33 | 11 | 0.036315 |

## 端点与可复核证据

### 斑块间重捕位移

Plazio 等记录了 *Maculinea teleius* 蝴蝶的标记重捕历史。`Plazio-et-al-2020-data.xlsx` 的两个年度表分别有 1,317 和 805 个编号。年度表内编号唯一，每年重新编号，按年度和编号识别当季成虫。每只取首次捕获至**首个后续日期**重捕的位移。当天再捕不作为后续日期，没有后续日期重捕的不补零。同一天的重复记录均未出现相互冲突的端点。每只最多贡献一个位移，捕获间隔并不固定。2012 年得到 329 条，2013 年得到 260 条。[论文](https://doi.org/10.1111/jeb.13688) · [Dryad](https://doi.org/10.5061/dryad.nk98sf7rb) · [数据镜像](https://zenodo.org/records/3998043)

使用 `Habitat patches` 表中的 UTM 34U 东、北坐标计算斑块参考点间的欧氏距离，米除以 1,000。同斑块没有可分辨的内部位移。2012 年有 265 个同斑块记录，2013 年有 242 个。按原点分组并不能排除跨组的共同目的地或未观测的离开研究区事件。

**独立于留出观测的正距离集合**由 `butterfly_support()` 提供。该函数仅读取 `Habitat patches` 表的样地坐标和逐年调查标记，不接触任何捕获表。按设计列举同年全部受调查地点对，去除零值、去重并按升序返回千米数值。2012 年全部 20 个斑块纳入调查，产生 190 个不同正距离，范围约 0.17977–4.72906 千米，默认跨年并集与之相同。`butterfly_support(2013)` 只有斑块 7 和 9 之间的约 0.228265 千米。对 2013 年按实际设计进行条件预测时，正距离只有这一个可能值。用此先验集合的结果需同未使用样地设计的结果分开报告。集合只表示观测设备与样地布设允许记录的距离，不能据此赋予各距离相同的发生概率。

### 仰泳蝽跨塘位移

Baines 等的 *Notonecta undulata* 研究包含 36 个半自然水塘。工作簿首表 795 个 `ID` 均唯一，2016 年 440 个，2017 年 355 个。按工作簿 `Column header definitions`，138 个 `dispersed = 1` 的个体在其他塘被重捕，`dispersal_distance` 为两塘间欧氏距离，单位为米。按给出的端点核对，98 个不同无向地点对内的报告距离一致。657 个 `dispersed = 0` 的个体在所有重捕时均处于初捕塘，因此其**水塘层面的位移为零**。脚本只在此状态明确且迁入地点、跨塘距离均为空的情况下赋零。没有把未分类或未重捕个体补为零。[论文](https://doi.org/10.1111/1365-2656.13008) · [Dryad](https://doi.org/10.5061/dryad.9kc572m) · [数据与字典](https://zenodo.org/records/4968455)

按 `Site_FirstCapture` 整塘留出。水塘号保留一位小数的原编号乘 10 后加前缀，例如 `1.2` 对应 `pond_12`。实际出现 24 个初捕塘，其中 8 个在两年均出现。重捕次数和时间窗口可能不同。该数据定义描述是否曾记录到跨塘移动，无法识别原塘内部运动，也无法排除外出后返回。

### 格雷厄姆山红松鼠出生地扩散

Merrick 和 Koprowski 的 *Tamiasciurus hudsonicus grahamensis* 来自美国亚利桑那州，与此前的芬兰欧亚红松鼠 *Sciurus vulgaris* 无个体重叠。`dispersal.distance.csv` 包含 63 个唯一 `an.id`。使用 `dist.moved`，即出生巢到定居领地中心的直线距离，单位为米。按 `year` 分为 15、13、18、17 只的四个年度队列。未另纳入同档案的协变量子表。同年可能有同窝个体，跨年可能有共同亲本。[论文](https://doi.org/10.1002/ece3.2612) · [Dryad 与字段说明](https://doi.org/10.5061/dryad.ts51k) · [数据镜像](https://zenodo.org/records/4983633)

### 普通鵟出生巢至首次重遇位置

Chakarov 等的 `resighted.csv` 含 160 个唯一 *Buteo buteo* 编号。按作者分析脚本中 `resighted$dist_a` 的变量说明，距离为出生巢至首次重遇位置，单位已是千米。逐条验证 `log1p(dist_a)` 与随表给出的 `ldi` 相差小于 \(10^{-8}\)。不再使用另按重遇日期和距离筛选的 `dispersers.csv`。按原始 `year` 分组，各 `bid` 所属队列唯一。`daystoresightingdeath` 在 23 至 2,716 天之间，观察结局可能为再次发现或死亡回收，不能将其解释为统一时长的定居距离。早期队列的首次重遇可能晚于后续队列的环志时间，按队列留出不能直接代表实时预测。[论文](https://doi.org/10.1111/mec.12493) · [Dryad](https://doi.org/10.5061/dryad.r058p) · [原表与作者脚本](https://zenodo.org/records/4979699)

### 海蟾蜍固定四日位移

Shine 等在法属圭亚那追踪 *Rhinella marina*。使用 `FrenchGuianaCaneToadTracking.xlsx` 的 `TrackingInfo`，按 `ID` 配对 `NumericalSequence` 为 1 和 5 的两次白天位置。34 个个体中 `Montjoly4` 缺第五天记录，其余 33 个均恰好相隔四天。按原始 `Site` 留出 4 个地点，全部发生于 2017 年，只可按地点检验。距离通过原始经纬度的半正矢公式统一复算，球半径取 6,371 千米。它衡量日间栖身点的净位移，不能代表沿途总运动距离。[论文](https://doi.org/10.1038/s41598-021-91262-8) · [Dryad](https://doi.org/10.5061/dryad.xsj3tx9fk) · [位置和汇总表](https://zenodo.org/records/5080507)

档案中另一个按日汇总表的 `Montjoly7` 和 `Kaw1` 分别报告 181.31 和 18.99 米，原始位置表的距离列为 8.27 和 16.59 米。原始坐标复算分别为 8.31 和 16.68 米。主表所有 32 个非缺失的 `DistanceBetweenDay1and5(m)` 与球面复算的差均小于 0.5 米。`Kaw4` 缺该列但有完整坐标，可计算为零。全部个体采用同一坐标算法，未根据两表结果逐条挑选。

## 统计解释

跨研究比较可把五项研究作为较高层次的重复单位。每个来源内优先整批留出上述年份或地点，不宜将同一斑块、同塘或同窝的个体当作完全独立重复。两个昆虫数据集有大量零值，且正距离受监测地点设计限制。其分数同时反映了观测分辨率和昆虫移动行为。跨年时监测覆盖范围改变，训练年份和测试年份的捕获机会未必相同。五项研究针对各自的观察端点，不能将其汇总为统一的年度速度样本。
