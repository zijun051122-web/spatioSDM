# 三项多年野外研究的终点与分组

从项目根目录运行。输出列及单位与 `docs/shoulder-plant/prepare.R` 一致。处理数据仅用 R 自带函数。为兼容部分网络环境，下载时优先使用本机 Python 的 requests，若不可用则回退到 R 的 download.file。原始表下载到 `file.path(dirname(tempdir()), "spatioSDM-transferable-field")`，可用参数 `cache` 改变缓存目录。脚本每次读取均校验 MD5，不执行外部分析脚本。输出不含 PIT 标签或原始坐标。

```r
source("docs/transferable-field/prepare.R")
x <- prepare_transferable_field()
stopifnot(nrow(x) == 6254L, sum(x$distance == 0) == 2872L)
with(x, table(dataset, year))
aggregate(group ~ dataset + series, x, function(g) length(unique(g)))
patch <- subset(x, dataset == "DiLeo2022")
juvenile <- subset(x, dataset == "Letcher2024")
seasonal <- subset(x, dataset == "LaRoque2026")
```

`dataset` 标识项目，`series` 标识物种。各项目内同一 `group` 在不同物种与年份共用。按组留出应同时留出该起点全部记录。按 `year` 前推时已知起点可再次出现，检验的是同一监测区域的后续样本。`distance` 是千米，`year` 为终点确认年。三种观测口径应单列。蝴蝶为根据遗传资料指派的出生斑块到产卵斑块距离。鳟鱼为幼鱼时期开始的跨年重捕位移。北卡罗来纳州溪流鱼为季节性移动。后两项都不能直接代表从出生地到首次繁殖地的距离。

|研究与系列|有效单位|起点组|零值|终点年份|
|---|---:|---:|---:|---|
|DiLeo2022 · Melitaea_cinxia|721 个单终点全同胞家系|120|280|2008–2012|
|Letcher2024 · bkt|3,403 尾|91|1,519|2001–2016|
|Letcher2024 · bnt|1,858 尾|66|988|2001–2015|
|LaRoque2026 · bluehead_chub|73 尾|27|15|2021–2024|
|LaRoque2026 · creek_chub|110 尾|30|32|2021–2024|
|LaRoque2026 · green_sunfish|56 尾|24|27|2021–2024|
|LaRoque2026 · redbreast_sunfish|33 尾|17|11|2021–2024|

## 蝴蝶的遗传指派

Michelle DiLeo、Etsuko Nonaka、Arild Husby、Marjo Saastamoinen 在芬兰奥兰群岛 Saltvik 对 *Melitaea cinxia* 开展追踪。用[原文方法和结果](https://pmc.ncbi.nlm.nih.gov/articles/PMC9174707/)、[Dryad 数据](https://doi.org/10.5061/dryad.7h44j0zws)和 [Zenodo 6612907 镜像](https://zenodo.org/records/6612907)的 `fullsibfamLevelData.csv` 复算。亚群出生来源由前一年幼虫的遗传资料推断，以次年幼虫家系所在斑块为终点。沿用作者高置信指派表。原文只有约 32% 家系通过指派，可能偏向采样充分的家系。

原表 799 行，498 行起讫斑块不同。档案 README 标作米，但直接按原数字计算正距离，2008、2012 年均值分别为 0.603846、1.677112，最大值 10.34197，与论文结果的 0.60、1.68、10.3 千米对应。因此沿用原数字作为千米。760 个家系号中 39 个各出现两次，不能确定产卵先后，整家系排除，未择远或择近。余下按 `YearTo` 每年 24、56、79、216、346 个，按 `PatchFrom` 留组。斑块内移动记为零，不能据此认定没有飞行。该量衡量遗传指派支持的家系传播，不能等同于给每只成蝶贴标签。未见与项目中捷克蛱蝶、波兰蓝蝶或婆罗洲重捕记录重叠。

## 野生幼鱼跨年重捕

Benjamin Letcher 的 [USGS 2024 发布页](https://www.usgs.gov/data/passive-integrated-transponder-tag-data-west-brook-ma-usa)与[原始 CSV 和元数据 XML](https://doi.org/10.5066/P14PDHXM)来自美国马萨诸塞州 West Brook 及三条支流。[长期监测方法](https://doi.org/10.1111/1365-2656.12308)和[同站资料](https://doi.org/10.1002/fsh.10067)不另算研究。仅取自然繁殖的溪红点鲑 *Salvelinus fontinalis*（bkt）和褐鳟 *Salmo trutta*（bnt），后者是已建立的外来种。明确排除放流的大西洋鲑。

- 从 91,103 行中选择 PIT 编号完整的活鱼，核验编号与调查轮次组合唯一。年龄队列 `cohort` 由初捕体长和已知年龄体长分布推定，指春季出砾年份。因 `isYOY` 也包括次年春天的鱼，同时要求起点满足 `year == cohort`、`ageInSamples` 为 0 至 2，按调查顺序取首次幼鱼记录。终点取次年首次重捕，年龄季数 3 至 6。核对物种、标签及队列一致。
- 先确定 5,452 对起讫记录，再剔除跨河道的 178 对及同河道缺里程的 13 对。跨支流的里程差无法代表沿水路的距离，不改选更晚的重捕。保留 5,261 尾，间隔 80–474 天。起点不一定在孵化地，终点未必是定居地。筛选会排除部分远距离移动。
- **单位校验**。原始 XML 把 `distMoved` 称作米，但全部 35,252 个非空值逐行等于 `section - lagSection`。核心区河段一般长约 20 米，外围编号另有定义。实际使用两端到同一汇流点的 `riverMeter` 绝对差除以 1,000。按起始河道及米标的组合匿名分组，两个物种合计 91 组，最大净位移 1,018.53 米。零值表示同一定位单元。

## 季节性溪流位移

Ashley LaRoque、Seoghyun Kim 与 Akira Terui 的 [Ecology and Evolution 论文](https://doi.org/10.1002/ece3.72996)和 [Zenodo 17870953](https://doi.org/10.5281/zenodo.17870953)。取北卡罗来纳大学格林斯伯勒校区溪流，研究范围分为 43 个十米河段。[作者仓库的固定版本 CSV](https://raw.githubusercontent.com/aterui/public-proj_cmr-movement/4dca576/data_raw/data_cmr_src.csv) 与 Zenodo 归档内的 `data_raw/data_cmr_src.csv` 经校验完全一致，脚本直接下载该表。仅用其中四个主要物种，分别为 *Nocomis leptocephalus*、*Semotilus atromaculatus*、*Lepomis cyanellus*、*Lepomis auritus*。2020 年 11 月至 2024 年 8 月共 15 次调查，2022 年 2 月未调查，故第 5、7 轮是相邻的实地观察。

用字符型 `Tag_ID2`，仅保留存活记录。同次调查重复时按作者方法取末次，按标签找最早一对相邻调查的捕获记录，并要求终点确实记为重捕。排除一条标签匹配但终点重捕标志为否的记录。每尾仅一对。取两端河段中心沿程距离差的绝对值，按初始段分组，合计 39 组。272 尾中 85 尾留在同段，最大距离 390 米。间隔约 63–171 天，不能解释为固定时长的扩散速率。2024 年 redbreast_sunfish 只有一尾且为零，单年推断应谨慎。与既有日本北海道的 Terui2017 研究共享作者 Akira Terui，区域、时期及物种不同。若按共同作者聚类需合并。

## 适用范围

本批没有看到重复使用既有研究样本的证据。选择依据是可核验的实地端点、年份、分组和新来源。未用模拟距离，未按模型得分挑选。按系列计数不能替代项目数。共享地点、监测强度改变、成功重捕条件、同源遗传指派及离散河段分辨率均可能影响分布，不宜由这些记录单独推断所有野生个体的无条件远程扩散。
