# 四项独立的动物扩散距离验证资料

本批研究涉及四个此前未纳入的物种。三项鸟类数据记录繁殖地之间的移动，一项两栖类数据记录溪流中的重捕位移。按是否有公开个体距离、可解释的单位、可核验的分组和个体标识选取，没有用任何模型得分筛选。它们可用来检验模型在新观测条件下的表现，无法直接代表所有动物的出生地扩散或年度扩散速度。

## 复现与字段

在仓库根目录运行。脚本只在调用时取数，使用 Zenodo 上的 Dryad 公开镜像，四项档案均按 CC0 授权。默认缓存为 `file.path(dirname(tempdir()), "spatioSDM-transfer-animal")`。各文件以固定 SHA-256 校验，雪鸻压缩包只读取指定的 CSV。R 没有 `tools::sha256sum` 时需安装 `digest`。原档案留在临时目录。

```r
source("docs/transfer-animal/prepare.R")
z <- prepare_transfer_animal()
stopifnot(nrow(z) == 2177L, sum(z$distance == 0) == 186L,
          is.integer(z$year), sum(!is.na(z$year)) == 1514L)
by(z, z$dataset, function(d) table(d$group))
# 可选的独立下载复核
stopifnot(identical(z, prepare_transfer_animal(cache_dir = tempfile())))
```

`dataset` 是研究编号，`series` 是单独拟合的物种或亚种，`distance` 单位为千米，`group` 为必须一同留出的组。鸟类 `year` 为原表的整数年份，与字符型 `group` 含义一致。蝾螈以整条溪流为组，`year` 留为 `NA_integer_`。所有记录按研究内组别排序，缺失年份不补零。每个来源单独评估，同名年份不代表同一调查。

| dataset | 观测与最小留出单位 | 年组或溪流数 | 纳入数 | 零值 | 均值（km） |
|---|---|---:|---:|---:|---:|
| northern_spotted_owl | 繁殖地变动确认年，1990–2017 | 28 | 1,302 | 0 | 6.19631 |
| piping_plover | 跨季巢间移动的原表年份，2012–2018 | 7 | 123 | 0 | 10.62699 |
| snowy_plover | 同季巢间移动年份，2006–2011 | 6 | 89 | 0 | 0.73098 |
| spring_salamander | 首末次捕获点之间的沿溪位移，按溪流留出 | 5 | 663 | 186 | 0.01278 |

## 各研究的取数口径

**北方斑林鸮（*Strix occidentalis caurina*）**。Jenkins 等的 `dispersalDistanceData_aug282019.csv` 记录 2,158 次繁殖地变动。原表字典将 `YR` 定义为移动得到确认的年份，`DIST` 为千米。每个 `BIRD` 只保留最早确认的一条，未发现同个体同年多条。研究共 1,302 个体，去重后人数与作者报告一致。这里合并研究范围内的目的地区域，保留所有年份和全部 `AREA` 代码（含 `OTH`），不使用移动后才知道的区域给个体分配预测模型。研究针对已确认变动的个体，没有将未记录变动的鸟补为零。该物种不同于项目先前使用的横斑林鸮 *Strix varia*。[论文](https://doi.org/10.1093/condor/duz055) · [Dryad](https://doi.org/10.5061/dryad.931zcrjfr) · [数据镜像](https://zenodo.org/records/4118589)

**笛鸻（*Charadrius melodus*）**。Stantial 等在美国新泽西的研究将跨季繁殖扩散定义为上一季最后一次已知筑巢点到下一季首次已知筑巢点的直线距离。选取 `2012-2019_Between_Season_Dispersal.csv` 的 `DistanceKM`，不混入同季改巢记录。233 条事件来自 127 个 `BandID`。每只鸟只考虑首次有记录的年份。编号 70、92、96、112 在各自最早年份均有两条不同距离，缺少可确定先后的日期，因此整组排除这四个个体，余 123 只。原表中的 2019 年记录均非首次。`Year` 原义是筑巢尝试的年份，档案未进一步明确是区间的哪一端。保留其原始标记，不把它解释为精确获知距离的日期。[论文方法](https://academic.oup.com/condor/article/126/1/duad047/7267554) · [Dryad](https://doi.org/10.5061/dryad.jm63xsjhb) · [数据镜像](https://zenodo.org/records/8321929)

**雪鸻（*Charadrius nivosus*）**。Halimubieke 等在墨西哥 Bahía de Ceuta 记录同季两次筑巢之间的直线距离。`Within year full.csv` 的 298 行组成 149 个焦点鸟与年份组合，共 111 个焦点编号。逐对核对两行的编号、年份、巢次和 `nest_dist`、`nest_dist_x`。147 个距离可由两巢的 `easting` 和 `northing` 坐标复算，最大差异小于 \(10^{-6}\) 米。另两个组合的坐标和距离均不全。

同一对巢的有序编号标识一次移动。有 24 次移动由仍保持配偶关系的双方各记录一遍。先判断每只焦点鸟的最早观测年，只有该次移动涉及的所有焦点鸟均处于各自最早年才纳入，同一对巢只计一次。得到 90 次移动，其中一条缺距离，最终为 89 次，按米换算为千米。此处以移动事件为单位，无法彻底排除更换配偶后的社交关联。[论文方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC6787864/) · [Dryad](https://doi.org/10.5061/dryad.3185h66) · [数据镜像](https://zenodo.org/records/3967712)

**溪流蝾螈（*Gyrinophilus porphyriticus*）**。Addis 与 Lowe 的 `Dispersal.csv` 含 663 个唯一 `id`。使用 `absolute_distance`（米），全表与 `abs(raw_distance)` 完全一致。用 `final_location - initial_location` 独立复算有符号距离，659 行吻合，编号 `GBP3-6-7`、`GCDB2-4`、`GCNR1-3Y8`、`GZY1-5-6` 各相差 1 米。保留作者的专用距离列，包括全部 186 个零值。单米误差对短距离观测尤其重要。每条溪流的上、下游一起留出，五条溪流依次为 bear、canyon、cascade、paradise、zigzag。四年研究中不同个体的首末次捕获间隔可能不同，原距离表没有个体对应的日历年，故只做空间留出。[论文](https://doi.org/10.1086/721763) · [Dryad](https://doi.org/10.5061/dryad.cvdncjt46) · [数据字典与原表](https://zenodo.org/records/6819204)

## 解释限制

跨年检验衡量早期记录对较晚队列的适用性。首次被记录的移动不一定是动物终生首次移动。部分事件的终点在下一季才确定，严格实时预测应以训练截止日能否确认终点为准。重复个体去重和整组留出能够减少信息重用，仍无法消除不同年份间的共同地点、亲缘、配偶、调查努力或观察范围造成的依赖。统计汇总时应区分研究数、年组数和个体或移动事件数。
