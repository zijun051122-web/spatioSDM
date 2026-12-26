# 新增鸟类扩散距离档案

按公开个体记录、可核对的距离定义和可用于分折的标识选取研究，在建模前确定数据口径。第一批四项与随后发现的第五项分别返回，均未按模型得分筛选。五个物种与本项目此前的八项生物研究、英国蛾类及瑞典鸣螽不同，不会重复纳入同一生物个体。这是目的性取样，未覆盖所有可用档案。

## 复现

在项目根目录中运行。需要 R 包 `readxl`。没有 `tools::sha256sum` 的 R 版本另需 `digest`。原始档案均为 Dryad 的 CC0 数据。脚本只下载数据文件，使用固定 SHA-256 核验字节，默认缓存于 `file.path(dirname(tempdir()), "spatioSDM-new-animal")`。可另指定 `cache_dir`。首次下载及从缓存重读的结果应完全一致。

```r
source("docs/new-animal/prepare.R")
birds <- prepare_new_animal()
stopifnot(nrow(birds) == 1148L, sum(birds$distance == 0) == 527L)
by(birds, birds$dataset, function(x) table(x$group))

# 单独复核，不并入前四项来确定模型或参数
flicker <- prepare_flicker()
stopifnot(nrow(flicker) == 240L, sum(flicker$distance == 0) == 2L)
table(flicker$group)
```

`dataset` 对应来源，`series` 是一项研究中共同拟合的物种，`distance` 以千米计。字符列 `group` 是最小留出单位，同组数据一起进入训练或测试。仅冬季年、标记年及出生年可用于按年排序。其他标识没有时间含义。分组可减少数据重用，不能保证各组统计独立。

## 第一批四项

| dataset | 距离终点 | group | 组数 | 个体数 | 零值 | 均值（km） |
|---|---|---|---:|---:|---:|---:|
| great_tit | 繁殖林地最近边界 | 1996–2011，冬季年 | 16 | 1,022 | 496 | 0.33227 |
| monk_parakeet | 首年记录的巢树 | 个体编号 | 76 | 76 | 31 | 0.15801 |
| barred_owl | 定居、死亡或最后遥测位置 | 2020、2021，标记年 | 2 | 31 | 0 | 41.68660 |
| black_backed_woodpecker | 已知扩散终点 | 出生火场面积分组 | 7 | 19 | 0 | 11.36403 |

**大山雀（*Parus major*）**。比利时 Boshoek 的 `rawD.Rdata` 包含 1,022 只鸟各 10 个候选繁殖林地。按作者脚本只取 `real == 1`，核对 `RN` 唯一、所选林地与实际繁殖林地一致、出生年等于 `winter`、繁殖年等于次年。按研究明确给出的口径取 `T_mindist`，即出生巢到所选林地边界的最短距离（米），同林地一律记零。均值 332.266 米，最大 2,209 米，和论文报告的 332.3 米与约 2.2 千米吻合。`bdist` 和 `Edist` 是不同字段，不与该口径混用。样本只含在研究区内次年繁殖的鸟，不能从零值推断完全没有移动。参见 [Vardakis 等的论文](https://besjournals.onlinelibrary.wiley.com/doi/full/10.1111/2041-210X.12404)、[Dryad 档案](https://doi.org/10.5061/dryad.ft702)和[数据与作者脚本镜像](https://zenodo.org/records/5000138)。

**和尚鹦鹉（*Myiopsitta monachus*）**。仅取 `DawsonPell_2021_B_Natal_dispersal.xlsx` 的 `Dispersal distance`（米）。76 个唯一 `ID` 均标为首年找到，全部零值与同树标记一致。未加入另一份成年繁殖地变动表。该表没有年份或出生树编号，只能做个体留出。亲属、同树个体和共同移动行为可能造成不同折间的依赖。参见 [Dawson Pell 等的论文](https://doi.org/10.1111/mec.15818)、[Dryad 档案](https://doi.org/10.5061/dryad.ffbg79csb)和[数据字典与原表](https://zenodo.org/records/4452758)。

**横斑林鸮（*Strix varia*）**。按 `distancebysex_input.csv` 的 `final` 取全部 31 个标签的终点直线位移（千米）。标记年份 2020 年仅 8 只，2021 年 23 只。观察结束原因包括死亡和遥测中断，无法把这些记录一概解释为成功定居。两个标签的 `max` 小于 `final`。197816 相差约 0.92 米，197828 的 `max` 为 4.068 千米而 `final` 为 89.072 千米。后一个标签在作者的 `distancebysex_over30day_input.csv` 中也有相同的终点值，其 `distancebysex_step_input.csv` 记录了约 49.7 千米的单步，和 4.068 千米的最大位移无法同时成立。保留预定字段 `final`，逐行检查未超过总路径长度，未尝试改写原值。此复核不能消除原表的不确定性。参见 [Watson 等的论文](https://doi.org/10.1093/ornithapp/duad061)、[Dryad 档案](https://doi.org/10.5061/dryad.6djh9w179)和[原表与说明](https://zenodo.org/records/10119091)。

**黑背啄木鸟（*Picoides arcticus*）**。采用作者分析已知终点的 `dispersal_distance.csv`，19 个唯一 `RowID`，`Total_Dist` 由米换为千米。作者另做区间删失分布分析，其 `dispersal_distribution.csv` 有 15 个确切距离和 13 个区间。15 个确切距离均可在前表换算并保留三位小数后找到。两表的行号不能直接关联，未重复计入确切值，也未把区间端点当作实测。文章报告七处火场，距离表没有火场编号，按七个不同的 `Fire.size` 值将同面积记录一同留出，作为出生火场的近似分组。结论限于终点已知样本，长距离迁出导致的观测偏差仍然存在。参见 [Stillman 等的论文](https://academic.oup.com/beheco/article/33/1/27/6372392)、[Dryad 档案](https://doi.org/10.5061/dryad.3tx95x6gw)和[原表与说明](https://zenodo.org/records/5391920)。

## 第五项独立复核

**Northern Flicker（*Colaptes auratus*）**。这是另一物种在加拿大不列颠哥伦比亚省的独立研究。使用 `prepare_flicker()` 单独提取 `natalrecruitdistance.xlsx`，`dataset` 为 `northern_flicker`。原表 243 条记录的 `distance` 与出生巢、繁殖巢两组 UTM 坐标计算的欧氏距离逐条吻合，误差均小于 \(10^{-7}\) 米。两个零值对应相同坐标，最大距离约 15.826 千米，与原文相符。参见 [Wiebe 的论文](https://doi.org/10.1093/auk/ukaa007)、[Dryad 档案](https://doi.org/10.5061/dryad.bk3j9kd71)和[数据镜像](https://zenodo.org/records/4980350)。

依据 `sexreturn` 判断返回个体，雄性取 `mbnum`、雌性取 `fbnum` 作数字环号。这是按列名和成对记录结构作出的识别假设。其中一只雌鸟缺号，数字环号 160391452 的两条雄鸟记录同为色环 `ygpa`，但出生年为 2009 与 2010。为防同一编号跨训练与测试集，保守排除缺号的一行和冲突的两行，未根据距离挑选保留哪一次。余下 **240 条**对应 240 个唯一数字编号，含 **2 个零值**，均值 3.694395 千米。`group` 为 `yearborn` 的四位年份，1997–2012 年期间缺 1999 年，共 15 组。没有为无记录年份补零。

这些研究分别观察到林地选择、巢树移动、遥测终点和本地繁殖距离。比较应在各自定义下进行。鸟类出生和繁殖确认可能相隔数年，跨出生年留出不等于在该年实时预测。单次终点位移也不能直接换算成逐年速度或物种扩散前沿。
