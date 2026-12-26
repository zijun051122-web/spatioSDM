# 独立种子传播距离观测

在项目根目录用 R 运行以下命令。脚本只依赖 R 自带组件。首次调用从 Zenodo 按固定记录号下载 CSV，按 MD5 校验后缓存到系统临时目录。再次调用会校验缓存。可用 `cache` 指定其他目录。仓库不保存原始数据。

```r
source("docs/external-seed/prepare.R")
d <- prepare_external_seed()
stopifnot(nrow(d) == 2828L, sum(d$distance == 0) == 22L)
aggregate(distance ~ dataset + series, d, length)
aggregate(group ~ dataset + series, d, function(x) length(unique(x)))
```

每行是一条距离观测。`dataset` 标识独立研究，`series` 标识拟合一个距离分布的条件，`group` 是该条件内须整组留出的重复单元，`distance` 单位为 km。应在每个 `dataset × series` 内分折。折内可有大量相同距离，直接保留这些记录。比较方法时应按研究、条件及留出组展示差异，并避免把同组的种子当作独立重复。

| 研究 | 观测数 | 拟合条件 | 每条件留出单元 | 记录距离 |
|---|---:|---|---|---|
| Yu2025 | 2,580 | 蝇大小 × 种子大小 × 蝇有无，共 8 组 | 3 个实验组 | 0–18 m |
| GonzalezVaro2017 | 207 | 野生橄榄，母树位于林地外基质 | 34 棵母树 | 15.44–1,321.36 m |
| GonzalezVaro2017 | 41 | 野生橄榄，母树位于林地 | 14 棵母树 | 15.41–299.93 m |

## 昆虫搬运实验

Yu、Chomicki 和 Chen（2025）研究了蚂蚁搬运种子过程中盗食性蝇的作用。采用 [Current Biology 原文](https://doi.org/10.1016/j.cub.2025.05.049) 对应的 [Zenodo 15706493 数据和分析脚本](https://zenodo.org/records/15706493)。作者附图 S1G 中的最终传播距离以厘米计，读取 `Distance_total` 后除以 100,000。该值包含不同生物搬运环节，不能解读为蝇单独飞行的距离。

沿用原始 `Fly_seed_sizes` 和 `Fly_presence` 分层，后缀 `present0`、`present1` 分别表示无蝇和有蝇。分层后按原始 `Group` 留出，各组包含多个 `Seed_point`，共 172 个投放点，每点 15 粒。作者的混合模型也区分了组与组内投放点。3 个编号在各条件间复用，不能宣称有 24 个独立地点。保留全部 22 个零距离。若评分涉及零点处的密度，应事先说明如何处理离散的零值或记录精度，避免仅为某一种核移除零值。

## 野生橄榄母树鉴定

González-Varo 等（2017）通过 DNA 条形码及微卫星识别传播者和来源树。使用 [Molecular Ecology 原文](https://doi.org/10.1111/mec.14181) 对应的 [Dryad 数据](https://doi.org/10.5061/dryad.f9320) 在 [Zenodo 4937543 的存档](https://zenodo.org/records/4937543)。读取 `fully_identified_dispersal_events.csv` 中的 `dispersal_distance_m`，除以 1,000。每个 `seed_id` 唯一，按 `source_habitat` 分层，再按 `source_id` 留出整棵母树。

这里观察到的是在采样位置找到且双重鉴定成功的种子。未鉴定的远源种子、采样边界、栖架布设和传播者组成均可能改变距离分布。不同母树的种子可落在同一采样点。该分折检验在未见母树上的迁移表现，无法同时证明对新采样点或新地区有效。

## 可选的人工标记试验

`prepare_external_seed(include_mimics = TRUE)` 会额外返回 `GonzalezVaro2017_mimics`。此研究用带颜色的模拟种子追踪赤狐和松貂的搬运，原始资料见 [Oikos 原文](https://doi.org/10.1111/oik.04508)、[Dryad 数据](https://doi.org/10.5061/dryad.62h5m) 和 [Zenodo 5009832 存档](https://zenodo.org/records/5009832)。按传播者分层并留出整个年份（2008–2010），取 `euclidean_dispersal_distance` 米值除以 1,000。保留原始 104 个事件（95 份粪样），同一粪样内的多来源标记不跨年，不按 `n_seeds` 扩增。该样本为人工标记物，默认排除，建议单独报告。

## 解释范围

这些距离反映给定试验或采样设计下的单次传播结果。它们可以检验距离分布的预测能力。记录不包含同一谱系跨年的逐年推进，也没有给出传播后建立种群的概率。因此不能从本表单独识别跨年相关性、年度扩散速度或持续定殖风险。
