# 跨年分布监测输入

在项目根目录运行。需要 R，若当前版本的 `tools` 无 SHA-256 函数则需 `digest`。缓存默认为 `file.path(dirname(tempdir()), "spatioSDM-atlas-data")`，也可传入 `cache_dir`。脚本下载和复读时均按固定的 SHA-256 校验原文件，仓库不保存原始档案。

```r
source("docs/atlas-data/prepare.R")
x <- prepare_atlas()
habitat <- atlas_hubbard_sites()
stopifnot(nrow(x) == 57740, nrow(habitat) == 371)
with(x, table(project, year))
```

`project + species + site + year` 唯一。每个项目内，一个站点在所有物种和年份使用同一坐标，不同站点没有重复坐标对。训练时无需该站未来仍被访问。两项目共 2,580 个站和 8 个物种序列。同项目的物种共享监测条件，不能当作八个独立地区。下表只对相邻两个日历年均有合格调查的同站数据计算变化。

| 监测物种 | 总站年 | 检出 | 未检出 | 0→1 | 1→0 |
|---|---:|---:|---:|---:|---:|
| BHVI | 4471 | 760 | 3711 | 502 | 505 |
| BLBW | 4471 | 2399 | 2072 | 664 | 675 |
| BTBW | 4471 | 2796 | 1675 | 610 | 664 |
| BTNW | 4471 | 2751 | 1720 | 728 | 768 |
| Anaxyrus americanus | 9964 | 5234 | 4730 | 1209 | 1179 |
| Pseudacris crucifer | 9964 | 4751 | 5213 | 314 | 318 |
| Lithobates sylvaticus | 9964 | 4425 | 5539 | 829 | 749 |
| Lithobates pipiens | 9964 | 2366 | 7598 | 652 | 729 |

## HubbardBrook 林地鸟类

美国新罕布什尔州 Hubbard Brook Experimental Forest。原始调查来自 [Rodenhouse 和 Sillett 的 EDI 数据](https://doi.org/10.6073/pasta/faca2b2cf2db9d415c39b695cc7fc217)。本次实际读取 [AHMbook 0.2.12 的 HubbardBrook.rda](https://github.com/cran/AHMbook/blob/0.2.12/data/HubbardBrook.rda)，参见[数据字典](https://github.com/cran/AHMbook/blob/0.2.12/man/data_HubbardBrook.Rd)与[包许可证 GPL ≥3](https://github.com/cran/AHMbook/blob/0.2.12/DESCRIPTION)。原始 EDI 条目标题的截止年早于 R 包数组的 2018 年，年度按实际数组的年份标签确定。未另行确认 EDI 原档的单独再发布条款，脚本仅加载公开包，不再分发源数据。

373 个样点排除 2 个缺经纬度者。WGS84 样点经度 −71.79195 至 −71.70358，纬度 43.91606 至 43.95997，全部在 N43W072 内。最近邻间距中位约 100 m，整个站网约 7.08 × 4.88 km。按原始行对齐计数和站点协变量，站号采用 `PlotID`。站表单独提供海拔（米）、坡向（度）、坡度原值及林型，空林型记缺失。

固定取调查序列的第 1、2 次计数，单次 10 分钟。两次都有调查日期和有效非负计数才构成站年，两次均为 0 才输出 0。2002–04 年没有通过这项条件的站年，故使用 2005–18 连续区间。每年 158–364 站，371 站各有 4–14 个合格年份。按原数组顺序选取 2005–07 每年均有至少 20 个检出和 20 个未检出站的前四种，依次为 Blue-headed Vireo、Blackburnian Warbler、Black-throated Blue Warbler、Black-throated Green Warbler。包说明区分 100 m 观测上限与计数数组的 50 m 范围，使用计数数组。

## NAAMP_MN 明尼苏达两栖类

[T. Foreman、E. Grant、L. Weir 的 USGS 发布页](https://www.usgs.gov/data/north-american-amphibian-monitoring-program-naamp-anuran-detection-data-eastern-and-central)与[ScienceBase 原文件及元数据](https://doi.org/10.5066/F7G44NG0)。XML 中访问和使用限制均为 none。明尼苏达州在统一方案并要求观察员通过听辨测试的 2006–15 年调查次数最多。选取有稳定种级记录的四种，避开含复合种标识的灰树蛙。

- 从 `Stops.csv` 的有效听音调查出发。按 `RunID` 匹配 `Runs.csv`，按 `SiteID` 匹配 `Coordinates.csv`，同时核对 `RouteNumber`。只留 `UnifiedProtocol = 1`、`SkippedStop = 0`、坐标有效且同站年三个调查时窗分别恰有一次访问的记录。未访问、跳站、访问次数不符或未能定位的站年均排除。
- 按 `RunID + StopNumber` 将这 29,892 次有效访问连接到 `Counts.csv`。任一次有该物种 1–3 级鸣叫记录即为 1，三次合规调查均无该种记录才为 0。每年 817–1,152 站，2,209 个站中 1,817 个至少两年有调查，156 个覆盖全部十年。
- 原表提供站点固定十进制经纬度，经度 −96.8534 至 −89.6577，纬度 43.5014 至 49.345。元数据未标明水平基准。这里按 WGS84 兼容地理坐标使用，不能据此声称坐标达到米级或每年重测过位置。同路线站点可能共享天气、人员和地理背景。

**解释边界。** `detected` 表示在上述固定调查强度下有无检出。气象、物候、观察员、噪声和漏检都可能造成变化。只有同时建模检出过程或获得额外证据后，才可把 0→1、1→0 进一步解释为真实定殖、消失。空间留出应按区域分块，时间测试应限制为监测当时可知的信息。
