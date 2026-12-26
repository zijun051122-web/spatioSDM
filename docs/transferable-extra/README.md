# USGS 增补实测样本

从项目根目录运行。读取 HTML 需要 `xml2`，旧版 R 另需 `digest`。下载到 `file.path(dirname(tempdir()), "spatioSDM-transferable-extra-birds")`。固定核验完整 CSV 和完整表 20 的 SHA-256。USGS 页面附有随请求变化的页脚脚本，未将页脚纳入校验。输出无坐标、环志号或具体巢址。

```r
source("docs/transferable-extra/prepare.R")
e <- prepare_transferable_extra()
stopifnot(nrow(e) == 253L)
with(e, table(dataset, year))
```

## 帝雁繁殖扩散

Brian D. Uher-Koch 和 Jordan M. Thompson 的[USGS 发布说明](https://www.usgs.gov/data/emperor-goose-anser-canagicus-nest-visit-fate-and-dispersal-distances-yukon-kuskokwim-delta)与[ScienceBase 数据及元数据](https://doi.org/10.5066/P136KC8G)。研究者在阿拉斯加 Manokinak River 连续监测 14 块相邻样地。读取 `fidelity_dat.csv`。602 次记录均为连续两个年度已知巢址的标记雌鸟，245 个不同 `BIRDID`。按作者字段 `DIST` 从米换成 km，`YEAR` 为后一巢年份。

原表中有 295 个前巢也以当年巢出现，按巢号逐一回查并用投影坐标重算直线距离，最大绝对差小于 0.000002 米。1 条 2016 年记录与前巢的个体号冲突，仅剔除该条。其余未能回链的前巢本身没有同期前一年记录可对照，直接采用作者给出的距离。每只鸟仅保留最早合格的一次，得到 244 只，终点覆盖 2001–2017 年，距离 0.001–4.236 km。14 块样地未在原表提供分区键，`group` 仅为个体匿名标识，无法代表独立样地。GPS 平均精度约 ±3 米，小于定位误差的原始值保留。野外出现、繁殖、重返样区并被连续发现的条件均会影响距离分布。

## 西南柳霸鹟出生扩散

Scarlett L. Howell、Barbara E. Kus 和 Shannon M. Mendia 在[USGS 调查报告 2022–1082 表 20](https://pubs.usgs.gov/publication/ofr20221082/full)列出加州圣迭戈县环志雏鸟的出生巢到首次成年观测位置的直线距离。仅读取 `Confirmed` 区段。9 只重捕确认出生巢的个体分别对应 9 个不同的标准化出生领地代码。作者明确每只仅在首次成年发现年纳入，原表未公开环志号码，不能自行跨档案去重。8 只未确认来源的鸟全部排除，未把区间中点当实测值。报告距离的单位为 km，分辨率 0.1 km，均值复算 3.1 km。终点年为 2017、2018、2019 年，分别 1、4、4 只。

出生地均在同一 MON 监测区。使用完整出生领地码分组，不把字母前缀推作相互独立的地理区域。两个项目共用 USGS 发布平台，但调查团队、物种和地区均不同。均为能够确认起终点的条件样本，不能由此估算总体迁出率。
