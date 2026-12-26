# 五项新的标记再捕和遥测研究

五项研究共 **2,222 个个体，8 个系列，861 个分组，574 条记录为零**。按档案、研究地点、物种和采集设计与此前 47 项及地区案例核对，没有重复使用原试验。每个个体只保留一个两点位移。选取依据为能否核实个体、端点、单位和分组，脚本不拟合模型。此次植物候选中未找到同时符合这些条件且未用过的资料，纳入的是两栖类、昆虫和淡水鱼。

| 研究 | 记录数 | 距离范围（米） | 系列及留出单位 | 确认年与样本数 |
|---|---:|---:|---|---|
| Unglaub2021 | 617 | 0–1,031.21 | 大冠螈，25 个起始池塘 | 2013 年 236，2014 年 381 |
| Terui2017 | 116 | 0–300 | 樱鳟，两种处理共 46 个释放河段 | 2015 年 116 |
| Konvickova2023 | 636 | 2.24–3,724.85 | 两种蛱蝶，按个体分组 | 2009 年 636 |
| GarroneNeto2026 | 142 | 184–2,925 | *Psalidodon paranae*，按个体分组 | 2020 年 62，2021 年 65，2022 年 15 |
| Borges2022 | 711 | 1–166 | 孔雀鱼，两条溪流共 12 个调查月份 | 2009 年 549，2010 年 162 |

## 复现与分组检查

在仓库根目录运行，依赖 `readxl` 和 `terra`。默认把 7 个原始文件缓存到系统临时目录下的 `spatioSDM-block-plant`，也可传入 `cache`。每次按 Zenodo 原件校验 MD5。压缩包只读取所列数据表，不运行档案代码。输出五列 `dataset, series, group, distance, year`，距离单位千米，年份为终点获确认的公历年。

```r
source("docs/block-plant/prepare.R")
d <- prepare_block_plant()
stopifnot(identical(d, prepare_block_plant()))
print(xtabs(~ dataset + year, d))
blocks <- split(d, d$dataset)
for (x in blocks) {
  groups <- sort(unique(x$group), method = "radix")
  train <- match(x$group, groups) %% 2L == 1L
  tab <- table(x$series[x$distance > 0], train[x$distance > 0])
  stopifnot(ncol(tab) == 2L, all(tab > 0L))
  if (length(unique(x$year)) > 1L) {
    train <- x$year == min(x$year)
    tab <- table(x$series[x$distance > 0], train[x$distance > 0])
    stopifnot(ncol(tab) == 2L, all(tab > 0L))
  }
}
```

示例验证研究内按分组字符串字节序奇数位训练、偶数位测试时，各系列两侧都有正距离观测。对跨年研究也检验首个完成年训练、后续年份测试的可行性。分组编号在研究内使用，同一河段或同一次月度调查应在同一侧。按时间留出时，大冠螈两年可共享池塘，检验的是已有区域中后续个体。按个体留出的蛱蝶和巴西溪流鱼可能共享地点和采样日，不能据此宣称跨地点预测。861 个分组也不能替代 5 项独立研究。

## 测量定义和局限

**Unglaub2021**。德国北部的 *Triturus cristatus*。[论文第 2.2 节](https://doi.org/10.1111/mec.16114) 与 [Dryad](https://doi.org/10.5061/dryad.b2rbnzs9r) 的 [Zenodo 5148590 镜像](https://zenodo.org/records/5148590) 提供 2012–2014 年 5,564 个个体的捕捉记录。仅用 `CMR_Data_2021.xlsx` 的个体捕捉史、状态与池塘对照表，以及 `Coordinates_2021.xlsx` 的 33 个池塘经纬度。

- 捕捉史中的 `0` 为未捕获。按年份表头每年两列，取当年最先有记录的池塘。2014 年两列的副表头均为 CE2，按原始列序读取。每只只取首对相邻年份均捕到的记录，连续三年捕到的 61 只仅进入前一对，跳过中间整年未捕获的两年跨度。
- 由经纬度计算池塘间测地线距离，非遗传反推。501 条零值仅表示两次捕捉在同一池塘，池塘内活动和中途往返无法识别。不同月份捕获使实际间隔并非恰好一年。

**Terui2017**。日本北海道 Osatsu 溪的 *Oncorhynchus masou masou*。[论文](https://doi.org/10.1098/rspb.2017.1491) 中 1,200 米河道分为 60 个 20 米河段，2015 年 7 月标记，9 月再捕。[Dryad](https://doi.org/10.5061/dryad.14mt6) 的 [Zenodo 4972867 镜像](https://zenodo.org/records/4972867) 中仅用 `data_submission.zip` 内的 `MarkRecapture` 工作表。215 个独立编号中 99 个没有再捕终点。116 个有记录的有向距离逐条等于两次河段编号差乘 20 米，取绝对值。73 条同河段记零。按感染处理 0 和 1 分为 62 条与 54 条，组号均为释放河段。该距离分辨率受河段宽度限制。

**Konvickova2023**。捷克 Dinotice 和 Lušová 河谷的 *Argynnis adippe* 与 *A. niobe*。[论文第 2.3–2.4 节](https://doi.org/10.1111/mec.16784) 说明 2009 年夏季逐次记录捕捉坐标并累加相邻捕点间距离。[Dryad](https://doi.org/10.5061/dryad.kd51c5b9d) 的 [Zenodo 7603404 镜像](https://zenodo.org/records/7603404) 中 `SupplData4.xlsx` 有 815 个独立个体。仅保留 `No. Captures = 2`，使 `Trajectory length (m)` 只含一段。两种分别有 490 和 146 个体。另 179 条包含多段，无法从总长度还原首尾净位移。此条件与再捕概率有关，只适合作为单季观察样本。档案中其他工作表的编号、大小写与捕获次数不能稳定对应，未强行拼接日期或地点。

**GarroneNeto2026**。巴西大西洋森林溪流的 PIT 电子标记研究。[Zenodo 24293350 原始档案与字段说明](https://doi.org/10.5281/zenodo.24293350) 提供标签表、14,226 条探测及 5 个天线间沿河道的 10 对距离。研究编号沿用数据集发布年。269 条鱼中 214 条有探测，142 条至少在两个不同天线被检测。按本地时间排序，取每条鱼第一次探测到首次出现在另一设备的间隔，使用 `channel_distance_m`，完成年对应第二个天线首次探测。释放区没有精确坐标，未转换成距离。其余 72 条仅见于同一设备，55 条无探测，均未补零。数据仅反映有跨站记录者的首次跨站距离，观测值离散，无法识别遗漏站点及往返。

**Borges2022**。特立尼达 Taylor 和 Caigual 两溪流的 *Poecilia reticulata*。[论文](https://doi.org/10.1111/ele.13929) 与 [Dryad](https://doi.org/10.5061/dryad.2280gb5t6) 的 [Zenodo 5940222 镜像](https://zenodo.org/records/5940222) 记录各次再捕相对前次捕点的最小移动距离。使用 `taylor.dispersed.updown.csv` 和 `c.disp.subsetted.csv` 两张逐次移动表中的 470 和 651 条记录，取每条鱼档案中最早带日期的 `abs(min_direct)`，两溪流各保留 335、376 个体。未使用需要完整随访才可知的生涯累计距离、活动范围或最终捕捉次数。

- Taylor 日期为月/日/年，Caigual 为日/月/年。按 `Capture.Date` 与两表调查轮次校验，2009 年 6 月到 2010 年 5 月共 12 轮。Taylor 有 4 行文字月份标为 5 月，日期和轮次均对应 6 月，按日期处理。方向距离绝对值与有值的 `min_dist` 均一致，编号 FTY2K8K0902 单列缺 `min_dist`，有向距离为 −134 米。
- 逐次移动表只含正位移，不能据此估计定居概率。这里保留 10 米以下移动，未套用论文按相对初始池塘距离界定的个体扩散类别。未观测的往返和池塘内运动仍无法恢复。

上述数据可检验各自观测条件下的距离分布，不能将不同物种、测量间隔和仪器分辨率的位移直接合并为年扩散速度。
