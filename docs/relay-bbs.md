# 科罗拉多州 BBS 路线首停点复访

Ziolkowski 等发布的 [北美繁殖鸟类调查 2026 版](https://doi.org/10.5066/P144YU3S)覆盖 1966–2025 年，许可为 CC0 1.0。[USGS 调查说明](https://www.usgs.gov/data/2026-release-north-american-breeding-bird-survey-dataset-1966-2025)记载，标准公路路线约长 39.2 km，共 50 个停点。每站观察 3 分钟，记录约 400 米内看见的鸟和所有听到的鸟。官方坐标仅对应路线起点，所以本面板只用首停点，避免把全程记录都归到起点。

## 复算

在仓库根目录运行以下 R 代码。使用 R 包 `terra`。原始文件缓存在仓库外，未随脚本提交。

```r
source("docs/relay-bbs.R")
d <- relay_bbs("../full_runs/spatio-relay")
x <- subset(d, species == "AMRO")
s <- lapply(c(2011, 2015, 2019), function(y) x$site[x$year == y])
stopifnot(nrow(d) == 9048, length(unique(x$site)) == 146,
          sum(table(x$site) > 1) == 143, sum(table(x$site) == 23) == 14,
          length(intersect(s[[1]], s[[2]])) == 80,
          length(intersect(s[[1]], s[[3]])) == 80,
          length(Reduce(intersect, s)) == 67)
```

脚本用 [ScienceBase 原始档案与校验清单](https://www.sciencebase.gov/catalog/item/6a0b0b0ab66b0188da36aedd?format=json)的 MD5 核对每个文件，已存在的文件若不匹配则终止。在 R 无法下载时，可选用系统 Python 和 `requests` 自动重试同一组链接。若网络仍受限，可手动将该版本的 `Routes.csv`、`Weather.csv`、`SpeciesList.csv` 和未解压的 `50-StopData.zip` 放入 `../full_runs/spatio-relay/data/`，给每个文件名加前缀 `bbs2026_` 再运行。下载不涉及上传站点资料。

## 访问、零值和物种

- 取逐站记录齐全时期中 2020 年停调前的连续 23 年，即 1997–2019 年。仅纳入美国科罗拉多州（`840/17`）随机布设的 50 站公路路线（`RouteTypeID=RouteTypeDetailID=1`）。选择该州因其基期有至少 100 个合格站，且与新罕布什尔州 Hubbard Brook 地理分离。`site` 为州前缀加路线号，使用档案的 NAD83 起点经纬度转 WGS84。
- `Weather.csv` 中只保留 `RPID=101`、`QualityCurrentID=1`、`RunType=1` 的标准合格单次调查，每个路线年唯一。按 `RouteDataID` 关联 `50-StopData/Fifty2.csv`，核对年份、路线和协议。全部 2,269 个合格路线年的去重分类单元数均等于 `TotalSpp`。
- 另要求首停点至少检出一种鸟，剔除首停点全静默的 7 次，以免把可能未采样的停点当成零。这也可能漏掉真正的全零访问。仅对其余 2,262 个路线年，目标种 `Stop1>0` 记 1，目标种 `Stop1=0` 或该次完整路线清单未列该种记 0。未访问年份不补零。
- 以 1997–2011 年首停点检出次数排序，固定前四种。选择只用训练年份，侧重常见种。四种共享调查路线，属于同一项目 `BBS_CO`。

下表前三列计数将 1997–2011 年的 1,457 次访问拆分为首停检出、该种仅在后续停点检出、整条路线均未检出。后两类都属于首停未检出。

| 物种代码 | AOU | 英文名 | 首停检出 | 首停明确为零 | 全程未列该种 | 2011 检出站 |
|---|---|---|---:|---:|---:|---:|
| AMRO | 07610 | American Robin | 715 | 580 | 162 | 52 |
| WEME | 05011 | Western Meadowlark | 631 | 579 | 247 | 46 |
| MODO | 03160 | Mourning Dove | 550 | 724 | 183 | 30 |
| HOLA | 04740 | Horned Lark | 475 | 371 | 611 | 32 |

## 复访规模和解释边界

栅格去重和气候掩膜前，共有 146 个站，其中 143 个跨年复访，14 个覆盖全部 23 年。1997–2011 年共 139 个站、1,457 个站年。2011、2015、2019 年各有 100、100、102 个站。两个后续年份分别与 2011 年重合 80 个站，三年均受访的有 67 个站。

同一路线使用统一的档案起点，无法排除历年停点微调。年度单次短时观察受天气、听辨和观察者变化影响，零表示当次未检出。零转一可来自漏检、局部数量变化或真实定殖。与上一年最近阳性站的距离只能用作站点检出变化的空间代理，不能据此识别母源、个体移动距离或无条件扩散速率。
