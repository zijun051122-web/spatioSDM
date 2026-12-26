# 个体扩散资料与独立性核查

从仓库根目录运行。脚本只取数、核对并换算单位。默认对象按物种与项目给出 566 行，跨年分析须另外筛选已知终点年。

```r
source("docs/transferable-animal/prepare.R")
a <- prepare_transferable_animal()
m <- prepare_transferable_transition()
stopifnot(nrow(a) == 566L, nrow(m) == 42L)
# 若使用严格的定居首日定义，替换原有狐獴行，禁止叠加。
b <- rbind(subset(a, dataset != "meerkat_settlement"), m)
timed <- subset(b, !is.na(year))
stopifnot(nrow(timed) == 248L)
with(timed, table(dataset, year))
```

需要 R、`readxl` 及 SHA-256 支持。旧版 R 需 `digest`。潜鸟表在 Windows 已用 PowerShell 与 64 位 Microsoft Access ODBC 驱动只读验证，其他平台另有未实测的 `mdb-export` 路径。默认下载到 `file.path(dirname(tempdir()), "spatioSDM-transferable-animal")`，也可显式传入 `cache_dir`。每次加载均按代码中固定的 SHA-256 核验原始文件。下载中断时可从下列档案直接下载相应文件，按 `档案编号_文件原名` 放入缓存后重试。原始文件、坐标、个体号及具体领地名不进入仓库。各物种只在项目内部编码来源组，比较时须使用 `dataset`、`series`、`group` 联合键。改用严格狐獴子集时请整体替换，组代号随子集重新生成。

| dataset | 默认记录 | 来源组 | 有终点年 | 测得零 | 年份 |
|---|---:|---:|---:|---:|---|
| damaraland_mole_rat | 75 | 25 | 75 | 0 | 2014–2020 |
| common_loon | 140 | 88 | 131 | 1 | 1997、1999–2017 |
| meerkat_settlement | 46 | 12 | 46 | 7 | 2013–2017 |
| white_tailed_eagle | 305 | 189 | 0 | 0 | 仅报告预计年 |
| 狐獴替换子集 | 42 | 11 | 42 | 3 | 2013–2017 |

## 南非达马拉兰鼹形鼠

Kyle Finn、Jack Thorley、Hanna M. Bensch 和 Markus Zöttl 的[论文](https://doi.org/10.3389/fevo.2022.879014)与[公开档案 v4](https://doi.org/10.6084/m9.figshare.19196732.v4)。读取 `DisperserDataAnalysis.xlsx` 的 76 次带标识重捕事件。两次捕捉对应不同群，第二次捕捉日期严格晚于第一次，作者年份字段与重捕年逐行一致。同一个体另有一次从新群继续转移，按 `RecapDate` 排序仅保留最早一次，按 `NatalGroup` 分组。项目有 25 个保留的出发群，各年 8、12、15、22、8、5、5 只。

距离为两个捕捉地点的球面大圆距离，单位 km，半径取 6378.137 km。论文采用群体捕捉现场各一个 GPS 代表点，捕获者可以明确追踪到个体，但位置有群尺度误差。未捕获、无标记移入和没有变群记录者不在风险集内。这套样本只能用于给定被检测到的跨群转移时的距离分析。

**原始算法核对。** 工作表第 21–24 列依次为纬、经、纬、经。作者附码 `Finn_Rcode.R` 直接把这两对数据传给按经、纬取值的 `distHaversine`。反置经纬后的 76 次均值为 909.728 m、最大 5232.227 m，可复现稿件约 910 m 和 5232 m 的结果。按表头和研究地正确解释坐标得到均值 872.819 m、最大 4765.424 m。代码同时核对这两种均值，输出仅用按地理顺序计算并去重后的距离。

## 美国威斯康星州普通潜鸟

Walter Piper 的[长期研究数据库](https://doi.org/10.5061/dryad.m905qftzf)及[镜像 5551022](https://zenodo.org/records/5551022)。使用 `permanent_loon_data_(1).accdb` 中作者整理的 `GRAND ABJ LIST + natal dispersals`。内部字段说明确认 `1st LG STY distance` 为 km，`1st LG STY year` 为定居年。首个长期领地包括同年配对至少 60 日、已筑巢，或前一年底与次年初均见配对的情形。该研究按个体、出生领地和首次长期定居领地记录，定居不保证繁殖成功，距离精度也低于精确巢间测距。跨年配对有回顾性确认的可能，档案未给单独的验证发布日期。

389 行中 144 行有数值距离。要求 `Band Combo`、`Natal Terr`、`First "Long Stay" Territory` 均非空且无问号，排除 4 行后 140 个环志组合唯一。保留 1 个零及远端记录，按出生领地分组。定居年缺失的 9 个体仅限固定分组分析，余下 131 只覆盖 80 个出发领地及 20 个实测年份，1998 年无记录。未把未见定居者补成零。资料为现场团队长期跟踪的个体史，使用 USGS 金属环及色环识别，未复用跨物种环志汇编。研究区外个体的发现率、未知定居年以及边缘年份样本量均会影响代表性。

## 南非狐獴的定居首日

Nino Maag、Maria Paniw、Gabriele Cozzi、Marta Manser、Tim Clutton-Brock 和 Arpat Ozgul 的[论文](https://doi.org/10.1086/719029)、[数据](https://doi.org/10.5061/dryad.jm63xsj85)与[带字段说明的镜像](https://zenodo.org/records/5842298)。读取 `1b_Survival_data.RData` 中 `surv.st`。作者 README 将 `groupID` 定义为迁出者的原居群，将 `netdispl` 定义为相对出发地的欧氏净位移。该团队[方法附录图 S1](https://repository.up.ac.za/bitstreams/c6d45503-d227-46ae-ac7b-154bf9cfa985/download)把原点定在被逐离原群时的位置，结合位移曲线与现场观察确认定居阶段。不能把这个原点进一步解释为幼体的精确出生洞。档案未在该字段旁单独写单位，按米除以 1000。完整定居阶段位移上端为 10633.37，与原文约 10.7 km 的量级一致。

检查 `indID` 与日期组合唯一后，每只雌性仅取最早标为 `Settlement` 的记录。默认 46 只中有 4 只从定居期开始观察。独立函数另要求该个体前一日已记录，属于同一联盟、同一出发群，并且当日为 `Transience`。这给出 42 个转阶段个体，分属 22 个联盟、11 个原居群，逐年为 1、14、6、14、7 只。其中 3 个零值前一日也为零，原样保留。生存表的 `Start` 是分阶段 Cox 计时，所有定居首日都从零计，未将其当作位移计数器。

该指标只代表定居首日的记录位移。它无法替代稳定定居后的最终位置或全文报告的定居距离，尤其不能据零值断言未发生扩散。日度定位、阶段划分及后续现场确认均可能造成误差。以原居群整体留出可降低共同迁移的相关性，个体数不能用作独立联盟数。鼠与狐獴同属南非 Kalahari 研究地区，跨研究汇总宜将两者合为一个地理簇。

## 芬兰白尾海雕

Ida Penttinen、Carina Nebel 和 Toni Laaksonen 的[论文](https://doi.org/10.1111/1365-2656.70202)及[公开表格](https://doi.org/10.6084/m9.figshare.28920065.v1)。`WTE_habitat_imprinting_Finland.xlsx` 的 `Dataset1` 中每个 `Individual` 仅出现一次。用 `Natal.dispersal.distance.m` 除以 1000，按 `TerritoryID, natal` 整组留出。未使用替代领地选择集。论文将预计定居年用于构造可用栖息地，不能据此确定观测何时完成，因此全部标为 `NA_integer_`。此项只适合固定分组分析。与[早期 285 只的芬兰白尾海雕档案](https://doi.org/10.6084/m9.figshare.23591850.v1)交叉比对有 265 个相同个体号，仅使用本批 305 只这一版本。

## 其他筛查

[美国苍鹰档案](https://doi.org/10.2737/RDS-2019-0014-2)的原始下载在本机返回 HTTP 403，未使用论文频数图反推个体。[另一项南非非洲鼹鼠研究](https://figshare.com/articles/dataset/31282909)的幼体记录中，变群个体含短期折返及消失状态，无法可靠识别定居端点。项目亦未将一般遥测步长、备选巢位、群质心间的推测距离、没有观测到的长距离迁移作为独立个体记录。
