# BioTIME 2.0 九项监测的来源与复算说明

本分析用九个监测项目的群落清单，检验**同一坐标在后期调查中能否再次检出目标种**。九项共 36,045 个有记录的站年，各取两种，共 72,090 条站点物种年记录。没有调查依据的站年留空。清单中没有目标种只代表这个采样事件未记录到该种，不能据此确认局地灭绝。

## 固定版本与复算

使用 Dornelas、Antão、Bates 等（2025）的 [BioTIME 2.0 数据论文，Global Ecology and Biogeography 34，e70003](https://doi.org/10.1111/geb.70003) 和 [2025 年 4 月 15 日文件版，Zenodo 15222193](https://doi.org/10.5281/zenodo.15222193)。库中各研究分别授权，引用和复用时请同时保留原项目来源与相应条款，见 [BioTIME 使用说明](https://biotime.st-andrews.ac.uk/usageGuidelines.php)。

在仓库根目录运行以下 R 代码。脚本只需下载查询表，按 MD5 校验缓存。本文用同版元数据和引文表按 `STUDY_ID` 另行核对。分析材料仅提供处理方法和汇总数，不附原始查询表、逐站清单或点位坐标。

```r
source("docs/relay-biotime.R")
d <- relay_biotime("../full_runs/spatio-relay")
stopifnot(nrow(d) == 72090L, !anyNA(d),
          !anyDuplicated(d[c("project", "species", "site", "year")]))
```

| 档案文件 | MD5 |
|---|---|
| [biotime_v2_query_15April25.rds](https://zenodo.org/records/15222193/files/biotime_v2_query_15April25.rds?download=1) | `2fed9f6c8028d4c44d80769c594be056` |
| [biotime_v2_metadata_15April25.csv](https://zenodo.org/records/15222193/files/biotime_v2_metadata_15April25.csv?download=1) | `3daed71ed554888309f9f2443a847bea` |
| [references_biotime_v2_15April25.csv](https://zenodo.org/records/15222193/files/references_biotime_v2_15April25.csv?download=1) | `3c963064177e4369ccb730cee536651e` |

## 从群落清单到复访

1. [取数脚本](relay-biotime.R)从 11,989,233 行查询表中按项目和方案年份截取。台账经纬度的数值组合定义站点。只保留丰度有限且大于零的记录，CWAC 另限 6–8 月，Phoenix 限 1–3 月。没有正丰度记录时，不生成该站年。
2. 在各站年内按月、日、`SAMPLE_DESC` 排序，取首个事件标识下的全部记录。Toronto 先去掉标识中的子样编号，合并同站同日子样。其他项目不汇总全年多次访查。日期不全时排序还取决于档案标识，首个事件未必是当年的首次实地到访。
3. 选定事件后才限定 `resolution == "species"` 及符合双名格式的 `valid_name`，同一站年同一物种去重。事件存在但没有可用的目标种记录就记 0，故零也可能受分类精度限制。
4. 基期有 $n$ 个站时，要求目标种的检出数与未检出数都至少达到 $\max(5,\lceil 0.10n\rceil)$。按截至基期的累计检出站年数降序、学名顺序打破并列，取前两种。后期标签不参与选种。
5. [建图脚本](relay-input.R)调用 [at_panel](atlas-input.R)，限于环境项齐全的格子。基期同格冲突按站号排序只取一站，复访必须匹配该站号。投影格宽是模型参数，无法提高原始坐标或环境图的精度。以下数量经冻结面板复核，末列为**每种**在基期及两个后期可用的站数，按连续三列给出。两个后期分别与基期匹配，无须三期全部到访。

| ID 与项目 | 取数年份 | 坐标数 | 站年数 | 基期、后期一、后期二 | 格宽 km | 各期站数 |
|---|---|---:|---:|---|---:|---|
| 67 CWAC | 1992–2004 | 297 | 1,464 | 2000、2002、2004 | 16 | 90、60、66 |
| 569 Ponderosa | 2002–2020，缺 2008 | 100 | 1,256 | 2014、2017、2020 | 0.5 | 26、25、22 |
| 634 Sweden | 1996–2019 | 716 | 9,409 | 2011、2015、2019 | 12 | 461、349、373 |
| 642 Toronto | 2013–2020 | 142 | 1,017 | 2016、2018、2020 | 1 | 118、118、111 |
| 676 Cusuco | 2006–2019 | 128 | 1,582 | 2013、2016、2019 | 0.2 | 115、103、83 |
| 702 Phoenix | 2000–2023，筛后始于 2001 | 117 | 1,380 | 2015、2019、2023 | 1 | 58、18、18 |
| 784 Hertta | 1998–2017 | 675 | 3,800 | 2011、2014、2017 | 12 | 133、83、43 |
| 785 Hokkaido | 1999–2012 | 106 | 781 | 2008、2010、2012 | 5 | 41、40、38 |
| 846 NFPD | 1997–2019 | 3,567 | 15,356 | 2011、2015、2019 | 7 | 336、114、92 |

## 各项原始来源、目标种和许可

以下许可按该版元数据的 `PERMISSIONS` 字段记录。编号 676 和 784 在同版引文表没有对应条目，列出档案联系人而不推定作者身份。其他各项的编号为引文表 `CITATION_ID`。原始站点和调查表的在线版本可能已有更新，复算以本页指定的 BioTIME 版本为准。

**67 · 南非 CWAC 水鸟。** Animal Demography Unit（2012），AfrOBIS，[Coordinated Waterbird Counts，文献 26](https://obis.org/dataset/a60f84ee-0e25-428e-b171-16686b554702)，CC BY。目标种为 *Chroicocephalus cirrocephalus*、*Larus dominicanus*。只比较南半球冬季湿地计数。原拟 2006 年末访仅有 3 个同站复访，按[分析约定](relay-design.md)改用两年步长。

**569 · 美国亚利桑那州黄松林下植物。** Margaret M. Moore、Jeffrey S. Jenness、Daniel C. Laughlin、Robert T. Strahan、Jonathan D. Bakker、Helen E. Dowling 和 Judith D. Springer，[美国林务局研究档案，2021，文献 335](https://doi.org/10.2737/RDS-2021-0092) 与 [Ecology 数据论文，2022，文献 336](https://doi.org/10.1002/ecy.3661)，CC0。目标种为 *Pinus ponderosa*、*Erigeron flagellaris*。永久样方仅 1 平方米，不同样方可落入同一预测格。此处未按围栏内外分别建模。

**634 · 瑞典固定路线鸟类。** Åke Lindström 和 Martin Green（2020），隆德大学生物系，[Swedish Bird Survey，文献 384](https://doi.org/10.15468/hd6w0r)，PDDL。目标种为 *Fringilla coelebs*、*Anthus trivialis*。原调查在 2 km × 2 km 样区内结合路线和定点计数，记录坐标代表调查单元。

**642 · 加拿大多伦多流域底栖大型无脊椎动物。** Jessica Fang 和 Ryan Scott（2022），Toronto and Region Conservation Authority，[Regional Watershed Monitoring Program，文献 388](https://data.trca.ca/dataset/benthic-macroinvertebrate-data-from-trca-s-regional-watershed-monitoring-program-2013-2020)，[TRCA Open Data Licence v1.0](https://trca.ca/about/open-data-licence/)。目标种为 *Baetis flavistriga*、*Stenelmis crenata*。调查使用 500 微米网具，许多类群仅鉴定到属，种级未检出尤其容易受鉴定深度影响。项目题名截至 2021 年，本版用于计算的数据截至 2020 年。

> Contains information made available under the Toronto and Region Conservation Authority (TRCA)’s Open Data Licence v 1.0

**676 · 洪都拉斯 Cusuco 国家公园鸟类。** 本项结果使用 [Operation Wallacea 的 Honduras Birds 数据，BioTIME 676](https://biotime.st-andrews.ac.uk/selectStudy.php?study=676)，档案联系人 Samuel E. I. Jones、Thomas Edward Martin。数据采用 [Open Database License，ODbL](https://opendatacommons.org/licenses/odbl/1-0/)，须保留署名并遵循适用的相同方式共享条款。生成本项分析表的修改方法见 [ry_bio_one](relay-biotime.R)。目标种为 *Myadestes unicolor*、*Chlorospingus flavopectus*。原方案每个调查点一季有多次 10 分钟视听计数，本分析只取排序首个事件。

**702 · 美国亚利桑那州凤凰城鸟类。** Paige S. Warren、Susannah B. Lerman、Heather Bateman、Madhusudan Katti 和 Eyal Shochat（2023），Environmental Data Initiative，[CAP LTER 定点鸟类计数，第 22 版，文献 432](https://doi.org/10.6073/pasta/cfb2ea74d8f4f5bddb2061b8e54b8bf3)，CC0。目标种为 *Haemorhous mexicanus*、*Zenaida macroura*。原调查有独立观察者的 15 分钟重复计数，本分析取冬季首个事件。后期各有 18 个复访站，估计易受少数站点影响。

**784 · 芬兰 Hertta 电捕登记。** [Finnish electrofishing register Hertta，BioTIME 784](https://biotime.st-andrews.ac.uk/selectStudy.php?study=784)，档案联系人 Teppo Vehanen、Tapio Sutela，Public Domain PDDL。目标种为 *Cottus gobio*、*Barbatula barbatula*。单次电捕的捕获量按面积换算密度。元数据说明部分点位由 KKJ 转换成 WGS84 并舍入至小数点后两位，相邻样点可能被合并。

**785 · 日本北海道保护流域溪流鱼类。** Akira Terui、Hirokazu Urabe、Masayuki Senzaki 和 Bungo Nishizawa，[PNAS，2023，文献 651](https://doi.org/10.1073/pnas.2218044120)。Akira Terui、Nobuo Ishiyama、Hirokazu Urabe、Satoru Ono、Jacques C. Finlay 和 Futoshi Nakamura，[PNAS，2018，文献 652](https://doi.org/10.1073/pnas.1800060115)。[作者项目](https://github.com/aterui/public-proj_fishery-stability)对应的 BioTIME 条目标为 CC BY。目标种为 *Salvelinus leucomaenis*、*Barbatula barbatula*。原调查采用电捕和撒网，整理时剔除了零丰度条目与只调查一年的站点，保留样本已受复访条件限制。

**846 · 英格兰 NFPD 淡水鱼。** U. K. Environment Agency（2019），[Freshwater fish surveys，文献 692](https://www.data.gov.uk/dataset/823e7de7-33a2-4fc6-9a79-4c7672130094/freshwater-fish-surveys-nfpd)，[Open Government Licence](https://www.nationalarchives.gov.uk/doc/open-government-licence/version/3/)。目标种为 *Cottus gobio*、*Salmo trutta*。使用反复电捕的递减捕获调查。BioTIME 整理时已去除目标选择性调查、只调查一年的站点与全程零捕获调查。全群落没有捕获的时段在本表中无法评估。

> © Environment Agency copyright and/or database right 2020. All rights reserved.

## 解释边界

- 九项共有 18 个项目内物种序列，按归档学名去重后为 16 种。Hertta 与 Hokkaido 共用 *Barbatula barbatula*，Hertta 与 NFPD 共用 *Cottus gobio*。Ponderosa 和 Phoenix 同在亚利桑那州。跨项目汇总应考虑共享物种、区域与档案整理规则，不能凭研究编号断言统计独立。
- 站号由坐标代替。舍入会合并位置，坐标修订可能把同一站拆开。首个非空事件和物种鉴定规则都可能改变检出率，且跨项目调查努力不同。条件于非空清单的评估无法覆盖未调查地点、整体零捕获或未入档事件。
- 这里比较的是后期记录状态。它同时受检测概率、栖息地、管理干预、季节与真实生物过程影响。站点到最近既有检出格的距离只能作为表观空间变化指标，河网连通性、个体移动路径及真正的定殖或灭绝均未直接观测。
