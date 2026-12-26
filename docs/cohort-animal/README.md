# 动物出生地扩散及繁殖地位移

[prepare.R](prepare.R) 从 8 个研究项目提取 469 条位移，分为 9 个序列，保留 74 个零。另有 1 个群织雀项目作为单独的补充检查。所有距离均为两个位置之间的位移，单位为千米。代码不拟合模型，不按预测表现筛选数据。

## 复算

在仓库根目录运行以下代码。需要 `readxl`。如当前 R 没有 `tools::sha256sum`，还需 `digest`。已用新缓存联网下载 12 个原始文件并校验 SHA-256。默认缓存位于 `file.path(dirname(tempdir()), "spatioSDM-cohort-animal")`，可传入 `cache_dir`。各 Zenodo 档案将数据授权标为 CC0。正文和数据各自的引文见下。

```r
source("docs/cohort-animal/prepare.R")
x <- prepare_cohort_animal()
w <- prepare_cohort_weaver()
stopifnot(nrow(x) == 469L, sum(x$distance == 0) == 74L,
          nrow(w) == 444L, sum(w$distance == 0) == 413L)
forward <- x[x$dataset %in% c("spotless_starling", "dark_eyed_junco",
                              "thorn_tailed_rayadito"), ]
stopifnot(nrow(forward) == 305L, !anyNA(forward$year))
with(forward, table(series, year))
```

`dataset` 标识项目，`series` 标识拟合单位，`group` 是该序列内固定分组的留出单位。`distance` 以原始米数除以 1,000，`year` 为原档标注或按观测年龄可确定的终点年，不能确定时为 `NA_integer_`。重复的组名或距离可以来自不同个体。没有按导出的五列去重。

| 项目或序列 | 个体记录 | 组数 | 零值 | 留出单位 | 终点年及跨年可用性 |
|---|---:|---:|---:|---|---|
| spotless_starling | 113 | 69 | 2 | 已知父鸟，未知时按出生年合组 | 2003–2012，10 年 |
| dark_eyed_junco | 32 | 28 | 0 | 出生巢坐标 | 1997–2007，缺 2000 年，共 10 年 |
| thorn_tailed_rayadito · Nav | 68 | 68 | 17 | 环号 | 2007–2015，9 年 |
| thorn_tailed_rayadito · PNFJ | 92 | 92 | 47 | 环号 | 2009–2015，7 年 |
| irish_badger | 23 | 8 | 0 | 原社群 | 2011–2017 有 21 条，另 2 条未知，建议全组固定留出 |
| white_browed_sparrow_weaver | 33 | 18 | 0 | 出生群 | 未知 |
| black_sparrowhawk | 39 | 25 | 0 | 领地 | 未知 |
| eastern_chipmunk | 50 | 5 | 8 | 扩散季型与种群规模组合 | 未知 |
| eastern_grey_kangaroo | 19 | 3 | 0 | 出生队列 | 未知 |
| sociable_weaver（单列） | 444 | 19 | 413 | 幼鸟初捕群 | 1999–2005、2008–2013，共 13 年，限补充分析 |

跨年冻结建议只取表中前四个序列。预测终点年 `t` 时只用 `year < t` 的已完成记录。若再要求跨家庭或样地外推，需要额外剔除任何与测试组同组的历史记录。出生年与环志年不能替代终点年。这里估计的是在该年度完成并能观测到的位移分布，无法据此估计尚未返回个体的距离或所有出生个体的迁出概率。个别年度样本只有 1 只。位移可能受检测范围、存活、返回和定居条件共同选择，不能将所有记录视为独立重复的项目。

## 可按完成年冻结的项目

**无斑椋鸟，西班牙。** Juan G. Rubalcaba、José P. Veiga、Vicente Polo 的[原始数据](https://doi.org/10.5061/dryad.885c4)和[论文](https://doi.org/10.1111/jav.00974)研究父鸟交配状态与后代扩散。[档案 4942729](https://zenodo.org/records/4942729)的说明文件明确给出出生年 `Year`、首次繁殖年龄 `Age` 和出生地扩散距离 `Distance`（米）。按 `Year + Age` 计算首次繁殖年。观察表 86 行与实验表 73 行分别去掉不可合并的绿植指标和处理列后，有 46 行完全相同。合并后每个 `RecruitID` 只有一个一致的记录。61 个已知父鸟各成一组，14 个父鸟未知的样本按 8 个出生年分组。处理和对照共同表示该项目观察到的混合样本。该分组能保护已知同父后代，不能排除未知亲缘、亲代与后代或共享环境依赖。

**暗眼灯草鹀。** Eric B. Liebgold、Nicole M. Gerlach、Ellen D. Ketterson 的[原始数据](https://doi.org/10.5061/dryad.1jd40)与[论文](https://doi.org/10.1111/mec.12508)记录了当地幼鸟出生巢和孵化次年的繁殖巢。[档案 4964542](https://zenodo.org/records/4964542)的 60 个环号中，32 个有完整巢到巢坐标，另 28 个缺次年巢坐标，不用捕获点填充。取第 4、5 与 8、9 列的欧氏距离，年份为 `Hatch Year + 1`。同一团队的[后续数据](https://doi.org/10.5061/dryad.85kc60b)与[后续论文](https://doi.org/10.1111/mec.15040)属于同一项目。[档案 4969817](https://zenodo.org/records/4969817)明确标注 UTM 和返巢年度，59 个环号全部重叠。脚本交叉校验出生年及两端坐标，不增加样本。相同出生巢坐标跨年合组，组号仅用于分折。

**智利棘尾雀 Aphrastura spinicauda。** Esteban Botero-Delgadillo、Verónica Quirici、Yanina Poblete、Élfego Cuevas、Sylvia Kuhn、Alexander Girg、Kim Teltscher、Elie Poulin、Bart Kempenaers、Rodrigo A. Vasquez 的[数据](https://doi.org/10.5061/dryad.7tp60)和[论文](https://doi.org/10.1002/ece3.3342)。[档案 4991121](https://zenodo.org/records/4991121)的 `BreedDisp database` 包含两个繁殖地、289 次繁殖成鸟重捕。按环号保留最早一条繁殖地点间位移，不要求两次捕捉相邻年。保留 `Distance` 的米值，不使用 `BreedDisp` 的领地直径阈值。表内 `Recapt. year` 是日历年，README 对该列的描述为间隔。脚本在当地的逐环捕获历史表核验所留 160 个终点年均有重捕。另一次 RR291 在 2011 年与捕获史不一致，该环保留的是更早的 2009 年。出生地扩散表只有事件流水号，不能排除与成鸟重叠，因此整张不用。Navarino Island 和 Fray Jorge 国家公园分成两个序列，按同一研究项目计权。

## 固定组留出项目

**爱尔兰欧洲獾。** Aoibheann Gaughran、Teresa MacWhite、Enda Mullen、Peter Maher、David Kelly、Nicola Marples、Margaret Good 的[数据](https://doi.org/10.5061/dryad.jwstqjq4k)和[论文](https://doi.org/10.1002/ece3.5753)。[档案 4091632](https://zenodo.org/records/4091632)有 23 只具备原社群与新社群的个体，保留 `Distance_m` 并与一位小数的 `Distance_km` 交叉核对。使用原群与迁入群间直线距离。原文说明其中 4 例来自遗传推断，其余依据 GPS 或捕捉记录，不能全部解释为连续跟踪到定居。仅含有两端的扩散事件，未迁出者和起点不明的移入者没有补零。`Year of Dispersal` 按原表保留，Ray 和 Jenny 两条缺失。另有一条标为 2017 年，晚于原文项圈回收时间。事件年未必等于确认定居年，建议保留 23 条固定组分析，勿对 21 条有年记录作严格实时可得性主张。

**南非白眉雀织布鸟。** Xavier A. Harrison、Andrew J. Young、Jennifer E. York 的[数据](https://doi.org/10.5061/dryad.30qt0)和[论文](https://doi.org/10.1111/mec.12978)研究 Tswalu Kalahari Reserve。使用[档案 4950301](https://zenodo.org/records/4950301)内 `33 Birds Final Dispersal Table.csv` 的 33 个唯一环号，从出生群到首次占据主导繁殖位置的群，仅有作者确认迁出的记录。年份列含跨年区间和外部表指针。用 `sparrow weaver group coords.txt` 的 East、North 重算欧氏距离，31 条与 `distance` 在 0.000001 米内一致。PUKU 出生的两只个体按坐标重算为 245.97、71.84 米，作者终表为 277.51、102.96 米。统一保留作者终表，未删去差异记录。

**南非黑雀鹰。** Petra Sumasgutner、Gareth J. Tate、Ann Koeslag、Arjun Amar 的[数据](https://doi.org/10.5061/dryad.1d1js)和[论文](https://doi.org/10.1111/1365-2656.12518)研究开普半岛当地繁殖招募。[档案 5002983](https://zenodo.org/records/5002983)的 `dispersal data` 表有 39 个不同 ID，取出生巢到招募繁殖地的 `distance from the nest of origin`。米值与原表 log10 栏核对，换算后早繁组均值 5.14 千米，与论文一致。只给出 `year ringed`，不能据此推断首次繁殖年份。

**加拿大东部花栗鼠。** Gabrielle Dubuc Messier、Dany Garant、Patrick Bergeron、Denis Réale 的[数据](https://doi.org/10.5061/dryad.77r3p)和[论文](https://doi.org/10.1111/mec.12022)研究魁北克 Mounts Sutton。取[档案 5023581](https://zenodo.org/records/5023581)的 `dryad-data.zip` 内 `dispersal-data.csv`，用分号分隔和小数逗号读取。作者说明是出生洞到定居洞的欧氏距离，[同项目学位论文](https://archipel.uqam.ca/4921/)第 2 章的幼体扩散图明确单位为米。50 个唯一 ID，按扩散季型与同期种群规模组成 5 批。秋季出生个体可能到次春才确认定居，未用编号前缀或种群规模反推完成年。

**澳洲东灰大袋鼠。** Wendy J. King、Dany Garant、Marco Festa-Bianchet 的[数据](https://doi.org/10.5061/dryad.b999q)和[论文](https://doi.org/10.1002/ece3.1498)研究 Wilsons Promontory 国家公园。取[档案 4933389](https://zenodo.org/records/4933389)的 `dispersers Dryad.xlsx`。20 行中 1 行缺距离，保留 19 行 `distance moved (m)`，与论文的 17 雄、2 雌及最大 4,009 米相符。ID 列全部为空，依据作者每行一只的表和论文人数核对，无法按身份独立去重。仅有出生队列和部分最后观察月龄。原文采用 750 米扩散阈值，起点为首次捕获处，约七成为育儿袋中首次标记，终点来自机会性观察。这是已检出且超过阈值的位移，存在明显截断。未使用另表中反复测量的母子间距。

## 单列补充与研究重叠

**南非群织雀。** René E. van Dijk、Rita Covas、Claire Doutrelant、Claire N. Spottiswoode、Ben J. Hatchwell 的[数据](https://doi.org/10.5061/dryad.gr7p0)和[论文](https://doi.org/10.1111/mec.13308)。[档案 4965041](https://zenodo.org/records/4965041)将 1–5 标为幼鸟、6 标为成年。仅取最初记录为代码 1 的幼鸟，以幼鸟初捕群近似出生群，配对首次代码 6 的较晚重捕。站点 UTM 单位为米。清除完全重复行，排除日期、年份或站点不确定的环号。512 个环号具备年龄和日期配对。

捕获表只有群号，坐标表只有环号与 UTM。为防止用目标个体的移动来确定群位置，先排除所有曾标为代码 1 的环号。其余个体仅在所有捕获均为同群时用于建立站点表。每群须有至少两个不同环号提供一致坐标，群与坐标一一对应。两个端点均可定位的有 444 只，另 68 只无法定位。413 只重捕时仍在原群，记录为群尺度的零。同群内的实际移动无从测量。成年重捕与首次繁殖是不同事件。站点表来自整个调查期，不能证明站点映射在历史预测时已经可用。补充检查可以按成年重捕年分层，需与严格时间检验分开。

**项目间依赖。** Dany Garant 同时署名本批花栗鼠、东灰大袋鼠和既有的[树燕项目](https://zenodo.org/records/5655858)。Ben J. Hatchwell 同时署名补充群织雀、既有的[和尚鹦鹉](https://zenodo.org/records/4452758)和[长尾山雀](https://zenodo.org/records/4992291)项目。它们的物种和采样项目分别不同，若按共同作者聚类应相应合并。署名核对来自可用档案，匿名或不完整的署名不能保证排尽所有团队关联。未使用北美沿用的 BBL 汇编。丹麦北极燕鸥档案未能取得可校验的原始表，树懒阶段表无法确认定居终点，均未计入。
