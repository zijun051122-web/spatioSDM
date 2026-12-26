# 按完成年份分组的长期动物位移

[prepare.R](prepare.R) 将四项现场研究整理为 959 条个体位移，包含 36 个观测零值。另提供 1 项独立的鸭类登记记录敏感性检查。脚本只做原始资料核对、个体配对与分组，不使用预测分数。每项研究内同一个体最多一次。

## 复算

从仓库根目录运行。需要 `readxl`，若 R 无 `tools::sha256sum` 还需 `digest`。脚本从公开 Zenodo 档案下载，用固定 SHA-256 校验原始文件，默认缓存在 `file.path(dirname(tempdir()), "spatioSDM-block-animal")`。已用全新缓存联网复算四项主资料。鸭类原文件约 65 MB，单独调用，下载较慢。

```r
source("docs/block-animal/prepare.R")
x <- prepare_block_animal()
stopifnot(nrow(x) == 959L, sum(x$distance == 0) == 36L,
          all(x$group == as.character(x$year)))
with(x, table(dataset, distance == 0))
with(x, tapply(year, dataset, function(y) length(unique(y))))
# 可选，联网重新获取并逐行核验
stopifnot(identical(x, prepare_block_animal(cache_dir = tempfile())))

ducks <- prepare_block_ducks()
stopifnot(nrow(ducks) == 4901L, sum(ducks$distance == 0) == 160L)
with(ducks, table(series, distance == 0))
```

`distance` 为千米，`year` 是年度记录完成时点，`group` 为同一年份的字符表示。鸟类巢位采用后一巢年份，越冬记录采用第二个冬季结束年份，袋獾使用同次调查的捕获年份。没有用出生年、首次被观察到的年份或论文发表年代替终点年份。

| dataset | 实测端点 | 完成年范围 | 有记录年份数 | 个体数 | 零值 | 均值 km |
|---|---|---|---:|---:|---:|---:|
| long_tailed_tit | 相邻繁殖年首巢 | 1995–2016 | 22 | 174 | 2 | 0.307271 |
| song_sparrow | 相邻繁殖年巢位 | 1977–2014 | 33 | 256 | 7 | 0.026688 |
| golden_crowned_sparrow | 相邻冬季活动中心 | 2011–2019 | 9 | 132 | 0 | 0.029397 |
| tasmanian_devil | 同次调查两晚捕获站 | 2004–2016 | 13 | 397 | 27 | 1.731770 |

## 原始证据与纳入规则

**长尾山雀**（*Aegithalos caudatus*）。Leedale 等在英国谢菲尔德 Rivelin Valley 的[研究](https://doi.org/10.1111/mec.14553)与[公开档案](https://zenodo.org/records/4992291)。`Leedale_2018_data_B_breedgenloc.txt` 含 1,719 条成鸟及年度首巢记录。坐标 `Easting, Northing` 用投影平面欧氏距离，单位按[原文方法](https://eprints.whiterose.ac.uk/id/eprint/128208/1/Leedaleetal_Fine_scale_genetic_structure_and_helping_decisions_in_a_cooperatively_breeding_bird.pdf)采用米。避免同一对亲鸟重复贡献巢位，仅用雌鸟 810 条、493 个 ID。各 ID 每年最多一条，所有相邻年组合共 292 对，逐只取最早一对得 174 只。没有用基因型或帮手与受助巢之间的距离。

**歌带鹀**（*Melospiza melodia*）。Germain 等在加拿大 Mandarte Island 的[长期繁殖研究档案](https://zenodo.org/records/5000104)。按 `Main_Dataset.txt` 文件开头变量表，`female.animal_Num` 为雌鸟唯一身份，`UTM_X, UTM_Y` 为巢址投影坐标，按米计算欧氏距离。公开表是繁殖日期分析子集，1,040 个雌鸟年度记录、505 个雌鸟身份，配对者不另计。509 对相邻年比较中每只取最早一对，得 256 只。1977–2014 中缺 1980、1981、1988、1989、2000 五个完成年。不跨缺失年度配对，不补零。

**金冠带鹀**（*Zonotrichia atricapilla*）。Madsen 等的[原论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10410770/)和[公开资料](https://zenodo.org/records/8300469)。`gcsp_datasets.rdat` 内有 2009–2018 年开始的十个冬季。依照档案 `Final_analysis.R`，按每年 11 月 1 日至次年 3 月 1 日（含）取鸟群主网格 `location1` 与坐标表 `coordinates` 对应的观测。仅接受当年 `attr` 名单中的数字环号，排除仅有色环组合或无法确认的标记。同一观测行同一只鸟最多计一次，至少六次有效观测才计算该冬季的平面均值位置。每格 10 m。共 580 个有效个体冬季、357 只，形成 214 对相邻冬季，取最早一对后有 132 只。十个冬季仅能形成九个完成年份。两冬活动中心差异反映越冬地点忠诚性，群内共同行动、空间网格和观察强度都会影响结果。

**袋獾**（*Sarcophilus harrisii*）。Lazenby 等的[原文 第 2.1.3 节](https://pmc.ncbi.nlm.nih.gov/articles/PMC6078421/)及[公开资料和陷阱位置说明](https://zenodo.org/records/5007539)。原作者为保护受威胁物种截短了坐标，明确可作相对空间分析。按作者空间捕获分析所用的平面米制及约 25 km² 的站网尺度，在单次调查内作差，不恢复地理位置。为降低截短后首尾跳变的风险，九站中只取所有陷阱均保留六位东坐标的 Granville、Narawntapu 和 wukalina。Bronte、Buckland、Fentonbury、Kempton、Takone、Woolnorth 均排除。这是基于站位表的保守限制，不能保证剩余坐标无误。

- 主捕获表按站点、调查编号、月份和年份与对应站位工作簿的 27 个调查页逐一核对，再按陷阱号匹配。Narawntapu 的 `07BB` 依据四张同名月份调查页核为 2007 年。同一调查页重复的相同站号及坐标合并，不将同号不同坐标任意配对。
- 三站 2,306 条中排除 wukalina 2016 年仅有三位短码的 16 条；其余 2,290 条含 594 个完整 15 位芯片号，未见芯片跨站。相同芯片同夜同陷阱只记一次。每只取最早具有两个不同捕获夜的调查，且只取头两夜。398 只符合，1 只在端点同夜有冲突陷阱号而排除，不另选后续组合。
- 397 只分属 Granville 139、Narawntapu 177、wukalina 81。两端间隔 1–8 夜，164 只相隔一夜。同一研究按物种合并，年份间站点组合、调查季节和重捕概率均会变化。

## 单独敏感性资料，北美鸭类

Cox 等的[论文](https://doi.org/10.1093/ornithapp/duad041)、[原始分析档案](https://zenodo.org/records/8361462)和[美国鸟类环志实验室重遇字段说明](https://www.pwrc.usgs.gov/BBL/manual/enc.php)。这些是加拿大草原地区标记后秋季重遇的记录，主要涉及猎获。`DISTANCE` 是作者发布的两端直线距离（英里），乘 1.609344 得 km。短距离受坐标精度及地点概化影响，零值可能只是同一地理网格。未恢复原始位置。

**档案完整性限制。** README 列出 185,155 条、6 个物种。当前固定校验的 `ENC_6sp_PrairieDucks_filtered.csv` 有 159,739 行数据，末行残缺，完整环号只有 159,738 行、5 个物种。缺少 NOPI，BWTE 同年重遇仅到 2005 年。无法据此还原全部论文样本。因此只在 `prepare_block_ducks()` 返回这一研究，和前四项分开报告。

1. 取标记年与重遇年相同的 61,693 条。`E_CREATE_YEAR` 为登记年份，排除 6 条缺失和 3 条早于重遇年的记录。要求标记月份较早或同月标记日严格早于重遇日，排除 3 条同日记录。32 条标记日代码 99 的记录均在更早月份，不推断具体日期。余下 61,681 个不同 `ORIGINAL_BAND`，每只一次。
2. 按合规个体数降序取前 4 种，MALL 56,604、BWTE 2,082、GWTE 1,110、GADW 1,067。AMWI 818 只未纳入。原档共同来源只计一个研究。按物种、登记年、原始环号排序后，每个物种和登记年分层无放回随机抽取最多 30 个体。固定种子 20261226，使用 Mersenne-Twister 和 Rejection 采样，完成后恢复调用者随机状态。抽样不依据位移大小。这是对整份归档先选物种的回顾性复查，物种名单本身使用了全期数量信息。
3. 得 4,901 只，160 个零值，2,609 只登记晚于重遇年。以登记年为 `year` 和 `group`，同一登记年应跨物种联合留出。不同年份的 228 个物种年单元不能视为 228 个独立年。登记年比重遇年更贴近当时可获得的记录，但受补录和汇报延迟影响。

| series | 登记年范围 | 有记录年份数 | 个体数 | 零值 | 均值 km |
|---|---|---:|---:|---:|---:|
| BWTE | 1960–2011 | 50 | 1,216 | 37 | 1,883.436 |
| GADW | 1960–2018 | 58 | 914 | 46 | 1,692.141 |
| GWTE | 1961–2019 | 59 | 965 | 6 | 1,939.670 |
| MALL | 1960–2020 | 61 | 1,806 | 71 | 1,169.780 |

## 使用边界

年分组隔离同年记录。相邻年的调查地点可能相同，连续的年度位移还可能共享观测季。一个个体只保留一次不能消除气象、空间和亲缘造成的相关性。按完成年排队只能保证野外观测已经结束，历史档案的后续整理或更正日期并不总是已知。没有把缺失、迁出或从未重捕视作零。估计对象限于有合格端点个体的净位移，不能外推为完整路径、个体迁出概率或扩散前缘速度。
