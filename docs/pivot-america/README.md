# 美洲新增的两项野外研究

在仓库根目录运行，需要 `xml2`，无 `tools::sha256sum` 的 R 版本还需 `digest`。默认缓存位于 `file.path(dirname(tempdir()), "spatioSDM-pivot-america")`，可以通过 `cache_dir` 自定目录。脚本核验两份 CSV 的完整 SHA-256 以及五份 USGS 报告中原始 HTML 数据表的逐字节 SHA-256，避开网页动态页脚。原文件、坐标、个体编号和详细领地名不进仓库。

```r
source("docs/pivot-america/prepare.R")
birds <- prepare_pivot_america()
pairs <- prepare_pivot_america(unique_pairs = TRUE)
stopifnot(nrow(birds) == 91L, nrow(pairs) == 85L)
with(birds, table(series, year))
```

`pairs` 是替换分析，不能叠加。两份缓存复读结果完全一致。输出距离均为 km。没有按距离、性别、是否繁殖成功或模型表现选样。以下组数为各序列的来源样地或领地数，同项目下组数不可相加作为独立研究数。

| 项目与序列 | 个体 | 来源组 | 终点年及逐年样本数 | 距离范围 km |
|---|---:|---:|---|---:|
| pinedale_songbirds · BRSP | 33 | 6 | 2021–24，3、3、18、9 | 0.01140–0.28504 |
| pinedale_songbirds · SABS | 21 | 6 | 2022–24，8、10、3 | 0.00600–0.35188 |
| pinedale_songbirds · SATH | 8 | 4 | 2023–24，4、4 | 0.02421–0.36444 |
| pendleton_vireo · Vireo bellii pusillus | 29 | 26 | 2020–24，9、4、9、2、5 | 0.37–23.00 |

## 怀俄明州皮恩代尔的跨季繁殖巢址

Emily R. Shertzer 与 Anna D. Chalfoun 的 [USGS 2026 年发布说明](https://www.usgs.gov/data/mark-recapture-and-habitat-data-adult-sagebrush-songbirds-tracked-pinedale-wyoming-during-2020)和 [ScienceBase 数据与元数据](https://doi.org/10.5066/P1EOPE4V)。监测地点为美国怀俄明州 Sublette County、Pinedale 周边。按作者鸟种码保留三个序列，BRSP 为 Brewer’s Sparrow，SABS 为 Sagebrush Sparrow，SATH 为 Sage Thrasher。它们共用调查设计和研究团队，应合计为一项研究。

1. 将 `nest_data_2020_2024_Final.csv` 的 350 个鸟巢关联记录按 `BandNumber` 精确连接到 `SageSongbirdSurv_Final.csv` 内 592 个唯一环号。350 行均匹配，涉及 129 只鸟和 248 个巢。同一只鸟和同一巢没有重复行。用环志表的原始 `plot` 标识调查样地。同一巢关联的所有个体均属同一标签，样地有空间相关性，不能当作六项独立研究。
2. 每个鸟年要求 `first_of_yr` 和 `last_of_yr` 各恰有一个真值。223 个鸟年中，2022 年一个 SABS 鸟年有两个首巢和两个末巢标记，排除该鸟年的两条记录。仅以年份严格相邻的同一个体前季末巢和后一季首巢配对。81 个候选配对中，每只鸟保留终点年最早的一次，共 62 只。选取的是**观测到的**末巢与首巢，不能保证覆盖该鸟的每次真实筑巢。
3. 两端使用巢表的 UTM 12T 米坐标 `UTME`、`UTMN`，以平面欧氏距离除以 1000。环志表中的领地均值坐标未进入计算。终点年取后一季实际巢记录的 `year`。按时间前推时只能把比目标年更早完成的配对用于训练。
4. 6 个起止巢完全相同的配对各对应两只不同环号，可能为共同繁殖的配偶。主表按个体保留。采用 `unique_pairs = TRUE` 时，每个有序巢号对仅保留一次，BRSP、SABS、SATH 分别 31、17、8 条。结果仍有仅一端共享的巢，必须保留原样地分组。样本条件是连续两年在调查范围找到可关联巢址，远距离离区者可能漏记。

## 加州彭德尔顿营的出生领地到首个繁殖领地

Suellen Lynn、Barbara E. Kus 与合作者的五份 USGS 年报均说明，记录源自彩环复见。按同一只鸟出生领地中心到次年已知繁殖领地中心的距离测量。精度与逐巢 GPS 记录不同。只提取在彭德尔顿营 Santa Margarita River 标记的雏鸟，要求下一年复见时有明确领地。出版年份和终点年份分开处理。

| 终点年 | 原表 | 纳入条件 | 保留 |
|---|---|---|---:|
| 2020 | [2020 年报表 13](https://pubs.usgs.gov/publication/ofr20241009/full) | 2019 年标记的本地幼鸟 | 9 |
| 2021 | [2021 年报表 17](https://pubs.usgs.gov/publication/ofr20231096/full) | 2020 年标记的本地幼鸟 | 4 |
| 2022 | [2022 年报表 7.1](https://pubs.usgs.gov/publication/ofr20241006/full) | 上次在 2021 年见到，年龄确定为 1 岁 | 9 |
| 2023 | [2023 年报表 8.1](https://pubs.usgs.gov/publication/ofr20241065/full) | 上次在 2022 年见到，年龄确定为 1 岁 | 2 |
| 2024 | [2020–24 汇总表 11.1](https://pubs.usgs.gov/publication/ofr20251057/full) | 上次在 2023 年见到，年龄确定为 1 岁 | 5 |

前两表另有 5 只和 1 只从 San Luis Rey River 迁入者，均非本地出生队列。保留本地出生后外迁的记录，包括 23 km 的观测。年报逐年公布的本地雏鸟复见数与取数结果一致。2021 年 4 条刊出值均值为 1.175 km，正文写 1.1 km，脚本保留表列值，不按正文回调。2020–21 年表值精确至 0.1 km，随后为 0.01 km。

每只鸟只有一次一龄年度。部分年报不公开完整环号，无法在表外再次核验个体身份。跨年按相同原始出生领地代码整组，输出匿名组号。实际只有一个标记站，26 个领地不可当作多个独立研究站。此前的西南柳霸鹟研究在上 San Luis Rey River 及 Lake Henshaw，物种、来源站及调查对象均不同，但 Barbara E. Kus 和 Shannon M. Mendia 等参与两批研究。涉及跨研究独立性时应注明这一团队关系。

## 未纳入的候选

[北部大平原笛鸻](https://doi.org/10.5066/P13HB5KF)的公开表提供捕获史与协变量，未给出可复核的个体巢间连续距离。[南大西洋褐鹈鹕](https://doi.org/10.5066/P9BZ5TL9)的繁殖季轨迹需要额外推断巢址。两者均未将区域变更或 GPS 活动步长代替个体繁殖扩散。
