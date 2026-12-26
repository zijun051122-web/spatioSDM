# 新增实测距离的来源与分组

在仓库根目录运行。需要 R 包 `readxl`。原始档案按固定记录号下载到系统临时目录，以来源提供的 MD5 校验。可用 `cache` 改变缓存位置。脚本只读取数据，不执行下载档案中的程序。

```r
source("docs/new-seed/prepare.R")
d <- prepare_new_seed(verify_units = TRUE)
stopifnot(nrow(d) == 2817L, sum(d$distance == 0) == 6L)
aggregate(group ~ dataset + series, d, function(x) length(unique(x)))
plants <- subset(d, dataset != "Brunet2019")
foraging <- subset(d, dataset == "Brunet2019")
```

`dataset` 表示研究，`series` 为拟合单一分布的单位，`group` 为该序列中需整组留出的单元，`distance` 为千米。4 项植物研究合计 2,509 条记录。另有一项蜜蜂觅食研究，建议单列。没有把模拟结果、种子替代物、样带密度、样本平均距离或实验内重复访视展开为独立个体。

| 数据来源 | 条数 | 序列与留出组 | 原始距离范围 |
|---|---:|---|---:|
| Augspurger2016 | 1,309 | 翅果，20 棵母树 | 5.3–45.4 m |
| OConnell2018 | 280 | 3 个种群，分别 12、10、12 棵母树 | 2.84–3,633.02 m |
| DiazMartin2022 | 800 | 棕榈，34 棵母树 | 0–1,442.52 m |
| Mittelman2020 | 120 | 种子，17 个释放点 | 0.9–79 m |
| Brunet2019 | 308 | 3 种蜂，每种 2 个年份 | 0–1,028.27 cm |

## 各研究的记录与限制

**塔上释放实验。** 在 `Data files.zip` 的 `Individual fruits.csv` 中保留 `DistFrmTower` 有记录的 1983 年 *Platypodium elegans* 翅果。年份、母树和果实编号组成唯一键。40 m 高塔释放的实验有固定风况和有限的搜索区。按母树留出只能检验同一次释放条件下新母树果实的预测。未找回的果实距离未知。[原文实验 2](https://doi.org/10.1002/ece3.1905) [数据](https://zenodo.org/records/4997451)

**热带树木花粉传递。** 读取 `PollenDispersal_SeedLevel.csv`，每行一个唯一子代，用 `Mother_Sire_Distance` 表示亲本间距。*Miconia affinis* 在 Alfagia、Camino de Plantaciones、Gamboa 三个种群分别有 93、89、98 条记录，按母树分组。原始列名未写单位。启用 `verify_units` 时，脚本另取共用这些植株的繁殖树坐标表，以局部等距近似计算米制亲本间距，280 条记录与原列的相对差异均小于 1%。坐标表不算新增样本。[原文](https://doi.org/10.1111/btp.12603) [亲本距离](https://zenodo.org/records/4954336) [坐标复核](https://zenodo.org/records/4975053)

**棕榈花粉传递。** 用 `DistanceCalculation.zip` 的 `AssignedFathers.csv` 确定每个 *Oenocarpus bataua* 子代的双亲。核对父本顺序，再将 `data.csv` 的母树坐标按母树 ID 匹配，不能将母树坐标表与子代按行直接拼接。两亲本的 UTM 平面距离以米计。重算的 41 个子代组平均值与原档 `output.csv` 排序后最大绝对误差小于 1e−8 m。保留 5 条零距离，重复采样的母树整组留出。标识中的 2022 为数据及论文网络出版年份，期刊卷期为 2023 年。[原文](https://doi.org/10.1086/721918) [数据](https://zenodo.org/records/5963008)

上述两项花粉研究均以可指派双亲的子代为观察对象。父本可跨母树共享。所量距离是有效花粉传递的两端间距，无法由此确定昆虫实际飞行路径或全部散逸花粉的分布。

**刺豚鼠搬运种子。** 在 2017、2018 两年的线绳追踪表中，以年份、`Pontos` 和 `Semente` 辨识每粒 *Joannesia princeps* 种子。对状态明确为已传播（`Destino == "D"`）的记录按日期排序，保留每粒首次出现该状态时的 `Distancia`，分别为 59、61 粒。原始表中重复同日的两对记录均为未移动状态，未进入此子集。同一地点跨年留在同一折。结果以发现已搬运种子为条件，不估计未移动概率。两次检查之间可能多次搬运，首次观测不保证对应首次搬运。[原文](https://doi.org/10.1111/btp.12788) [数据与状态说明](https://zenodo.org/records/4989560)

**蜜蜂斑块内觅食。** 只用 `NetDistances` 表的非空记录，含 1 个零距离。熊蜂、蜜蜂、切叶蜂分别有 149、69、90 次觅食，`NetDistanceTraveled` 单位为厘米。这里记录每次观察的起止点净位移。无个体 ID，不能排除同一只蜂多次觅食。两年分折检验年份间迁移，不能据此推断出生地扩散或长期迁移。[原文](https://doi.org/10.1371/journal.pone.0212561) [数据](https://zenodo.org/records/4985071)

全部数据均对应一次观察窗口中的距离。把一条记录视为一次事件即可，不应把距离当作年均速度，也不能从这些资料独立验证多年累计位移机制。
