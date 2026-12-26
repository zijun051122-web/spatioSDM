# 四项独立动物扩散距离研究

这四份公开档案共提供 1,042 条可核验的个体距离，包含 71 条零值。按是否公开原始距离、能否解释单位、能否区分个体或明确每行对应一个个体、能否按年分组选择档案。选取过程中没有拟合模型或使用模型成绩。这是便利样本，不能视为对所有物种的随机抽样。

## 复现

在项目根目录运行以下 R 代码。需要 `readxl`。较早版本 R 若没有 `tools::sha256sum`，还需要 `digest`。

```r
source("docs/external-animal/prepare.R")
animals <- prepare_external_animal()
stopifnot(nrow(animals) == 1042L, sum(animals$distance == 0) == 71L)
by(animals, animals$dataset, function(z) {
  stopifnot(!is.unsorted(z$group))
  table(z$group)
})
```

脚本从 Zenodo 的 Dryad 公开镜像下载四份数据，并按 Dryad 登记的 SHA-256 逐文件核对。缓存默认位于 `file.path(dirname(tempdir()), "spatioSDM-animal")`。若已有原文件，可通过 `cache_dir` 指向其所在目录。下载失败或校验不一致时停止。所有数据档案标注为 CC0 1.0，原始档案不随项目分发。

## 分组与时间顺序

每份档案对应一个 `dataset`，按物种学名标记一个拟合单元 `series`。`distance` 的单位是千米。`group` 是四位整数年份，例如 `2008`，在每个物种内按年份从早到晚排列。同一年全部记录分入同一折，同年内部保持原表顺序。不同物种分别切分，不能将同名年份合并为同一调查。缺年不补零。

| dataset | group 原字段和含义 | 有记录的年份（含两端） | 年组数 | 个体数 | 零值 | 均值（km） |
|---|---|---|---:|---:|---:|---:|
| tree_swallow | `year.hy` 出生年 | 2004–2018 | 15 | 193 | 43 | 13.156 |
| tawny_owl | `Year_of_birth` 出生年 | 1979–2016，缺 1981、1984、2010 | 35 | 192 | 0 | 10.463 |
| florida_scrub_jay | `YearBorn` 出生年 | 1980–2014 | 35 | 585 | 28 | 1.608 |
| roe_deer | `Year` GPS 追踪年 | 2005–2017 | 13 | 72 | 0 | 9.606 |

按早晚年份切分检验的是跨出生队列或跨追踪年份的泛化能力。早出生的鸟可能在晚出生的鸟之后才首次繁殖。若要模拟严格的实时预测，训练集还须根据事件观测日期剔除当时尚未确认的距离。按出生年分组可让同窝个体留在同一折，但不同年份可能共享亲本、地点或监测人员，无法保证各折统计独立。

## 距离定义与筛选留痕

- **树燕**（*Tachycineta bicolor*）。读取 `natal_dispersal.csv`，193 个 `idadult` 各出现一次。`distance` 为出生农场到繁殖农场的距离，按配套工作簿字段说明从米换算到千米。43 个零值全部对应同一农场，农场内的移动无法从这一字段分辨。公开表全样本均值为 13.156 km，档案摘要给出 12.7 km，二者存在差异。这里保留完整原表，不据摘要反向删改个体。参见 [Carle-Pruneau 等的数据](https://doi.org/10.5061/dryad.mpg4f4r16)、[镜像与字段说明](https://zenodo.org/records/5655858)和[配套论文](https://doi.org/10.1111/oik.08349)。
- **灰林鸮**（*Strix aluco*）。读取 `local_recruit_data.csv` 的 192 个唯一 `Offspring_ID`。`natal_dispersal` 是出生巢箱到首次繁殖巢箱的直线距离，单位已是千米。档案另含子样本 `local_89.csv`，不重复计入。参见 [Passarotto 等的数据](https://doi.org/10.5061/dryad.9kd51c5jj)、[镜像与字段说明](https://zenodo.org/records/5831920)和[配套论文](https://doi.org/10.1093/beheco/arab149)。
- **佛罗里达灌丛鸦**（*Aphelocoma coerulescens*）。`FLScrubJay_dispersal.xlsx` 的 `Data` 表有 2,173 行半年期记录、607 个 `JayID`。同一只鸟的距离可重复出现。依据 `Metadata` 表，只取 `Disperse = 1` 的事件行，得到 601 个唯一编号，全部满足 `Seq = DispSeq`。6 个个体虽有距离字段却无事件行，另有 16 个事件缺失距离，均不补值。保留 585 个个体的 `DispDist`，从米换算到千米。28 个零值均有继承领地标记。参见 [Suh 等的数据](https://doi.org/10.5061/dryad.stqjq2c0f)、[镜像与工作簿](https://zenodo.org/records/5006615)和[配套论文](https://doi.org/10.1093/beheco/araa007)。
- **欧洲狍**（*Capreolus capreolus*）。`data_dispersal_revised.txt` 提供 146 条幼体记录，无独立个体编号。行数与原文个体数一致，未见完全重复行，无法另按编号验证。按论文方法与数据字典，只在 `Dispersal_yes_no = yes` 的个体中使用 `Dispersal_Distance_km`，即 49 个典型扩散、9 个中止扩散和 14 个渐进扩散个体。距离是扩散前后活动区 GPS 位置几何中心之间的直线距离。其余 74 个留居个体在修订表也有数值，作者没有把这些数值定义为上述扩散距离。2004 年只有留居个体。这里估计的是已判定扩散者的条件分布，不能据此估计扩散概率。参见 [Hewison 的数据](https://doi.org/10.5061/dryad.nvx0k6drh)、[镜像与数据字典](https://zenodo.org/records/4503837)和[原文方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC7944087/)。

三项鸟类研究只涵盖能在调查体系内确认结局的个体。迁出范围、死亡、失访和随访时间不足都可能影响尾部与晚期队列。没有把缺测当做零距离，也没有对未观测个体作删失校正。四组距离分别受空间分辨率、行为判定和观察窗口影响，适合检验对应观测条件下的距离分布，不能直接代替年度扩散速度或物种入侵前沿的推进距离。
