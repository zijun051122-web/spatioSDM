# 两项按实际迁居终点年整理的鸟类实测数据

从项目根目录运行以下代码即可复算。首次运行从 Zenodo 下载两个数据表至本机临时目录下的 `spatioSDM-cohort-extra`，核对仓库发布的 MD5。使用 R 自带函数，不执行下载包中的分析代码。

```r
source("docs/cohort-extra/prepare.R", encoding = "UTF-8")
d <- prepare_cohort_extra()
with(d, table(dataset, year))
```

输出仅含 `dataset`、`series`、`group`、`year`、`distance`。距离由米换成千米，年份来自第二次筑巢年或定居日期。没有坐标、原始环号或巢号。两项合计 180 个不同个体，每个个体仅出现一次。两份数据均以 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 发布，引用时请保留各自作者、来源和下列加工说明。

| 项目 | 终点年份 | 个体 | 组 | 零值 | 距离中位数，km |
|---|---|---:|---:|---:|---:|
| `baltic_dunlin` | 2003–2017、2019–2023 | 91 | 20 | 3 | 0.0951 |
| `little_owl` | 2009–2012 | 89 | 44 | 0 | 7.603 |

## 波罗的海黑腹滨鹬的繁殖巢址变化

[数据与变量说明](https://doi.org/10.5281/zenodo.18769181)由 Jelena Belojevic 发布。论文作者为 Jelena Belojević、Lisa Kreye、Florian Braig、Mikko Oranen、Clemens Küpper、Kari Koivula 和 Veli-Matti Pakanen。研究对象为 *Calidris alpina schinzii*，原研究测量连续繁殖年份巢与巢之间的距离。[Animal Conservation 论文](https://doi.org/10.1111/acv.70104)

`dispersal_between_final.csv` 的 MD5 为 `2b9e0b896e5c63a4faea72f4e37c5c32`。依据同档案的 `metadata_breeding_dispersal.xlsx` 区分巢和幼鸟群。423 行中 187 行为雌鸟。为避免同一伴侣对的迁居被重复计数，仅用雌鸟。排除终点仅见幼鸟群的 2 行和环号未匹配两年母鸟身份的 1 行。其余 184 行全部间隔一年，每只取最早合格年份对，保留 91 只，起点巢号和终点巢号各自无重复。`distance.nests` 为上年度末巢至本年度首巢的距离。按 `year2` 分组和划分年份，保留 3 个报告为零的值。

该样本限于能在连续年份找到巢位的雌鸟。远距离迁居后未重遇的个体并未观测到，原表也未公开精确巢址。按前 2/3 个观测年份训练时，2015 年为最后训练年，训练 68 条、后期 23 条。固定按组号字节序奇偶分割为 37 条和 54 条。同一繁殖地及相邻世代间仍可能相关。

## 纵纹腹小鸮的离巢定居

[Zenodo 补充数据](https://doi.org/10.5281/zenodo.4034531)的作者为 Julien Fattebert、Marco Perrig、Beat Naef-Daenzer 和 Martin U. Grüebler。Zenodo 作者元数据将 Perrig 拼作 Perric，合并作者簇时宜按论文和原 CSV 署名统一。研究包含寄养和补饲处理，跟踪 *Athene noctua* 幼鸟从育雏巢箱到定居地的迁移。[原论文及方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC6742985/)

`2019_Fattebert_Experimentally_disentangling_intrinsic_extrinsic_drivers_natal_dispersal_Data1.csv` 的 MD5 为 `2c88d7ffbfc8f4a2c362179ba99bc9a5`。160 只幼鸟中，89 只有 `transfer=completed`、定居日 `datesettle` 和净位移 `net_dist`，其余 71 只未提供完整迁居终点，未补成零。89 个报告值与育雏巢箱和定居坐标复算的欧氏距离相差均不超过 0.5 米。27 只经历寄养，故起点取实际育雏巢箱，不推断为遗传亲本巢。

按作者报告的定居日提取年份，2009–2012 年依次为 5、31、49、4 只。5 只在孵化后的下一历年定居。孵化日加报告日龄有 20 只与定居日相差 1–4 天，但所有个体的年份一致。利用全部 160 个体的原巢和寄养巢家庭编号构成无向连通分量，避免同巢、寄养关系在固定分割中跨组。89 条入组记录有 44 个家庭组，固定奇偶分割为 42 条和 47 条。

按前 2/3 个观测年训练时，2010 年为最后训练年，训练 36 条、后期 53 条。4 个家庭有跨年记录，其中 1 个家庭跨过该训练截点。个体没有重复，家庭内部仍可能相关。两项研究的纳入和整理未使用预测分数。
