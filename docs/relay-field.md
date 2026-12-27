# 奥地利跨年监测站点面板

## 数据来源

Bakran-Lebl 等于 2026 年通过奥地利健康与食品安全局（AGES）发布了 *National monitoring of alien mosquito species in Austria*。每年一份 Darwin Core 归档，分别为 [2020](https://doi.org/10.15468/5jsn9v)、[2021](https://doi.org/10.15468/pz78jp)、[2022](https://doi.org/10.15468/sgjwen)、[2023](https://doi.org/10.15468/xfqey7)、[2024](https://doi.org/10.15468/gcqphf) 和 [2025](https://doi.org/10.15468/xnzzav)。原始资料采用 [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) 许可。下述筛选及聚合由本项目完成，使用数据时请引用对应年度的来源并遵守其非商业使用条件。

在仓库根目录运行以下代码。[读取脚本](relay-field.R) 从 AGES 下载年度归档，逐个校验 MD5，保存在 `root/data`。归档内容若有变化，脚本会停止。原始表不随包分发。

```r
source("docs/relay-field.R")
root <- "../full_runs/spatio-relay"
d <- relay_field(root)
table(d$year, d$species)
```

## 检出定义

取有明确种级记录、2023 年训练基期至少有 30 个原始站点检出的三个物种，即 *Aedes albopictus*、*Aedes geniculatus*、*Aedes japonicus*。第四种 *Aedes koreicus* 在该基期只在两个站点检出。物种键按项目约定去掉科学名中的空格，项目键为 `Austria`。选种、站点筛选和分辨率均未使用后期模型分数。

- 站点为归档中的 `locationID`，另以 `eventID` 区分各次记录。原始 855 个站号各自只有一对经纬度，跨年未发现站号换址。不同站号可以落在同一坐标附近。坐标单位为十进制度，来源报告的不确定性为 25 m。文件未给出 `geodeticDatum`，故按 [GBIF 的默认处理](https://techdocs.gbif.org/en/data-publishing/data-quality-recommendations) 假定 WGS84。
- 仅保留 `eventRemarks` 为 `trap status: ok` 的直接观测。脚本检查同一事件同一物种只有一行，且 `occurrenceStatus` 与计数是否为零相符。只鉴定到属、物种缺行和未复访均不填零。
- 每个站年对三个物种分别要求至少 5 次有效记录。此下限是本次分析的采样努力筛选条件。每种只要有一次 `present` 即记为 1，全部为 `absent` 才记为 0。不同物种的有效观测日期不一定相同。年度结果反映卵的检出，仍可能受观测次数、鉴定方法与站点更替影响。

## 可用样本与限制

共保留 817 个站点、1,838 个站年和 5,514 个站年物种组合。表中复访匹配要求同一站号。后期只列监测覆盖，未用检出标签计算模型成绩。

| 年度 | 合格站点 | 与 2023 年同站 |
|---|---:|---:|
| 2020 | 228 | 64 |
| 2021 | 313 | 100 |
| 2022 | 355 | 215 |
| 2023 | 318 | 318 |
| 2024 | 331 | 254 |
| 2025 | 293 | 195 |

按 [跨期比较代码](atlas-input.R) 以 2023 年为基期，设 2 km 网格，每格按站号保留一个基期站。施加环境缺测掩膜后，基期 64 站，2024 和 2025 年分别复访 51 和 40 站。三种按上述顺序各有 17、20 和 47 个基期检出站，训练期可计算的新增检出距离分别仅 3、8 和 7 个。训练历史不足以稳定比较核形状，应同时报告选核程序是否回退至指数核。

相邻站点聚集，不能把检出记录总数当作独立空间重复。网格大小也不代表气候数据的原始分辨率。新增检出距离混合了漏检、历史分布不完整和站点间距等因素，不能直接解释成个体移动距离或自然扩散速度。
