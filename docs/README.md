# 研究结果与复现

[中文首页](../README.md) · [English overview](README.en.md) · [数据与实操](workflows.md) · [函数索引](functions.md)

这里按研究问题整理 spatioSDM 的实测比较、数学推导与历史实验。初次使用软件请从[可运行示例](examples)开始。想判断某个数字能否用于自己的研究，请先看该实验的预测目标、留出方式和参照方法。

## 从真实数据开始

[落基山两种陆鸟](field/README.md)演示如何只用西部的训练记录，预测东部两个后续年份的检出。该项目是下文跨区域实验的一部分。你可以用[网格示例](examples/rockies.R)重跑预测，查看[15 个项目的全部得分](field/paired-projects.csv)，或用[官方 biomod2](field/biomod.R)拟合一个新的环境集成模型，再把集成图交给 spatioSDM。图表、原始项目署名和复算入口见[案例档案](field/README.md#复算文件与数据署名)。

## 定殖、持续占据与种群数量

**0.2.0 的主要问题是到达之后会发生什么。** 同一片区域的下一期记录，可能来自新定殖、原种群延续，也可能因调查次数变化而改变。我们分别检验了检出概率、寻找新地点的效率和种群数量。

| 想了解的内容 | 入口 |
|---|---|
| 38 个项目的主结果、失败情形及与 drmr、mrangr、geohabnet、TreeMig 的比较 | [实测报告](colonisation/README.md) · [离线图表](colonisation/report.html) |
| 各研究的原站和留出区得分，哪些项目拉动了平均值 | [分项目结果](colonisation/tables/by-project.csv) · [配对比较](colonisation/tables/paired.csv) |
| 状态更新的推导，有限研究数和簇内相关下的推断范围 | [数学推导](colonisation/proof.md) |
| 运行环境、数据来源、许可和复算次序 | [复算指南](colonisation/reproduce.md) · [论文与数据署名](colonisation/sources.md) |
| 如何把方法用在自己的调查记录上 | [复访与普查教程](../vignettes/patch-dynamics.Rmd) · [数量预测示例](workflows.md#从普查到数量预测) |

GitHub 上可以直接阅读 Markdown 报告和 CSV 表格。交互图表是 HTML 文件。可[下载仓库压缩包](https://github.com/zijun051122-web/spatioSDM/archive/refs/heads/main.zip)，解压后用浏览器打开 `docs/colonisation/report.html` 或下表中的相应文件。复现实验时请另行记录所用的提交编号，在对应版本下按各自的复算说明操作。

## 跨年与跨区域的分布预测

三个实验依次考察多物种批量投影、原站复访、未调查区域外推。对照时要看双方拿到的历史调查、环境图层和初始扩散源是否相同。

| 研究问题 | 结果和计算 | 设计与证据 |
|---|---|---|
| 未来年份和整片区域一起留出后，能预测多少新增检出？ | [32 项比较](front-study.md) · [图表](front-report.html) · [复算](front-run.R) | [设计](front-design.md) · [推导](front-proof.md) · [文献](front-literature.md) · [旧指标](front-legacy.md) |
| 用连续更新的来源预测原站下一期和再下一期，表现如何？ | [17 项比较](relay-study.md) · [图表](relay-report.html) · [复算](relay-run.R) | [设计](relay-design.md) · [推导](relay-proof.md) · [文献](relay-literature.md) · [旧误差](relay-legacy.md) |
| 共享环境情景时，与官方 megaSDM 的预测和耗时有何差别？ | [批量比较](atlas-study.md) · [图表](atlas-report.html) · [复算](atlas-run.R) | [设计](atlas-design.md) · [推导](atlas-proof.md) · [功能与文献](atlas-literature.md) · [建模脚本](atlas-model.R) |

进一步核对时可按以下路径查找。

- **跨区调查**　[原始站号复核](front-stations.md) · [BioTIME 新站](front-biotime.md) · [新增鸟类项目](front-extra.md)
- **同站复访**　[BioTIME 2.0](relay-biotime.md) · [欧洲鸟类](relay-europe.md) · [奥地利站点](relay-field.md) · [美国 BBS](relay-bbs.md) · [年度卷积差异](relay-parity.md)
- **批量投影**　[自动选核的历史验证](atlas-selector.md) · [官方软件调用](atlas-official.R) · [耗时测试](atlas-speed.R)

## 扩散距离的直接验证

这些研究用位移距离检验扩散核。阅读时先确认观测窗口、零位移、分组和年份，再看与相同均值或相同时间尺度的参照分布相比，距离评分是否改善。单一距离分数无法说明模型在未调查地点的检出表现。

| 从什么问题开始 | 实测与图表 | 推导、诊断与计算 |
|---|---|---|
| 同均值时，简单指数核还有多少改进空间？ | [四个研究站](pivot-study.md) · [图表](pivot-report.html) | [方案](pivot-design.md) · [推导](pivot-proof.md) · [复算](pivot-run.R) |
| 同时换到新年份和未见过的来源组会怎样？ | [稳定核](transferable-study.md) · [图表](transferable-report.html) | [方案](transferable-design.md) · [推导](transferable-proof.md) · [复算](transferable-run.R) |
| 中段局部平滑能否改善预测？ | [中段平滑](shoulder-study.md) · [图表](shoulder-report.html) | [方案](shoulder-design.md) · [推导](shoulder-proof.md) · [失分分析](shoulder-gap.md) · [复算](shoulder-run.R) |
| 多个距离区间联合校准后，保留研究等权的结果如何？ | [区间校准](cohort-study.md) · [图表](cohort-report.html) | [方案](cohort-design.md) · [推导](cohort-proof.md) · [失分分析](cohort-gap.md) · [数值复核](cohort-check.md) · [复算](cohort-run.R) |
| 按整组或整年估计形状是否更稳定？ | [谱核与峰值核](block-study.md) · [图表](block-report.html) | [方案](block-design.md) · [推导](block-proof.md) · [失分分析](block-gap.md) · [数值复核](block-check.md) |
| 在概率尺度校准后，平均风险有何变化？ | [概率校准](risk-study.md) · [图表](risk-report.html) | [方案](risk-design.md) · [推导](risk-proof.md) · [失分分析](risk-gap.md) · [独立复核](risk-review.md) |
| 局部带宽和观测范围如何影响比较？ | [变带宽核](population-study.md) · [图表](population-report.html) | [方案](population-design.md) · [推导](population-proof.md) · [整组留出](population-test.md) · [失分分析](population-gap.md) · [Portal 重捕](population-portal-test.md) |
| 小样本下向 Gamma 分布收缩是否有利？ | [跨期检验](transfer-study.md) · [图表](transfer-report.html) | [方案](transfer-design.md) · [推导](transfer-proof.md) · [失分分析](transfer-gap.md) · [截止年](transfer-availability.md) · [英国案例](transfer-uk.md) |
| 保留零位移后，能否改善相对 Gamma 和对数正态的表现？ | [自适应核](adaptive-study.md) · [图表](adaptive-report.html) | [方案](adaptive-design.md) · [推导](adaptive-proof.md) · [差距分析](shape-gap.md) · [稳健性](adaptive-robust.md) · [英国案例](adaptive-uk.md) |
| 固定均值后，核形状本身能改变多少？ | [同均值对照](kernel-study.md) · [图表](kernel-report.html) | [方案](kernel-study-design.md) · [推导](kernel-proof.md) · [英国案例](kernel-uk.md) · [数值检验](kernel-verify.R) |

## 到达时间与首次检出

- [临界年扩散率的推导与示例](../vignettes/dispersal-frontier.Rmd)介绍达到目标网格需要多快的扩散速度。参见[适用范围](validation.md)和[数值复核](verify-frontier.R)。
- [首次检出模型](arrival-validation.md)关注监测开始后多久出现记录。可继续查看[交互图表](arrival-report.html)、[实验设计](arrival-design.md)、[理论推导](arrival-theory.md)和[数值复核](verify-arrival.R)。
- 英国蛾类案例包括[空间留出检验](moth-hindcast.md)、[误差分解](moth-error-audit.md)及[早期改进来源](arrival-gap.md)。瑞典鸣螽的[独立检验](independent-check.md)比较了早期与后期记录的距离分布。

## 方法从哪里来

[Shipley 等（2022）](https://doi.org/10.1111/ecog.05450)将扩散限制与逐期物种分布投影结合。[Engler、Hordijk 和 Guisan（2012）](https://doi.org/10.1111/j.1600-0587.2012.07608.x)在 MigClim 中考虑了定殖年龄对繁殖体产出的影响，首页示例用简化的成熟等待期演示这一机制。[Bullock 等（2017）](https://doi.org/10.1111/1365-2745.12666)比较了多种植物的种子扩散核。把这类距离数据用于分布预测前，还需区分一粒种子的位移和一个种群每年向外推进的距离。

## 怎样引用这些结果

不同轮次有时复用同一批历史数据，或采用不同的分组与评分方式。**请勿把各报告的样本数相加。** 引用改善幅度时同时写明参照模型、预测期、目标、区域和研究权重。数学推导中的保证取决于相应假设，跨项目平均分的改善也可能伴随部分项目退步。

软件引用可通过 `citation("spatioSDM")` 或 [CITATION.cff](../CITATION.cff) 获取。数据、原始研究和外部包请按各报告中列出的来源另行引用。[更新记录](../NEWS.md)说明版本变化，[开发说明](../DEVELOPMENT.md)介绍测试流程，[早期设计](../DESIGN.md)保留历史设计背景。
