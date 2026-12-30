# 方法依据、软件版本与数据署名

[研究报告](README.md) · [复现说明](reproduce.md) · [数据项目表](tables/biotime-sources.csv)

## 四个参照软件

| 文献与软件 | 这次具体吸收的做法 | 仍然存在的差距 |
|---|---|---|
| Lischke 等，2026，*Ecography*，[TreeMig framework ver. 1.0](https://doi.org/10.1002/ecog.08172) · [官方框架](https://treemig.wsl.ch/en/treemig-framework/) | 繁殖体释放、输入、休眠、萌发、建立、幼体成熟和成体留存分别推进。不同物种可用不同图 | 我们只有幼体和成体两级。没有拟合林分高度级、林下光照、物候、干扰管理及区域树种参数库，树木演替情景仍应使用专门模型 |
| Plex Sulá 等，2026，*Methods in Ecology and Evolution*，[geohabnet](https://doi.org/10.1111/2041-210X.70377) · [CRAN](https://cran.r-project.org/package=geohabnet) | 支持显式有向边、通透性、有效来源数、孤立点诊断及指数和幂律图。增加守恒迁移供群落模型调用 | 未替代其完整网络指标、可视化和全球栅格处理。官方网络只给连通性，必须指定如何转换成检出预测 |
| da Cunha Godoy 等，2026，[drmr 软件预印本](https://doi.org/10.32942/X2VT0N) · [官方文档](https://pinskylab.github.io/drmr/) | 加入密度制约输出、局地留存、扩散输入和重复观测。个体复测可单独估计各时间间隔的退出与补充 | 有限网格滤波和代入式强度模型无法替代完整的层次参数后验。没有从单访资料联合识别年龄、繁殖、移动和检出过程 |
| Markowska 等，2026，[mrangr 软件预印本](https://doi.org/10.32942/X2FQ0W) · [官方文档](https://popecol.github.io/mrangr/) | 支持非负竞争矩阵、密度制约招募与可控的漏检、缺访模拟。用双物种情景隔离竞争的作用 | 当前为期望场投影，缺少完整随机群落过程、复杂相互作用与多种野外采样方案。未从野外数据估计种间作用系数 |

两篇软件预印本引用的是 EcoEvoRxiv 版本。软件版本号、上线日期、文章发表是三种不同信息。TreeMig 的论文框架版本、R 接口版本和可执行程序版本也不可互换。

以下 2026 年研究进一步影响了验证方式。

- Fredston 等在西北大西洋夏鲆的历史回报试验中，将动态范围模型和统计分布模型、持续基线放在同一预测任务上比较。这里保留原地延续、历史收缩和完整过程三种对照，并把数量与检出误差拆开。[The American Naturalist](https://doi.org/10.1086/743270)
- Shepta 等用多尺度复访模型把不完全检出与跨期占据分开。这里区分真缺访、已访问零检出与正检出，只对同一时间步内的复访使用封闭状态假设。我们没有实现论文完整的三级层次模型。[Methods in Ecology and Evolution](https://doi.org/10.1111/2041-210X.70232)
- Feng 等在 74 个树种的长期调查中考察了招募对海拔分布变化的作用。这里分开核对原有记录留存和新增记录，避免把总数相近当成两个机制都准确。不同地区、物种或尺度的招募作用不能从该文直接外推。[Forest Ecology and Management](https://doi.org/10.1016/j.foreco.2026.123887)
- Schubert 等比较了哥斯达黎加恢复林中幼苗与幼树的空间异质性，发现某些处理下没有补充的样方较常见。我们据此单独检验相同期望补充量下的成批进入，几何批量是假设，文献没有为 FIA 估计该分布。[Applied Vegetation Science](https://doi.org/10.1111/avsc.70058)

## 真实调查与模拟输入

数据读取和变换见[档案](archive.R)、[独立监测计划](panels.R)、[林地](forests.R)、[FIA](fia.py)、[瑞士植物记录](records.py)。仅发布研究或任务层面的计分结果、来源及代码。各源数据、软件和二进制文件保留各自条款，本仓库的 MIT 许可只适用于自行编写的软件。

### 多项目主档案

采用 Dornelas 等的 [BioTIME 2.0 论文](https://doi.org/10.1111/geb.70003)及 [2025 年 4 月 15 日固定归档](https://doi.org/10.5281/zenodo.15222193)。按同一坐标和年份汇总正丰度记录并生成检出清单。原始汇编项目、数据提供方、各项目授权和引用编号见[逐项署名](tables/biotime-sources.csv)，从 59 个候选项目提取引用，按档案引用编号去重后保留 [76 条文献记录](tables/biotime.bib)。档案未提供独立 BibTeX 条目的 6 项按元数据署名，438 为 Andrew Hoey，678 为 Peter R. Long，595 为 National Park Data Portal，640 为 Dan Exton，679 与 681 为 Kathy Slater。候选表也列出未达标的调查。596 与 597 为 UK Environmental Change Network 的蝴蝶和蛾类调查。Contains public sector information licensed under the [Open Government Licence v3.0](https://www.nationalarchives.gov.uk/doc/open-government-licence/version/3/). 755 的数据另见 [Mushet 等的 USGS 数据集](https://doi.org/10.5066/P9G8TM2S)。本地必须从提供方取得原始数据，引用结果时请一并引用所使用的原调查。

### 繁殖鸟与重复访问

- 美国 National Ecological Observatory Network，繁殖鸟固定点计数 [RELEASE-2026](https://doi.org/10.48443/v6hs-mx57)，使用 [neonDivData 的 data_bird](https://daijiang.github.io/neonDivData/reference/data_bird.html) 和[固定提交](https://github.com/daijiang/neonDivData/tree/482ee8edf04d0fe9bcf91facca23062775b706e8)。只用每年的首轮、排除附带观察。九点和单点方案各自汇总，单站内部保持协议一致。使用了 2016 至 2024 年记录。
- [AHMbook](https://cran.r-project.org/package=AHMbook) 0.2.12，Kéry 与 Royle。SwissTits 来自 Swiss Ornithological Institute 的 MHB 项目，2004 至 2013 年。EurasianLynx 来自 Foundation KORA 的 SCALP 和 Progetto Lince Italia，1994 至 2016 年，只用确认等级记录。FrenchPeregrines 来自 Groupe Pèlerin Jura 的 René-Jean Monneret、René Ruffinoni 及同事，1964 至 2016 年。使用包内提供的站点条件或分区，不反推匿名地理坐标。
- Moor、Bühler、Bergamini、Vorburger、Holderegger、Schmidt、Egger，2021，[瑞士阿尔高州两栖动物与池塘资料](https://doi.org/10.16904/envidat.270)。使用 1999 至 2019 年可访问池塘，12 种。按区域整块遮蔽，拒绝把未建成或不可调查的池塘记成未检出。

### 森林复测

- 马来西亚沙巴 SAFE，Svátek 等的[树木普查](https://doi.org/10.5281/zenodo.14882506)和 Orme 等的[地点名录](https://doi.org/10.5281/zenodo.3906082)，CC BY 4.0。2011 至 2019 年主年度实测列，按统一直径下限过滤。
- 英国 EIDC，Kirby 等的[1971 与 2000 年代初调查](https://doi.org/10.5285/4d93f9ac-68e3-49cf-8a41-4d02a7ead81a)和 Smart 等的[2020 至 2022 年阔叶林调查](https://doi.org/10.5285/42c203c8-44de-40e2-a694-b1e8cbd4c8e1)。Contains public sector information licensed under the [Open Government Licence v3.0](https://www.nationalarchives.gov.uk/doc/open-government-licence/version/3/). 按每处八个共同样方计算检出样方数。
- 美国 Smithsonian Conservation Biology Institute 与 ForestGEO，[前三轮团队数据及使用说明](https://github.com/SCBI-ForestGEO/SCBI-ForestGEO-Data/tree/9c6437afed3da292741840ab5ce327a4b54eff98/tree_main_census)，[Bourg 等 2013 年方法](https://doi.org/10.1890/13-0010.1)，2008、2013、2018 年。第四轮为 Valentine Herrmann、Iris Kennedy、Kristina Anderson-Teixeira、Krystal Bagnaschi、Rachel Hoffman、Erin MacMonigle、Caroline Troy、Jessica Shue、Christopher Pate、Lukas Magee、David Mitre、William McShea，2024，[SCBI-ForestGEO 2023 普查数据](https://doi.org/10.5281/zenodo.11192302)，[固定文件](https://github.com/SCBI-ForestGEO/2023census/tree/705d5b63b2aeafd48f82b412a755492b39366053)。用活树干汇总，前三轮匹配树干编号，第四轮只用总数。**正式发表前**请按项目组的数据使用说明填写[使用登记表](http://ctfs.si.edu/datarequest/index.php/request/form/9)并确认主数据库修订。此次未替作者提交表格。
- 美国林务局 [FIA DataMart](https://research.fs.usda.gov/products/dataandtools/fia-datamart) 2026 年 12 月快照，[用户手册 9.4](https://research.fs.usda.gov/sites/default/files/2025-08/wo-v9-4_Aug2025_UG_FIADB_database_description_NFI.pdf) 第 1、2、3 章。[75 个文件的 SHA-256](fia-sha256.csv)固定 37 州 PLOT、TREE 和 REF_SPECIES。官方在线文件会更新，代码区分复算与新快照重做。分析不代表林务局的全州资源量估计。均为公开号和抽样记录，不提供任何原始位置。

### 苏黎世的机制情景与真实报告

- 使用 [EnviDat.531](https://doi.org/10.16904/envidat.531) 提供的苏黎世地理、用地及气候输入和 TreePars 树种参数。[TreeMig v1 框架归档](https://doi.org/10.16904/envidat.753)用于版本识别，实际运行环境另见[复现说明](reproduce.md)。模拟株数、种子和生物量只是输入，未充当真实标签。
- Swiss National Biodiversity Data and Information Centres – InfoSpecies / Info Flora，[瑞士维管植物国家数据库](https://doi.org/10.15468/7jffp3) [v1.31](https://ipt.gbif.ch/resource?r=infoflora-trac&v=1.31)，CC BY 4.0。使用 1996 至 2025 年记录。目标树木按公开的 5 千米网格处理，其他植物用于界定有记录的格期。末两个五年段调查量变化较大，结果只描述记录概率。

## 流程署名

统计分析流程参考 Kassis T, Agarwal V, He Y, Patel D, Brueckner AM (2026). *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents*. [arXiv:2609.00065](https://doi.org/10.48550/arXiv.2609.00065)。该项用于记录研究流程，生态学判断和数据来源见上文。
