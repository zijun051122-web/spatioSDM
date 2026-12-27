# 如何检验扩散预测能否迁移到新地点

## 同时留出站点与年份

Anselmetto 等在俄勒冈州 184 个站点的繁殖鸟调查中，同时排除测试年和测试站的全部记录。原研究检验模型在同一区域内跨年份的表现，训练时允许使用测试年之后的资料。[Leveraging long-term data to improve biodiversity monitoring with species distribution models，Journal of Applied Ecology，2025](https://doi.org/10.1111/1365-2664.70177)

Koldasbayeva 与 Zaytsev 用植物和鱼类记录比较随机、空间分块和时间前推等验证方法，再用独立的后期记录检验。[Foundation for unbiased cross-validation of spatio-temporal models for Species Distribution Modeling，Ecological Informatics，2025](https://doi.org/10.1016/j.ecoinf.2025.103521) Farchadi 等对长鳍金枪鱼分布的跨期检验还显示，环境越偏离训练条件，预测误差越大。[Data integration improves species distribution forecasts under novel ocean conditions，Ecography，2025](https://doi.org/10.1002/ecog.07997)

**建议分别报告同站复访、新站和整片新区的误差。** 预测新站未来检出时，只用截止年及以前的训练站。测试站及同格记录不能进入适宜度拟合、初始源、年率估计、站点历史或调参。检查测试点到最近训练点的距离和环境差异，避免把近邻插值的结果推广到陌生地区。

## 多个邻近源能提供什么信息

Gillies 等用沙丘植物样方复查定殖，分别考察本地适生面积与 500 米内其他样方的基期平均丰度。[Evidence That Metapopulation Dynamics Maintain a Species' Range Limit，Ecology Letters，2025](https://doi.org/10.1111/ele.70128) Gregory 等对红嘴鸥繁殖斑块分别建模定殖和持续，以高斯距离权重汇总周围各斑块上年的繁殖数量或成功情况。其权重描述邻域影响，未直接追踪扩散个体。[Social cues from neighboring patches influence patch dynamics in a spatially structured population of a colonial bird，Ecology，2026](https://doi.org/10.1002/ecy.70349)

**建议固定环境和训练站，比较无空间项、最近阳性源与多源加权。** 若只有检出记录，可用邻域加权阳性数除以同一邻域全部受访站的权重和，减轻站点密度差异的影响。单列邻近观测稀少的站点。只有一个邻站时权重会抵消，须另查绝对距离的影响。该比例仍受漏检影响，不能当作个体迁入概率。若新站没有基期调查，只能验证后期检出，无法判定是否新增定殖。

## 等面积与等调查投入分别比较

Fajardo 等在等面积网格和共同覆盖目标下比较三种保护方案，提供了固定面积比较空间排序的例子，未检验扩散模型。[Social implications of the 30×30 global conservation target，Nature Communications，2026](https://doi.org/10.1038/s41467-026-71860-8) Newman 等将调查总预算分解为建站和每站调查投入，说明相同站数可以对应不同成本和检出机会。[An analytical solution for optimising multi-species detection surveys，Ecological Modelling，2025](https://doi.org/10.1016/j.ecolmodel.2025.111169)

**建议预先固定预算和可选范围。** 地图按实际地表面积累加，等距投影下的等格数不能保证等面积。站点排序则在共同受访集合内选前 *K* 站，报告覆盖的阳性站比例。若边界有 *m* 站并列而名额只剩 *r* 个，每个并列站按 *r/m* 计入期望命中数。缺少成本资料时只称等站数比较。另报全部测试站的概率误差，避免仅凭排名判断概率校准。
