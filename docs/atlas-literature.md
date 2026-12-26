# 多物种跨期预测的依据与功能边界

**需要分别验证距离分布、后期分布和分布变化。** 欧洲鸟类环志研究在处理迁徙与报告偏差后，发现长距离扩散普遍存在，支持把不同尾部形状纳入候选集。[Standardised empirical dispersal kernels emphasise the pervasiveness of long-distance dispersal in European birds，Journal of Animal Ecology，2023](https://doi.org/10.1111/1365-2656.13838)

即使气候模型预测对了分布移动方向，观测到的移动速度也可能更快。进一步限制可达性会有低估扩张的风险，因此保留无扩散约束对照。[Species range shifts often speed ahead of their modeled climatic niches，PNAS，2026](https://doi.org/10.1073/pnas.2515903123) 瑞典植物的跨期验证发现，持续出现比定殖和局地消失更容易预测。因此在同站复访中，除了总体误差，还需按基期检出状态拆分，分别检查新增与消失。[Underprediction of extirpation and colonisation following climate and land-use change using species distribution models，Diversity and Distributions，2024](https://doi.org/10.1111/ddi.13834)

背景点也会改变适宜度。环境分层与调查努力加权分别针对环境覆盖不均和观测机会不均，需在独立数据上检验。[How sensitive are species distribution models to different background point selection strategies? A test with species at various equilibrium levels，Ecological Modelling，2024](https://doi.org/10.1016/j.ecolmodel.2024.110754) [Species-observer link and kernel density estimation of background points allow for sampling bias correction in bird species distribution models，Ecography，2025](https://doi.org/10.1002/ecog.08202)

## 对照官方实现

以 [megaSDM 2.0.0 固定源码](https://github.com/brshipley/megaSDM/tree/ff0bf9a9c5a807b391e5492f551a98c8df6828aa) 为准。本地参考包的 `DESCRIPTION` 和全部 `R/*.R` 与该提交在统一换行符后逐字节一致。原始框架见 [megaSDM: integrating dispersal and time-step analyses into species distribution models，Ecography，2022](https://doi.org/10.1111/ecog.05450)。

| 环节 | megaSDM 2.0.0 | spatioSDM 已实现 | 差异与限制 |
|---|---|---|---|
| 背景点 | `BackgroundBuffers` 可估算半径、限制陆海域。`BackgroundPoints` 支持随机、Varela 分箱和可选主成分分析。 | [sample_background](../R/background.R) 按块无放回抽样，可选环境分层、随机补足、调查努力权重和可达域。 | 官方把缓冲区样本与全域样本混合。本包分别指定区内外配额，环境分层使用原变量。半径、陆海掩膜和努力面由调用者提供。 |
| 多物种投影 | `MaxEntModel` 调用 Java MaxEnt，`MaxEntProj` 支持重复拟合结果的筛选与汇总。 | [run_sdm_batch](../R/batch.R) 按物种并行，每个物种拟合一次，跨情景复用同一环境输入的预测，可写出栅格和失败清单。 | 批处理要求预先对齐环境栅格，不自动执行重复模型筛选。即使特征与正则一致，`maxnet` 和 Java 的输出尺度也可能不同。 |
| 时间推进 | [dispersalRate](https://github.com/brshipley/megaSDM/blob/ff0bf9a9c5a807b391e5492f551a98c8df6828aa/R/dispersalRate.R) 将独立年度指数增量相加，多年为 Gamma 分布。 | 传 `rate_km` 沿用年度增量假设。传 `distances` 则由 [select_dispersal_kernel](../R/select_kernel.R) 比较指数、Gamma、对数正态、`pivot` 与 `local`。 | 自动选择中的指数指窗口正距离服从指数分布，可另含零点质量。多年与年度独立卷积的形状不同。 |
| 变化与丰富度 | 后续距离由上期二值图更新，但增减和重叠统计对照基期。`createRichnessMaps` 可按类群汇总。 | [dispersal_series](../R/dispersal.R) 用相邻期计算增减和重叠，`CellChange` 对照基期。批处理中全体物种成功后才叠加丰富度。 | 直接比较同名统计列可能混用参照期。跨包应从各期地图相对同一基期重算，按类群汇总需另行指定物种集合。 |

## 怎样判断扩散核的贡献

选核按训练档案留组或按年向前验证。提供年份和站号时默认排除验证站的历史记录。各候选共用训练集估计的窗口均值，以该均值归一化连续分级概率评分（CRPS），再对验证折等权平均。默认按配对标准误和预设次序选择，可用折不足时退回窗口指数。该规则用于选型，不能替代独立后期检验。

[跨期方案](atlas-design.md)在基期冻结拟合，后续使用上期预测源。主情景保持基期环境不变，使用后期实测气温的情景仅作历史回放。双方都用基期未检出站作背景，因而这项比较不检验自动背景抽样。要单独判断扩散核的贡献，需固定适宜度、初始源、年均尺度及二值门限再替换扩散核。

[训练资料](atlas-input.R)取相邻年度中从未检出转为检出的站点，计算到上年最近检出格的正距离。漏检、站距与环境变化都能影响这项表观位移，不能由此推断个体年行程。连续可侵入适宜度也不直接等同于校准后的占据概率。
