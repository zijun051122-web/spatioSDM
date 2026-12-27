# 同站跨期预测怎样检验扩散假设

**先分清持续出现与新增检出。** Shepta 等在分层重复调查中分别估计持续占据、定殖与检出，并通过模拟考察罕见状态转移带来的估计困难。[A dynamic multi-scale occupancy model to estimate trends in habitat use in spatially and temporally complex systems，Methods in Ecology and Evolution，2026](https://doi.org/10.1111/2041-210X.70232)

在每年只有一次调查的站点，可按基期是否检出分组，分别报告复访数、转变数和概率误差。较少的新增记录可能被大量稳定站点掩盖。若缺少独立检出率信息，基期漏检也会造成表观新增，此时只能解释为检出状态变化。多年度间隔的两端都检出，也不能证明中间持续占据。

**分开检验环境、时间惯性和空间传播。** Solà 等用两期繁殖鸟类图集，分别比较局地生境、邻域连通性及两者共同解释定殖与消失的能力。[Evaluating the influence of neighborhood connectivity and habitat effects in dynamic occupancy species distribution models，Ecography，2024](https://doi.org/10.1111/ecog.06985) Olsson 等在淡水生态预报中同时使用季节基线与延续最近观测的朴素对照，并按预测时长比较。[What can we learn from 100,000 freshwater forecasts? A synthesis from the NEON Ecological Forecasting Challenge，Ecological Applications，2025](https://doi.org/10.1002/eap.70004)

据此可先比较沿用基期状态、仅用环境和加入空间传播的预测，再固定环境、初始源、筛选门槛与距离尺度，单独替换指数核。若改善只来自基期已检出站，就不足以证明对新增检出的预测更好。

**验证范围要与用途一致。** Wilson 等用南大洋追踪数据分别检验跨时间和跨空间预测。[Temporal and spatial transferability in telemetry-based dynamic species distribution models: The effects of algorithms and pseudo-absence techniques，Ecological Modelling，2026](https://doi.org/10.1016/j.ecolmodel.2026.111702) 同站未来预测宜在截止年冻结模型和调参规则，按预测年距报告误差。外推到新站还需整站或整片区域留出。使用后期实测环境得到的是历史回放。

**另行检验机制。** Song 与 Levine 从生态模型推出可由时间序列检验的协方差必要条件。[Rigorous validation of ecological models against empirical time series，Nature Ecology & Evolution，2025](https://doi.org/10.1038/s41559-025-02864-8) 将这种思路用于扩散时，需要从具体传播与观测假设重新推导可检验条件。站点预测误差下降本身无法确定个体扩散核的真实形状。
