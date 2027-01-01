# 按任务查找函数

[项目首页](../README.md) · [数据格式与示例](workflows.md) · [研究结果与复现](README.md)

spatioSDM 0.2.0 公开了 74 个函数和 5 个 `predict()` 方法。点击函数名可查看帮助页源文件。在 R 中加载包后输入 `?fit_sdm` 这类命令，即可阅读排版后的参数、返回值和示例。

[准备数据](#准备数据) · [拟合环境模型](#拟合环境模型) · [评估和解释](#评估和解释) · [逐年投影与批量运行](#逐年投影与批量运行) · [从调查记录预测分布](#从调查记录预测分布) · [定殖与种群动态](#定殖与种群动态) · [指定距离分布](#指定距离分布) · [用位移样本选核与估计形状](#用位移样本选核与估计形状) · [入侵风险与路径](#入侵风险与路径)

## 准备数据

| 函数 | 用途 |
|---|---|
| [`get_occurrences()`](../man/get_occurrences.Rd) | 从 GBIF 请求并清理一个或多个物种的出现点 |
| [`align_env()`](../man/align_env.Rd) | 统一训练区与研究区栅格的坐标系、分辨率和范围 |
| [`align_scenario()`](../man/align_scenario.Rd) | 将多期环境情景对齐到研究区网格 |
| [`env_subsample()`](../man/env_subsample.Rd) | 在环境空间分组，减少相似环境中的重复记录 |
| [`sample_background()`](../man/sample_background.Rd) | 在指定可达域内抽背景点，可按环境分层或调查努力加权 |
| [`spatial_block_cv()`](../man/spatial_block_cv.Rd) | 把样点分配到空间或环境分块，用于训练内部验证 |

## 拟合环境模型

先用 `method = "glm"` 试跑。若使用默认最大熵模型，请先安装 `maxnet`。

| 函数 | 用途 |
|---|---|
| [`fit_sdm()`](../man/fit_sdm.Rd) | 用出现点、背景点或调查缺失点拟合单一物种的适宜度 |
| [`fit_nested_sdm()`](../man/fit_nested_sdm.Rd) | 将粗尺度预测作为细尺度模型的额外变量 |
| [`fit_adm()`](../man/fit_adm.Rd) | 根据数量观测拟合泊松、负二项或加性丰度模型 |
| [`tune_sdm()`](../man/tune_sdm.Rd) | 通过空间分块验证为一种算法选择超参数 |
| [`fit_ensemble()`](../man/fit_ensemble.Rd) | 重复拟合多种算法，保留各集成成员 |
| [`ensemble_project()`](../man/ensemble_project.Rd) | 在新环境中汇总集成预测，输出均值、中位数或成员间离散程度 |

## 评估和解释

在训练区内选择算法和阈值。保留最终测试数据，直到流程确定后再使用。

| 函数 | 用途 |
|---|---|
| [`evaluate_sdm()`](../man/evaluate_sdm.Rd) | 在给定的评估点计算 AUC、TSS 和阈值 |
| [`compare_models()`](../man/compare_models.Rd) | 在同一组评估点上比较多个已经拟合的模型 |
| [`null_auc()`](../man/null_auc.Rd) | 用零模型检验观测到的 AUC |
| [`calibrate()`](../man/calibrate.Rd) | 用等渗回归将原始预测映射到校准样本的观测频率 |
| [`variable_importance()`](../man/variable_importance.Rd) | 检查置换单个变量后模型表现下降多少 |
| [`response_curve()`](../man/response_curve.Rd) | 查看一个环境变量变化时模型的响应 |
| [`thresholds()`](../man/thresholds.Rd) | 按不同判据计算将连续预测划分为有无的阈值 |
| [`binary_map()`](../man/binary_map.Rd) | 将阈值应用于连续适宜度图，得到二值图 |

## 逐年投影与批量运行

[两物种情景脚本](examples/scenarios.R)演示如何共享环境预测，更多细节见[情景工作流](workflows.md#多物种与多情景)。

| 函数 | 用途 |
|---|---|
| [`run_sdm_batch()`](../man/run_sdm_batch.Rd) | 共享环境图层，为多个物种和情景生成分布、占据网格统计及丰富度图 |
| [`constrain_dispersal()`](../man/constrain_dispersal.Rd) | 对单个时间步的适宜度施加扩散距离限制 |
| [`dispersal_series()`](../man/dispersal_series.Rd) | 逐期更新分布和扩散来源，可设置新种群的成熟等待期 |
| [`dispersal_diagnostics()`](../man/dispersal_diagnostics.Rd) | 检查尚未占据的适生网格中，扩散距离是否实际限制了到达 |
| [`dispersal_frontier()`](../man/dispersal_frontier.Rd) | 求各期占据每个网格所需的临界年率，并汇总速率不确定性 |
| [`create_time_maps()`](../man/create_time_maps.Rd) | 把同一物种逐期的有无状态编码为分布变化图 |
| [`stack_richness()`](../man/stack_richness.Rd) | 将同一时期多个物种的二值分布相加，逐格计算物种数 |
| [`richness_diff()`](../man/richness_diff.Rd) | 比较两张物种丰富度图 |

## 从调查记录预测分布

此处预测的是指定调查条件下能否检出。若要区分未占据和漏检，请见下一节。

| 函数 | 用途 |
|---|---|
| [`fit_arrival()`](../man/fit_arrival.Rd) | 用连续随访及右删失记录拟合首次检出时间 |
| [`fit_range_dynamics()`](../man/fit_range_dynamics.Rd) | 用早期调查预测后期检出，选择空间约束与持续机制 |
| [`range_dynamics_series()`](../man/range_dynamics_series.Rd) | 在适宜度栅格上逐期更新连续检出预测 |
| [`survey_diffusion()`](../man/survey_diffusion.Rd) | 从固定站点的检出与未检出记录推到未来和未访问位置 |
| [`survey_turnover()`](../man/survey_turnover.Rd) | 从调查前后配对记录学习新增检出的排序 |
| [`survey_alerts()`](../man/survey_alerts.Rd) | 在访问预算内分配入选概率，处理并列分数和候选资格 |

## 定殖与种群动态

[四站点脚本](examples/visits.R)演示如何保留未调查站点并限制扩散来源。数量与访次使用不同的数据结构。

| 函数 | 用途 |
|---|---|
| [`patch_network()`](../man/patch_network.Rd) | 从平面坐标或有向连接矩阵构建站点网络，指定可作为来源的站点 |
| [`patch_pressure()`](../man/patch_network.Rd) | 计算各站接收的传播压力，或按来源可供迁出的总量分配输入 |
| [`patch_habitat()`](../man/patch_network.Rd) | 结合训练期复访与可选协变量估计站点的栖息地条件 |
| [`fit_patch_dynamics()`](../man/fit_patch_dynamics.Rd) | 结合复访次数估计占据状态，预测定殖、持续占据与检出 |
| [`forecast_patch_panel()`](../man/forecast_patch_counts.Rd) | 用历史留出结果校准站点的检出、新增检出和数量预测 |
| [`forecast_patch_counts()`](../man/forecast_patch_counts.Rd) | 根据重复普查预测站点数量的留存与补充 |
| [`forecast_linked_census()`](../man/forecast_linked_census.Rd) | 有个体匹配资料时，按普查间隔分别估计退出和新增 |
| [`project_patch_community()`](../man/project_patch_community.Rd) | 模拟扩散、建立、成熟与竞争对多物种数量的影响 |
| [`sample_patch_surveys()`](../man/project_patch_community.Rd) | 从群落情景模拟带缺访和漏检的重复调查 |

## 指定距离分布

请先核对[距离单位和时间步](workflows.md#扩散率的不确定性)。单步核的距离参数与年度核规格采用不同的单位约定。

| 函数 | 用途 |
|---|---|
| [`dispersal_kernel()`](../man/dispersal_kernel.Rd) | 为一个时间步构造扩散核 |
| [`p_dispersal()`](../man/p_dispersal.Rd) | 查询单步位移至少达到某个距离的概率 |
| [`dispersal_kernel_spec()`](../man/dispersal_kernel_spec.Rd) | 用千米及年定义扩散分布和时间尺度 |
| [`multi_year_kernel()`](../man/multi_year_kernel.Rd) | 构造给定年数内的累计位移分布 |
| [`kernel_survival()`](../man/kernel_survival.Rd) | 计算指定时长内累计位移达到给定距离的概率 |
| [`mixed_reach()`](../man/mixed_reach.Rd) | 在同一条轨迹的速率持续相关时计算累计可达概率 |
| [`dispersal_uncertainty_spec()`](../man/dispersal_uncertainty_spec.Rd) | 指定年均距离的不确定性分布及证据来源 |
| [`sample_dispersal_rates()`](../man/sample_dispersal_rates.Rd) | 从给定的不确定性分布抽取扩散率 |
| [`dispersal_uncertainty()`](../man/dispersal_uncertainty.Rd) | 将年扩散距离的不确定性传递到预测结果 |

## 用位移样本选核与估计形状

常规分析可先读[选核示例](workflows.md#用实测距离选核)。下列专用核支持不同研究设计，自动选择只比较帮助页列出的五种候选。

| 函数 | 用途 |
|---|---|
| [`select_dispersal_kernel()`](../man/select_dispersal_kernel.Rd) | 在训练数据内按年份或组比较五个候选核，返回重拟合结果 |
| [`fit_speed_kernel()`](../man/fit_speed_kernel.Rd) | 以位移除以时间估计持续速率的混合分布 |
| [`fit_adaptive_kernel()`](../man/fit_adaptive_kernel.Rd) | 从分组位移估计自适应核并保留零距离概率 |
| [`fit_transfer_kernel()`](../man/fit_transfer_kernel.Rd) | 按组或时间验证，确定向 Gamma 参照分布收缩的程度 |
| [`fit_local_kernel()`](../man/fit_local_kernel.Rd) | 根据分组或时间验证选择局部平滑带宽 |
| [`fit_transport_kernel()`](../man/fit_transport_kernel.Rd) | 在概率尺度上校准距离分布并保持均值 |
| [`transport_crps()`](../man/fit_transport_kernel.Rd) | 给概率校准核计算连续分级概率评分及成对比较 |
| [`fit_block_kernel()`](../man/fit_block_kernel.Rd) | 按整组或整年估计形状，提供谱方法与局部峰值方法 |
| [`fit_envelope_kernel()`](../man/fit_envelope_kernel.Rd) | 联合调整多个距离区间，并约束全距离评分 |
| [`fit_shoulder_kernel()`](../man/fit_shoulder_kernel.Rd) | 单独调节距离分布中段的平滑程度 |
| [`fit_stable_kernel()`](../man/fit_stable_kernel.Rd) | 在保持均值的同时控制组间与年际评分波动 |
| [`fit_pivot_kernel()`](../man/fit_pivot_kernel.Rd) | 以同均值单指数为参照估计有限样本下的形状调整 |
| [`pivot_crps()`](../man/fit_pivot_kernel.Rd) | 计算上述调整核的连续分级概率评分 |
| [`observed_kernel()`](../man/observed_kernel.Rd) | 按已知观测范围和可观测取值修正固定时窗的距离分布 |
| [`guarded_kernel()`](../man/observed_kernel.Rd) | 在同一观测设计下，将修正结果向匹配的 Gamma 参照收缩 |

## 入侵风险与路径

相对风险图用于比较同一设置下的空间差异。解读为绝对入侵概率前需要独立的观测和校准。

| 函数 | 用途 |
|---|---|
| [`introduction_pressure()`](../man/introduction_pressure.Rd) | 构建潜在引入来源的压力图 |
| [`establishment_probability()`](../man/establishment_probability.Rd) | 将低密度下的阿利效应纳入建立概率 |
| [`invasion_risk()`](../man/invasion_risk.Rd) | 将适宜度、引入压力和可达性合成归一化的相对风险图 |
| [`invasion_front()`](../man/invasion_front.Rd) | 标出入侵分布的前沿边界 |
| [`spread_rate()`](../man/spread_rate.Rd) | 估计入侵传播速度 |
| [`spread_paths()`](../man/spread_paths.Rd) | 在阻力面上寻找最小代价传播路径 |
| [`niche_shift()`](../man/niche_shift.Rd) | 比较原生与入侵分布区的环境生态位 |

## 如何调用预测方法

调用 `predict()` 时，R 会根据第一个参数的对象类型选择方法。具体参数取决于模型。

| 拟合时调用 | 预测内容与帮助页 |
|---|---|
| `fit_sdm()` | [适宜度](../man/predict.spatioSDM_fit.Rd) |
| `fit_ensemble()` | [集成模型的预测](../man/predict.spatioSDM_ensemble.Rd) |
| `fit_adm()` | [丰度](../man/predict.spatioSDM_adm_fit.Rd) |
| `fit_arrival()` | [截至给定年数的累计首次检出概率](../man/fit_arrival.Rd) |
| `fit_patch_dynamics()` | [下一期或多期的占据状态与计划访问下的检出概率](../man/fit_patch_dynamics.Rd) |

[返回函数索引](#按任务查找函数) · [查看所有 R 源文件](../R) · [测试用例](../tests/testthat)
