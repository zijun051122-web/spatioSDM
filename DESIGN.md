# spatioSDM 架构设计与路线图

## 1. 设计原则

1. **模块化、可组合**：沿用 megaSDM 的"积木函数"哲学——每个函数做一件事，可独立
   调用也可串联成完整工作流。
2. **无强制建模器依赖**：扩散、时间步、子采样、验证等模块只依赖 `terra`，不与
   MaxEnt Java 绑定；建模器作为可插拔后端。
3. **可插拔扩散核**：扩散是生态分布模型里最被简化的一环，本包把"扩散核"抽象为
   一等公民（`dispersal_kernel()` 返回纯函数），便于替换与扩展。
4. **诚实的不确定性**：优先提供空间分块 CV，避免随机划分在空间自相关下的乐观偏差。
5. **可复现**：函数默认设 `seed`，输出确定性结果。

## 2. 分层架构

```
① 数据层   env_subsample()          环境分层子采样（PCA 分箱，Varela/Castellanos）
② 验证层   spatial_block_cv()       空间分块交叉验证（k-means 近似分块）
③ 扩散层   dispersal_kernel()       可插拔扩散核（指数/对数正态/Weibull/正态/复合）
           constrain_dispersal()    扩散约束投影 → 可侵入适宜度（支持景观阻力）
④ 动态层   create_time_maps()       多时间步分布动态图（0/1 编码，瞬态动态）
⑤ 群落层   stack_richness()         物种丰富度堆叠
           richness_diff()          扩散约束 vs 无约束差异
⑥ 建模层   fit_sdm()                ✓ 统一建模接口（maxnet/glm/gam/gbm/randomForest）
           predict.spatioSDM_fit()  ✓ 预测到栅格/数据框
⑦ 评估层   evaluate_sdm()           ✓ AUC + TSS + maxTSS 阈值
⑧ 调优层   tune_sdm()               ✓ 空间分块 CV 网格搜索（借鉴 kuenm）
⑨ 集成层   fit_ensemble()           ✓ 多算法/多重复（bootstrap）集成建模
           ensemble_project()       ✓ 集成预测 + 逐像元不确定性（median/mean/sd/cv/ci95）
⑩ 并行层   parallel = TRUE           ✓ future.apply::future_lapply（Windows 友好）
⑪ 诊断层   variable_importance()      ✓ 置换重要性（借鉴 dismo）
           response_curve()          ✓ 单变量响应曲线（部分依赖）
           thresholds()              ✓ 五种二值化阈值
⑫ 分块层   spatial_block_cv()         ✓ k-means / 棋盘格 / 环境分块（借鉴 blockCV）
⑬ 扩散层   dispersal_kernel()         ✓ 新增 gamma / cauchy / 任意多分量混合核
           constrain_dispersal()     ✓ 各向异性（方向+比）与风场/水流漂移
⑭ 数据层   get_occurrences()         ✓ GBIF 下载 + 清洗（去重/去零坐标/去低精度）
⑮ 丰度层   fit_adm()                 ✓ 计数建模（Poisson/负二项/Poisson GAM，借鉴 adm）
⑯ 嵌套层   fit_nested_sdm()          ✓ 多尺度嵌套（coarse→fine，借鉴 sabinaNSDM）
⑰ 诊断层   thresholds()              ✓ 9 种阈值（含 MTP/LPT/固定灵敏特异度）
⑱ 整合层   fit_sdm(weight=)          ✓ 观测权重整合多数据类型（借鉴 intSDM）
── 待实现 ──────────────────────────────────────────────────────────────────
（核心功能已齐备；后续为工程化：CRAN 发布、更多后端、性能优化）
```

## 3. 已实现模块的关键设计决策

### 3.1 扩散核（dispersal.R）

- 每个核返回 **survival/尾函数** `P(D >= d)`，在 d=0 处恒为 1，与 megaSDM 的
  "概率随距离衰减"语义一致，可直接相乘得到可侵入适宜度。
- `"log-normal"` 通过解 `mu = log(rate) - sigma^2/2` 保证均值恰为 `rate`；
  `"weibull"` 同理解 `lambda = rate / Gamma(1+1/k)`；`"normal"` 默认 sd = rate/3。
- `"composite"` = `mix_frac`·指数(短) + (1-mix_frac)·指数(长)，长距离尺度
  `long_scale·rate`，用于刻画罕见长距离扩散（厚尾）。

### 3.2 约束投影（constrain_dispersal）

- 源点支持 SpatRaster（值>0 为源）/ SpatVector / 2 列矩阵，统一转 SpatVector 并
  继承适宜度栅格的 CRS（避免 `distance` 的 CRS 报错）。
- 距离：默认 `terra::distance`（欧氏）；传 `resistance` 时用 `terra::gridDist`
  （代价/阻力距离）。
- 输出 = 适宜度 × 核(距离)，即 Shipley et al. (2022) 的 "invadable suitability"。

### 3.3 环境子采样（env_subsample.R）

- 数值变量默认先 `prcomp(scale=TRUE)`，取累计方差 ≥95% 的 PC 轴（或指定轴数）；
  含分类变量时跳过 PCA 用原值（与 megaSDM 一致）。
- 每变量分 `nbins` 个等宽区间，多变量箱用 base-nbins 编码为单 id，每箱保留 1 点。

### 3.4 时间步图（time_maps.R）

- 二值图层（每时段一层）→ 十进制编码：`code = sum(presence_j · 2^(n-j))`，MSB 在前。
- `codes="integer"` 返回数值栅格；`codes="factor"` 用 `terra::set.cats` 附加
  可读二进制串标签（如 "101"）。NA 单元保留 NA（状态未知）。

## 4. 已知限制

- `spatial_block_cv()` 用 k-means 做**近似**空间分块，未实现真正的规则网格/六边形
  分块或 `blockCV` 式地理分割；对强聚集数据可能产生非连通折叠。
- 扩散核为**各向同性**（isotropic），未考虑方向性/风/水流。
- `constrain_dispersal` 对超大栅格（数十万像元）的 `distance`/`gridDist` 计算量较大，
  未做并行或分块优化。
- 尚未接入真实建模器（MaxEnt 等），`fit_sdm()` 未实现。

## 5. 路线图

- [x] `fit_sdm()`：统一建模后端（maxnet/glm/gam/gbm/randomForest）
- [x] `tune_sdm()`：空间分块 CV 网格搜索（借鉴 kuenm 的调优思想）
- [x] `evaluate_sdm()`：AUC + TSS 评估
- [x] `fit_ensemble()` + `ensemble_project()`：多算法/多重复集成 + 逐像元不确定性
- [x] 并行化：`future::plan(multisession)`（Windows 友好，替代 parLapply）
- [x] `man/` 文档（roxygen2）与 `vignettes/` 完整教程（真实 WorldClim 数据）
- [x] `dispersal_kernel()` 增加 `"gamma"`、`"cauchy"` 核与混合核（任意多分量）
- [x] 空间分块（棋盘格 + 环境分块，借鉴 blockCV），替代单一 k-means
- [x] 诊断能力：置换重要性 / 响应曲线 / 多阈值（借鉴 dismo）
- [x] 各向异性扩散（方向/风场/水流阻力）
- [x] GBIF 下载与清洗（rgbif）
- [ ] 并行化：`future::plan(multisession)` 替代串行（Windows 友好）
- [ ] `man/` 文档生成（roxygen2）与 `vignettes/` 完整示例
