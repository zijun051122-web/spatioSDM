# spatioSDM

<!-- badges: shown on the GitHub repo page (private repos still render these) -->
[![R-CMD-check](https://github.com/zijun051122-web/spatioSDM/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/zijun051122-web/spatioSDM/actions/workflows/R-CMD-check.yaml)

扩散约束、多时间步的物种分布建模（Species Distribution Modelling）R 包。

`spatioSDM` 是对论文 *megaSDM: integrating dispersal and time-step analyses into
species distribution models*（Shipley et al. 2022, Ecography 2022: e05450）的
**升级与重构**。它保留 megaSDM 的"时间步 + 扩散 + 批量并行"思想，同时补齐其最
关键的短板：

| megaSDM 的局限 | spatioSDM 的改进 |
|----------------|------------------|
| 扩散只用一个指数分布 | **8 种可插拔扩散核**：指数 / 对数正态 / Weibull / gamma / 正态 / cauchy / 复合 / 任意混合 |
| 扩散约束假设直线距离 | 支持**景观阻力**（cost-distance）做有效距离，另有各向异性与风场漂移 |
| 仅随机留出 / 用户自定义验证集 | 内置**空间分块交叉验证**（k-means / 棋盘格 / 环境分块） |
| 环境子采样过程不透明 | `env_subsample()` 返回选中点并暴露分箱 id |
| 仅 MaxEnt 单一算法 | 统一接口 `fit_sdm()` 接入 5 种 R 原生算法（maxnet/glm/gam/gbm/randomForest） |
| 无自动化模型调优 | `tune_sdm()` 基于空间分块 CV 的网格搜索 |
| 无逐像元不确定性 | `ensemble_project()` 输出 median/mean/sd/cv/ci95 不确定性层 |
| 无变量重要性 / 响应曲线 | `variable_importance()` 置换重要性 + `response_curve()` 部分依赖 |
| 无物种入侵分析 | 7 个入侵函数：风险 / 传播速度 / 传播路径 / 生态位转移 / 建立概率 / 前沿 |
| 扩散率是单点值，没有不确定性 | `dispersal_uncertainty()` 把年均距离当随机变量传播，输出可达概率与范围指标区间 |
| 不同核的参数不在同一生态尺度 | `dispersal_kernel_spec()` 统一用年均扩散距离参数化，多年累计有解析/数值卷积 |
| 无法判断扩散率是否真的限制了景观 | `dispersal_diagnostics()` 报告候选距离、到达概率分位数与饱和指数 |
| 只有单步扩散，没有逐代推进 | `dispersal_series()` 按时间步接力扩散，支持新种群成熟期 |

## 已实现的核心函数

| 函数 | 作用 | 对应 megaSDM |
|------|------|-------------|
| `dispersal_kernel()` | 构造 8 种扩散核（指数/对数正态/Weibull/gamma/正态/cauchy/复合/任意混合） | 取代 `dispersalRate()` 的固定指数 |
| `p_dispersal()` | 评估扩散核在若干距离处的值 | — |
| `constrain_dispersal()` | 扩散约束投影 → "可侵入适宜度"（支持景观阻力/各向异性/风场漂移）；`elapsed_years>1` 时指数核按 Gamma 累计 | `dispersalRate()` |
| `dispersal_series()` | 多时间步逐代扩散推进（源逐步更新、核按间隔累计为 Gamma、`suitability_mode="binary"` 默认复刻官方二值门、输出动态统计表） | `dispersalRate()` 的时间步循环 |
| `dispersal_diagnostics()` | 尺度感知的扩散饱和诊断（新增定殖候选距离分布、到达概率、d10/d50/d90、F10/F50/F90、饱和指数、binary vs probability saturation）；支持 4 个核 | 新增方法 |
| `dispersal_kernel_spec()` | 以**年均扩散距离**统一参数化 exponential/gamma/weibull/log-normal（同一生态尺度可比） | 新增方法 |
| `multi_year_kernel()` | 年度核 → n 年累计位移（exponential/gamma 精确 Gamma 卷积；weibull/log-normal FFT 数值卷积） | 新增方法 |
| `kernel_survival()` | 统一的 `P(S_n >= d)` 查询接口（上层不再判分布公式） | 新增方法 |
| `dispersal_uncertainty_spec()` | 把年均扩散距离描述为正随机变量（fixed/samples/lognormal/truncated-normal/gamma） | 新增方法 |
| `dispersal_uncertainty()` | 扩散率不确定性传播 → 逐像元 accessibility probability、saturation probability（含 MCSE）、范围指标区间 | 新增方法 |
| `get_occurrences()` | 从 GBIF 下载并清洗分布点 | `OccurrenceCollection()` |
| `fit_adm()` | 丰度型 SDM（Poisson/负二项/Poisson GAM 计数建模） | 借鉴 `adm`（2025） |
| `fit_nested_sdm()` | 多尺度嵌套建模（coarse 预测作 fine 协变量） | 借鉴 `sabinaNSDM`（2024） |
| `env_subsample()` | 环境分层子采样（PCA 分箱） | `OccurrenceManagement()` |
| `create_time_maps()` | 多时间步分布动态图（0/1 编码） | `createTimeMaps()` |
| `spatial_block_cv()` | 空间/环境分块交叉验证（k-means / 棋盘格 / 环境分块） | 借鉴 blockCV |
| `stack_richness()` | 物种丰富度堆叠 | `createRichnessMaps()` |
| `richness_diff()` | 扩散约束 vs 无约束丰富度差 | `createRichnessMaps()` |
| **`fit_sdm()`** | **统一建模接口**（maxnet/glm/gam/gbm/randomForest） | 取代 MaxEnt Java |
| **`predict()`** | 对 `spatioSDM_fit` 对象预测到栅格/数据框 | `MaxEntProj()` |
| **`evaluate_sdm()`** | AUC + TSS + maxTSS 阈值评估 | `MaxEntModel()` |
| **`null_auc()`** | 零模型显著性检验（随机重定位重复建模，返回 p 值与百分位） | `nullAUC()` |
| **`align_env()`** | 环境层对齐到目标网格（CRS/分辨率/范围，拒绝粗化插值） | `TrainStudyEnv`/`PredictEnv` |
| **`align_scenario()`** | 未来情景层对齐到基准网格 | `PredictEnv` |
| **`tune_sdm()`** | 基于空间分块 CV 的超参数网格搜索 | 借鉴 `kuenm` |
| **`fit_ensemble()`** | 多算法/多重复（bootstrap）集成建模，支持并行 | 借鉴 `biomod2` |
| **`ensemble_project()`** | 集成预测 + 逐像元不确定性（median/mean/sd/cv/ci95） | 借鉴 `biomod2` |
| **`variable_importance()`** | 置换变量重要性 | 借鉴 `dismo` |
| **`response_curve()`** | 单变量响应曲线（部分依赖） | 借鉴 `dismo` |
| **`thresholds()`** | 九种二值化阈值（maxTSS/kappa/等敏等异/MTP/LPT/固定灵敏特异度） | 借鉴 `dismo` + ddi.70019 |
| **`fit_sdm(weight=)`** | 观测权重整合多种数据类型 | 借鉴 `intSDM`（2025） |
| **`binary_map()`** | 适宜度 → 二值分布图 | 便捷封装 |
| **`compare_models()`** | 多模型对比表（按 AUC 排序） | 便捷封装 |
| **`calibrate()`** | 概率校准（等渗回归） | 便捷封装 |
| **`introduction_pressure()`** | 引入压力面（距港口/道路/城市距离衰减） | 物种入侵 |
| **`invasion_risk()`** | 入侵风险 = 适宜度×引入压力×扩散可达性 | 物种入侵 |
| **`spread_rate()`** | 入侵传播速度（Skellam 径向 + 质心位移） | 物种入侵 |
| **`niche_shift()`** | 生态位转移检测（Schoener's D + 中心偏移） | 物种入侵 |
| **`spread_paths()`** | 最小成本传播路径/廊道 | 物种入侵 |
| **`establishment_probability()`** | 建立概率（Allee 效应 sigmoid） | 物种入侵 |
| **`invasion_front()`** | 入侵前沿边界提取 | 物种入侵 |

> `fit_ensemble()` 和 `tune_sdm()` 均支持 `parallel = TRUE`（基于
> `future.apply::future_lapply`，Windows 友好，替代 megaSDM 的 `parLapply`），
> 可通过 `future::plan(future::multisession, workers = N)` 加速。

## 依赖

- R >= 4.1.0
- **terra** >= 1.7（核心硬依赖）+ base `stats`/`methods`
- 建模后端（可选，按需加载）：`maxnet`、`gbm`、`mgcv`、`randomForest`
- 并行（可选）：`future`、`future.apply`
- 开发/测试：`testthat`、`pkgload`、`roxygen2`、`knitr`、`rmarkdown`

**不依赖** MaxEnt Java 程序 —— 建模用 R 原生算法（`maxnet` 是 MaxEnt 的 R 实现），
扩散/时间步/子采样/验证模块更可脱离建模器独立运行。

## 安装与加载

```r
# 依赖已在 E:\megaSDM_study\R_runtime 内自包含安装
# 从源码加载（开发模式）
setwd("E:/megaSDM_study/spatioSDM")
pkgload::load_all(".")

# 或构建/安装
# install.packages("E:/megaSDM_study/spatioSDM", repos = NULL, type = "source")
```

## 快速示例

```r
library(terra)

# 1) 构造一个复合扩散核（短距离 90% + 长距离 10%，长距离尺度 5 倍）
k <- dispersal_kernel("composite", rate = 1.23, mix_frac = 0.9, long_scale = 5)
k(c(0, 5, 50))   # 距离 0/5/50 km 处的扩散概率

# 2) 扩散约束投影：20x20 栅格，源在左上角，年均扩散 5 km
s <- rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20, ymin = 0, ymax = 20, vals = 0.5)
src <- rast(s); values(src) <- 0; src[1, 1] <- 1
inv <- constrain_dispersal(s, src, rate = 5, kernel = "exponential")
plot(inv)   # "可侵入适宜度"：近源高、远源低

# 3) 时间步分布图（101 = 先弃后返 / wane-wax）
m1 <- s > 0.5; m2 <- s > 0.6; m3 <- s > 0.4
tm <- create_time_maps(c(m1, m2, m3), codes = "factor")

# 4) 建模：用 glm 拟合，预测到整个栅格
m <- fit_sdm(occ, env, bg = bg, method = "glm")
suit <- predict(m, env)     # SpatRaster，值在 [0,1]
ev <- evaluate_sdm(m, occ, bg = bg)   # AUC / TSS / 阈值

# 5) 调优：基于空间分块 CV 网格搜索 gbm 超参数
res <- tune_sdm(occ, env, bg = bg, method = "gbm", k = 5)
res$best_params     # 最优超参数
suit_best <- predict(res$best_model, env)

# 6) 多算法集成 + 逐像元不确定性
ens <- fit_ensemble(occ, env, bg = bg,
                    methods = c("glm", "gbm", "maxnet", "randomForest"), nrep = 3)
proj <- ensemble_project(ens, env, metrics = c("median", "mean", "sd", "cv", "ci95"))
plot(proj)   # 一致图 + 不确定性（sd/cv/95%区间宽度）
```

## 扩散距离和新种群成熟期

假定三个相邻像元 A、B、C 的中心相距 1 km。起初仅 A 有成熟种群，第一年末 A 失去适宜性，B 被占据，C 仍为空。此时能否继续向 C 推进，取决于 B 何时开始产生繁殖体。以下合成例子让 B 在定殖满两年后获得扩散能力。

```r
library(spatioSDM)
r <- terra::rast(nrows = 1, ncols = 3, xmin = 0, xmax = 3000,
                 ymin = 0, ymax = 1000, crs = "EPSG:3857", vals = 1)
src <- r
terra::values(src) <- c(1, 0, 0)
future <- r
terra::values(future) <- c(0, 1, 1)
habitat <- c(r, future, future, future, future)

k <- dispersal_kernel_spec("exponential", annual_mean = 1.6)  # km/年
out <- dispersal_series(habitat, 2000:2004, source = src,
                        kernel = k, maturity_years = 2)
out$stats[, c("year", "NumberCells")]
# 2000–2004 年的占据像元数依次为 1、1、1、1、2。
```

在这个例子里，一年推进至少 1 km 的概率约为 0.535，至少 2 km 的概率约为 0.287。以 0.5 为阈值，A 可以到达 B。B 于 2001 年末定殖，2003 年达到成熟条件，在 2003–2004 年的扩散中首次到达 C。若将成熟期设为 0，C 在 2002 年即可被占据。模型只在输入年份更新占据状态，研究逐年接力扩散需要相应时间分辨率的适宜度图层。

比较核形状时，可将示例中的 `k` 换成 `dispersal_kernel_spec("weibull", annual_mean = 1.6, shape = 2)`，再把同一个 `k` 传给 `dispersal_diagnostics(src, future, spec = k, elapsed_years = 1)`。规格中的速率统一为 km/年。对多年窗口，指数与 Gamma 年度距离的和有解析解，Weibull 与对数正态采用数值卷积。字符串核接口继续支持原有的时间窗计算。

**解读与依据。** 这里的距离是沿扩张方向可推进的标量预算，核尾部描述从最近合格源跨越给定距离的能力。像元的成功定殖还取决于繁殖体数量、方向和建立过程。示例中的速率、成熟期和阈值均用于演示。

- Shipley 等（2022，*Ecography*）把扩散限制与逐时间步分布预测结合，作为本包递推的基线。[论文](https://doi.org/10.1111/ecog.05450)
- Engler、Hordijk 和 Guisan（2012，*Ecography*）在 MigClim 中令繁殖体产出随定殖年龄变化。本包采用简化的成熟年龄阈值。[论文](https://doi.org/10.1111/j.1600-0587.2012.07608.x)
- Bullock 等（2017，*Journal of Ecology*）比较了 168 组植物种子扩散数据，不同数据集的核拟合表现不同。对具体物种，应以相应尺度的数据约束核形状；单粒种子的移动距离与种群年扩张距离需要分别估计。[论文](https://doi.org/10.1111/1365-2745.12666)

## 测试与覆盖率

```r
testthat::test_dir("tests/testthat")   # 184 个 test_that 块 / 482 条断言，全部通过
covr::package_coverage()               # 86.6%
```

`R CMD build` 后的源码 tarball 经 `R CMD check --no-manual` 本地通过
（**Status: OK**，0 error 0 warning，含测试与 vignette 重建）。

## 文档与教程

- **函数帮助**：`man/` 目录（roxygen2 生成），安装后 `?fit_sdm`、`?tune_sdm` 等。
- **完整教程**：`vignettes/spatioSDM.Rmd` —— 用合成数据走一遍完整流程（可离线
  复现）。
- **真实数据教程**：`vignettes/real-data.Rmd` —— 同一流程改用 GBIF 分布记录与
  WorldClim 气候层，覆盖数据获取、去偏子采样、空间分块调优、扩散约束投影与
  时间步动态。各代码块为 `eval = FALSE`（需联网与栅格缓存，构建时不执行）。

## CI（GitHub Actions）

`.github/workflows/R-CMD-check.yaml` 在每次 push / PR 时自动运行 `R CMD check`
（含全部 testthat 测试 + vignette 构建）。构建状态见仓库 Actions 页。

## 目录结构

```
spatioSDM/
├── DESCRIPTION           # 包元数据（Imports: terra, stats, methods）
├── NAMESPACE             # 40 个导出函数与 importFrom
├── LICENSE / .Rbuildignore / .gitignore / .gitattributes
├── .github/workflows/    # GitHub Actions CI
├── R/                    # 20 个源文件
│   ├── dispersal.R       # 8 种扩散核 + 约束投影 + dispersal_series
│   ├── kernel_spec.R     # 年度核规格 / 多年累计 / 生存函数
│   ├── uncertainty.R     # 扩散率不确定性采样与传播
│   ├── diagnose_dispersal.R # 尺度感知的扩散饱和诊断
│   ├── occurrence.R      # get_occurrences：GBIF 下载 + 清洗
│   ├── env_subsample.R   # 环境分层子采样（PCA 分箱）
│   ├── align_env.R       # 环境层与情景层对齐
│   ├── model.R           # fit_sdm 统一建模接口 + predict
│   ├── adm.R             # fit_adm 丰度建模
│   ├── nested.R          # fit_nested_sdm 多尺度嵌套
│   ├── ensemble.R        # 集成 + 逐像元不确定性（可并行）
│   ├── evaluate.R        # AUC / TSS 评估
│   ├── null_model.R      # null_auc 零模型 AUC
│   ├── tune.R            # 空间 CV 网格搜索调优（可并行）
│   ├── spatial_cv.R      # 空间分块交叉验证
│   ├── diagnostics.R     # 变量重要性 / 响应曲线
│   ├── time_maps.R       # 时间步分布动态（0/1 编码）
│   ├── richness.R        # 丰富度堆叠 + 差异
│   ├── invasion.R        # 入侵风险 / 速度 / 路径 / 生态位转移
│   └── util.R            # 内部工具（阈值 / 二值化 / 校准 / 对比）
├── man/                  # 帮助页（44 个，与 NAMESPACE 手工同步维护）
├── tests/testthat/       # 单元测试（20 个文件，184 块 / 482 断言）
├── vignettes/            # 教程（合成数据 + 真实数据各一篇）
├── DEVELOPMENT.md        # 开发约定（手工维护 NAMESPACE/Rd、构建与检查流程）
└── DESIGN.md             # 架构设计与后续路线图
```

## 与 megaSDM 的许可证说明

megaSDM 为 MIT 许可，本包借鉴其**思想与函数命名/数据流**（属 API 层面的合理
借鉴），实现为全新代码；其中"可侵入适宜度"、"时间步编码"、"环境子采样分箱"
等方法的原始出处已在各函数 roxygen 注释中标注引文（Shipley et al. 2022；Varela
et al. 2014；Castellanos et al. 2019）。请在使用/发布时同样注明出处。
