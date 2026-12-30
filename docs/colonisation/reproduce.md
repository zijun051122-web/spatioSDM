# 如何复算与审计

[研究报告](README.md) · [数学推导](proof.md) · [数据与文献](sources.md) · [完整配对表](tables/paired.csv)

## 不下载原始记录，先核对数字

从仓库根目录运行。以下操作只需要 Python 3.10 以上的标准库。第一条命令独立重算表中全部方法对的误差、相对变化、任务数和去掉最大贡献项目后的平均增益。第二条复算命题 7 的联合约束和逐簇概率。第三条重建可离线浏览的报告。审计从研究、物种、折、时间和区域的汇总层开始。原始样地是否真的被屏蔽，只能通过完整复算确认。

```sh
python docs/colonisation/check_tables.py
python docs/colonisation/joint_limits.py
python docs/colonisation/explore.py
```

进入 [report.html](report.html) 时在本机浏览器打开即可。GitHub 的文件页面默认显示源码。页面使用同目录的分组表在制作时写入数值，查看时无需网络。

## 从原始记录重做

新建独立于仓库的工作目录。原始文件及安装包超过数 GB，CmdStan 编译、临时文件和并行计算还需要额外空间。完整工作流需要能访问各数据源并遵守[原始条款和引用要求](sources.md)。脚本不替用户提交登记表。以下命令自项目根执行，路径为示例。

```sh
python -m pip install pandas==2.3.3 requests==2.32.5 openpyxl==3.1.5
python docs/colonisation/reproduce.py ../spatio-run --list
python docs/colonisation/reproduce.py ../spatio-run
```

[运行器](reproduce.py) 顺序执行各条命令，某阶段失败时立即退出。例如只生成主档案预报可用 `--end main`。在同一环境和版本下重启可加 `--start drmr`，指定 R 可加 `--rscript /path/to/Rscript`。完整重做需要先安装下面列出的 R 包和外部程序。运行器不会修改 R 安装或把数据写入 Git。发布时按阶段执行，计算量大的模型拆成若干不重叠的批次。

### 版本与依赖

本次使用 Windows 11 x64、R 4.6.1、Python 3.12.4。R 建议使用隔离库。基础分析包有 `pkgload` 1.5.3、`data.table` 1.18.6.1、`terra` 1.9-46、`Matrix` 1.7-5、`jsonlite` 2.0.0、`AHMbook` 0.2.12。测试使用 `testthat` 3.3.2、`knitr` 1.51、`rmarkdown` 2.31 和 Pandoc。项目自身从本地源代码以 `pkgload::load_all()` 装载。终端支持 UTF-8。各项外部比较的依赖不用随 spatioSDM 一起安装。

| 对照 | 版本与复现定位 | 实际使用 |
|---|---|---|
| [drmr](https://github.com/pinskylab/drmr/tree/d9f6d6753eaa01c01d7e8a656ed5500531abdb2d) | v1.1.3 源码归档 MD5 `299dadea99d7fc9ecbd7bee5f40218d4` | cmdstanr 1.0.0，CmdStan 2.40.0，instantiate 0.2.4，posterior 1.8.1。调用 `fit_drm` 和官方 `predict` |
| [mrangr](https://popecol.github.io/mrangr/) | 1.0.2，Windows 归档 MD5 `63486a0c4cda63722d1fbe72fac879ae` | rangr 1.0.10。调用 `initialise_com` 和 `sim_com` |
| [geohabnet](https://cran.r-project.org/package=geohabnet) | 2.3，Windows 归档 MD5 `906d10241c42521abc415e23ab263e34` | 调用 `sean`、`neg_expo`、`inv_powerlaw`，保留原分辨率。terra 提示聚合因子全为一，未二次聚合 |
| [TreeMig R](https://gitlabext.wsl.ch/TreeMig/treemig-r/-/tree/7b2e4baf16b489bb8e7c66701f16a9224f95a8c7) | R 包 0.3.1，源文件 main ZIP 的提交号见链接，MD5 `e928608eac43eb2f64e48598c006a132` | `newConfig` 和 `runTreeMig` 调用归档内的 TM.exe v2.0，MD5 `b8a28598f3dbde6e84cff910eae49677` |

drmr 的 [v1.1.3 安装说明](https://github.com/pinskylab/drmr/blob/v1.1.3/README.md) 举例用较早的 CmdStan。本次 Windows 运行把原 Stan 源文件放在已安装包的 `bin/stan` 内，通过 CmdStan 的 make 构建所需的 `drm.exe` 和 `predict.exe`。没有更改模型方程。环境变量 `CMDSTAN` 指向 2.40.0 根目录，动态库查找路径包含 `stan/lib/stan_math/lib/tbb`。本机 GCC 15.2 与 GNU make 使用 `O=1`、`PRECOMPILED_HEADERS=false`、`CXXFLAGS+=-g0`、`IS_UCRT=false`、`runtime=mingw15.2.0` 和 `arch=intel64`。其他环境按官方方式编译，先用一个任务运行完整预测再批量启动。不同编译器、库版本与随机数实现可能影响模拟、抽样诊断和结果末位。TreeMig 在其他系统的可执行程序不一定与本次完全相同。

### 运行顺序

| 阶段 | 作用及检查点 |
|---|---|
| `prepare` | 下载或检查 BioTIME、NEON、阿尔高，读取 AHMbook。若已有指定版本的 BioTIME 主 RDS、元数据和文献，设置 `BIOTIME_CACHE` 为该目录。RDS 有 11,989,233 行，读取时需要足够内存 |
| `main first other` | 运行主清单、首份清单和其余四个监测计划。每个对象把 `train` 与 `test` 分开传递 |
| `geo mrangr drmr neon` | 前三步运行官方包，每次保存一份小型预测。最后读入并按共同外层目标计分。先看[官方适配](official.R)与[方案](protocol.md) |
| `extend-main extend-other extend-neon stages` | 只在训练内做时间和区域校准，另跑多物种阶段、无竞争及无休眠情景 |
| `wood` | 下载马来西亚、英国和美国三个森林档案。用 openpyxl 只读解析 SAFE，计算 SCBI 的匹配和新增 |
| `inputs tree records zurich` | 提取三个固定 TreeMig 输入。服务器不支持区间下载时，下载[完整示例包](https://doi.org/10.16904/envidat.531)后用 `python docs/colonisation/tree_inputs.py ../spatio-run path/to/exampleapplicationstreemig.zip`，从 tree 继续。模拟结束再读取 Info Flora v1.31 的 16,441,739 条原始记录，评分用真实档案 |
| `north fia replay input-south south input-midwest midwest` | 三批 FIA。北部原模型及新增起点回算分开。读取[75 个文件的 SHA-256](fia-sha256.csv)，若在线文件已变更，严格复算须取得匹配快照。使用新版资料时在新目录显式运行 `fia.py ROOT --fresh`，南部另加 `--south`，中西部另加 `--midwest`，检查新清单并独立报告。不能把新快照当成本次复算 |
| `rep-prepare rep-geo rep-mrangr rep-drmr rep-score` | 第二批动物计数按[复核设计](replication.md)拟合。7 项研究，14 个任务 |
| `points-prepare points-drmr points-score` | 对前一步因栅格冲突的项目保留原坐标，9 项研究，18 个任务。只在双方都能接受相同点坐标时比较 |
| `open overlap turnover` | [调查覆盖](open.md)的额外选项和事后回放。用归档正记录的地点交集检查 77 个已评分研究编号（此前 23 项与本次 38、7、9 项），不导出位置。按基年与未来检出拆分误差 |
| `report audit credit check limits explore` | 重新汇总并检查计分范围和概率守恒，导出引用，独立核对配对结果，复算官方对照的证据边界，在工作目录生成报告和 tables |

若分批，`run.R ROOT drmr 1 2` 仅算 NEON 第 1、2 个任务，`replicate.R ROOT drmr 1 2` 仅算第二批相应任务。geohabnet 同样按单任务编号。mrangr 两个物种成对运行，任务编号只传入每对中的奇数。原坐标调查用 `replicate.R ROOT drmr --points 1 2`。NEON 有 64 个任务，栅格复核有 14 个，原坐标复核有 18 个。三批缓存分别放在 `predictions`、`replication` 与 `points`。已有拟合自动跳过，读入评分时核对任务标识。改变软件版本、输入、分支或种子后应使用新目录，不能依靠标识核对发现所有配置变化。每组随机种子从 $410000+100i$ 开始，$i$ 为批次中的任务序号，mrangr 同种子比较有无竞争。预测用样地自身历史或训练区先验，未调查区不回填标签。

### 发布批次的运行记录

本轮合计 96 个 drmr 任务（NEON 64、栅格复核 14、原位置 18），按预定诊断共追加 15 次抽样。最终 92 个达标，主表包含所有任务。mrangr 共完成 39 对物种，每对各有两种相互作用配置。geohabnet 共 78 个任务。运行中的两次 mrangr 分批进程在写完各自最后一对结果后，读取脚本末尾时报告解析错误。同期在该入口加入了原坐标分支。复查了入口解析、按不变的适配器重启栅格批次、读取全部 7 个复核缓存并核对任务标识。没有用模拟替身或删除任务来填补错误。若更改正在使用的脚本，应在不同的工作树中进行。

从相同原始记录重新拟合时，模型诊断可能受环境影响。先核对[39 项自动检查](tables/audit.csv)，再核对分组结果。发布版本的 Python 复算覆盖 7,702 个工作流、区域、指标和方法对的组合。

## 表格和模型索引

主表 [paired.csv](tables/paired.csv) 中，`risk` 为 `challenger` 的风险，`reference` 为 `model` 的风险。正的 `improvement` 等于后者减前者，`relative_pct` 再除以后者并乘 100。若对照为零，百分比留空。每对只用两边都有结果的同一调查。胜数为严格小于。`units` 为项目数，在 NEON 为野外站数，在 FIA 为州数。`tasks` 是项目与物种组合数。两种计数都不是独立研究个数。

| 结果 | 解读 |
|---|---|
| [fold-scores.csv.gz](tables/fold-scores.csv.gz) | 最细公开层级为项目、物种、折、区域、期次和方法的汇总。n 为组内地点数，positive 为地点检出比例之和。无逐站标签。time 为原站的未来，region 为全史遮蔽的区域未来。horizon 表示第几次目标调查，lag 表示与基年的间隔。FIA、BunceUK、SCBI 的年份字段表示轮次，实测日期见相应方案 |
| [scores.csv](tables/scores.csv) · [by-period.csv](tables/by-period.csv) · [by-project.csv](tables/by-project.csv) | 可用样本上的全期、逐期和项目平均。先平均站点，在有重复访问时每个站年先平均访次的 Brier 损失。再平均目标期、折、物种和项目。缺一侧预报时方法各自的总表不一定可直接相减，比较优先用配对表 |
| [selection](tables/selection.csv) · [replication-selection](tables/replication-selection.csv) · [points-selection](tables/points-selection.csv) · [overlap](tables/overlap.csv) · [neon-selection](tables/neon-selection.csv) | 主试验及复核筛选、共用归档位置、NEON 调查覆盖。`replication_distinct` 是去掉与当时已纳入的项目有完全相同坐标后的子集。`points_distinct` 对全部 77 个项目做同样筛选。主试验 first 为同样任务换用年度首份清单 |
| [gains](tables/gains.csv) · [primary-inference](tables/primary-inference.csv) · [dependence](tables/dependence.csv) · [cluster-sensitivity](tables/cluster-sensitivity.csv) | 主试验配对增益、保留权重的有限样本检验、不同的依赖分组及其敏感性。项目剔除结果为压力测试 |
| [official-diagnostics](tables/official-diagnostics.csv) · [replication-diagnostics](tables/replication-diagnostics.csv) · [points-diagnostics](tables/points-diagnostics.csv) | 三组官方运行记录。drmr 的 retained 标识实际用于评价的抽样，reliable 表示通过全部诊断。后缀 _converged 只用通过的物种。重试是同一任务的另一轮拟合。三张 time 表按任务去重，记录并行进程中各任务耗时之和，不能当作整机墙钟时间或相对加速倍数 |
| [open-diagnostics](tables/open-diagnostics.csv) · [turnover](tables/turnover.csv) · [分期](tables/turnover-by-period.csv) · [分项目](tables/turnover-by-project.csv) | 来源覆盖、四类检出转移的带符号 Brier 贡献与组均值偏差。公式见[推导](proof.md)。分解在预测锁定后进行 |
| [panel-selection](tables/panel-selection.csv) · [panel-weights](tables/panel-weights.csv.gz) | 每组训练期内的模型权重和可用验证对。仅用于历史收缩、原状态和数量过程的组合。无有效对时回退等权 |
| [treemig-process](tables/treemig-process.csv) · [zurich-effort](tables/zurich-effort.csv) · [zurich-prevalence](tables/zurich-prevalence.csv) | 苏黎世模拟指标与档案记录分别统计。模拟没有充当调查真值 |
| [stem-components](tables/stem-components.csv) · [stem-sensitivity](tables/stem-sensitivity.csv) | SCBI 个体链接和补充分解，及最高丰度树种影响 |
| [北部](tables/fia-selection.csv) · [南部](tables/south-selection.csv) · [中西部](tables/midwest-selection.csv) | 各州样地数、遮蔽县数和调查时间间隔。对应的 fits 表为估计参数。[中西部分解](tables/midwest-attribution.csv)保留有记录与无记录地块的带符号贡献 |
| [joint-limits](tables/joint-limits.csv) · [joint-witnesses](tables/joint-witnesses.csv) | 追加分析。对每个方法对同时使用两区分差，计算在两区均不优时产生同一分差表的最大概率。见[命题 7](proof.md)。分组为 source 时保留来源簇，individual 时分开所有项目或野外站。该值不可当作实际检验 p 值 |
| [audit.csv](tables/audit.csv) | R 端独立计算、屏蔽、样本、权重、情景和公式核查。脚本不使用任何原始文件之外的外部服务来计算误差 |

`brier` 是预测单次检出或一次普查有记录的概率平方误差。`count_mse` 比较期望计数，`log_count_mse` 比较 log(1+计数) 与 log(1+期望计数)。`retained_mse` 和 `recruit_mse` 分别对相邻轮次的匹配与新增记录计分。`absent_start` 和 `present_start` 只按基年实测状态分层，在未知区只作事后评分。某层没有记录时保留缺失。`mean_p` 与 `prevalence` 分别为平均概率和检出比例。

`top20` 是每个任务 20% 向上取整的计划访查数，`found` 和 `gains` 为分摊同分后命中数与实测新增数。`recall` 按所有新增事件合并，不能与项目等权 Brier 混为一种权重。`found_event` 和 `event_recall` 则按联合事件排序。未进行某项测算的单元格保持空白。缺访与观测为零在所有输入里分开。

### 代码标签

- `patch` 为状态更新。只用出现的版本是 `no_abundance`。监测史只有二值时 `patch` 本身即为二值版本。`panel` 是训练侧校准组合。`renewal` 是仅按调查次数推进的计数模型，`linked` 另用匹配数。
- `history` 为向适宜性收缩的历史均值，`habitat` 为静态参考，`carry` 为硬延续，`dual` 和 `window` 为原方法的双尺度及窗口指数传播。`exponential` 是在新过程中只替换图。`no_flow` 仅移除动态邻域输入，`no_spatial` 另移除图平滑的适宜性，`no_survival` 禁用原地延续并重拟合，`no_colonisation` 在同一已拟合对象上禁止新建群。
- `open` 和 `filled` 分别把 `source_prior` 设为 1 和 0。两者都允许未覆盖区域获得背景输入。只有前者收缩已有来源。默认 `patch` 不补齐。
- `geo_calibrated` 使用 geohabnet 的节点强度加训练校准。`geo_exp_patch`、`geo_power_patch` 仅将其图接到本包中。`mrangr` 的基准情景为零种间作用。`stages` 按接收端压力推演阶段，`transport` 按迁出端分配。关键参数见 [official.R](official.R)。
- `flow`、`passive`、`no_bank` 为 TreeMig 情景前缀，后缀分别代表观察校准、增加调查史、增加状态更新。详见 [zurich.R](zurich.R)。
- `census_wave` 按轮次分离留存与补充，`census` 使用实测年间隔。`census_background` 只用全区补充率，`census_no_flow` 不用邻域，`census_empirical` 混合训练末期状态，`census_global` 只把起点改成等权，`empirical_no_flow` 同时去掉邻域，`empirical_static` 冻结混合起点。`census_grouped` 只引入分批进入。

### 包本身的检查

```sh
Rscript --vanilla -e "testthat::test_local('.', stop_on_failure=TRUE)"
R CMD build .
R CMD check --no-manual spatioSDM_0.2.0.tar.gz
```

软件包自动测试只需要自带的小样本和合成输入。研究脚本和官方包不进入 R 包的构建产物。核对真实数据结论时需另外使用上面的结果表或完整运行器。
