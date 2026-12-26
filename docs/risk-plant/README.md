# 三项新的植物传播野外试验

共 891 条距离，其中 52 条为零。三项研究共有 43 个可整组留出的投放批次、样地或田块。每个系列单独拟合，跨条件共享一块样地时全研究统一分折。资料筛选只依据研究身份、实测终点、单位和分组，脚本不拟合模型。

| 研究 | 观测数 | 距离范围（米） | 系列及分组 | 训练 / 测试记录数 |
|---|---:|---:|---|---:|
| Galvez2022 | 151 | 0.4–44.1 | 高、低豹猫密度区各 7、10 个有终点的投放批次 | 97 / 54 |
| Sunyer2013 | 210 | 0–20 | 两种栎树 × 三种气味处理，共 20 个样地 | 93 / 117 |
| Lenda2018 | 530 | 0–118.3 | 平地、坡地各 3 个田块 | 273 / 257 |

## 复现与分组

在仓库根目录运行。需要 R 包 `readxl` 及可读 RAR 的 `bsdtar` 或 `tar`。本机用 Windows 自带的 `tar.exe` 验证通过。只有 GNU tar 的 Linux 环境可安装 `libarchive-tools`。原件缓存在系统临时目录下的 `spatioSDM-risk-plant`，可以传入 `cache` 自定路径。脚本每次核对文件 MD5，仅从压缩包提取并复核 `acorns.xls`。默认输出 `dataset, series, group, distance, year`，距离为千米。各试验只有单次或无法逐条标年的观测，`year` 全为整数型缺失。

```r
source("docs/risk-plant/prepare.R")
d <- prepare_risk_plant()
stopifnot(identical(d, prepare_risk_plant()))
d$train <- as.logical(ave(seq_len(nrow(d)), d$dataset, FUN = function(i) {
  g <- d$group[i]
  match(g, sort(unique(g), method = "radix")) %% 2L
}))
stopifnot(!anyDuplicated(unique(d[c("dataset", "group", "train")])[c("dataset", "group")]),
          all(table(d$series[d$distance > 0], d$train[d$distance > 0]) > 0L))
print(xtabs(~ series + train, d))
print(xtabs(~ series + train, unique(d[c("dataset", "series", "group", "train")])))
```

表中数量按各项研究内组号字符串的字节序排序，奇数位训练，偶数位测试。10 个系列两侧均有正距离记录。Sunyer 有些样地只有部分系列能测得距离，若分系列重新排序，会将同一样地的不同物种或处理拆到两侧。上述分法避免了这个问题。Lenda 平地只有 1 个训练田块、2 个测试田块，坡地相反，组间不确定性大。留出一个批次也无法排除动物在相邻批次间活动，各组不能视作彼此统计独立的研究。

## 观测口径与局限

**Galvez2022**。Gálvez 与 Hernández 在巴拿马跟踪中美洲刺豚鼠搬运的 *Attalea butyracea* 棕榈种子。[论文](https://doi.org/10.1093/beheco/arac008) 和 [Dryad](https://doi.org/10.5061/dryad.9p8cz8wj2) 的方法说明规定在投放点周围 45 米内寻找标记。这个半径限制可观测范围，范围内也可能漏检。2019 年雨季和延续到 2020 年 1 月的过渡期按同一风险区合并，两个区域各只有一个研究地点。

- [Zenodo 5914383](https://zenodo.org/records/5914383) 的文件清单把 b 与 c 的用途对调。按实际表头与变量字典读取 b 表的 `distance`，单位米。400 枚种子各有唯一编号，151 条有效距离与局部坐标模长相符，未测得的 249 条不填零。
- 按种子编号联结投放表 a 的 `set`。编号 300 在 a 表归第 1 批，在 b 表归第 2 批，采用 a 表后两批各 20 枚。所有有终点的种子每个连续 20 号编号段都只对应一个投放批次。编号 387、879 的 a 表搬运状态为 0，但 b 表有距离与坐标，均保留并标明冲突。
- 论文结果段写低、高密度区分别追踪 100、44 枚，距离表实际为 101、50 枚。原表分别得到 5.84 ± 7.05 米及 5.88 ± 6.00 米（均值 ± 样本标准差），四舍五入与论文一致。使用可核验原表全体有距离记录，不猜测作者筛选了哪些个体。

**Sunyer2013**。[论文](https://doi.org/10.1111/1365-2435.12143) 在西班牙 Collserola 自然公园的 20 个样地各放置 18 枚标记橡果。实验覆盖 *Quercus ilex* 和 *Q. pubescens*，每个物种分别设清水、灵猫、鼠类气味处理。与既有 [MoranLopez2016 的供种树与景观管理实验](https://doi.org/10.1111/oik.02884) 为不同的研究设计与档案。

- 从 [Dryad](https://doi.org/10.5061/dryad.763bh) 的 [Zenodo 4954764](https://zenodo.org/records/4954764) 镜像读取 `acorns.xls` 的 `aglans` 表。360 个唯一 `code` 只取首次 `distance_1 (cm)`，除以 100 得米。未处理的 137 枚及已移走却无首次距离的 13 枚均不补值。论文描述有 11 枚移走后未找到，首距缺值与最终失踪不是同一统计口径。
- 187 条正距离和 23 条明确记录为 0 的首次处理均保留，含 22 枚原地被食及 1 枚未标注具体类别的 `17C4`。目标是处理后首次记录到的位置，含原地处理与取食。不能把它解释为存活种子的传播或定殖距离。

**Lenda2018**。[论文第 2.5、2.6.3 节及图 6b](https://besjournals.onlinelibrary.wiley.com/doi/pdf/10.1111/1365-2745.12827#page=13) 研究波兰南部农田中 *Juglans regia* 核桃经重力和天气造成的二次移动。只取 2016 年涂苦味漆、逐一编号的真实核桃，排除 2010 年木球实验。与此前西班牙喜鹊搬运核桃的试验地点、传播机制及档案均不同。

- [Dryad](https://doi.org/10.5061/dryad.v57t0) 的 [Zenodo 4936430](https://zenodo.org/records/4936430) 镜像中，`Passive_dispersal.xls` 的 `Data` 表有 600 个不同 `Walnut_ID`。按 `Explanations` 使用实测起点到终点的 `Net_distance`（米），排除无终点的 70 枚，保留 29 条零距离。100 米是投放点距林缘的距离，不能当成搜索上限。
- 11 条净位移存在中间步长缺失。其余 519 条按 12 段和终点各允许 0.05 米舍入误差检查几何约束，2 条净位移大于步长总和，18 条最长一步大于其余各步加净位移之和。无法确认错误发生在哪一列，沿用论文的 530 条实测净位移，不用步长重建或替换。这项研究存在原始数据一致性风险。
