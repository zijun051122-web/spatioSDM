# Portal 啮齿动物的样方内重捕位移

美国亚利桑那州 Portal 实验提供一个独立研究、三个物种序列。估计对象是满足质控、连续两次合格捕获均在同一样方的已重捕个体，其两个捕获站之间的直线位移。一个作者定义的个体只贡献一次。种间共享样地和调查流程，不能当作三个独立研究。

## 来源和复算

使用 [PortalData 6.133.0 固定快照](https://github.com/weecology/PortalData/tree/a72d6f619059a2eec380a3888480eb7bf708cd4b)，数据为 CC0，见[项目 DOI](https://doi.org/10.5281/zenodo.1215988)、[啮齿动物数据说明](https://github.com/weecology/PortalData/blob/a72d6f619059a2eec380a3888480eb7bf708cd4b/Rodents/README.md)和[现场方法](https://github.com/weecology/PortalData/blob/a72d6f619059a2eec380a3888480eb7bf708cd4b/SiteandMethods/Methods.md)。

从仓库根目录运行，仅需 R 自带包。

```r
source("docs/population-portal/prepare.R")
x <- prepare_population_portal()
with(x, table(series, distance == 0))
s <- portal_support(x$group[1], x$start[1])
stopifnot(all(vapply(seq_len(nrow(x)), function(i) {
  d <- portal_support(x$group[i], x$start[i])
  length(d) == 48L && all(d > 0) && all(diff(d) > 0) &&
    (x$distance[i] == 0 || x$distance[i] %in% d)
}, logical(1))))
```

默认将六份 CSV 写入 `file.path(dirname(tempdir()), "spatioSDM-population-portal")`，可指定 `cache_dir`。缺失时先取固定提交的原始 CSV，再尝试主分支的相同文件，均须通过脚本中的固定 MD5。原始文件服务不可用时，脚本改取 [GitHub 固定 ZIP](https://codeload.github.com/weecology/PortalData/zip/a72d6f619059a2eec380a3888480eb7bf708cd4b)。已有 ZIP 时可用 `prepare_population_portal(cache_dir = tempfile(), archive = "PortalData.zip")`。脚本核对压缩包末尾的提交号和各 CSV 的 MD5。缓存文件若与固定版本不符，会停止并报告路径。

## 取数规则

1. `Portal_rodent.csv` 共 79,828 条。只取 `period > 0`、`pit_tag == TRUE` 且有作者跨年个体 `id` 的记录。按 `period, plot` 唯一连接 `Portal_rodent_trapping.csv`，要求日期相符、`sampled == 1`、`qcflag == 1`（至少一年质控）和 `effort == 49`。先在所有合格物种中排除对应多个物种的同一 ID，再按 `Portal_rodent_species.csv` 选 PP、DM、PB，得到 32,476 条。
2. 按 `Portal_rodent_datanotes.csv` 和现场方法检查数字列 `note1`。数据说明一处写作 `Note2`，实际 `note2` 和 `note3` 为新标记符号。只保留 `note1` 为空或 1、12、16、17，分别容许部分非位置字段缺失、体尺疑点、据 PIT 回填性别或物种、陷阱内产仔。剔除缺站号、列在 `Portal_suspect_stakes.csv` 中的记录，以及 `note5` 非空的逃逸、移除、死亡记录。剩余 31,173 条。
3. 使用 `Portal_UTMCoords.csv` 中 `type == "stake"` 的 1,176 个站点记录。要求每个样方的 7 × 7 站号完整、坐标互异且所有 `flag == 0`。样方 1 的 55 号重复、54 号缺失，样方 18 和 24 分别有 9 和 1 个低精度标记。整组排除这三个样方，不猜测补点。余下 21 个样方有 28,015 次合格捕获，涉及 9,349 个 ID。
4. 每个 ID 按 `period` 排序，只考察最早两条合格捕获。4,807 个 ID 至少有两条。其中 52 个在任一端点的同一期有多条记录，另外 195 个跨样方。全部排除，不另找后续配对替换。终表 4,560 行，保留 490 个同站零值。

| `series` | 物种 | 个体数 | 同站数 | 有记录的样方数 | 第二次捕获年份范围 | 不同年份数 |
|---|---|---:|---:|---:|---|---:|
| PP | *Chaetodipus penicillatus* | 2,384 | 227 | 18 | 1993–2025 | 30 |
| DM | *Dipodomys merriami* | 1,124 | 99 | 16 | 1991–2025 | 33 |
| PB | *Chaetodipus baileyi* | 1,052 | 164 | 18 | 1996–2024 | 26 |

`dataset` 固定为 `Portal`，`group` 为字符型样方号，`year` 为第二次合格捕获的公历年，`start` 为第一次的整数站号。两端 UTM 东北坐标的欧氏距离除以 1,000 得 `distance`（km）。`portal_support(group, start)` 从站位表计算同样方该起点到其余 48 站的去重升序正距离，零值单独处理。该集合只用样方和起点，不依赖实测重捕终点或测试集频率。21 个合格样方的 1,029 个起点各有 48 个不同正距离，终表所有非零值均落在相应集合内。用 Python 对 ZIP 另行配对和直接计算坐标差，与 R 的站点矩阵查表按物种、样方、年份、起点、距离排序后逐行相符。

## 可解释范围

- 组间验证宜按整个样方留出，同一研究中物种、邻近样方和调查年份仍可能相关。按年份前推只代表依据较早完成的配对预测较晚完成的配对。
- 共有 3,256 对相隔一个 `period`，其余间隔更长，最长相隔 37 期。期号按调查次序递增，存在漏查及同月多次调查，不能换算成等长月份。首次合格捕获可能晚于首次被观察到的日期。
- 围栏、处理组、陷阱吸引力和重捕概率都会影响终点。跨样方移动、未重捕个体不在估计对象内，零只表示在原站重捕。结果不能直接解释为自然扩散率、全程路长或远距离迁移尾部。
- 固定站坐标以 2011 年测量为主，部分补测在 2017 年。跨年沿用这套布局，且历史上作者有时依据缺失标记推定满额布捕。已知设计的可行站点不保证每一站在每一期都有相同捕获机会。
