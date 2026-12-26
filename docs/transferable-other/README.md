# 跨年幼体位移及两个补充观测

[prepare.R](prepare.R) 从不同来源提取三组实地记录，均按每个个体一次、距离以千米计。主表只含项圈蜥。另两项有不同的观测终点，单独调用。选取和核验过程未读取模型分数。

## 复算

从仓库根目录运行。需要 `readxl`，R 无 `tools::sha256sum` 时另需 `digest`。原档按 SHA-256 核验，缓存到 `file.path(dirname(tempdir()), "spatioSDM-transferable-other")`，也可传入 `cache_dir`。空缓存重新下载和复用缓存的结果已逐项核对。

```r
source("docs/transferable-other/prepare.R", encoding = "UTF-8")
d <- prepare_transferable_other()
p <- prepare_transferable_proxy()
stopifnot(identical(names(d), c("dataset","series","group","year","distance")),
          nrow(d) == 158L, nrow(p) == 388L, sum(d$distance == 0) == 125L,
          identical(p, rbind(prepare_transferable_boards(), prepare_transferable_hel())))
with(rbind(d, p), table(dataset, year))
```

| 数据集 | 物种 | 终点年 | 个体 | 零值 | 留出单位 |
|---|---|---:|---:|---:|---|
| peck_ranch_lizard | *Crotaphytus collaris* | 2000–2006 | 158 | 125 | 34 处初捕林间空地 |
| virginia_boards | *Plethodon cinereus* | 2016–2018 | 320 | 107 | 3 个调查样地 |
| amazon_hel_parent | *Heliconia acuminata* | 1999–2009 | 68 | 0 | 5 个调查样地 |

各组在同一项目内才有意义。不同个体可以共享完全相同的五列，导出后不可再按行去重。三项的地点、物种及档案与先前工作区数据未见重复。跨年留出允许同一地点重现，按地点拆分仍可能有共享终点或邻近样地。各年不能视作独立研究。

## 主表 · 美国密苏里州 Peck Ranch 项圈蜥

Alan R. Templeton 的 [Dryad 主档](https://doi.org/10.5061/dryad.63xsj3v50)、[个体表与字典镜像](https://zenodo.org/records/6763856)及[林隙 GPS 航点](https://doi.org/10.5281/zenodo.15557864)。个体表为 CC0，SHA-256 与 2025 年更新版本一致。航点为 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)，脚本按林隙求平均位置并转为两点距离。相关论文包括 Templeton、Neuwald 与 Conley 的[年龄结构研究](https://doi.org/10.1111/acv.12809)和 Templeton、Brazeal 与 Neuwald 的[林隙间扩散研究](https://doi.org/10.1890/10-1994.1)。这些材料只计一个项目。

工作簿覆盖 1984–2014 年。6,745 行中 4,939 行有可读的数字编号，保留小数后缀以区分复用。按日期排序，仅取编号首次出现且当年仅一次标为 `New H` 的新孵化个体，去除大小写与空格差异后有 498 只。174 只在下一公历年有同号观测，仅取该年首次记录。要求重捕码为标记年后两位加 `HR` 或 `R`，165 只通过。再剔除任一端有备注问号或同日同号多行的 7 只，核对日期、年份与两端航点。对更晚年份的同号记录不作筛选。每个终点年的人数依次为 33、49、43、7、23、1、2。

依据作者的命名说明，将纯数字林隙号映射到 Stegall Mountain 的 `SM` 前缀，其他按大写编号匹配。GPS 表按制表符实际解析为九列，经纬度分别在第六、五列。去除林隙号尾部的字母分区，以同一林隙的全部航点等权平均经纬度作为代表点，按球半径 6,371 千米取大圆距离。最远约 2.215 千米。同林隙记零，分区内的活动不可见。档案 GPS 基准标记为 Wake-Eniwetok，未与其他地理底图混合。

该量衡量初见幼体到次年初次再见的林隙间位移。初捕位置仅近似孵化地点，重捕不能确认首次繁殖。资料来自恢复与计划烧除背景下的重引入种群。标记确认、存活、再捕和年份不均衡会影响分布，尤其最后两年合计仅三只。按已知年份前 2/3 训练，2000–2003 年训练 132 只，2004–2006 年测试 26 只。再加起点组奇偶隔离时测试 19 只。

## 代理一 · 弗吉尼亚州红背螈

Raisa Hernández-Pacheco、Chris Sutherland、Lily M. Thompson、Kristine Grayson 的[论文](https://doi.org/10.1098/rsos.182192)、[Dryad 原档](https://doi.org/10.5061/dryad.4bq41sg)和[下载镜像](https://zenodo.org/records/4953309)，CC0。以 `edf` 表内编号为单位，样地取 `plot`。六张 `tdf` 的 50 个板号和坐标完全相同，脚本只下载第一张，核对板号与一米矩形网格。使用每只首次标记与其后最早一次再捕，按板中心计算欧氏距离，两次间隔 14–391 日。每只最多一次，终点年人数依次为 38、269、13。

1,516 行含 863 个不同编号，其中 320 个至少出现两次，252 个见于多块板。论文结果段写有 653 个重复捕获个体，该数恰为总行数减去编号数。此处依据逐个编号复算。短期活动、有限网格和重捕概率会影响位移，同板记零。按地块字节序仅 T1 为偶数组，2018 年在 T1 没有测试记录，时间及地块同时隔离时没有可评分折。

## 代理二 · 巴西亚马孙林下草本的局地亲本候选

Marina Corrêa Côrtes、María Uriarte、Maristerra R. Lemes、Rogério Gribel、W. John Kress、Peter E. Smouse、Emilio M. Bruna 的[论文](https://doi.org/10.1111/mec.12495)、[Dryad 原档](https://doi.org/10.5061/dryad.b003f)和[下载镜像](https://zenodo.org/records/4967409)，CC0。只读坐标、招募年、各年繁殖标记和 10 个微卫星位点。作者样地内的成株调查覆盖 1.26 公顷，幼苗调查覆盖中央 0.5 公顷。

700 株幼苗中 549 株十个位点均完整，459 株繁殖成体中 389 株完整。对每株完整幼苗，候选为同样地、不同编号、在招募年之前至少有一年已繁殖的成体。逐位点要求至少一个相同等位基因，成体任一等位基因缺失时该位点不排除这株候选。只有恰好一株候选且其所有位点完整时才保留。匹配时不使用空间距离，最后由样地平面坐标求欧氏距离。68 株幼苗对应 55 个候选成体。招募年按原表，为观测到幼苗的年份。

这是同地块唯一相容成体到幼苗的位移。十个位点的相容性不能单独证明亲子关系，也无法确定母本。外来亲本、误分型和抽样边界都可能影响归属。保留规则还可能偏向另一亲本未检出的个体。这一终点不宜用于直接声称种子传播距离或纯花粉距离的预测效果。

## 其他候选

法国 [Pierre Vérots 大冠螈档案](https://doi.org/10.5281/zenodo.1407907)缺可核验的塘间距离，未将塘号当作坐标。[黄腹铃蟾](https://doi.org/10.5061/dryad.q83bk3jdz)按区间编码，未用区间中点充当精确距离。[佛罗里达褐安乐蜥](https://doi.org/10.5061/dryad.70rxwdc9t)公开说明与任务吻合，但本次未取得可直接复算的原始表。
