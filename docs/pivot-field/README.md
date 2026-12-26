# 德国 Westerholz 野外蓝山雀相邻繁殖年巢间距离

从项目根目录运行。脚本只依赖 R 自带功能。首次运行将两个 CSV 存入 `file.path(dirname(tempdir()), "spatioSDM-pivot-field")`，可用 `cache` 参数指定其他目录。每次读取都核对 Zenodo 给出的 MD5。输出列与 `docs/transferable-field/prepare.R` 相同。

```r
source("docs/pivot-field/prepare.R")
x <- prepare_pivot_field()
with(x, table(dataset, year))
aggregate(group ~ dataset + series, x, function(g) length(unique(g)))
stopifnot(nrow(x) == 257L, sum(x$distance == 0) == 49L)
```

## 研究站与实测端点

Peter Santema、Bart Kempenaers 的[论文](https://doi.org/10.1093/beheco/arac111)及[野外方法和繁殖扩散定义](https://pmc.ncbi.nlm.nih.gov/articles/PMC9918859/)记录了德国巴伐利亚 Landsberg am Lech 附近 Westerholz 森林蓝山雀 *Cyanistes caeruleus* 的六个繁殖季。研究人员用植入式被动标签识别个体，跟踪 277 个巢箱并记录繁殖。用 [Zenodo 7329280](https://zenodo.org/records/7329280) 中的繁殖个体表 [bri.csv](https://zenodo.org/records/7329280/files/bri.csv?download=1) 和巢箱间米制距离表 [distance.csv](https://zenodo.org/records/7329280/files/distance.csv?download=1)。未使用访问其他巢箱的轨迹或亲子配对表。无需获取原始坐标。

1. `bri.csv` 的 1,195 行对应 761 只成鸟在 2015–2020 年的繁殖记录。每个 `ID` 每年唯一，各行均有产卵和成功离巢记录。按个体、年份排序，只取年份相差一年的同一成鸟。得到 402 对，和论文中相邻繁殖年样本总数一致。
2. 对每只成鸟保留最早符合条件的一对。先确定端点再匹配距离。作者表有 277 × 276 个有向非对角巢箱对，核验正反方向距离相等。若再次使用同一个巢箱则距离为零，其余用表中两箱间距离除以 1,000 得到千米。论文把移动超过 70 米且超出先前领地的情形归为扩散。这里估计全部巢间位移的分布，保留阈值以内的距离。
3. `dataset = "westerholz_blue_tit"`，`series = "Cyanistes_caeruleus"`，`group` 为匿名起始巢箱，`year` 是第二次繁殖的实测年份，`distance` 为千米。最终有 257 只成鸟、156 个起始巢箱、49 个零值。2016–2020 年依次为 62、52、46、46、51 只。

## 独立性与适用范围

同物种的旧研究站为英国 Wytham 及法国 Dmuro、Emuro、Epirio、Rouviere。Westerholz 是不同地区的独立站点。尚未发现与旧站的重复观测。已排除 [Wytham 大山雀](https://zenodo.org/records/5016967)及 [Wytham 蓝山雀](https://zenodo.org/records/5004866)的附加表，以免把同站的研究重复计数。

繁殖伴侣可能共享起点和终点。257 只鸟涉及 222 个起始箱与年份组合，其中 35 对记录同年同起点，17 对还共享终点。按起始巢箱留组可以保护上述共同起点。按时间前推则允许已知巢箱在后年再次出现。该站只能作为一项研究。仅观察到研究区内连续两年有记录的成功繁殖者，离开监测区、未繁殖、繁殖失败和漏检均可能导致选择偏差。不能把这组距离解释为出生地至首个繁殖地的距离，也不能据此估计所有个体远迁的概率。

## 未纳入的长期站点

[西班牙斑姬鹟档案](https://doi.org/10.20350/digitalcsic/9933)的目录列出了个体、年份与巢箱位置，下载原表多次返回 HTTP 504。[芬兰 Oulu 柳山雀档案](https://doi.org/10.23729/fd-45e5cfd6-a464-3c69-9c7f-31d32310f8b5)要求另行申请访问许可。两者均未取得可复核的个体记录，不计入样本。筛选未使用任何模型得分。
