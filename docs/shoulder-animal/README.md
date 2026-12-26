# 出生地和繁殖地之间的动物位移

[prepare.R](prepare.R) 提取 7 个独立现场项目的 2,370 条位移，保留 528 个记录零值。按同一项目内个体区分，跨年出现多次时只取最早的合格终点。北海狮由作者逐只提供遭遇史，未公开可独立核对的个体编号。未使用 GPS 步长、北美 BBL 汇编或模型得分。

## 复算与划分

从仓库根目录运行以下代码。需要 `readxl`，没有 `tools::sha256sum` 的 R 版本还需 `digest`。原始文件从下列 Zenodo 档案下载，按脚本中的 SHA-256 校验，默认保存在 `file.path(dirname(tempdir()), "spatioSDM-shoulder-animal")`。两次独立下载后主表通过 `identical` 核验。北极燕鸥为 CC BY 4.0，归属和转换见下。其他数据档案标注 CC0。

```r
source("docs/shoulder-animal/prepare.R")
x <- prepare_shoulder_animal()
timed <- x[!is.na(x$year), ]
stopifnot(nrow(x) == 2370L, nrow(timed) == 2335L,
          sum(x$distance == 0) == 528L, length(unique(x$dataset)) == 7L)
with(timed, table(dataset, year))
```

每个 `dataset` 对应一个 `series`。固定分组使用全表，`group` 仅在本序列内定义。跨年检验先取 `timed`，每次只用严格早于目标年的训练记录。`year` 是可确定的观测终点年，出生队列和标记年不能代替它。`distance` 以千米计。出生群或巢址可能跨年重复，年份留出不能同时保证地理外推。多个个体可对应同一组、年份和距离，不应对导出五列再次去重。

| 项目 | 个体 | 分组依据及组数 | 零值 | 有年个体 | 终点年 |
|---|---:|---|---:|---:|---|
| crested_ibis | 193 | 出生队列 20 | 0 | 167 | 1999、2001–2017 |
| arctic_tern | 267 | 出生群 3 | 216 | 267 | 2005–2007、2009–2022 |
| wytham_blue_tit | 447 | 育雏巢箱 297 | 1 | 447 | 2005–2009 |
| swiss_tawny_owl | 153 | 育雏窝次 112 | 1 | 144 | 2006–2011 |
| florida_snail_kite | 127 | 出生湿地 16 | 0 | 127 | 2002、2004–2013 |
| montagus_harrier | 814 | 初始巢址 629 | 0 | 814 | 2008–2013 |
| steller_sea_lion | 369 | 出生群 4 | 310 | 369 | 2002–2015 |

## 巢址距离

**朱鹮。** Yuanxing Ye 发布的[原始数据](https://doi.org/10.5061/dryad.zw3r2286r)及[下载档案 4075482](https://zenodo.org/records/4075482)。Ye、Simone Santoro、Zitan Song、Canshi Hu、Zhi Zhang、Baoping Qing、Chao Wang 和 Changqing Ding 的[论文](https://doi.org/10.1093/ornithapp/duac042)将 `dispDist` 定义为中国朱鹮出生巢至首繁巢的距离（千米）。193 个唯一环号都保留。44 只被归为原巢区繁殖，实际巢间距离仍然大于零。逐行校验 `log10(1 + dispDist)`，误差小于 10⁻⁹。有年记录满足 `dispYear = natYear + ageDisp`，另外 26 条缺失，不补年。

**英国蓝山雀。** Sarah C. L. Knowles、Matthew J. Wood、Ricardo Alves、Ben C. Sheldon 的[数据](https://doi.org/10.5061/dryad.cd423)、[下载档案 4988498](https://zenodo.org/records/4988498)和[论文](https://doi.org/10.1111/1365-2656.12154)。Wytham Woods 的 447 个环号各一次，按育雏巢箱分组。使用 `Natal.dispersal.distance..m.` 除以 1,000，从实际育雏巢到首次被捕获繁殖的巢。逐条用两端平面坐标复算，最大误差小于 0.00000051 米。育雏巢有时不同于遗传亲本巢。终点为 `recruit_capture_YEAR`。与既有法国四地蓝山雀同种，地点和监测项目不同。

**瑞士灰林鸮。** Guillaume Emaresi、Pierre Bize、Res Altwegg、Isabelle Henry、Valentijn van den Brink、Julien Gasparini、Alexandre Roulin 的[数据](https://doi.org/10.5061/dryad.vq542)、[下载档案 4983650](https://zenodo.org/records/4983650)和[论文](https://doi.org/10.1086/674444)。`Tawny owl Dispersal distance recruits.xlsx` 记录离巢巢箱至首次繁殖巢箱。170 行共 159 个环号。按环号、距离、年度、窝号去完全重复，排除无距离的 3 环和同环有不同距离的 3 环，其余 153 只按原米值换算。最大 23.63 千米与原文一致。原文比较实验扩大和缩小窝的 131 只，本表纳入所有能核对的招募个体，包含其他窝和 1 条零距离。作者给出 `YEAR`，从 `BroodID` 末四位核对出生年。9 条两年相同，终点年存缺失。与已有芬兰灰林鸮同种，监测群体及实验不同。

**佛罗里达蜗鸢。** Robert J. Fletcher、Ellen P. Robertson、Rebecca C. Wilcox、Brian E. Reichert、Wiley M. Kitchens、James D. Austin 的[数据](https://doi.org/10.5061/dryad.p834j)、[下载档案 4960593](https://zenodo.org/records/4960593)和[论文](https://doi.org/10.1098/rspb.2015.1545)。取 `nests_success_data for Dryad.csv` 的 `distmoved`（千米），使用 `Year.NP..x`。864 个复访行中只取 `nestorder == 1`，合并同一巢的复访后得到 146 个独立编号，19 条缺距离。未用后续繁殖替补，也未使用候选湿地选择表的变换距离。127 条均为跨湿地迁出。此样本受可监测巢、繁殖结局表覆盖及跨湿地筛选影响，不能估计整个种群的留居比例。

## 繁殖季再见和群址距离

**法国蒙氏鹞。** Joël Chadoeuf、Alexandre Millon、Jean-Luc Bourrioux、Thierry Printemps、Benoit Van Hecke、Vincent Lecoustre、Vincent Bretagnolle 的[数据](https://doi.org/10.5061/dryad.g4n5q)、[下载档案 5004182](https://zenodo.org/records/5004182)和[论文](https://doi.org/10.1111/2041-210X.12872)。`unicapt.txt` 是作者筛选的雏鸟标记与后续繁殖季再见记录。仅解析已校验的数据字面量。用 6,371 千米球半径和半正矢公式计算 `Lat_marq/Lon_marq` 至 `Lat/Lon` 的大圆距离。1,215 行的中位数 31.86 千米、最大 626.79 千米，按千米四舍五入与论文的 32 和 627 一致。各 `codeobstot` 出生巢坐标一致，每年最多一次。每只只取最早 `Date`，共 814 只。不能确认每次再见时均已繁殖。监测边界、观察强度及回归率均可影响距离分布，未用论文模型校正距离。

**英国北极燕鸥。** Chris P. F. Redfern、David Steel、Paul G. Morrison 的[论文](https://doi.org/10.1111/ibi.13444)及 Christopher Redfern 的[原始数据与说明，CC BY 4.0](https://doi.org/10.5281/zenodo.16918052)。合并两个 `NESTING` 表的 273 个唯一环号，排除不在巢上捕获的另一张表。用论文给出坐标的 Inner Farne、Brownsman、Coquet Island 三处群址，以同一半正矢公式重算从雏鸟标记群到成年巢上重捕群的大圆距离。6 只来自论文没有给出经纬度的 Long Nanny，未用附近地名代替。原表可获得的环号总数少于正文汇总表，没有补造缺失的记录。成年重捕年满足出生年加年龄。重捕时点未必是首次繁殖。Coquet Island 坐标仅到百分之一度，2020–2022 仅有该岛重捕。零值只表明同群，组数少且努力量随地点和年份变化。

**阿拉斯加北海狮。** Kelly K. Hastings、Lauri A. Jemison、Grey W. Pendleton、Kimberly L. Raum-Suryan、Kenneth W. Pitcher 的[数据](https://doi.org/10.5061/dryad.48j0m)、[下载档案 5013351](https://zenodo.org/records/5013351)和[论文方法与表 2](https://doi.org/10.1371/journal.pone.0176840)。仅取 `SEAK.prn`，不叠加同项目岛内分表 `FI.prn`。每行一只雌性，15 个字符对应 2001–2015 年。研究者在首次发现携幼的前一年人为写入出生地。故首个非零码为出生群，紧邻下一位为首次观察携幼的产仔地。那一位所在的年才作为终点。369 行与论文人数一致，41 条与其他行具有相同的历史和出生年，没有个体环号，不能独立验证身份，也不能据此合并。

正文 F、H、W、G 四个出生群各有 220、67、60、22 只，档案只有 F、H、W、V，人数一一对应。V 的 22 只首次产仔均在 V，与正文 Graves Rock 完全留居一致。唯一只出现在后续产仔位置的 Z 由排除法对应无幼体标记的 Biali Rock。这两项对应为据论文与档案作出的推断。地点取[美国政府 2024 年 50 CFR 第 226 部分表 1、表 2](https://www.govinfo.gov/content/pkg/CFR-2024-title50-vol10/xhtml/CFR-2024-title50-vol10-part226.html)，表 1 的 Forrester 和 Hazy 各有两端，逐坐标取中点。White Sisters 用表 1 单点，Graves Rock 和 Biali Rock 用表 2 同名地点单点。由群址参考点计算大圆距离，最大 423.62 千米，精度限于群址。310 条同群记零。首次观察携幼不能保证是第一次生产。

## 单列与排除

`prepare_shoulder_houbara()` 单独返回摩洛哥北非鸨 167 行，按 14 处释放地分组，不并入主表。Loïc A. Hardouin、Alexandre Robert、Marie Nevoux、Olivier Gimenez、Frederic Lacroix、Yves Hingrat 的[数据](https://doi.org/10.5061/dryad.3523q)、[下载档案 4978115](https://zenodo.org/records/4978115)和[论文](https://doi.org/10.1111/1365-2664.12302)。使用 `settlement_distance.xlsx` 的 `Settlement_Distance`，按原文量级采用千米。终点为雌性首巢或雄性首次展示地。`YearR` 是释放年。原档 167 个唯一编号多于论文连续追踪的 86 只，无法对应同一分析子集，单位也未在列名明示。与原加那利群岛项目同种不同地。

上述七个主项目的公开作者名单相互没有重叠，亦未发现与旧档案共享样本的证据。跨项目个体身份无法穷尽核对，尤其不宜把同种异地视为独立物种重复。北象海豹只有出生队列汇总计数，野猪为初捕至死亡距离，潜鸟原档下载中断未通过校验，均未纳入。
