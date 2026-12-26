# 英爱异色瓢虫首次记录网格

本目录只整理[内部方案第 3 点](../risk-design.md)的观测端点。每个 1 km 格只计第一次有记录的年份。距离描述新报告位置与历史记录之间的空间关系，不能直接当作某只瓢虫的传播路径、年扩散速度或定殖日期。

## 数据与署名

- Roy, H. E., Brown, P. M. J., Harrower, C., Dean, H. J., Rorke, S. L. & Roy, D. B. (2017). [Harmonia axyridis invasion: UK distribution data 2004–2016](https://doi.org/10.5285/70ee24a5-d19c-4ca8-a1ce-ca4b51e54933). NERC Environmental Information Data Centre. © UK Centre for Ecology & Hydrology. Open Government Licence.
- Brown, P. M. J. et al. (2018). [Spread of a model invasive alien species, the harlequin ladybird Harmonia axyridis in Britain and Ireland](https://doi.org/10.1038/sdata.2018.239). *Scientific Data* **5**, 180239. [期刊原文](https://www.nature.com/articles/sdata2018239)说明记录来源、网格编码和报告强度的时间变化。

保留档案中全部满足精度要求的格，没有额外裁切国界。尽管数据题名写作 UK，资料也包含爱尔兰及海峡群岛编码。最终 16,101 个含初始年份的不同格中，15 个采用单字母格号，8 个以 WA 或 WV 开头。按作者提供的完整格号识别单元，用其提供的格中心经纬度统一计算距离。

## 复算

在仓库根目录运行，使用 R 自带包。

```r
source("docs/risk-ladybird/prepare.R", encoding="UTF-8")
x <- prepare_risk_ladybird()
stopifnot(nrow(x)==16098L, identical(names(x), c("year","near","radial")))
table(x$year)

# 可选的全量穷举复核
stopifnot(identical(x, prepare_risk_ladybird(exhaustive=TRUE)))
```

默认缓存位置为 `file.path(dirname(tempdir()), "spatioSDM-risk", "lady.zip")`。缺失时下载 [EIDC 数据包](https://data-package.ceh.ac.uk/data/70ee24a5-d19c-4ca8-a1ce-ca4b51e54933.zip)。数据包中的访问日期可变，故每次核验内部制表符文件 `data/Harmonia_axyridis_UKDistribution_2004to2016.txt` 的字节数 7,319,142 和随包 `data/checksum.hash` 给出的 MD5 `38e72ead496fe168b80ce55ebda3a096`。脚本读取日期、精度、1 km 格号及格中心坐标，不输出记录者字段。

## 年份、筛选与顺序

1. 原表 48,510 行。其中 483 行缺少 `GR_1KM`、`LATITUDE_1KM` 与 `LONGITUDE_1KM`，分别有 38、3、442 行原始精度为 2、5、10 km。剩下 48,027 行均有 1 km 格中心，且原始记录精度不超过 1 km。更精细的记录也使用 1 km 格中心。
2. 统一取 `ENDDATE` 的公历年作为记录所属年。全部纳入行都有结束日期。100 行无起始日期，310 行有起止日且起日早于终日，其中 12 行跨年。采用终年可避免跨年记录被提前作为来源。若有起日就改按起年，另保留缺起日者的终年，只有 3 个格的首次年份会改变。档案没有给出真实的提交或公开时刻，不能断言记录在当年已可供实时预测。
3. 验证每个格号只对应一对格中心坐标，再按终年、格号字符字节序排列，保留各格第一行。16,101 个不同格中有 3 个 2003 年初始格，分别为 `SU5516`、`TQ3223` 和 `TR0547`。三格只用于建库。输出其余 16,098 格，保留该次序，不在准备脚本中随机打乱。
4. 2004–2011 年 10,163 格，2012–2016 年 5,935 格。没有因远距离、零值或个别年份记录少而删行。

| 年 | 新格数 | 年 | 新格数 |
|---|---:|---|---:|
| 2004 | 98 | 2011 | 1,116 |
| 2005 | 482 | 2012 | 551 |
| 2006 | 1,410 | 2013 | 801 |
| 2007 | 2,736 | 2014 | 1,948 |
| 2008 | 1,182 | 2015 | 1,479 |
| 2009 | 1,838 | 2016 | 1,156 |
| 2010 | 1,301 | | |

## 两个距离端点

设首次记录年为 $y_i$，格中心为 $p_i$。以 6,371 km 为地球半径，用半正矢公式计算球面大圆距离 $d$。输出列 `year` 为 $y_i$，其余两列的单位均为 km。

- `near` 为 $\min_{j:y_j<y_i}d(p_i,p_j)$。逐年更新历史库，同年新增格互不作为来源。即使下游模型参数冻结，定义观测端点仍会用到较早的留出年份的格。不能把它解释为训练截止年一次性预测全部未来格的位置。
- `radial` 为 $d(p_i,\bar p_{2003})$。初始中心 $\bar p_{2003}$ 取三个初始格中心经纬度的分别算术平均，固定不更新。
- 两列若有零值会原样保留。本次结果中两列均无零值。

默认计算先在往年格中按纬度邻近取至多 25 个不同候选，取最小球心角作可行上界 $b$。任意两点的球心角不小于纬度差的绝对值，因为球面余弦公式给出 $\cos\theta\le\cos(\phi_1-\phi_2)$。因此扫描纬度差不超过 $b$ 的**全部**往年格即可得到全局最小值。上下边界另各留 $10^{-12}$ 弧度余量。候选数只影响计算耗时。用 `exhaustive=TRUE` 对全部 16,098 格逐个扫描完整历年库，结果与默认路径逐行完全相同。另以单位球三维弦长复核 `radial`，最大差小于 $1.3\times10^{-12}$ km。

新格的空间接近、监测投入和报告渠道都会影响记录距离。不同年份的目的格互不重复，较早年份又会进入后续来源库，因此记录不能自动视为独立样本。
