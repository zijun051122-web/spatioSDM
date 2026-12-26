# 六项独立归档的种子传播研究

从项目根目录运行，需安装 `readxl`。首次读取从 Zenodo 或 Figshare 下载七个指定文件，逐个核对 MD5。默认缓存 `file.path(dirname(tempdir()), "spatioSDM-cohort-plant")`，可用 `cache` 指定其他位置。脚本对已有缓存也核对校验和，作者的分析代码只读一处单位标签，不执行。

```r
source("docs/cohort-plant/prepare.R")
x <- prepare_cohort_plant()
stopifnot(nrow(x) == 7647L, sum(x$distance == 0) == 7L)
table(x$dataset, x$year, useNA = "ifany")
```

`dataset` 是档案级研究编号。每个研究内按 `series` 区分物种，`group` 是跨物种共用的分组键，`distance` 为千米，表中范围以米展示。`year` 优先给出可确认终点的年份，完整投放批次或跨年季只给保守上界，缺少依据时留空。不能将这些年份当作传播历时。实跑有 15 个系列、111 个研究内分组。按每项研究内所有组的字节序，奇、偶位分到两侧时，各系列两侧均有正距离。

|研究|记录|组及依据|范围（米）|可用年份与各年条数|
|---|---:|---|---:|---|
|Milleron2013|68|7 个母树与陷阱连通分量|0.783–36.838|2008 年 68|
|MartinezBaroja2021|220|17 个季节与投喂站组合|1.400–209.995|2016、2017 年各 178、42|
|PuenteRuiz2026|194|3 个投放站|0.05–37.20|2014、2015、2016 年各 71、55、68|
|Nascimento2026|447|30 个样线与站位组合|0.05–6.00|2024、2025 年各 216、231|
|Ma2026|3,973|13 个标准化样地|0.1–50|2016 至 2019 年各 779、929、1,267、998|
|Zhang2025|2,745|41 个投放点|0–46.883|未知|

## 原始依据与清理

**Milleron2013**　Millerón、López de Heredia、Lorenzo、Alonso、Dounavi、Gil、Nanos 的 [Molecular Ecology 论文](https://doi.org/10.1111/mec.12200)、[Dryad 档案](https://doi.org/10.5061/dryad.17829) 和 [Zenodo 镜像](https://zenodo.org/records/4935760)。西班牙 Montejo 林地的欧洲山毛榉 *Fagus sylvatica* 于 2008 年 10 月 21 日收种高峰取样。独立重算母树到陷阱的 UTM 平面距离。158 对果皮和胚按编号后缀配对，核对坐标。只取六个微卫星位点完整的 115 份果皮，二倍体等位基因对按无序比较。364 棵候选成树中，缺失位点视作未知，要求仅一棵可能匹配且该树六位点完整，不以距离排除候选。68 粒通过，每一已分型的胚位点都与母体共享至少一个等位基因，20 粒的胚有部分位点缺失。未使用幼树、作者的拟合距离或随机归属。8 棵母树和 12 个陷阱间以每粒种子连边，共享母树或陷阱的记录不跨组。最大组有 47 粒。未采样母树、有限位点及分型误差仍会影响归属。

**MartinezBaroja2021**　[Martínez-Baroja 等，Journal of Ecology，第 2.2 节](https://doi.org/10.1111/1365-2745.13642) 与 [Figshare v1](https://doi.org/10.6084/m9.figshare.14156705.v1)。西班牙中部农场欧亚喜鹊 *Pica pica* 贮藏 *Quercus ilex* 橡实，追踪无线电标记，搬运当天定位。工作簿第一表的 `n_total`、季节与年内编号、季节与终点坐标均无重复。两季统一使用 `distance` 米值。第一季用第二表投喂点重算 178 条，最大差小于 0.013 米。第二季投喂站已另行布设，不能套用第一季坐标。两季分别在 2016 年 4 月和 2017 年 3 月结束，按结束年记录。同一鸟的领地可能包含多个站，站的组数不代表鸟的数量。

**PuenteRuiz2026**　Puente-Ruiz、Muñoz Gallego、Peláez、Dirzo、Perea 的 [Integrative Zoology 论文](https://doi.org/10.1111/1749-4877.70155) 与 [Figshare v3](https://doi.org/10.6084/m9.figshare.32190504.v3)。美国加州 Jasper Ridge，以标记橡实追踪狐松鼠 *Sciurus niger* 的搬运。391 行只取 `numdesplaz == 1` 且有 `distance` 的首次移动，剔除标签 L14INF 的一行完整重复，余下 `tag_new` 各自唯一。保留 *Q. agrifolia* 92 粒和 *Q. lobata* 102 粒，包括样本少的 JR3 12 月 15 日批次。距离为投放点到首次定位点的米值，未用距树干的厘米数。搜索半径 50 米，跟踪最长 30 天。2014 年 JR1 与 2015 年 JR2、JR3 的八次试验只有三个站。按投放年和 `diaofre` 合并同日批次。2015 年 12 月 9 日投放的 37 粒在 `diadesplaz` 标为第 30 天，因此两站同日投放的 68 粒整体推迟至 2016 年可用。这是根据试验日数得到的上界，不能解读为 2016 年开展了新试验。时间差异与站点、投放批次混杂。

**Nascimento2026**　Marylluce Nascimento、Geraldo Nascimento、Xavier Arnan 的 [Figshare v1 数据及字段表](https://doi.org/10.6084/m9.figshare.34112808.v1)。巴西东北部 Caatinga 林地的蚂蚁搬运试验。4,783 条按种子物种、样线、站位、轮次、时段及重复编号核对唯一。只保留搬运 `R`、未失踪 `N` 且有距离的 447 条，排除 228 条缺失距离的搬运、16 条仍有距离但已失踪的搬运及 1 条标为原地取食却有距离的记录。按字段表将厘米换算为千米。Cu 为 *Croton* sp. 322 条，Jm 为 *Jatropha mollissima* 125 条。实际采样日期核对前两轮属于 2024 年、后两轮属于 2025 年。跨轮和跨物种共用站位，可能重复观察同一蚁群。

**Ma2026**　Feng Ma、Lingling Zhang、Zegang Chen、Xifu Yang 的 [Figshare v1 数据及 readme](https://doi.org/10.6084/m9.figshare.35361094.v1)。四川都江堰四个冬季投放 23,040 粒种子。实验年、原样地与标签号的组合唯一。仅保留首个贮藏终点明确的 `SH == 1`，与 `fate == "SH"` 和 `distance_SH` 非缺失逐行一致。记录投放点到首次贮藏位置的米值，次年春天追踪回收的记录不另计距离。原表 `year` 标记 2015 至 2018 四个冬季的开始年，按次春回收信息确定整季可用上界为原年加一，无法确定每次搬运的准确年份。按 `site_std` 将 B11、B12 合为 B1，B21、B22 合为 B2。跨年份、处理和搭配物种共用样地，每个物种只设一个系列。

|物种编码|原档案名称|记录|
|---|---|---:|
|Ca|*Choerospondias axillaris*|87|
|Cf|*Castanopsis fargesii*|219|
|Cg|*Cyclobalanopsis glauca*|539|
|Co|*Camellia oleifera*|1,082|
|Qa|*Quercus acutissima*|145|
|Qs|*Quercus serrata*|536|
|Qv|*Quercus variabilis*|1,365|

Qa 仅一个冬季。Ca、Cf 只有首末两个冬季。其余系列也不保证每年样地组成相同。Ma2026 和 Nascimento2026 的依据均为公开数据档案，未据此认定论文发表状态。

**Zhang2025**　Jinyu Zhang 和 Bo Wang 的 [Oikos 论文](https://doi.org/10.1002/oik.11740) 与 [Figshare v3](https://doi.org/10.6084/m9.figshare.29606753.v3)。工作簿第二表含两个种、各 41 个释放点、每点 60 粒，共 4,920 粒。仅取非缺失距离，作者绘图代码的单位为米。第三表逐行核对为这些记录的子列，不再合并。*Lithocarpus hancei* 945 粒，*L. pachyphyllus* 1,800 粒，保留 7 个零距离。无独立标签，*L. hancei* 第 21 点的等质量处理中有 5 行与其他行测得各字段相同。固定投放数支持并列值的解释，但无法排除重复录入，保留且全部同组。无可靠逐条年份。共有 2,588 粒结局为取食，157 粒为作者标记的成功传播。距离分布包括搬运后被吃掉的种子，不能解释为成功定殖的分布。

## 跨研究依赖与排除

本批按档案计六项。核对既有研究的档案、物种、地点、试验年份和处理，未发现重复使用同一批种子。跨档案没有通用个体标识，以下关系应纳入聚类敏感性检查。

- MartinezBaroja2021 与旧 [MolinaMorales2023](https://doi.org/10.1111/1365-2745.14004) 各九位作者有八位相同，均用喜鹊追踪，两批种子分别为橡实和核桃。它还与旧 [Pesendorfer2016](https://doi.org/10.1111/1365-2656.12501) 共享作者 Mario B. Pesendorfer，后者为 2009 至 2011 年圣克鲁斯岛灌丛鸦。按作者关系保守合并时三者应同簇。
- MartinezBaroja2021、PuenteRuiz2026、Ma2026 的 Qa、Qs、Qv 均属 *Quercus*，与旧 [Sunyer2013](https://doi.org/10.1111/1365-2435.12143)、[MoranLopez2016](https://doi.org/10.1111/oik.02884)、Pesendorfer2016 同属相关研究。Sunyer2013 还包含同种 *Q. ilex*，但在 Collserola 做气味处理。MoranLopez2016 按供种树和景观管理区分。若使用广义栎属可同时归入 Cg。Ma2026 与 Zhang2025 的 Zhang 分别为 Lingling 和 Jinyu，种子物种也不同。
- 分组防止同一已知投放点或母树在组间重复。跨年验证仍可能重复地点及搬运者。未找回、失踪和未测量距离均不补零。六项都受捕获、定位或亲本鉴定条件约束，不能从中估计无条件传播率或全域远距离尾部。
- 排除另一份[秦岭档案](https://doi.org/10.6084/m9.figshare.32101327.v1)。两种栎树 2016 和 2017 年间的四段站点与距离序列逐行相同，共 112 条，且 2023 年春季 *Q. aliena* 有 19 条贮藏记录，与[论文](https://doi.org/10.1002/ece3.74453)的描述有差异。缺少逐粒标签，无法判定重复或修复。
