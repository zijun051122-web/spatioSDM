# 新增种子位移数据

从项目根目录运行，需要 `readxl`。首次下载到 `file.path(dirname(tempdir()), "spatioSDM-shoulder-plant")`，可传入 `cache` 指定其他位置。每次读取均校验固定版本的 MD5。只读数据表，不执行档案中的脚本。

```r
source("docs/shoulder-plant/prepare.R")
d <- prepare_shoulder_plant()
stopifnot(nrow(d) == 1697L, sum(d$distance == 0) == 603L)
with(d, table(dataset, year, useNA = "ifany"))
```

默认有七项研究、11 个系列、81 个研究内分组。按各研究所有组的字节序奇偶分开时，每个系列两侧均有正距离。`series` 在每项研究内标记植物种类，`group` 区分需整组留出的样本，`year` 取终点观测年或整批可用年上界，`distance` 以千米计。表中换算为米便于核对原表。

|研究|记录|组|年份|范围（米）|
|---|---:|---|---|---:|
|Thompson2014|545|13 个母树与贮藏树连通分量|2006 年 388、2007 年 157|12.554–1,448.722|
|Bogdziewicz2017|685|4 个样地|2014|0–10.35|
|Rosin2017|61|11 个记录日|2014|0–46.28|
|Gopal2020|161|27 个源树位置|2018|0.3–10|
|Okawa2026|150|11 条样线|2025|0.31–21.459|
|Zhu2018|33|3 类生境|2013|0.1–2.27|
|Nelson2023|62|12 个投放站|2021|0.4–3.96|

## 主数据的取数与限制

**Thompson2014**　Pamela G. Thompson、Peter E. Smouse、Douglas G. Scofield、Victoria L. Sork，[Movement Ecology 论文](https://doi.org/10.1186/2051-3933-2-12)、[Dryad](https://doi.org/10.5061/dryad.64jk6)、[Zenodo 镜像](https://zenodo.org/records/4944639)。美国加州 Sedgwick 的橡树啄木鸟贮藏橡实。第二表 655 份 *Quercus agrifolia* 果皮按年和样本号唯一。十个微卫星位点逐对排序，只保留果皮完整、与 285 株同种成树中的唯一候选完全相符且该树十位点也完整的记录。缺失等位基因编码 0，不得用于排除竞争母树。没有使用距离先验。第一表 *Q. lobata* 果皮缺少整个位点，未作为待匹配种子。

论文说明贮藏树与供种树可以不同，贮藏树位于 *Q. lobata*。据此把第二表样本号中 `Lxxxx_` 的数字部分匹配到第一表该种的成树编号，22 个编号均唯一命中。使用原表 `N,W` 平面坐标计算直线距离。档案网页称十进制度，但数值量级约为 77 万和 384 万，与经纬度不相容。以米解释和论文地图、距离及 53.6 米中位数的量级相符。编号联表及单位为依据原表和论文作出的推断。严格匹配的样本数与论文允许误差的归属方法有别，未做坐标补点。52 棵母树与 22 棵贮藏树通过每粒种子连边，共享任一端点的记录整组留出。时间上前后两年可能重用这些树，母树漏采或分型错误仍会产生归属误差。与旧 [PuenteRuiz2026](https://doi.org/10.1111/1749-4877.70155) 同种，但该项是 2014–2015 年 Jasper Ridge 狐松鼠搬运试验。

**Bogdziewicz2017**　Michał Bogdziewicz、Elizabeth E. Crone、Michael A. Steele、Rafał Zwolak，[Journal of Ecology 论文](https://doi.org/10.1111/1365-2745.12673)、[Dryad 字段说明](https://doi.org/10.5061/dryad.2vk77)、[Zenodo 镜像](https://zenodo.org/records/4967865)。美国 Harvard Forest 的 *Quercus rubra*。按样地、投放站和标签号核验 720 粒唯一。只取 `found=1`，距离原单位为厘米。588 枚未搬离投放点的橡实距离为零，97 枚有正距离。未找回的 35 枚中 34 个零值及 1 个正值均不纳入。2013 年 10 月投放，2014 年 7 月随访结束，统一按整批上界。搜索通常以 20 米为半径，较远处不系统。本项与旧栎属研究同属，未发现同一批种子。保留原地试验结果会明显增加零点比例。

**Rosin2017**　Cooper Rosin、John R. Poulsen，[Biotropica 论文](https://doi.org/10.1111/btp.12410)、[Dryad](https://doi.org/10.5061/dryad.91g52)、[Zenodo 镜像](https://zenodo.org/records/4949481)。加蓬 Ipassa 保护区无线电线标追踪。只用第二表正式试验 76 枚，排除 4 条仅知大于 15 米、1 条未定位和 10 条线被剪断、标记脱落或缠挂的记录。保留 *Gambeya lacourtiana* 27 枚与 *Pentaclethra macrophylla* 34 枚，含原地取食的 15 个零值。论文按搬运者识别及标签状况筛选，本文按位移终点筛选，样本数不同。原表最后 4 条写为 2015 年 11 月 2 日，论文方法明确同一季自 2014 年 9 月 22 日至 11 月 2 日，故按同季合并。缺少站点号，按记录日分组，无法隔离跨日搬运者。18 行各字段与其他行一致，包含同一洞穴贮藏及原地取食，正式表粒数与论文相符，保留并同组。

**Gopal2020**　Abhishek Gopal、Divya Mudappa、T. R. Shankar Raman、Rohit Naniwadekar，[Acta Oecologica 论文](https://doi.org/10.1016/j.actao.2020.103698)、[Dryad](https://doi.org/10.5061/dryad.qv9s4mwd5)、[Zenodo 镜像](https://zenodo.org/records/4544026)。印度南西高止山脉 Anamalais 雨林。逐行匹配距离表和种子结局表的源树编号，核对物种、生境及终止日期。28 株中 PEMA04、PEMA05 的公开坐标相同，合为一个组。保留 *Canarium strictum* 3、*Heynea trijuga* 101、*Myristica dactyloides* 40、*Persea macrantha* 17 条。第一种仅两株。使用标签发现地到投放点的米值，不能排除标签脱离。字段较少且距离常按半米记录，93 行与其他行同值，无粒号供核查，按原表保留。结局表的 `Removed` 指在样地内找不到种子的数量，不能用作距离表频数。

**Okawa2026**　Ryunosuke Okawa、Hiroki Sato，[Plant Ecology 论文](https://doi.org/10.1007/s11258-026-01684-5) 与 [Figshare v2 及 README](https://doi.org/10.6084/m9.figshare.32880176.v2)。马达加斯加 Ankarafantsika 国家公园以线标和荧光涂料追踪 *Anacolosa pervilleana*。仅取 `Dispersal_seed.csv` 中起始位置到定位点的米值。150 行均值 4.499 米，与作者四舍五入的 4.5 米一致。含 5 条全部字段相同的并列值，没有独立标签编号可进一步去重，均留在同一样线。未重复计算微生境表。

**Zhu2018**　Yan Zhu、Dong Wang，[Nordic Journal of Botany 论文](https://doi.org/10.1111/njb.01882)、[Dryad](https://doi.org/10.5061/dryad.10bb924)、[Zenodo 镜像](https://zenodo.org/records/4993348)。秦岭 *Corydalis giraldii* 的蚁运试验。第三表的厘米距离排除 12 个缺失标记，在林下、弃耕地、路边各留 11 条。2013 年 6 至 7 月调查。同一投放卡送到同巢的多粒只记一次，因此分布的单位是搬运路线。三类生境留出可能同时改变蚂蚁组成，不能作为大量独立样地。

**Nelson2023**　Annika S. Nelson、Mariana Gelambi、Estefania Morales-M.、Susan R. Whitehead，[Ecology 论文](https://doi.org/10.1002/ecy.4032)、[Dryad](https://doi.org/10.7280/D1R39K)、[Zenodo 镜像](https://zenodo.org/records/7738988)。哥斯达黎加 La Selva 的 *Piper* 标记种子，取 2021 年 11 月 24 日 `Obj2_Dispersal_Distance.csv` 中从投放皿到巢口的实测距离。作者说明多粒可送入同一巢，保留 21 条同值记录，按站跨颜色和处理分组。同巢可能服务多个站。与旧 [Ruzi2022](https://doi.org/10.1111/btp.13098) 的巴拿马 *Zanthoxylum ekmanii* 2015–2016 年观察不同。与旧 [Burt2022](https://doi.org/10.1002/ecs2.4324) 共享作者 Susan R. Whitehead，按研究团队聚类时应合并。Burt2022 的走廊实验于 2018 年投放 *Piriqueta cistoides*，两项并未复用同一批种子。

## 补充档案与独立性

按公开档案、作者、地点、年份和植物分类核对，本批主数据未发现与旧项目重复的研究或样本。许多档案缺少跨表标签，不能据此断言逐粒独立。零距离、右删失、有限搜索、标签可见性及终点定义因项目而异。七项只有 Thompson2014 有两个可用年。上述结果都不等同于萌发或定殖。

仅 `prepare_shoulder_plant(supplement = TRUE)` 会额外追加以下两项，均不作新独立项目，逐行年份缺乏依据，记为 `NA`。

- **Oliveira2019**，[论文第 2.3 节](https://doi.org/10.1111/1365-2656.12979) 和 [Zenodo 4990279](https://zenodo.org/records/4990279)。Oliveira、Andersen、Arnan、Ribeiro-Neto、Arcoverde、Leal 在巴西 Catimbau 的研究与旧 [Nascimento2026](https://doi.org/10.6084/m9.figshare.34112808.v1) 共享 Xavier Arnan，并涉及同属 *Croton*、*Jatropha*。2015–2016 年共三轮，表中未注明各次年份。取 20 样地、6 种 772 条有距离的搬运事件，118 条低于论文所称 5 厘米阈值，部分站同种超过投放的 5 粒，不能判定逐粒独立。
- **BenZvi2020**，[论文第 2.2 节](https://doi.org/10.1002/ece3.6220) 和 [Zenodo 4613905](https://zenodo.org/records/4613905)。Gilad Ben Zvi、Itamar Giladi、Merav Seifan 与旧 [BenZvi2021](https://doi.org/10.3390/insects12020147) 为同一团队、同种 *Sternbergia clusiana*。取六个地点的 802 条投放后移动距离，未用投放点至指定巢口的设计距离。设计固定 1 米或 10 米，严重影响观测分布。旧项目研究从巢口再搬运，无法核验底层样本是否重合。
