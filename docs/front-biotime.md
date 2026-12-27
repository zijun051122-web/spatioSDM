# BioTIME 新站检验的调查来源和限制

使用 Dornelas、Antão、Bates 等的 [BioTIME 2.0 数据论文](https://doi.org/10.1111/geb.70003)及 [2025 年 4 月 15 日固定档案](https://doi.org/10.5281/zenodo.15222193)。按 `STUDY_ID` 对照[元数据](https://zenodo.org/records/15222193/files/biotime_v2_metadata_15April25.csv?download=1)和[引文表](https://zenodo.org/records/15222193/files/references_biotime_v2_15April25.csv?download=1)，两表 MD5 与[同版清单](relay-biotime.md)一致。下表的许可取自 `PERMISSIONS`，引文编号取自 `CITATION_ID`。复用时请保留数据库和原研究署名，参见 [BioTIME 使用说明](https://biotime.st-andrews.ac.uk/usageGuidelines.php)及 [ODbL 署名和相同方式共享条款](https://opendatacommons.org/licenses/odbl/summary/)。

[取数脚本](front-biotime.R)的候选表保留 14 项，按[跨区实验约定](front-design.md)排除 214 和 781，以下 12 项进入比较。站点按归档经纬度识别，只保留至少有一条正丰度记录的站年。**300、321、374 取全年各次记录的物种并集**，其余九项按月、日和事件编号排序，取首个非空事件。目标种未列入所选清单记作未检出，未调查或没有正丰度记录的站年不补零。全年汇总更容易受访问次数影响，首个事件则受季节和采样日期影响。两种口径都不能识别个体扩散距离。

| ID 与项目 | 署名与来源 | 许可 | 观测限制 |
|---|---|---|---|
| 217 Rockies | 美国林务局 USFS，[UMT 陆鸟监测，115](https://biotime.st-andrews.ac.uk/selectStudy.php?study=217) | CC BY | 公路样线定点调查与土地利用专题调查交替，逐年覆盖不均。 |
| 229 Tennessee | W. O. McLarney、J. Meador、J. F. Chamblee，[小田纳西河上游监测，122](https://biotime.st-andrews.ac.uk/selectStudy.php?study=229) | ODbL | 网捕、电捕及组合方法并用，河道连通距离可能远大于直线距离。 |
| 242 Croche | A. Paquette 等，[Lac Croche 林下植被，130](https://doi.org/10.1890/07-0513.1) | CC BY | 43 个永久样方，部分云杉只鉴定到属。细网格不增加定位精度。 |
| 300 KelloggYear | D. Landis、S. Gage，[Kellogg 黏虫板调查，161](https://doi.org/10.6073/pasta/6b6cc0ad7897d9008e8cf918bbf552d2) | CC BY | 以生长季每周监测为主，田间处理、捕获机会和目标类群有限。 |
| 321 JornadaYear | B. Bestelmeyer、D. Lightfoot、R. L. Schooley，[Jornada 围栏研究，186](https://doi.org/10.6073/pasta/0c38baecb2e10b4fe70d187ba6f08dda) | CC BY | 多夜活捕，围栏和对照处理可能改变出现率。临时标记不能串联跨年个体。 |
| 372 Satochi | 日本环境省生物多样性中心，Monitoring Sites 1000 [里地鸟类，235](https://www.biodic.go.jp/moni1000/findings/data/index_file_bird.html) | CC BY | 调查分繁殖季和越冬季，部分坐标降精度，敏感物种记录受限。 |
| 374 JPShoreYear | 日本环境省生物多样性中心，Monitoring Sites 1000 [滨鸟，237](https://www.biodic.go.jp/moni1000/findings/data/index_file_shorebird.html) | CC BY | 原表为分季、分物种最大计数，峰值日期可能各异。全年并集不代表同日共现。 |
| 428 Skagerrak | 挪威沿海鱼类监测，[Rogers 等，256](https://doi.org/10.1073/pnas.1010314108)、[Stenseth 等，257](https://doi.org/10.1098/rspb.1999.0827)、[Barceló 等，258](https://doi.org/10.1111/gcb.13047)、[Olsen 等，259](https://doi.org/10.1111/j.1461-0248.2009.01311.x) | CC BY | 围网捕获按种汇总年龄组，部分历史坐标来自邻点或地图。 |
| 555 Estuary | S. M. Bashevkin 等，[旧金山河口跨机构浮游动物数据第 4 版，332](https://doi.org/10.6073/pasta/8b646dfbeb625e308212a39f1e46f69b) | CC BY | 仅用 20 mm 调查的中型浮游动物子集，记录是单位水体密度，一年多次采样。 |
| 682 Carpathia | Operation Wallacea，[罗马尼亚鸟类定点调查](https://biotime.st-andrews.ac.uk/selectStudy.php?study=682) | ODbL | 10 分钟视听计数，时段与割草影响检出，部分样点曾调整。 |
| 683 Transylvania | Operation Wallacea，[罗马尼亚蝴蝶调查](https://biotime.st-andrews.ac.uk/selectStudy.php?study=683) | ODbL | 按详述方法为 5 分钟步行计数，天气影响调查次数和检出。 |
| 821 Iowa | Iowa Department of Natural Resources，[BioNet，682](https://programs.iowadnr.gov/bionet/)及[采样规程，683](https://publications.iowa.gov/20274/) | Public Domain Attribution Required | 限可涉水河段，剔除无法计算采样面积和只有一年记录的站点，复访样本经过筛选。 |

**署名与关联。** 682 和 683 在同版引文表中没有研究引文，两项元数据联系人均为 Joseph J. Bailey 和 Thomas E. Martin。它们共享罗马尼亚调查计划，与此前的洪都拉斯 Cusuco 项目同属 Operation Wallacea。372 和 374 同属日本监测计划。研究编号不同不能保证统计独立。300 的署名沿用 BioTIME 引文 161，链接指向范围更广的 [Landis 研究档案](https://portal.edirepository.org/nis/mapbrowse?packageid=knb-lter-kbs.23.26)。

**空间核查后排除的两项。** 214 Cascade 的林分坐标可对应多个永久样方，且部分缺失位置被补填，难以据此确定同一样方。[Andrews Forest LTER Site 与 J. F. Franklin，112，ODC-By](https://doi.org/10.6073/pasta/2315afa15ad0a2317b49565da6258c47) 781 Islands 横跨马约特与留尼汪两岛，统一的陆地平面距离不能表示两岛河系间的通达性。[R. Lagarde、N. Teichert、P. Valade、D. Ponton，645](https://doi.org/10.1111/btp.12865)及[原始档案，646，CC0 1.0](https://doi.org/10.5061/dryad.ksn02v72f)
