# NEON 小型哺乳动物重捕距离

[匿名表](distances.csv)包含 **23 只动物，10 个捕捉网格，4 个零值**。每个体仅一行，两个样地与物种组合属于同一 NEON 项目，仅用于额外敏感性验证。终点是首次记录为成年的重捕位置，无法确认出生地、繁殖定居地或迁居是否完成。

## 来源与复现

数据由美国国家生态观测网络 NEON 采集，产品为 [Small mammal box trapping，DP1.10072.001](https://data.neonscience.org/data-products/DP1.10072.001)。本次使用 [Read 等公开归档的 v7 原始数据](https://doi.org/10.6084/m9.figshare.5339407.v7)，对应 [Ecography 论文](https://doi.org/10.1111/ecog.03641)。归档作者为 Quentin Read、John Grady、Phoebe Zarnetske、Sydne Record、Benjamin Baiser、Jonathan Belmaker、Mao-Ning Tuanmu、Angela Strecker、Lydia Beaudrot、Katherine Thibault。归档早于 [NEON 2026 年许可更新](https://www.neonscience.org/impact/observatory-blog/getting-started-what-new-users-should-know-about-neon-data)，Figshare v7 接口未单列许可。此处保留 NEON 和归档论文的双重来源，仅输出处理后的距离表。

[原始捕捉表](https://ndownloader.figshare.com/files/9167545) `raw_NEON_mammal_data.csv` 共 22,277,759 字节，核对 Figshare 记录的 MD5 `c45114f22ce9afacc54abf75cb5bfc7b`。NEON 月度数据接口要求[账号令牌](https://data.neonscience.org/data-api/authentication/)。本次采用作者已公开的历史快照，限归档中 2013–2016 年的 35 个站点，不代表当前产品全部年份，也不保证每个站点均完整调查。

从项目根目录运行 `python docs/shoulder-neon/prepare.py`。Python 3.10 以上版本，首次下载需 `requests`。原始表仅存于系统临时目录下的 `spatioSDM-shoulder-neon`。脚本不执行归档中的代码，不读取模型得分。清理结果可从控制台核对。

## 纳入规则

1. 共 50,213 行，2013–2014 年使用 `individualID`，2015–2016 年使用 `tagID`。去掉同域的 `NEON.MAM.域号.` 前缀，保留 4–8 位包含数字的字母数字标记。以站点与该标记识别个体，不补零或拼接不确定的标签。关于标记重复和鉴定变化，见 [NEON 捕捉数据说明](https://www.neonscience.org/resources/learning-hub/tutorials/mammal-data-intro)。
2. 按日期取初次捕获标为幼年且 `recapture=N` 的动物，只查其第一条成年观测。要求终点 `recapture=Y`，同一 `plotID`，间隔至少 30 天或跨历年。两端均为目标物种，捕捉状态为 5 或旧表所用的 NA，排除非目标和标签替换。若首次成年不合格，不用更晚的记录补足。初捕至首次成年之间有日期重复、已知性别冲突、物种代码不一致、再次初捕或先前死亡的剔除。终点之后的记录仅用于描述性核查。
3. [NEON 捕捉指南图 1](https://data.neonscience.org/api/v0/documents/NEON_smammal_userGuide_vG?inline=true#page=7)给出 10 米间距。将 `trapCoordinate` 的字母和数字分别映射为行列，用 $0.01\sqrt{(\Delta i)^2+(\Delta j)^2}$ 得到千米距离，保留同一陷阱重捕的零值。`group` 是项目内匿名网格编号，`year` 为首次成年重捕年。
4. 在 22,424 个标记键中，106 个满足上述条件，分布在 40 个样地与物种组合。仅保留有至少 10 个配对、2 个网格、2 个终点年和至少 1 条正距离的序列。没有按照预测结果选择站点。

| 序列 | 终点年及个体数 | 网格 | 零值 | 间隔 | 跨年个体 |
|---|---|---:|---:|---:|---:|
| HARV *Peromyscus maniculatus* | 2015 年 5，2016 年 5 | 5 | 3 | 30–90 天 | 0 |
| ONAQ *Perognathus parvus* | 2014 年 5，2015 年 3，2016 年 5 | 5 | 1 | 31–273 天 | 2 |

**鉴定及选择偏差。** HARV 的 10 只均有 `cf. species` 鉴定提示，3 只在首次成年之后曾记录为其他物种，宜另报仅保留 ONAQ 的结果。HARV 有 1 只、ONAQ 有 3 只在成年记录后再被记为未成熟。归档早期存在生命阶段质控标记，所用年龄来自现场记录，无法视为精确成熟日。个体标记错误或再利用也无法完全排除。同网格重捕限制会低估远距离移出，日历年间也可能共享网格。样本量及追踪窗口只支持局部阶段位移的描述性比较。
