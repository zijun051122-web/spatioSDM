# Movebank 近 24 小时动物位移

## 来源与复算

数据来自 [Movebank Data Repository](https://datarepository.movebank.org/)。[manifest.csv](manifest.csv) 按 study 列出作者、原题名、物种、DOI、许可、DOI 链接和原始文件地址，作为 [steps.csv](steps.csv) 的逐项来源和署名表。使用这些衍生数据时请同时保留该清单，按原数据包署名并说明下面的筛选、匿名编号和距离换算。当前候选使用 [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) 或 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)，以清单各行的 `license` 为准。另见 [Movebank 数据政策](https://www.movebank.org/cms/movebank-content/data-policy)。

在项目根目录运行以下命令。前两步访问数据仓库并需要 `requests`。本地已有缓存时仅需最后一步，使用 Python 3.10 或更新版本的标准库，保留默认断言。

```sh
python docs/block-gps/catalog.py
python docs/block-gps/fetch.py
python docs/block-gps/pairs.py --audit
```

`fetch.py` 在 GPS 检索前五页、每页至多 100 项的目录快照中，选择元数据含 GPS、个体数至少 10、位置数至多 180,000、单一数字 study、作者、DOI 和开放许可的非人类研究。仅检查列出的 ORIGINAL 数据 CSV，跳过 reference、加速度、磁力计、元数据等文件。当前下载范围为 5,000 至 16,000,000 字节。较早已缓存的数据按实际文件清单核验。检索排序、网络可用性与文件大小会改变覆盖范围。

`pairs.py` 不联网。它读取 `cache/entry*.json` 的 `files`，用首列 UUID 查找同名 CSV，核对记录的字节数和末列 64 位十六进制 SHA-256。后者系下载时本地计算，用于查验文件一致性。`file_url` 和 `sha256` 依相同顺序用竖线分隔。`file_details` 还列明未读文件及原因。相同 study 的全部可用文件先合并再配对，缺文件可能使可用研究只覆盖原数据的一部分。原始缓存、轨迹、坐标及 ID 对照表不随结果发布。

## 筛选与配对

1. 依据 [官方字段字典](https://www.movebank.org/cms/movebank-content/movebank-attribute-dictionary) 和[离群标记说明](https://www.movebank.org/cms/movebank-content/deployments-and-outliers)，只保留 GPS、`visible=true` 且未被任一 `*marked-outlier` 列标记的行。整项排除人体研究。逐行剔除明确无定位的记录、经纬度缺失或越界的行、无效动物 ID、疑似人体或测试设备标识。某个体对应多个物种则整只排除。同一动物同一时刻同坐标只计一次，坐标冲突则舍弃该时刻。
2. 时间转为 UTC，无时区时按 UTC 解释。须有完整日期、时分秒，缺损值如秒字段含字母 S 直接丢弃。每只动物按时间升序找最早可行起点，取其后第一个间隔在 [23.5, 24.5] 小时内且同历年的终点。下一起点必须严格晚于上个终点。只保留首个配对成功的 UTC 年，最多取前 10 对，少于 10 对不跨年补足。
3. 按半径 6,371 km 的球面用半正矢公式求两端大圆距离，保留零，不插值，不缩放到整日。只纳入至少 10 只动物成功配对的研究。按 study 数字升序，每个第一作者保留首项符合条件者，姓名以 Unicode NFC、忽略大小写和多余空格后的完整字符串比较。选择过程不读取模型或分数。
4. `--audit` 对所有可配对及未配对的候选个体另用二分查找确定首个终点，以单位球弦长复核每个距离，允许误差小于 $10^{-7}$ km。还检查时间窗边界、记录无复用、跨年排除、零值与最多 10 对的规则。

## 读表与限制

配对表保留所有通过格式筛选的动物定位。主分析按事先写明的野生动物范围另排除 GPS49520609（家鸭市场流通）和 GPS300222057（宠物猫），其余包括野化家畜、野外操纵及放归。首次启动整表评分时核读标题发现这两项，查阅该批得分前确定编号。两项仍保存在清单和原配对表，完整面板单独核对。

[接收器精度实验 243688044](https://doi.org/10.5441/001/1.b0g6rq1t) 同时包含静止测试和野兔定位。其 GPS 主文件中有位置误差数值的 2,440 行全部缺个体及物种标识，按统一规则排除。另有 4,779 行具备个体与野兔物种标识，按常规质控后有 15 只可配对。`missing_id_and_taxon` 计同时缺少个体和物种的 GPS 行，可能和其他剔除原因重叠。

`steps.csv` 的 `dataset` 为 GPS 加 study 编号，`series` 统一为 daily，`group` 是研究内对个体 ID 按带 study 的 SHA-256 排序后的顺序号。个体键是 `(dataset, group)`，只能在同一数据快照内使用。`year` 是终点 UTC 年，`distance` 单位为 km。不同物种可同属一个研究。`manifest.csv` 中 `status=included` 的 `animals`、`steps`、`zeros` 给出实际入组总量，`year_counts` 为分年对数，`eligible_animals` 和 `eligible_pairs` 为排除整项研究前的合格数。`marked_rows` 包括不可见记录上的标记，与逐步排除数有重叠。

`no_entry_or_no_csv` 包括待处理、未生成清单或未列出可用 CSV 的项目。`no_verified_gps_file` 可由文件大小、未下载、无完整哈希、校验失败或字段不全引起。`unusable_timestamp` 表示时间缺损且无有效行。`fewer_than_10_animals` 表示配对后个体不足。清单只反映运行时缓存，补齐下载后应重跑最后一步。

本数据衡量两次定位间的净位移，不能直接推断路径长度、定殖扩散或传播速度。前段轨迹、采样间隔和定位精度会影响结果。个体内配对仍可能相关。第一作者去重也无法保证研究独立，例如大西洋加拿大多个岛屿的 `Hydrobates leucorhous` 项目共享物种及研究背景。外推时应考虑按研究、合作项目或物种聚合的敏感性。
