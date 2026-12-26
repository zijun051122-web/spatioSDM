\name{select_dispersal_kernel}
\encoding{UTF-8}
\alias{select_dispersal_kernel}
\title{按组或按结束年份验证并选择扩散核}
\usage{
select_dispersal_kernel(distance, elapsed_years = 1, group = NULL,
    year = NULL, recent = !is.null(year), power = 1, folds = 5L,
    rule = c("one_se", "minimum"), exclude_groups = !is.null(group))
}
\arguments{
\item{distance}{有限非负的实测扩散距离，单位 km，至少包含一个正值。}
\item{elapsed_years}{每段位移的持续年数，正整数，标量或与距离等长。}
\item{group}{可选的组标识，与距离等长。同一动物、家庭或地点的关联记录可用同一标识。}
\item{year}{可选的观测结束年份，与距离等长的有限数值向量。}
\item{recent}{是否按 \code{\link{fit_transfer_kernel}} 对较近时期的概率和尺度增权。有年份时默认启用。}
\item{power}{固定时间幂次，介于 0 与 2 之间。也可取 \code{"estimate"} 在每个训练集内估计。}
\item{folds}{验证折数上限，至少为 2 的整数。}
\item{rule}{默认 \code{"one_se"} 优先选择与最低分相差不超过一次配对标准误的较简单候选。
\code{"minimum"} 取平均分最低者。}
\item{exclude_groups}{给出组标识后默认剔除验证组在训练集中的所有记录。
有年份时可显式设为 \code{FALSE}，允许利用同组历史预测后续年份。}
}
\description{
仅用提供的训练档案进行内部验证，比较同均值、同零点和同时间尺度的五种距离形状，
再用全部所给记录重拟合所选核。需独立评估选择程序时，请在调用前另行留出评估数据。
}
\details{
有年份时依次验证最近若干个有更早记录的年份，每折只用更早年份训练。
默认剔除当年验证组的全部历史。允许同组历史时，内外层都仅限制时间顺序。
无年份时将组标识转为字符后按基数排序，循环分入各折；无组时按输入行号循环分折。
逐行分折假定各行可交换，排序可能影响选择，请优先提供组或年份。

比较顺序固定为单指数 \code{exponential}、\code{gamma}、对数正态
\code{lognormal}、\code{\link{fit_pivot_kernel}} 的 \code{pivot} 和
\code{\link{fit_local_kernel}} 的变带宽 \code{local}。各核保留训练折零距离质量，
窗口均值均为 \eqn{r=m t^b}，其中 \eqn{m} 包括零距离，\eqn{t} 为持续时间。
参数核采用与拟合核一致的窗口尺度律。单指数及 Gamma 使用一个完整概率区间的
\code{transport} 规格，对数正态使用一个正距分量的 \code{adaptive} 规格。

Gamma 形状与变带宽核所用的 Gamma 参照一致。对数正态用相同内层拆分估计对数标准差。
无年份时内层至多五个整组折；有多个年份时依照
\code{\link{fit_transfer_kernel}} 向前验证，只有一个训练年份时在该年内拟合。
若多年份训练集剔除关联组后没有可用内层历史，三种需要内层调参的候选在该折记为缺失。
仅比较所有可用折均有分数且能最终拟合的候选。

连续分级概率评分（CRPS）除以每条记录的训练预测均值 \eqn{r}，越小越好。
先在折内按记录等权平均，再按折等权平均。训练正距离少于五条的折跳过，
可用折少于两折时直接回退到保留零点的单指数。
在默认规则中，各候选使用其与最低分候选的逐折分差标准差除以可用折数的平方根，
按上述顺序取首个符合条件者。折间训练集重叠，该规则只用于简化选择，
不能用作显著性检验或新数据风险保证。
}
\value{
返回列表。将 \code{kernel} 传给 \code{\link{dispersal_series}} 的
\code{kernel} 参数，省略 \code{rate_per_year}。
\code{selected} 是所选候选名，底层规格名可能不同。
\code{scores} 提供模型名、计分折数、平均归一化 CRPS、超出最低分的差值、
配对标准误、是否符合选择规则及是否选中。
\code{folds} 给出各折年份、行数、组重叠、训练尺度和零点以外的质量、
使用状态、说明与各核得分。\code{splits} 为每折训练和验证行号列表。
\code{strategy}、\code{rule}、\code{fallback}、\code{reason} 记录分折策略、规则、
是否因折数不足回退及选择原因。
}
\references{
Koldasbayeva, D. and Zaytsev, A. (2025). Foundation for unbiased cross-validation
of spatio-temporal models for Species Distribution Modeling.
\emph{Ecological Informatics}, 92, 103521. \doi{10.1016/j.ecoinf.2025.103521}

Bates, S., Hastie, T. and Tibshirani, R. (2024). Cross-validation:
What does it estimate and how well does it do it?
\emph{Journal of the American Statistical Association}. \doi{10.1080/01621459.2023.2197686}
}
\examples{
x <- rep(c(0, 0.3, 1, 1, 3, 6, 9, 10), 4)
a <- select_dispersal_kernel(x, year = rep(2017:2020, each = 8))
a$selected
a$scores
kernel_survival(c(0, 1, 4), a$kernel, elapsed_years = 2)
}
