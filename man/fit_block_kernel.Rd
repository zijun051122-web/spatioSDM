\name{fit_block_kernel}
\alias{fit_block_kernel}
\title{利用整组或整年估计距离分布的形状}
\usage{
fit_block_kernel(distance, elapsed_years = 1, group = NULL, year = NULL,
                 recent = !is.null(year), power = 1,
                 method = c("spectral", "peak"), budget = 0.0002)
}
\arguments{
\item{distance}{有限非负距离向量，单位 km，至少一个正值。}
\item{elapsed_years}{正整数，长度为 1 或与距离等长。单个距离事件用 1。}
\item{group}{关联组标识，与距离等长，缺省每条记录各一组。}
\item{year}{可选数值型时期向量。指定时用此前记录校准后期预测，
排除同组记录，按期估计组间差异。}
\item{recent}{指定时期时默认使用近期权重。}
\item{power}{时长幂次，0 至 2 的数或 \code{"estimate"}。
零质量、均值、形状、幂次均沿用 \code{\link{fit_transfer_kernel}} 的基准估计。}
\item{method}{\code{"spectral"} 对各形状方向分别收缩。
\code{"peak"} 把两个概率区间的一部分质量移入中间区间。}
\item{budget}{仅作用于 \code{"peak"}。单次 CRPS 超过匹配 Gamma 的最大容许值，
按窗口均值计，介于 1e-8 和 1 之间。}
}
\description{
在包含 34 个区间的 Gamma 概率轴上调整分布形状。保留训练均值、零值质量和正半轴支持。
}
\details{
有至少两个可用前推期时，用前推正残差估计校准目标。否则用训练正距离。
有效校准组数不超过 1 或校准正值少于 3 时保留基准分布。
谱方法在质量、均值约束下将组间不稳定的方向向零收缩。有时期时在估计目标中
另去除离散化尺度切向。随后用带惩罚的 CRPS 求解概率质量，最后按有效组数、
正样本量及单次超额损失上限（窗口均值的 0.08 倍）限制幅度。
峰值方法只选择一个保均值的局部集中方向，按训练得分扣除一倍组间标准误选取。
两个上限均针对完全相同均值、零点质量和形状的匹配 Gamma。
这两种方法都不保证新总体上的平均损失更低。
}
\value{
返回可传给 \code{\link{transport_crps}} 及 \code{\link{multi_year_kernel}} 的
\code{dispersal_kernel_spec} 对象，内部核类型为 \code{"transport"}。
\code{fit} 含方法、校准样本量、有效组数、前推期数、收缩系数和调整幅度。
\code{fit$budget} 对峰值方法记录输入预算，对谱方法为无穷，表示未使用该参数。
}
\examples{
x <- c(0, 1, 2, 3, 2, 2, 3, 4, 1, 0, 2, 7)
f <- fit_block_kernel(x, group = rep(1:6, each = 2))
transport_crps(f, c(0, 1, 4))
g <- fit_block_kernel(x, year = rep(1:4, each = 3), method = "peak")
kernel_survival(c(0, 1, 3), g, elapsed_years = 1)
}
