\name{fit_stable_kernel}
\alias{fit_stable_kernel}
\title{控制组间与年际评分波动的保均值扩散核}
\usage{
fit_stable_kernel(distance, elapsed_years = 1, group = NULL, year = NULL,
                  recent = !is.null(year), power = 1)
}
\arguments{
\item{distance}{有限非负距离向量，单位 km，至少一个正值。}
\item{elapsed_years}{正整数，单值或与距离等长。一次性事件使用 1。}
\item{group}{可选组标识，长度与距离相同。缺省每条记录一组。}
\item{year}{可选时期向量。存在时期时按前推生成内部折，同组记录从对应折的历史中排除。若全部历史折为空则报错。}
\item{recent}{有时期时默认用近期权重。}
\item{power}{0 到 2 的时间幂次或 \code{"estimate"}。共用 \code{\link{fit_transfer_kernel}} 的估计规则。}
}
\description{
在共享的 Gamma 正距离概率坐标上调整 28 段质量，同时保持均值、零点概率与时间尺度。
惩罚内部留出折之间线性评分项的波动和它们与全样本拟合目标的偏差。
}
\details{
使用带对数障碍的二次目标，先在分位节点和区间中点施加额外损失限制，再解析核验全部区间极值。
正则项系数为 30 及 \eqn{0.05/\sqrt{n_+}}，振幅再乘 \eqn{n_+/(n_++40)}。
少于三个正距离或未改善惩罚目标时回退到共享的 Gamma。
对任何新距离，额外 CRPS 不超过匹配预测均值的百分之八。该限制不保证未知总体风险更低。
}
\value{
返回 \code{dispersal_kernel_spec} 类型的 \code{"transport"} 核，
适用于 \code{\link{transport_crps}} 和 \code{\link{multi_year_kernel}}。
\code{fit} 包含最坏额外损失 \code{harm}、最终振幅 \code{trust}、
归一化正距训练改善 \code{fitted_gain} 和惩罚 \code{penalty}。
}
\examples{
d <- c(1, 2, 3, 6, 2, 1, 0, 1, 4, 7, 2, 1)
f <- fit_stable_kernel(d, year = rep(2017:2020, each = 3))
transport_crps(f, c(0, 1, 2, 10))
}
