\name{fit_local_kernel}
\alias{fit_local_kernel}
\title{用分组或时间验证拟合局部变带宽扩散核}
\usage{
fit_local_kernel(distance, elapsed_years = 1, group = NULL, year = NULL,
                    recent = !is.null(year), power = 1)
}
\arguments{
\item{distance}{非负有限距离向量，单位 km，至少一个正值。}
\item{elapsed_years}{正整数，单值或与距离等长。一次传播事件使用 1。}
\item{group}{每行一个不可跨折的关联标识。缺省每行一组。}
\item{year}{数值型观察期标识，与距离等长。缺省用留整组验证。设置后按观测期从早到晚验证，并从每个训练段排除与待验证记录同组的行。}
\item{recent}{有观察期时默认启用。等权和近期衰减的权重各占一半。}
\item{power}{距离随窗口时长变化的指数，0 到 2 之间，默认 1。也可指定
\code{"estimate"}，用训练期内不同窗口长度的均值进行正则化对数回归。}
}
\description{
以 Gamma 和局部均匀分布混合拟合径向距离。各均匀分布的中心为标准化的正距离，
半宽由邻近次序统计量的间距确定。两个分量的零值概率和均值相同。
}
\details{
以正距离个数平方根向上取整为单侧邻居数，边界处截断，平秩取平均。
半宽为邻域跨度的一半乘以 0.5、1 或 2，限制在中心值的 2 到 90 个百分点之间。
用训练内分组或时间前推的连续分级概率评分选择倍率和混合比例。
比例向二分之一收缩，惩罚强度为组或时段总权重平方和的平方根。
只有一组或一期时使用倍率 1 与等权混合，不报告验证收益。
窗口幂次、逐期排除关联组及近期权重与 \code{\link{fit_transfer_kernel}} 相同。
单次事件不能直接换算成年扩散速度。若只有一个有效时长，
\code{"estimate"} 返回先验值 0.75。估计幂次不能保证各时间步的可加性。
}
\value{
\code{dispersal_kernel_spec} 对象。包括 \code{annual_mean}、\code{annual}、
\code{parameters}（\code{shape}、\code{share}、\code{bandwidth} 倍率、
\code{relative_width} 范围、零点概率、幂次与积分参数）和 \code{fit}。
\code{fit$cv} 中 \code{gain} 和 \code{lower} 是相对同倍率等权混合的内层改善及下界，
单位 km。\code{objective} 是相对 Gamma 的惩罚后改善。三者都不是总体风险保证。
}
\seealso{\code{\link{fit_transfer_kernel}}, \code{\link{multi_year_kernel}},
\code{\link{observed_kernel}}, \code{\link{kernel_survival}}}
\examples{
x <- c(0, 0.3, 1, 1.2, 3, 2.2, 0.3, 4)
s <- fit_local_kernel(x, group = rep(1:4, each = 2))
s$fit$cv
kernel_survival(c(0, 1, 2), s, elapsed_years = 1)
}
