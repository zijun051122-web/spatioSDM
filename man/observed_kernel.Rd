\name{observed_kernel}
\alias{observed_kernel}
\alias{guarded_kernel}
\title{按观测设计修正固定时窗的扩散距离分布}
\usage{
observed_kernel(spec, support = NULL, upper = Inf, elapsed_years = 1)

guarded_kernel(spec, support = NULL, upper = Inf, elapsed_years = 1)
}
\arguments{
\item{spec}{\code{\link{fit_local_kernel}} 或 \code{\link{fit_transfer_kernel}} 的拟合结果。
\code{observed_kernel} 还接受 \code{\link{dispersal_kernel_spec}} 的 Gamma 或指数核。}
\item{support}{至少两个不同的已知可能距离（km）。排序后每对相邻点之间的开区间必须
不可能观测到结果。不能用样本中恰好出现的距离代替观测设计。}
\item{upper}{事先规定的记录上限（km）。必须提供距离集合或有限上限，或同时提供两者。}
\item{elapsed_years}{单个正整数时长。单次事件使用 1。}
}
\description{
将每个不可观测开区间上的生存函数取区间平均，规定上限以上置零。
对设计允许的任何结果，这一操作使原曲线的连续分级概率评分降低相同的常数。
}
\details{
区间以外保持原状，但超过上限的概率集中到上限。仅给正距离且没有上限时保持原均值和零质量。
若包含零，零质量可能变化。有限上限改变均值。该分布只描述记录尺度。
支持集合可能随起点改变。不能用于估计未观测的长距离尾部。

\code{guarded_kernel} 将修正后的拟合核再向同样修正的匹配 Gamma 收缩，
保留能保证优于未做观测修正的匹配 Gamma 的比例。
当无法在浮点精度下得到正下界时会报错。对同样做过观测修正的 Gamma 无此保证。
}
\value{
\code{observed_distance_kernel} 对象，含 \code{mean}、\code{zero}、
\code{survival_fn(d, strict = FALSE)}（默认大于等于，严格时为大于）、
\code{crps(y)}（km）、\code{admissible(y)}（是否符合设计）、\code{interval_survival}、
\code{integral_squared} 和 \code{guaranteed_gain}（相对修正前同一曲线的改善，km）。
保护版还含 \code{retained}、实际局部权重 \code{share}、相对于未修正匹配 Gamma 的
\code{gamma_floor}（km）、\code{gamma_projection_gain} 及 \code{adverse_bound}。
保护版的 \code{guaranteed_gain} 参照已缩小局部权重的连续核。
任何下界均只适用于设计允许的结果。此对象不用于栅格传播。
}
\seealso{\code{\link{fit_local_kernel}}, \code{\link{fit_transfer_kernel}}}
\examples{
s <- fit_local_kernel(c(0, 1, 2, 3, 1, 2, 1, 0))
a <- observed_kernel(s, support = 1:3)
a$crps(c(0, 1, 2, 3))
a$admissible(c(1, 1.5))
guarded_kernel(s, support = 1:3)$gamma_floor
}
