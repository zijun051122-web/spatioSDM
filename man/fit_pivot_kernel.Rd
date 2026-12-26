\name{fit_pivot_kernel}
\alias{fit_pivot_kernel}
\alias{pivot_crps}
\title{以同均值单指数为参照的有限样本形状调整}
\usage{
fit_pivot_kernel(distance, elapsed_years = 1, group = NULL, year = NULL,
                 recent = !is.null(year), power = 1)
pivot_crps(spec, distance, elapsed_years = 1)
}
\arguments{
\item{distance}{非负、有限距离向量，单位 km。训练时至少一个正距离。}
\item{elapsed_years}{正整数，标量或与距离等长。一次定居或重捕事件取 1。}
\item{group}{可选组标识，与距离等长。用于共用训练设置的分组检查。}
\item{year}{可选数值时期向量。与 group 同时给出时，共用前推校准要求至少有一折保留历史训练资料。}
\item{recent}{有时期时是否对近期观测增权，作用于概率和尺度。}
\item{power}{时间幂次，0 至 2 或 \code{"estimate"}。}
\item{spec}{由 \code{fit_pivot_kernel} 拟合的对象。}
}
\description{
将正距除以其算术均值，在单指数样本的有限样本参考分布下居中。
当经验生存曲线偏离参考的积分平方距离超过两倍参照噪声时，才校准形状。
保持全距均值和零点概率，按概率区间重新分配解释正距离的质量。
}
\details{
依据 \code{\link{fit_transfer_kernel}} 的尺度、零点与时间幂次建立正距坐标。
估计形状时同等使用每个训练正距，不按年份再次加权。
在独立同分布的正指数样本下，归一化距离除以正距数服从
\eqn{\mathrm{Beta}(1,n-1)}。该参照用于确定中心和噪声，不要求实际数据独立或服从指数，
也不提供实际数据的显著性检验。
低于门槛、少于三个正值或未改善居中目标时，严格回退到同均值的单指数。
任意正负改进以参考损失减新核损失计算，单点额外 CRPS 至多为预测均值的 8\%。
}
\value{
\code{fit_pivot_kernel} 返回 \code{dispersal_kernel_spec} 类型的
\code{"transport"} 核，正部参考形状固定为 1。\code{fit} 含经验能量
\code{energy}、参考噪声 \code{noise}、信号系数 \code{gate}、振幅 \code{trust}
和最坏归一化额外损失 \code{harm}。
\code{pivot_crps} 返回数据框，列 \code{exponential} 是匹配单指数损失，
\code{pivot} 是新核损失，\code{gain} 为二者之差，\code{lower} 与
\code{upper} 是给定拟合的逐点分差界。均使用原距离单位。
}
\examples{
x <- c(0, rep(1, 12), rep(3, 4), 10)
f <- fit_pivot_kernel(x)
pivot_crps(f, c(0, 1, 3, 10))
kernel_survival(c(1, 2), f, elapsed_years = 1)
}
