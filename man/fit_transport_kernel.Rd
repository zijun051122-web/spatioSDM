\name{fit_transport_kernel}
\alias{fit_transport_kernel}
\alias{transport_crps}
\title{在概率尺度校准均值不变的距离分布并计算成对 CRPS}
\usage{
fit_transport_kernel(distance, elapsed_years = 1, group = NULL, year = NULL,
                     recent = !is.null(year), power = 1, stabilize = FALSE)

transport_crps(spec, distance, elapsed_years = 1)
}
\arguments{
\item{distance}{非负有限距离向量，单位 km。拟合至少需要一个正值。评分时使用待评价距离。}
\item{elapsed_years}{正整数时长，单值或与距离等长，事件距离用 1。}
\item{group}{与距离等长的关联组标识。缺省每行一组。}
\item{year}{数值型观测期，与距离等长。提供后按时间前推，训练排除与当期同组的记录。}
\item{recent}{有观察期时默认启用，等权和近期衰减权重各半。}
\item{power}{0 至 2 的时长幂次，或 \code{"estimate"}。估计规则与
\code{\link{fit_transfer_kernel}} 一致，只有一个有效时长时估计结果为先验 0.75。}
\item{stabilize}{可选的探索性规则。按有效校准组数加大正则化，仅一个有效校准组时回到匹配 Gamma。}
\item{spec}{\code{fit_transport_kernel}、\code{\link{fit_block_kernel}} 或
\code{\link{fit_envelope_kernel}} 的拟合结果。}
}
\description{
保持预测均值、零点质量和时间尺度不变，在正距离 Gamma 的概率轴上学习分段线性单调变换。
拟合使用带二次惩罚的连续分级概率评分（CRPS）。不使用观测设计、距离上限或测试数据。
}
\details{
基准 Gamma 用训练内留组或前推 CRPS 确定形状。当没有时期或只有一个时期时，
校准目标是按训练正距离均值标准化的正距离。多个时期则用此前训练段的尺度
标准化后续正距离，只采用有正值预测尺度的前推段。可用段为空时保留匹配 Gamma。

概率切点为 0、0.025、0.075、0.15、0.25、0.4、0.55、0.7、0.82、0.91、
0.96、0.99、0.998 和 1。对区间质量施加总质量和条件均值约束，每段保留至少原质量的
百分之一。向原质量的卡方惩罚强度为 0.03 乘以一加训练组总权重的二范数，
再除以可用正校准数的平方根。可选规则再乘以 \eqn{1+11/(g-1)}，
其中 \eqn{g} 为有效校准组数。有时序时按时期计组。用
\code{\link{multi_year_kernel}} 计算窗口分布，不适用独立步长卷积。
}
\value{
拟合返回 \code{dispersal_kernel_spec} 对象。其 \code{parameters} 含
\code{positive}、\code{zero}、\code{shape}、\code{power}、\code{basis} 和
\code{weights}。\code{fit} 给出训练量、有效组数、校准量、正则化强度及
\code{training_gain} 和 \code{training_lower}。后两者针对标准化正距离的
训练目标，不能解释为预测风险下界。

评分返回数据框，每行包含匹配 \code{gamma}、\code{transport} 两个 CRPS，
\code{gain} 为前者减后者，\code{lower} 和 \code{upper} 为对任意非负结果
的单条分差范围，单位 km。该范围不是置信区间。正的观测改善不足以证明总体优越性。
}
\seealso{\code{\link{fit_local_kernel}}, \code{\link{kernel_survival}}}
\examples{
d <- c(0, 1, 1, 1.1, 3, 2, 0.2, 5, 0.5, 3)
f <- fit_transport_kernel(d, group = rep(1:5, each = 2))
f$parameters$weights
kernel_survival(c(0, 1, 5), f, 1)
transport_crps(f, c(0, 1.3, 4.5))
}
