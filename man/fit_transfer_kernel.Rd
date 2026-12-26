\name{fit_transfer_kernel}
\alias{fit_transfer_kernel}
\title{用分组或时间验证拟合向 Gamma 收缩的扩散核}
\usage{
fit_transfer_kernel(distance, elapsed_years = 1, group = NULL, year = NULL,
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
对正距离拟合 Gamma，并用中心位于实测正距离的均匀分布混合修正形状。
参照与混合核共用同一加权均值和零点质量。根据训练集内的留出 CRPS 选择带宽和修正比例。
}
\details{
除以窗口长度的 \code{power} 次方后拟合。时段有序时，先用约前三分之一的时段初始化，
依次预测下一时段。衰减权重以观测期序号为单位，半衰期为 2 和观测期个数平方根中的较大值。
若只给一组或一期，以训练 CRPS 拟合 Gamma，修正比例为 0。
若关联组排除导致全部时序验证都不可用，函数会报错。
估计时长指数时，斜率惩罚以 0.75 为中心，强度为 1。只有一个有效时长时
\code{"estimate"} 直接返回先验值 0.75，不能从这一窗口辨识指数。

均匀分量的相对半宽候选为 0.1、0.3、0.6 和 0.9。修正比例上限为
\eqn{1/(1+\sqrt{\sum_g a_g^2})}，其中 \eqn{a_g} 为每个组或时段的总权重。
模型保持零点概率。选择分数与下界仅适用于训练内的验证预测。

对长度为 \eqn{t} 的新窗口，分布按 \eqn{t^{\mathrm{power}}} 放大。
每个栅格步单独应用时间缩放，幂次不为 1 时分步和单步投影不等价。
单次事件距离不自动代表年推进速度。未校正抽样范围、漏检、删失或地点变化。
}
\value{
\code{dispersal_kernel_spec} 对象，含 \code{annual_mean}、\code{annual}、
\code{parameters}（Gamma 形状 \code{shape}、修正比例 \code{share}、带宽、正值和零值概率、
时长指数、局部分布及交叉积分）和 \code{fit}。后者包含训练量、组数、权重有效组数、
是否前推、近期加权标记、内层验证量、候选表 \code{cv}、选择行号及惩罚强度。
表中 \code{gain} 与 \code{lower} 为对同条件 Gamma 的内层 CRPS 改善和下界，单位 km。
}
\seealso{\code{\link{fit_adaptive_kernel}}, \code{\link{multi_year_kernel}}, \code{\link{kernel_survival}}}
\examples{
x <- c(0, 0.3, 1, 1.2, 3, 2.2, 0.3, 4)
s <- fit_transfer_kernel(x, year = rep(2017:2020, each = 2))
s$fit$cv
kernel_survival(c(0, 1, 2), s, elapsed_years = 1)
}
