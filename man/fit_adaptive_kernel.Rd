\name{fit_adaptive_kernel}
\alias{fit_adaptive_kernel}
\title{从分组位移样本拟合保留零距离的扩散核}
\usage{
fit_adaptive_kernel(distance, elapsed_years = 1, group = NULL)
}
\arguments{
\item{distance}{非负有限距离向量，单位 km，至少一条正距离。零须为实际观测值。}
\item{elapsed_years}{正整数，单值或与距离等长。单次传播事件用 1，此时尺度为每次事件。}
\item{group}{与距离等长的非缺失组标识，例如年份或亲本。默认每行独立成组。}
}
\description{
对正速度施加保持算术均值的对数正态平滑，保留观测零值的概率质量。
用训练数据留整组交叉验证选择平滑带宽。
}
\details{
速度为距离除以观察年数。每条记录获得等权，乘以
\eqn{\exp(h Z - h^2/2)}，其中 \eqn{Z} 为标准正态变量。
在 \code{1/(4*n), 0.04, 0.08, 0.16, 0.32, 0.64, 1.28} 中选择
逐记录平均连续排序概率分数（CRPS）最小的合格带宽，并列选小者。
与经验生存函数的平方积分距离不超过样本均速乘以各组样本比例平方和的四分之一
（归一化容差 \code{1e-12}）。只有一组时取最小带宽，交叉验证分数缺失。
计算时间最坏按样本量平方增长，预测时间与不同正速度数成正比。

多年外推假设窗口内速度持续不变。只有一次性事件距离时不应把它直接解释为年推进量。
观测零值可能来自空间分辨率。模型不校正漏检、删失或抽样范围。
阈值达到正位移的样本比例时可达半径为零，原地仍可达。
}
\value{
\code{dispersal_kernel_spec} 对象，含 \code{annual_mean}、\code{annual}、
\code{parameters}（相对均速的中心、无条件权重、零与正值比例及带宽）和 \code{fit}。
后者含样本数 \code{n}、组数 \code{groups}、有效组数 \code{effective_groups}、
候选表 \code{cv}、选中行号 \code{selected}、训练 \code{crps}、
平方积分偏离 \code{deviation}、上限 \code{limit} 和生存函数平方积分 \code{integral_squared}。
}
\seealso{\code{\link{fit_speed_kernel}}, \code{\link{multi_year_kernel}}, \code{\link{kernel_survival}}}
\examples{
s <- fit_adaptive_kernel(c(0, 0.4, 0.8, 1, 2.5, 3), group = rep(1:3, each = 2))
s$fit$cv
kernel_survival(c(0, 1, 2), s, elapsed_years = 1)
}
