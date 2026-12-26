\name{fit_envelope_kernel}
\alias{fit_envelope_kernel}
\title{带有全距离评分约束的多区间联合扩散核}
\usage{
fit_envelope_kernel(distance, elapsed_years = 1, group = NULL, year = NULL,
                    recent = !is.null(year), power = 1)
}
\arguments{
\item{distance}{有限非负距离向量，单位 km，至少一个正值。}
\item{elapsed_years}{正整数，单值或与距离等长。单次距离事件取 1。}
\item{group}{可选的组标识向量，与距离等长，缺省每条各一组。}
\item{year}{可选的数值型时期向量。指定时基准用前推校准，
同组关联记录从当期历史拟合中排除。}
\item{recent}{有时期时默认启用近期权重。}
\item{power}{0 至 2 的时间幂次，或 \code{"estimate"}。
估计规则、零值概率、均值和 Gamma 形状与 \code{\link{fit_transfer_kernel}} 一致。}
}
\description{
保持零点质量、预测均值不变，用一个带全局损失约束的凸规划联合确定
34 个正距离区间的概率。整组和跨年输入使用同一形状估计规则。
}
\details{
基准仍由训练内留组或历史前推确定。形状目标采用全部训练正距离，
按共同的训练正均值和时长标准化。每个区间至少保留基准概率的百分之一。
以正样本数和有效组数控制卡方正则，在条件均值节点施加保守的二次约束，
把任意非负结果的超额连续分级概率评分限制在预测均值的百分之八以内。
之后再乘以 \eqn{n_+ p/(60+n_+ p)}，其中 \eqn{p} 为正值概率。
不足三个训练正值时保留匹配 Gamma。
以上界限只针对相同基准的单次分差，不能代替跨地区或未来时期的风险验证。
}
\value{
返回类型为 \code{dispersal_kernel_spec} 的 \code{"transport"} 核，
可用于 \code{\link{transport_crps}} 与 \code{\link{multi_year_kernel}}。
\code{fit} 记录正值数、有效组数、正则强度、预算、振幅 \code{trust}、
归一化超额损失上界 \code{harm} 与训练改善 \code{training_gain}。
}
\examples{
d <- c(0, 1, 2, 3, 2, 3, 5, 0, 1, 6, 9, 8)
f <- fit_envelope_kernel(d, group = rep(1:6, each = 2))
transport_crps(f, c(0, 2, 6))
g <- fit_envelope_kernel(d, year = rep(2019:2022, each = 3))
kernel_survival(c(0, 1, 5), g, elapsed_years = 1)
}
