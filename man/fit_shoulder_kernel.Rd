\name{fit_shoulder_kernel}
\alias{fit_shoulder_kernel}
\title{中段局部平滑的保均值扩散核}
\usage{
fit_shoulder_kernel(distance, elapsed_years = 1, group = NULL, year = NULL,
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
按正距离的邻域间隔平滑各训练样本，再将连续的平滑目标投影到
Gamma 概率分段上。保持零点概率、含零均值和时间尺度不变。
}
\details{
使用两种排序邻域。以训练 Gamma 的正距离分位为参考，在第 50 到
90 百分位减小局部带宽，并将相应分段的正则惩罚减半。
跨组或逐年前推比较四个平滑倍率。振幅向 1 收缩。
每段保留原质量的百分之一。少于三个正距离时，直接使用匹配 Gamma。
解析计算所有极值，将任何距离上的额外 CRPS 限定为共同均值的百分之八以内。
这是最坏损失界。未知总体中平均分差的符号依赖研究和年份的分布。
}
\value{
返回 \code{dispersal_kernel_spec} 类型的 \code{"transport"} 核，
适用于 \code{\link{transport_crps}} 和 \code{\link{multi_year_kernel}}。
\code{fit} 含内部对比表 \code{cv}、倍率 \code{width}、
振幅 \code{trust} 和归一化最大额外损失 \code{harm}。
}
\examples{
d <- c(0, 1, 2, 3, 2, 3, 5, 0, 1, 6, 9, 8)
f <- fit_shoulder_kernel(d, group = rep(1:6, each = 2))
transport_crps(f, c(0, 2, 6))
g <- fit_shoulder_kernel(d, year = rep(2019:2022, each = 3))
kernel_survival(c(0, 1, 5), g, elapsed_years = 1)
}
