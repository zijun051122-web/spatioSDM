\name{sample_background}
\encoding{UTF-8}
\alias{sample_background}
\title{在训练域内按栅格单元抽取背景点}
\description{
在所有环境变量均有限的单元中，不放回地抽取背景点。可按可达域、
训练观测的距离和调查努力限制候选单元，也可按环境组合分层。
背景点用于刻画可用环境，不能当作调查已确认的缺失记录。
}
\usage{
sample_background(
  env, occ, n = 1000, method = c("random", "environment", "hybrid"),
  buffer_km = NULL, buffer_fraction = 1, accessible = NULL,
  bias = NULL, exclude_occ = TRUE, seed = 1, nbins = 5L,
  hybrid_fraction = 0.5, block_cells = 100000L
)
}
\arguments{
\item{env}{一个或多个预测变量构成的 \code{SpatRaster}，每层均应有值。}
\item{occ}{训练集出现点。接受点状 \code{SpatVector}，或前两列为数值
横纵坐标的矩阵、数据框。无坐标系标记时按 \code{env} 的坐标解释。
所有点必须落在有效训练域中，传入不同坐标系的点会报错。}
\item{n}{抽取的不同单元数，正整数。}
\item{method}{\code{"random"} 按单元随机抽样，\code{"environment"}
按环境组合分层，\code{"hybrid"} 先分层再从余下单元随机补足。}
\item{buffer_km}{可选的正数。单元中心至最近训练点的最大距离（千米），
用于界定缓冲区。需要明确的坐标系。经纬度使用球面距离，投影坐标使用
平面距离并转换单位。}
\item{buffer_fraction}{缓冲区内的目标比例，取值在 0 至 1 之间。
默认只取区内，0 表示只取区外。非默认值要求指定 \code{buffer_km}。}
\item{accessible}{可选的训练域。与 \code{env} 对齐的单层数值或逻辑
\code{SpatRaster} 中仅有限正值可用，也可传入相同坐标系的多边形
\code{SpatVector}，按单元中心栅格化。可以合并研究区、陆地或海域和
训练折掩膜。默认不另行推断陆海界线。}
\item{bias}{可选的同网格单层数值调查努力栅格。正值越大，单元抽取
优先级越高。零和缺失值排除该单元。候选域内的负值及无穷值会报错。
需事先用独立调查信息或仅用训练数据构建。}
\item{exclude_occ}{是否剔除训练出现点所在单元。重复出现的单元只剔除一次。}
\item{seed}{非负整数随机种子。调用结束或报错后恢复调用者的随机数状态。}
\item{nbins}{每个连续变量等宽分箱数，至少为 2 的整数。}
\item{hybrid_fraction}{混合设计中按环境分层抽取的比例，取值在 0 至 1
之间。其余采用随机抽样。}
\item{block_cells}{每个读取块的目标单元数，正整数。实际按整行读取，
每块至少一行。}
}
\details{
在交叉验证的每个训练折内单独调用。仅传入训练出现点，并用
\code{accessible} 或掩膜后的 \code{env} 排除验证区域。未排除的完整栅格
都会成为候选域。缓冲区由传入点的实际坐标确定，边界计入区内。区外样本
仍须满足训练域及调查努力限制。区内配额取 \code{floor(n * buffer_fraction + 0.5)}，
区外取余数。任一区域候选不足即报错，不自动放宽限制。

环境分层只在需要分层的区域内，用合格单元共同估计各连续变量的极值。
常量层使用一个箱，分类栅格按类别编码分箱。各层箱号组合构成分层。
每个区域先在所有非空层各取一个，再在未耗尽的层各取一个，逐轮继续。
最后一轮名额不足时，按各层下一候选的随机优先级填满。变量很多时，
每层可能只有少量单元，此时分层的效果有限。

每个单元用独立均匀随机数 \eqn{U} 和努力权重 \eqn{w} 计算
\eqn{-\log(U)/w}，按从小到大的顺序抽取。程序在对数尺度排序以避免溢出。
分层时先在层内排序，再按轮次和优先级排序。没有努力栅格时权重相同，
对应等概率单元抽样。在经纬网格中，各单元的实际面积可能不同。
若希望按面积抽样，可将单元面积纳入权重。混合设计先对总量和区内配额
分别按分层比例四舍五入，区外分层配额取两数之差。随机补足采用另一组
独立优先级，并移除已经选中的单元。

按块处理，每个抽样池只保留配额所需的最佳候选。环境分层需两次扫描，
随机抽样只需一次。缓冲距离由 \code{terra} 计算，可能生成临时栅格。
}
\value{
含 \code{x}、\code{y} 和 \code{cell} 三列的数据框，前两列为原坐标系
下的单元中心，末列为栅格单元编号。可直接传给 \code{\link{fit_sdm}} 的
\code{bg}。属性 \code{attr(result, "diagnostics")} 包含抽样方式、样本数、
种子、出现单元数、排除的出现单元数、缓冲半径、努力和掩膜标记。
其中 \code{zones} 给出各区域的候选数、实取数、分层数、随机数以及分层
阶段覆盖的环境组合数。
}
\references{
环境空间抽样比较见 \doi{10.1016/j.ecolmodel.2024.110754}。
调查努力加权的实证研究见 \doi{10.1002/ecog.08202}。
淡水系统可达域与采样偏差的比较见 \doi{10.1016/j.ecolmodel.2023.110592}。
}
\examples{
r <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10000,
                 ymin = 0, ymax = 10000, crs = "EPSG:3857", vals = 1:100)
train <- terra::xyFromCell(r, c(22, 54))
bg <- sample_background(r, train, n = 12, method = "hybrid",
                        accessible = r <= 80, buffer_km = 2,
                        buffer_fraction = 0.5, seed = 4)
attr(bg, "diagnostics")$zones
}
