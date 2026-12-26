\name{dispersal_frontier}
\alias{dispersal_frontier}
\title{计算多时间步占据的临界年扩散率}
\usage{
dispersal_frontier(
  suitability,
  time_steps,
  source,
  kernel = dispersal_kernel_spec("exponential", 1),
  uncertainty = NULL,
  suitability_threshold = 0.5,
  reach_threshold = 0.5,
  maturity_years = 0
)
}
\arguments{
\item{suitability}{有 CRS 的 SpatRaster，每个年份一层，第一层给出基准网格。
后续适宜度须在 [0,1] 内，可含 NA。}
\item{time_steps}{严格递增的年份，间隔为正整数，每层对应一个年份。}
\item{source}{已成熟的基准占据区。接受单层 SpatRaster（正值为源）、
点 SpatVector 或本栅格坐标系下的两列坐标矩阵。}
\item{kernel}{\code{\link{dispersal_kernel_spec}} 年度规格，年均距离为参考年率（km/年）。
核族与形状固定。}
\item{uncertainty}{来自 \code{\link{dispersal_uncertainty_spec}} 的年率分布。
不提供时将参考年率视为常数。整条轨迹共用同一个年率。}
\item{suitability_threshold}{适生阈值，范围 [0,1]。}
\item{reach_threshold}{可达概率阈值，严格在 0 与 1 之间。
对应 \code{\link{dispersal_series}} 二值模式的 \code{binary_threshold}。}
\item{maturity_years}{新占据后成为扩散源所需年数，非负。仅在每个区间起点检查。}
}
\description{
各向同性距离、二值适宜度、成熟期及局地消失条件下，求每个像元在每个年份
被占据所需的最低年均扩散率。对速率分布直接积分，无需抽样。
}
\details{
以年均值为 1 的多年核上尾分位数 q 为尺度，跨距离 d 所需的年率为 d/q。
新定殖取所有源中，源成熟所需年率和 d/q 二者最大值的最小值。
与原居民留存所需年率取较小值。适宜度缺失或低于阈值均中断留存，
重新定殖后重新计时。对每一临界值 b，概率取 P(R >= b)，包括恰好相等的离散质量。
概率描述速率不确定性下通过模型门槛的比例，不能替代野外检出概率。

本函数不含阻力、漂移与连续适宜度门。多年 Weibull 和对数正态使用
\code{\link{multi_year_kernel}} 返回的数值分位数（有解析解时除外）。
逐步使用分块距离矩阵，最坏每步计算量与源数和适生像元数的乘积成正比。
若只需一个速率的大范围投影，可直接使用 \code{\link{dispersal_series}}。
数学证明和可执行示例见 \code{vignette("dispersal-frontier", package = "spatioSDM")}。
}
\value{
各栅格与统计表只包含基准年之后的时间步。
\item{critical_rate}{SpatRaster，单位 km/年。0 表示任意正年率均可，
Inf 表示没有有限年率能实现占据（含不适生），当前适宜度缺失处为 NA。}
\item{occupancy_probability}{各时间步的总占据概率，含留存。}
\item{colonization_probability, loss_probability}{分别为从未占据到占据、从占据到未占据的
无条件概率。前一步缺失按未占据处理，当前步缺失输出 NA。}
\item{stats}{按年份给出卷积方法、单位年均值的可达距离、适生数、参考年率的
占据数与缺口、占据数的期望与标准差、期望缺口、所有当期适生格同时占据的
临界年率与概率。无适生格时最后两项为 NA。计数单位是像元。}
\item{time_steps, kernel, uncertainty_spec, suitability_threshold, reach_threshold,
maturity_years}{输入与实际采用的参数。}
}
\examples{
r <- terra::rast(nrows = 1, ncols = 3, xmin = 0, xmax = 3000,
                 ymin = 0, ymax = 1000, crs = "EPSG:3857", vals = 1)
src <- terra::setValues(r, c(1, 0, 0))
k <- dispersal_kernel_spec("exponential", 1.6)
u <- dispersal_uncertainty_spec("samples", values = c(1, 1.6, 3))
z <- dispersal_frontier(c(r, r, r), 0:2, src, k, u)
z$stats
terra::values(z$critical_rate)
}
