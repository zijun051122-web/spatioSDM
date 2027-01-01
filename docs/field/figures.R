# Reproduce the static GitHub charts from archived field scores and a fresh
# spatioSDM forecast. Run from the root: Rscript --vanilla docs/field/figures.R
# No downloads or external plotting packages. See docs/field/README.md.
source("docs/examples/rockies.R", encoding = "UTF-8")
out <- "docs/figures"
dir.create(out, showWarnings = FALSE)
check_close <- function(x, y, tolerance = 1e-9) {
  stopifnot(length(x) > 0L, length(x) == length(y), all(is.finite(x)),
            all(is.finite(y)), max(abs(x - y)) < tolerance)
}
field_scores <- read.csv("docs/front-scores.csv")
fresh <- subset(field_scores, cohort == "fresh" & area == "east")
case <- subset(fresh, project == "Rockies")
for (i in seq_len(nrow(field_summary))) {
  row <- field_summary[i, ]
  obs <- subset(case, species == row$species & year == row$year)
  obs <- obs[match(methods_scored, obs$model), ]
  check_close(obs$mse, as.numeric(row[1, methods_scored]))
  stopifnot(all(obs$n == row$visits), all(obs$positive == row$detections))
}
# Average the two horizons within each species, then species within projects.
methods_shown <- c("mega", "mega_native", "dual", "window", "habitat",
                   "annual", "nearest", "protected", "unrestricted")
scores <- subset(fresh, model %in% methods_shown)
stopifnot(!anyDuplicated(scores[c("project", "species", "horizon", "model")]),
          all(table(scores$project, scores$model) == 4L),
          all(scores$n == scores$planned), all(scores$horizon %in% 1:2))
sp <- aggregate(mse ~ project + species + model, scores, mean)
stopifnot(all(table(sp$project, sp$model) == 2L))
pr <- aggregate(mse ~ project + model, sp, mean)
paired <- aggregate(n ~ project, subset(scores, model == "dual"), sum)
for (m in methods_shown) {
  tmp <- pr[pr$model == m, ]
  paired[[m]] <- tmp$mse[match(paired$project, tmp$project)]
}
paired <- paired[order(-paired$n, paired$project), ]
stopifnot(nrow(paired) == 15, sum(paired$n) == 1650, paired$project[1] == "Rockies")
reported <- subset(read.csv("docs/front-overall.csv"),
                   cohort == "fresh" & area == "east" & horizon == 0)
check_close(colMeans(paired[methods_shown]),
            reported$mse[match(methods_shown, reported$model)])
stopifnot(sum(paired$dual < paired$mega) == 14,
          sum(paired$dual < paired$mega_native) == 15)
write.csv(paired, "docs/field/paired-projects.csv", row.names = FALSE)
write.csv(field_summary, "docs/field/rockies-errors.csv", row.names = FALSE)
# Separate 38-project test. Never pool these with the megaSDM exercise.
gains <- read.csv("docs/colonisation/tables/gains.csv")
stopifnot(nrow(gains) == 76L, all(table(gains$project, gains$zone) == 1L))
check_close(gains$dual - gains$patch, gains$gain_dual)
reported <- subset(read.csv("docs/colonisation/tables/paired.csv"),
                   study == "main" & metric == "brier" & challenger == "patch" &
                   model == "dual")
for (z in c("time", "region")) {
  d <- gains[gains$zone == z, ]
  r <- reported[reported$zone == z, ]
  check_close(c(mean(d$dual), mean(d$patch), sum(d$dual > d$patch)),
              c(r$reference, r$risk, r$wins))
}

# Editable SVG text, opaque background, and no linked resources.
ink <- "#102E39"
muted <- "#405967"
green <- "#00675F"
copper <- "#A3421C"
blue <- "#365790"
rule <- "#CAD8D9"
esc <- function(s) {
  s <- gsub("&", "&amp;", s, fixed = TRUE)
  s <- gsub("<", "&lt;", s, fixed = TRUE)
  gsub(">", "&gt;", s, fixed = TRUE)
}
rect <- function(x, y, w, h, col = "white", r = 0, stroke = "none", lw = 1) {
  sprintf('<rect x="%g" y="%g" width="%g" height="%g" rx="%g" fill="%s" stroke="%s" stroke-width="%g"/>',
          x, y, w, h, r, col, stroke, lw)
}
txt <- function(x, y, label, size = 19, col = ink, weight = 400, anchor = "start") {
  sprintf('<text x="%g" y="%g" text-anchor="%s" font-size="%g" fill="%s" font-weight="%g">%s</text>',
          x, y, anchor, size, col, weight, esc(label))
}
dot <- function(x, y, r, fill = green, stroke = "none", lw = 1) {
  sprintf('<circle cx="%g" cy="%g" r="%g" fill="%s" stroke="%s" stroke-width="%g"/>',
          x, y, r, fill, stroke, lw)
}
line <- function(x, y, x2, y2, col = rule, lw = 1, dash = "none") {
  sprintf('<line x1="%g" y1="%g" x2="%g" y2="%g" stroke="%s" stroke-width="%g" stroke-dasharray="%s"/>',
          x, y, x2, y2, col, lw, dash)
}
svg_file <- function(name, lang, height, title, alt, body) {
  svg <- c(sprintf(paste0('<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="%d" ',
              'viewBox="0 0 1080 %d" xml:lang="%s" role="img" aria-labelledby="title desc">'),
              height, height, lang),
           paste0('<title id="title">', esc(title), '</title>'),
           paste0('<desc id="desc">', esc(alt), '</desc>'),
           rect(0, 0, 1080, height, "#F3F7F6", 14),
           '<g font-family="Arial, PingFang SC, Microsoft YaHei, Noto Sans CJK SC, sans-serif">',
           body, '</g>', '</svg>')
  writeLines(enc2utf8(svg), file.path(out, paste0(name, "-", lang, ".svg")),
             useBytes = TRUE)
}
# Display bins only. Calculate errors on the original 8 km cells.
junco <- subset(field, species == "Juncohyemalis" & year == 2000)
junco$x <- ((junco$cell - 1) %% 131) %/% 3
junco$y <- ((junco$cell - 1) %/% 131) %/% 3
junco$n <- 1L
tiles <- aggregate(cbind(n, detected, mega, mega_native, dual) ~ x + y, junco, sum)
stopifnot(nrow(junco) == 92L, sum(junco$detected) == 43L, nrow(tiles) == 49L)
cols <- c("detected", "mega", "mega_native", "dual")
tiles[cols] <- tiles[cols] / tiles$n
check_close(colSums(tiles[cols] * tiles$n) / sum(tiles$n), colMeans(junco[cols]))
write.csv(tiles, "docs/field/junco-blocks.csv", row.names = FALSE)
scale_colour <- function(x) {
  cc <- grDevices::colorRamp(c("#EDF5F9", "#AEDBCF", "#52AEA6", "#126E77", "#113450"))(x)
  grDevices::rgb(cc[, 1], cc[, 2], cc[, 3], maxColorValue = 255)
}
plot_case <- function(lang) {
  zh <- lang == "zh"
  title <- if (zh) "落基山 · 暗眼灯草鹀" else "Dark-eyed Junco  /  Northern Rockies"
  alt <- if (zh) "2000 年东部 92 格中有 43 格检出。两套起点下的官方分数和本包分数按相同空间块比较。" else
    "In 2000, 43 of 92 eastern cells recorded a detection. Maps share the same blocks and colour scale."
  names <- if (zh) c("实际复访", "megaSDM", "megaSDM", "spatioSDM") else
    c("Field survey", "megaSDM", "megaSDM", "spatioSDM")
  notes <- if (zh) c("实测检出比例", "实测起点", "模型起点", "实测起点 · 双尺度") else
    c("Observed fraction", "Survey sources", "Modelled sources", "Survey sources · Dual")
  p <- c(txt(24, 40, title, 28, ink, 700),
         txt(1056, 39, if (zh) "1996 → 2000    /    东部留出区    /    92 格" else
             "1996 → 2000    /    Eastern holdout    /    92 cells", 21, muted, 500, "end"))
  x0 <- min(tiles$x)
  y0 <- min(tiles$y)
  step <- 19
  # Plot in the original north-up grid orientation, one tile per 3 by 3 cells.
  axes <- expand.grid(x = range(tiles$x)[1]:range(tiles$x)[2],
                      y = range(tiles$y)[1]:range(tiles$y)[2])
  for (i in seq_along(cols)) {
    cx <- 147 + (i - 1) * 262
    mx <- function(x) cx + (x - x0 - 4.5) * step
    my <- function(y) 164 + (y - y0) * step
    k <- cols[i]
    metric <- if (i == 1) "43 / 92" else
      sprintf("MSE  %.4f", mean((junco[[k]] - junco$detected)^2))
    p <- c(p, rect(cx - 124, 60, 248, 419, "#FFFFFF", 9, rule),
           txt(cx, 94, names[i], 24, if (i == 4) green else ink, 700, "middle"),
           txt(cx, 122, notes[i], 19, muted, 400, "middle"),
           dot(mx(axes$x), my(axes$y), 1.55, "#BBCBCD"),
           rect(mx(tiles$x) - 8.5, my(tiles$y) - 8.5, 17, 17,
                scale_colour(tiles[[k]]), 2, "#526D79", 0.8),
           txt(cx, 464, metric, 22, if (i == 4) green else ink, 700, "middle"))
  }
  # 3 tile widths = 72 km on the projected grid.
  p <- c(p, line(27, 505, 84, 505, ink, 3), line(27, 498, 27, 506, ink, 2),
         line(84, 498, 84, 506, ink, 2), txt(96, 512, "72 km", 18, muted),
         txt(201, 512, if (zh) "北 ↑" else "N ↑", 18, muted),
         txt(283, 512, if (zh) "检出比例或预测分数" else "Fraction or score", 18, ink),
         '<defs><linearGradient id="scale">',
         sprintf('<stop offset="%g" stop-color="%s"/>', (0:4)/4, scale_colour((0:4)/4)),
         '</linearGradient></defs>', rect(465, 493, 240, 16, "url(#scale)"),
         txt(c(465, 585, 705), 531, c("0", "0.5", "1"), 17, muted, 400, "middle"),
         dot(769, 503, 3, "#748992"),
         txt(784, 510, if (zh) "无测试记录" else "No test record", 18, muted),
         txt(1055, 512, if (zh) "每块 24 km" else "24 km tiles", 18, muted, 400, "end"))
  svg_file("rockies", lang, 545, title, alt, p)
}
# Compare whole workflows. Project rows are ordered by the number of test rows.
plot_projects <- function(lang) {
  zh <- lang == "zh"
  title <- if (zh) "留出整个东部区域，预测未来两期" else "Two future surveys in withheld regions"
  alt <- if (zh) "15 个项目逐项比较。双尺度流程对实测起点改善 14 项，对模型起点改善 15 项。" else
    "The dual workflow lowered MSE in 14 of 15 projects against survey sources and 15 of 15 against modelled sources."
  labels <- c(Rockies = "Rockies", WetFlanders = "WetFlanders", Carpathia = "Carpathia",
              KelloggYear = "KelloggYear", ABVFlanders = "ABVFlanders",
              JPShoreYear = "JPShoreYear", Transylvania = "Transylvania",
              Skagerrak = "Skagerrak", Satochi = "Satochi", JornadaYear = "JornadaYear",
              Estuary = "Estuary", CzechLSD = "CzechLSD", Croche = "Croche",
              Tennessee = "Tennessee", Iowa = "Iowa")
  lab <- if (zh) c("megaSDM · 实测起点", "megaSDM · 模型起点", "spatioSDM · 双尺度") else
    c("megaSDM · Survey", "megaSDM · Modelled", "spatioSDM · Dual")
  symbol <- function(i, x, y) switch(i,
    dot(x, y, 6.4, "#FFFFFF", copper, 3),
    rect(x - 5.6, y - 5.6, 11.2, 11.2, "#FFFFFF", 0, blue, 2.7),
    dot(x, y, 6.5, green, "#FFFFFF", 1))
  p <- c(txt(25, 40, title, 27, ink, 700),
         txt(1055, 39, if (zh) "15 项监测   /   1,650 条复访记录" else
             "15 projects   /   1,650 revisit records", 21, muted, 500, "end"))
  for (i in 1:3) {
    x <- c(39, 395, 774)[i]
    p <- c(p, symbol(i, x, 85), txt(x + 17, 92, lab[i], 21))
  }
  xmap <- function(z) 255 + 951 * z
  axis <- seq(0, 0.6, by = .1)
  y <- 178 + (0:14) * 34
  bottom <- 707
  p <- c(p, rect(14, bottom - 21, 1052, 43, "#DEEEEA", 5),
         txt(24, 137, if (zh) "项目" else "Project", 18, muted),
         txt(212, 137, if (zh) "记录" else "Rows", 18, muted, 400, "end"),
         txt(xmap(axis), 137, sprintf("%.1f", axis), 18, muted, 400, "middle"),
         txt(1052, 137, if (zh) "双尺度 MSE" else "Dual MSE", 18, muted, 400, "end"),
         line(xmap(axis), 147, xmap(axis), 729),
         line(17, y + 17, 1063, y + 17, "#DCE6E6"),
         txt(24, y + 7, labels[paired$project], 19),
         txt(212, y + 7, paired$n, 18, muted, 400, "end"),
         txt(24, bottom + 7, if (zh) "项目等权" else "Equal weight", 19, ink, 700),
         txt(212, bottom + 7, "1,650", 18, ink, 600, "end"))
  coords <- c("mega", "mega_native", "dual")
  all <- as.matrix(paired[coords])
  all <- rbind(all, colMeans(all))
  yy <- c(y, bottom)
  # Keep nearly equal or coincident estimates visible on different tracks.
  p <- c(p, line(xmap(apply(all, 1, min)), yy, xmap(apply(all, 1, max)), yy,
                 "#AABABC", 2.1))
  for (i in 1:3) p <- c(p, symbol(i, xmap(all[, i]), yy + c(-6, 0, 6)[i]))
  p <- c(p, txt(1052, yy + 7, sprintf("%.4f", all[, 3]), 19, green, 600, "end"),
         txt(24, 764, if (zh) "← 均方误差（MSE）越低越好" else
               "← Lower mean squared error (MSE) is better", 20, ink, 600),
         txt(1054, 764, if (zh) "每个项目各选 2 个物种，预测 2 期" else
               "Two species and two periods per project", 18, muted, 400, "end"))
  svg_file("transfer", lang, 786, title, alt, p)
}
# Separate within-package comparison: each dot is one project, not one record.
plot_occupancy <- function(lang) {
  zh <- lang == "zh"
  title <- if (zh) "加入定殖和持续占据后，哪些项目改善了？" else
    "How did the occupancy model change detection error?"
  alt <- if (zh) "38 个项目等权。原站 19 项、留出区 25 项的 Brier 分数下降。" else
    "Brier scores fell in 19 of 38 projects at monitored sites and 25 of 38 in held-out regions."
  p <- c(txt(23, 42, title, 27, ink, 700),
         txt(1055, 40, if (zh) "38 个项目 · 每点一项" else "38 projects · one dot each", 19,
             muted, 400, "end"))
  for (i in 1:2) {
    d <- gains[gains$zone == c("time", "region")[i], ]
    x0 <- 99 + (i - 1) * 527
    x <- function(v) x0 + 929 * v
    y <- function(v) 514 - 929 * v
    ticks <- (0:4)/10
    pct <- 100 * (1 - mean(d$patch)/mean(d$dual))
    tag <- if (zh) c("原站跨期", "整片留出区")[i] else c("Monitored sites", "Withheld region")[i]
    sub <- if (zh) sprintf("%d / 38 项改善  ·  平均误差降低 %.2f%%", sum(d$patch < d$dual), pct) else
      sprintf("%d / 38 improved   ·   %.2f%% lower mean error", sum(d$patch < d$dual), pct)
    p <- c(p, txt(x(.2), 86, tag, 24, ink, 700, "middle"),
           txt(x(.2), 116, sub, 19, green, 600, "middle"),
           rect(x(0), y(.4), 371.6, 371.6),
           line(x(ticks), y(0), x(ticks), y(.4)), line(x(0), y(ticks), x(.4), y(ticks)),
           txt(x(ticks), 540, sprintf("%.1f", ticks), 17, muted, 400, "middle"),
           txt(x0 - 11, y(ticks) + 6, sprintf("%.1f", ticks), 17, muted, 400, "end"),
           line(x(0), y(0), x(.4), y(.4), "#57696D", 2, "6 5"),
           sprintf('<g transform="translate(%g 328) rotate(-90)">', x0 - 60),
           txt(0, 0, if (zh) "占据动态模型 · Brier" else "Occupancy model · Brier",
               19, ink, 500, "middle"), "</g>",
           txt(x(.2), 573, if (zh) "原双尺度方法 · Brier" else "Earlier dual model · Brier",
               19, ink, 500, "middle"))
    flag <- d$patch < d$dual
    for (j in seq_len(nrow(d))) {
      xx <- x(d$dual[j])
      yy <- y(d$patch[j])
      p <- c(p, "<g>", paste0("<title>", esc(d$project[j]), "</title>"),
             if (flag[j]) dot(xx, yy, 5.4, green, "white", 1) else
               rect(xx - 4.7, yy - 4.7, 9.4, 9.4, "white", 0, copper, 2.3), "</g>")
    }
  }
  p <- c(p, dot(79, 618, 6.5), txt(95, 625, if (zh) "误差降低" else "Lower error", 19),
         rect(359, 612, 11, 11, "white", 0, copper, 2.5),
         txt(382, 625, if (zh) "误差升高" else "Higher error", 19),
         line(709, 618, 754, 618, muted, 2.4, "6 5"),
         txt(766, 625, if (zh) "两种方法误差相等" else "Equal error", 19))
  svg_file("occupancy", lang, 648, title, alt, p)
}
# The optional biomod2 tutorial can be audited without a network or Java.
bm <- read.csv("docs/field/biomod-scores.csv")
bm_check <- read.csv("docs/field/biomod-errors.csv")
stopifnot(!anyDuplicated(bm[key]))
bt <- merge(observed[c(key, "detected")], bm, by = key, all = TRUE)
stopifnot(nrow(bt) == 360, all(complete.cases(bt)), nrow(bm_check) == 4)
for (i in seq_len(nrow(bm_check))) {
  d <- bt[bt$species == bm_check$species[i] & bt$year == bm_check$year[i], ]
  stopifnot(nrow(d) == bm_check$n[i])
  for (m in c("ensemble", "dual", "habitat", "window")) {
    check_close(mean((d[[m]] - d$detected)^2), bm_check[[m]][i])
  }
}
plot_ensemble <- function(lang) {
  zh <- lang == "zh"
  title <- if (zh) "同一张 biomod2 集成图，加入调查信息后" else
    "Adding survey information to a biomod2 ensemble"
  alt <- if (zh) "两种鸟各两期，三组双尺度预测比集成图误差低。四组等权时无邻站预测误差最低。" else
    "Dual scores beat the static ensemble in three of four cases. The local baseline without neighbours had the smallest average error."
  p <- c(txt(24, 40, title, 27, ink, 700),
         txt(1053, 39, if (zh) "落基山 · 东部留出区" else "Rockies · Eastern holdout",
             20, muted, 400, "end"))
  method_labels <- if (zh) c("原集成图", "加检出基准 · 无邻站", "加检出基准与双尺度传播") else
    c("Static ensemble", "Local baseline only", "Baseline + dual kernel")
  cols <- c("ensemble", "habitat", "dual")
  err <- bm_check[order(bm_check$species, bm_check$year), ]
  xx <- as.matrix(err[cols])
  xx <- rbind(xx, colMeans(xx))
  stopifnot(all(xx > .20), all(xx < .36))
  x <- function(v) 272 + (v - .2) * 4590
  y <- c(169, 219, 274, 324, 385)
  tag <- if (zh) c("暗眼灯草鹀", "松金翅雀") else c("Dark-eyed Junco", "Pine Siskin")
  tag <- c(paste(rep(tag, each = 2), err$year, sep = "   "),
           if (zh) "四组等权" else "Equal weight")
  marks <- seq(.20, .36, by = .02)
  p <- c(p, rect(14, 362, 1052, 46, "#DEEEEA", 5),
         line(x(marks), 141, x(marks), 410),
         line(20, c(194, 246, 299, 351), 1055, c(194, 246, 299, 351), "#D7E2E3"),
         txt(x(marks), 130, sprintf("%.2f", marks), 18, muted, 400, "middle"),
         txt(25, y + 6, tag, 20, ink, c(rep(400, 4), 700)),
         txt(25, 130, if (zh) "物种与年份" else "Species and year", 18, muted),
         line(x(apply(xx, 1, min)), y, x(apply(xx, 1, max)), y, "#A1B1B5", 2.5))
  for (i in 1:3) {
    cx <- c(39, 352, 698)[i]
    marker <- function(a, b) switch(i, dot(a, b, 6, "white", copper, 3),
                                    rect(a - 5.3, b - 5.3, 10.6, 10.6, "white", 0, blue, 2.5),
                                    dot(a, b, 6.6, green, "white", 1))
    p <- c(p, marker(cx, 83), txt(cx + 18, 90, method_labels[i], 20),
           marker(x(xx[, i]), y + c(-10, 0, 10)[i]))
  }
  p <- c(p, txt(24, 444, if (zh) "← 均方误差（MSE）越低越好" else
                  "← Lower mean squared error (MSE) is better", 19, ink, 600),
         txt(1053, 444, if (zh) "同一批 360 条复访记录" else
               "Same 360 revisit records", 19, muted, 400, "end"))
  svg_file("ensemble", lang, 467, title, alt, p)
}

for (lang in c("zh", "en")) {
  plot_ensemble(lang)
  plot_case(lang)
  plot_projects(lang)
  plot_occupancy(lang)
}
