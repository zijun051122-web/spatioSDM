# Run from the package source root with Pandoc 3 on PATH.
# Combines the written evidence, native MathML, and a CSS-only study plot.
options(encoding = "UTF-8")
setwd("docs")
names <- c("relay-study","relay-proof","relay-literature","relay-legacy","relay-parity","relay-design")
anchors <- c("results","theory","evidence","past","parity","plan")
parts <- lapply(seq_along(names), function(i) {
  z <- readLines(paste0(names[i], ".md"), encoding = "UTF-8", warn = FALSE)
  # Display equation numbers in MathML as well as in the TeX source.
  for (j in 1:10) z <- gsub(paste0("\\tag{",j,"}"),paste0("\\qquad (",j,")"),z,fixed=TRUE)
  z <- sub("[打开离线对比图](relay-report.html) · ", "", z, fixed = TRUE)
  z[1] <- paste0(z[1], " {#", anchors[i], "}")
  for (j in seq_along(names)) {
    z <- gsub(paste0("(", names[j], ".md)"), paste0("(#", anchors[j], ")"), z, fixed = TRUE)
  }
  c(z, "")
})
d <- read.csv("relay-scores.csv")
eq <- read.csv("relay-equal.csv")
post <- read.csv("relay-retention.csv")
labs <- c(CzechJPSP="捷克繁殖鸟",
          UKBBS="英国繁殖鸟",
          FinnWBC="芬兰冬鸟",
          BBS_CO="科罗拉多鸟类",
          Austria="奥地利蚊类",
          CWAC="南非水鸟",
          Ponderosa="亚利桑那松林",
          Sweden="瑞典繁殖鸟",
          Toronto="多伦多底栖动物",
          Cusuco="洪都拉斯森林鸟",
          Phoenix="凤凰城鸟类",
          Hertta="芬兰溪流鱼类",
          Hokkaido="北海道鱼类",
          NFPD="英格兰鱼类")
titles <- c("官方对照¹","气温回放","同历史传播","固定源","调权窗口指数","自动持续项")
band <- function(v,labels,header){
  top <- max(1,ceiling(100*max(abs(v))))
  scale <- 5000/top
  rows <- sprintf(paste0('<div class="row"><span>%s</span><div class="track">',
        '<i style="left:%.4f%%;width:%.4f%%;background:%s"></i></div>',
        '<strong>%+.3f%%</strong></div>'), labels, 50+pmin(0,v*scale),
        abs(v)*scale,ifelse(v>0,"#057268","#b45829"),100*v)
  paste0('<div class="row axis"><span>',header,'</span><div><span>−',top,
    '%</span><span>0</span><span>+',top,'% </span></div><span>改善</span></div>',
    paste(rows,collapse=""))
}
panel <- function(i) {
  ref <- c("mega","mega","mega_history","fixed","window_tuned","relay")[i]
  fit <- c("relay","relay","common_relay","relay","relay","adaptive")[i]
  sc <- if(i==2)"replay"else "static"
  score <- function(m) {
    data <- switch(m,mega_history=eq,adaptive=post,d)
    g <- data[data$model==m & data$batch=="new" & data$scenario==sc,]
    stopifnot(nrow(g)==68)
    scores <- tapply(g$mse,list(g$project,g$horizon),mean)[names(labs),]
    c(rowMeans(scores),colMeans(scores),mean(scores))
  }
  v <- 1-score(fit)/score(ref)
  paste0('<div class="panel p',i,'">',band(v[1:14],labs,"新增监测项目"),'<hr>',
         band(v[15:16],c("第一期","第二期"),"预测期"),
         '<div class="row summary"><strong>汇总改善</strong><span></span><strong>',
         sprintf("%+.3f%%",100*v[17]),'</strong></div><p>参照 <code>',ref,
         '</code>　候选 <code>',fit,'</code></p></div>')
}
buttons <- paste0('<input id="h',1:6,'" name="split" type="radio"',
                  ifelse(1:6==1,' checked',''),'><label for="h',1:6,'">',titles,'</label>',collapse="")
plot <- paste0('<div class="forest"><div class="label">与对照相比的均方误差降幅</div><br>',buttons,
   paste(vapply(1:6,panel,character(1)),collapse=""),
   '<p>¹ 共同实测起点。绿色向右表示候选误差更低，橙色向左表示参照误差更低。各图横轴随选项调整。汇总按后期、物种和项目逐层等权。除气温回放外，均使用基期环境。同历史传播与自动持续项是补充分析。</p></div>')
pos <- grep("^## 跨期结果",parts[[1]])[1]
stopifnot(!is.na(pos))
parts[[1]] <- append(parts[[1]],c("", "~~~{=html}",plot,"~~~",""),pos)
style <- '<style>
:root{color-scheme:light;--ink:#172f3a;--teal:#006e68;--grey:#526b76;--line:#cfdddf}
*{box-sizing:border-box}html{background:#f6f8f7;color:var(--ink)}
body{margin:auto;padding:30px 5vw 120px;max-width:1160px;font:16px/1.85 "Segoe UI","Microsoft YaHei",sans-serif;background:white}
header{border-bottom:3px solid var(--teal);margin-bottom:1em}
.title{font-size:1rem;letter-spacing:.12em;margin:0;padding:0 0 .6em;border:0;color:var(--teal)}
nav>ul{display:grid;grid-template-columns:repeat(2,1fr);gap:10px;padding:0;font-size:.95em}
nav>ul>li{list-style:none;background:#f0f6f5;padding:10px 16px;border-radius:5px}nav ul ul{display:none}.summary{font-size:1.08em;color:var(--teal);padding-top:.6em}
a{color:var(--teal);text-underline-offset:.2em}a:hover{color:#a04425}nav a{text-decoration:none}
h1,h2,h3{line-height:1.45;break-after:avoid}h1{margin:2em 0 .6em;font-size:1.85rem;border-top:2px solid var(--teal);padding-top:1.2em}
#results{border:0;margin-top:.75em;padding-top:.3em}h2{margin:2em 0 .75em;font-size:1.4em}h3{font-size:1.05em;color:var(--teal)}li{margin-bottom:.5em}
body{overflow-wrap:anywhere}table{display:block;width:100%!important;overflow-x:auto;border-collapse:collapse;font-size:.94em;font-variant-numeric:tabular-nums;margin:1.2rem 0}
th,td{padding:7px 12px;border-bottom:1px solid var(--line);white-space:nowrap}
th{color:white;background:#204354}tr:nth-child(even){background:#f2f7f7}td strong{color:var(--teal)}
code{background:#f0f5f5;font-size:.92em;overflow-wrap:anywhere;padding:1px 3px}
pre{background:#f0f5f5;overflow:auto;padding:14px;line-height:1.6;font-size:.95rem}
math{font-family:"Cambria Math",math}math[display=block]{display:block;max-width:100%;padding:.7em 0;overflow-x:auto;overflow-y:hidden}
.forest{border:1px solid var(--line);padding:20px;border-radius:8px;break-inside:avoid}.label{font-weight:700;display:inline-block;margin:0 20px 8px 0}
.forest label{font-size:.94rem;cursor:pointer;padding-right:.76em;white-space:nowrap}.forest input:checked+label{font-weight:700;color:var(--teal)}.forest input{accent-color:var(--teal)}
.forest p{font-size:.9em;margin:.6em 0 0;color:var(--grey)}.panel{display:none;margin:.65em 0;font-size:.91em}
#h1:checked~.p1,#h2:checked~.p2,#h3:checked~.p3,#h4:checked~.p4,#h5:checked~.p5,#h6:checked~.p6{display:block}.row{display:grid;grid-template-columns:9em 1fr 6.5em;align-items:center;gap:12px;font-variant-numeric:tabular-nums}
.row>:last-child{text-align:right}.axis{color:var(--grey)}.axis>div{display:flex;justify-content:space-between}
.dual{border-left:1px solid var(--grey);background:#f2f6f6}.dual i{display:block;height:13px;margin:6px 0}.track{height:33px;position:relative;background:linear-gradient(90deg,#fbf3ec 50%,#eaf5f3 50%);border-bottom:1px solid white}
.track:before{content:"";position:absolute;left:50%;height:100%;border-left:1px dashed #47747c}
.track i,.track b{position:absolute;top:50%;background:#126969;height:13px;transform:translateY(-50%)}.track b{transform:translate(-50%,-50%);height:11px;width:11px;border-radius:50%;border:1px solid white}
.curves{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:1rem}.curves svg{width:100%}
@media(max-width:650px){.curves{grid-template-columns:1fr}body{font-size:15px;padding:16px}nav>ul{grid-template-columns:1fr}h1{font-size:1.45rem}.forest{padding:10px}.row{font-size:.86em;gap:5px;grid-template-columns:7.8em 1fr 6.2em}}
@media print{body{font-size:10pt;padding:0}h1:not(.title):not(#results){break-before:page}nav{display:none}tr{break-inside:avoid}th{background:white;color:black}math[display=block]{font-size:9pt}}
</style>'
src <- tempfile(fileext = ".md")
css <- tempfile(fileext = ".html")
writeLines(enc2utf8(unlist(parts)), src, useBytes = TRUE)
writeLines(enc2utf8(style), css, useBytes = TRUE)
dest <- "relay-report.html"
rc <- system2("pandoc", c("--standalone","-f","markdown-raw_tex-markdown_in_html_blocks",
             "--math-method=mathml","--syntax-highlighting=none","--toc","--toc-depth=1",
             "-M",shQuote("title=spatioSDM · 14 项新增监测与官方 megaSDM 跨期对比"),
             "-H",shQuote(css),shQuote(src),"-o",dest))
stopifnot(rc == 0)
out <- readLines(dest, encoding = "UTF-8")
out <- sub('<html xmlns=', '<html lang="zh-CN" xmlns=', out, fixed = TRUE)
writeLines(enc2utf8(out), dest, useBytes = TRUE)
stopifnot(sum(grepl("<math ",out)) > 12, any(grepl("class=\"forest\"",out)),
          !any(grepl("class=\"math (inline|display)\"",out)), !any(grepl("<script",out)))
cat("Wrote",dest,"with",sum(grepl("<math ",out)),"lines containing MathML.\n")
