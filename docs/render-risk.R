# Run from the package source root with Pandoc 3 on PATH.
# Combines the written evidence, native MathML, and a CSS-only study plot.
options(encoding = "UTF-8")
setwd("docs")
names <- c("risk-study","risk-proof","risk-gap","risk-review")
anchors <- c("results","theory","diagnosis","review")
parts <- lapply(seq_along(names), function(i) {
  z <- readLines(paste0(names[i], ".md"), encoding = "UTF-8", warn = FALSE)
  # Display equation numbers in MathML as well as in the TeX source.
  for (j in 1:10) z <- gsub(paste0("\\tag{",j,"}"),paste0("\\qquad (",j,")"),z,fixed=TRUE)
  z <- z[!grepl("](risk-report.html)", z, fixed = TRUE)]
  z[1] <- paste0(z[1], " {#", anchors[i], "}")
  for (j in seq_along(names)) {
    z <- gsub(paste0("(", names[j], ".md)"), paste0("(#", anchors[j], ")"), z, fixed = TRUE)
  }
  c(z, "")
})
d <- read.csv("risk-new-sources.csv")
labels <- c(blue_tit="法国蓝山雀",borneo_butterflies="沙巴果食蝶",fowlers_toad="Fowler 氏蟾蜍",
           Galvez2022="Galvez 棕榈", gunnison_sage_grouse="冈尼森艾草松鸡",houbara_bustard="加那利波斑鸨",
           lance_tailed_manakin="长尾娇鹟",Lenda2018="Lenda 胡桃",saltmarsh_sparrow="盐沼鹀",
           Sunyer2013="Sunyer 橡果",whimbrel="中杓鹬")
titles <- c("对 Gamma","加强正则化后对 Gamma","对上版局部核","对对数正态","冻结 · Gamma","滚动 · Gamma")
panel <- function(id) {
  mode <- c("group","group","group","group","later","rolling")[id]
  key <- c("gamma","stabilized","local","lognormal","gamma","gamma")[id]
  v <- d[d$model==key & d$mode==mode,]
  labs <- labels[names(labels)%in%v$dataset]
  vals <- (if(id==2) v$vs_gamma else v$gain)[match(names(labs),v$dataset)]
  maxval <- c(3.5,2,4,3,8,6)[id]
  scale <- 5000/maxval
  stopifnot(length(vals)==if(id%in%5:6) 7 else 11,all(abs(vals)<maxval/100))
  rows <- sprintf(paste0('<div class="row"><span>%s</span><div class="track">',
        '<i style="left:%.4f%%;width:%.4f%%;background:%s"></i></div>',
        '<strong>%+.3f%%</strong></div>'), labs, 50+pmin(0,vals*scale),
        abs(vals)*scale,ifelse(vals>0,"#057268","#b45829"),100*vals)
  paste0('<div class="panel p',id,'"><div class="row axis"><span>研究</span>',
         '<div><span>−',maxval,'%</span><span>0</span><span>+',maxval,'%</span></div><span>改善</span></div>',
         paste(rows,collapse=""), '<div class="row"><strong>按研究等权</strong><span></span><strong>',
         sprintf("%+.3f%%",100*mean(vals)),'</strong></div></div>')
}
buttons <- paste0('<input id="h',1:6,'" name="split" type="radio"',
                  ifelse(1:6==1,' checked',''),'><label for="h',1:6,'">',titles,'</label>',collapse="")
plot <- paste0('<div class="forest"><div class="label">新增研究的 CRPS 改善</div><br>',buttons,
   paste(vapply(1:6,panel,character(1)),collapse=""),
   '<p>第二幅为补充分析。右侧为本版占优，左侧为对照占优。冻结和滚动仅含有年份的七项研究。同一研究的多条序列等权。各图横轴范围以刻度为准。</p></div>')
pos <- grep("^## 3",parts[[1]])[1]
parts[[1]] <- append(parts[[1]],c("", "~~~{=html}",plot,"~~~",""),pos)
v <- read.csv("risk-curves.csv")
draw <- function(key,title) {
  u <- subset(v,model==key)
  path <- function(y,color,dash="") sprintf('<polyline fill="none" stroke="%s" %s stroke-width="2.5" points="%s"/>',
     color,dash,paste(sprintf("%.2f,%.2f",52+u$km*52,30+(1-y)*196),collapse=" "))
  line <- paste(sprintf('<path d="M52 %s H468" stroke="#dfe7e8"/><text x="42" y="%s" text-anchor="end">%d%%</text>',
          226-49*(0:4),230-49*(0:4),25*(0:4)),collapse="")
  ticks <- paste(sprintf('<text x="%d" y="246" text-anchor="middle">%s</text>',
           52+52*(0:8),0:8),collapse="")
  paste0('<div><strong>',title,'</strong><svg viewBox="0 0 484 278" role="img" aria-label="',
     title,'下的超越概率曲线" fill="#345766" font-size="13">',
     '<text x="52" y="17">超过该距离的概率</text>',line,ticks,
     path(u$gamma,"#bc622f"),path(u$transport,"#057268"),path(u$observed,"#223647",'stroke-dasharray="5 3"'),
     '<text x="257" y="268" text-anchor="middle">至历史最近报告格的距离（km）</text></svg></div>')
}
fig <- paste0('<div class="forest"><div class="label">英爱异色瓢虫 · 冻结预测与实际分布</div>',
   '<p><b style="color:#057268">━━ 新核</b>　<b style="color:#bc622f">━━ 匹配 Gamma</b>　<b style="color:#223647">┄┄ 后期实测</b></p>',
   '<div class="curves">',draw("full","2004–2011 年拟合"),draw("recent","仅用 2011 年重新拟合"),
   '</div><p>图中仅展示 0 至 8 km。积分和评分覆盖完整正半轴。垂直方向表示超越概率，贴近虚线的区间通常贡献较少的平方误差。</p></div>')
pos <- grep("^### 共同均值",parts[[1]])[1]
parts[[1]] <- append(parts[[1]],c("", "~~~{=html}",fig,"~~~",""),pos)
style <- '<style>
:root{color-scheme:light;--ink:#172f3a;--teal:#006e68;--grey:#526b76;--line:#cfdddf}
*{box-sizing:border-box}html{background:#f6f8f7;color:var(--ink)}
body{margin:auto;padding:30px 5vw 120px;max-width:1160px;font:16px/1.85 "Segoe UI","Microsoft YaHei",sans-serif;background:white}
header{border-bottom:3px solid var(--teal);margin-bottom:1em}
.title{font-size:1rem;letter-spacing:.12em;margin:0;padding:0 0 .6em;border:0;color:var(--teal)}
nav>ul{display:grid;grid-template-columns:repeat(2,1fr);gap:10px;padding:0;font-size:.95em}
nav>ul>li{list-style:none;background:#f0f6f5;padding:10px 16px;border-radius:5px}nav ul ul{display:none}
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
#h1:checked~.p1,#h2:checked~.p2,#h3:checked~.p3,#h4:checked~.p4,#h5:checked~.p5,#h6:checked~.p6{display:block}.row{display:grid;grid-template-columns:9em 1fr 5.7em;align-items:center;gap:12px;font-variant-numeric:tabular-nums}
.row>:last-child{text-align:right}.axis{color:var(--grey)}.axis>div{display:flex;justify-content:space-between}
.dual{border-left:1px solid var(--grey);background:#f2f6f6}.dual i{display:block;height:13px;margin:6px 0}.track{height:33px;position:relative;background:linear-gradient(90deg,#fbf3ec 50%,#eaf5f3 50%);border-bottom:1px solid white}
.track:before{content:"";position:absolute;left:50%;height:100%;border-left:1px dashed #47747c}
.track i,.track b{position:absolute;top:50%;background:#126969;height:13px;transform:translateY(-50%)}.track b{transform:translate(-50%,-50%);height:11px;width:11px;border-radius:50%;border:1px solid white}
.curves{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:1rem}.curves svg{width:100%}
@media(max-width:650px){.curves{grid-template-columns:1fr}body{font-size:15px;padding:16px}nav>ul{grid-template-columns:1fr}h1{font-size:1.45rem}.forest{padding:10px}.row{font-size:.86em;gap:5px;grid-template-columns:7em 1fr 5em}}
@media print{body{font-size:10pt;padding:0}h1:not(.title):not(#results){break-before:page}nav{display:none}tr{break-inside:avoid}th{background:white;color:black}math[display=block]{font-size:9pt}}
</style>'
src <- tempfile(fileext = ".md")
css <- tempfile(fileext = ".html")
writeLines(enc2utf8(unlist(parts)), src, useBytes = TRUE)
writeLines(enc2utf8(style), css, useBytes = TRUE)
dest <- "risk-report.html"
rc <- system2("pandoc", c("--standalone","-f","markdown-raw_tex-markdown_in_html_blocks",
             "--math-method=mathml","--syntax-highlighting=none","--toc","--toc-depth=1",
             "-M","title=spatioSDM·跨期扩散核与平均风险检验",
             "-H",shQuote(css),shQuote(src),"-o",dest))
stopifnot(rc == 0)
out <- readLines(dest, encoding = "UTF-8")
out <- sub('<html xmlns=', '<html lang="zh-CN" xmlns=', out, fixed = TRUE)
writeLines(enc2utf8(out), dest, useBytes = TRUE)
stopifnot(sum(grepl("<math ",out)) > 40, any(grepl("class=\"forest\"",out)),
          !any(grepl("class=\"math (inline|display)\"",out)), !any(grepl("<script",out)))
cat("Wrote",dest,"with",sum(grepl("<math ",out)),"lines containing MathML.\n")
