# Run from the package source root with Pandoc 3 on PATH.
# Combines the written evidence, native MathML, and a CSS-only study plot.
options(encoding = "UTF-8")
setwd("docs")
names <- c("adaptive-study","adaptive-robust","adaptive-proof","shape-gap","adaptive-uk")
anchors <- c("results","robust","theory","diagnosis","uk")
parts <- lapply(seq_along(names), function(i) {
  z <- readLines(paste0(names[i], ".md"), encoding = "UTF-8", warn = FALSE)
  z <- z[!grepl("](adaptive-report.html)", z, fixed = TRUE)]
  z[1] <- paste0(z[1], " {#", anchors[i], "}")
  for (j in seq_along(names)) {
    z <- gsub(paste0("(", names[j], ".md)"), paste0("(#", anchors[j], ")"), z, fixed = TRUE)
  }
  c(z, "")
})
d <- subset(read.csv("adaptive-sources.csv"),panel=="new" & mode=="group")
r <- subset(read.csv("adaptive-robust-source.csv"),iteration==0)
labels <- c(great_tit="大山雀",monk_parakeet="和尚鹦鹉",barred_owl="横斑林鸮",
  black_backed_woodpecker="黑背啄木鸟",clarkii="克氏双锯鱼",Augspurger2016="塔上释放翅果",
  OConnell2018="热带树木花粉",DiazMartin2022="棕榈花粉",Mittelman2020="刺豚鼠搬运种子")
panel <- function(key,id,matched=FALSE) {
  vals <- if (matched) {
    v <- r[r$reference==key,]
    v$gain[match(names(labels),v$dataset)]
  } else {
    v <- d[d$model==key,]
    v$improvement[match(names(labels),v$dataset)]
  }
  stopifnot(length(vals)==9, all(abs(vals)<.08))
  rows <- sprintf(paste0('<div class="row"><span>%s</span><div class="track">',
        '<i style="left:%.4f%%;width:%.4f%%;background:%s"></i></div>',
        '<strong>%+.2f%%</strong></div>'), labels, 50+pmin(0,vals*625),
        abs(vals)*625,ifelse(vals>0,"#057268","#b45829"),100*vals)
  paste0('<div class="panel p',id,'"><div class="row axis"><span>研究</span>',
         '<div><span>−8%</span><span>0</span><span>+8%</span></div><span>改善</span></div>',
         paste(rows,collapse=""), '<div class="row"><strong>按研究等权</strong><span></span><strong>',
         sprintf("%+.2f%%",100*mean(vals)),'</strong></div></div>')
}
titles <- c("Gamma","对数正态","保零 Gamma","保零对数正态","原 Erlang","经验分布")
keys <- c("gamma","lognormal","zero_gamma","zero_lognormal","erlang","empirical")
buttons <- paste0('<input id="h',1:6,'" name="split" type="radio"',
                  ifelse(1:6==4,' checked',''),'><label for="h',1:6,'">',titles,'</label>',collapse="")
plot <- paste0('<div class="forest"><div class="label">与哪一种参照比较</div><br>',buttons,
   paste(vapply(1:6,function(i) panel(keys[i],i,i%in%3:4),character(1)),collapse=""),
   '<p>右侧绿色表示自适应核的 CRPS 较低，左侧棕色表示参照较低。两个保零参照同时匹配内层留组调参，其他参照沿用主分析。图下方的原始数据表使用普通参照。</p></div>')
pos <- grep("^## 3",parts[[1]])[1]
parts[[1]] <- append(parts[[1]],c("", "~~~{=html}",plot,"~~~",""),pos)
style <- '<style>
:root{color-scheme:light;--ink:#172f3a;--teal:#006e68;--grey:#526b76;--line:#cfdddf}
*{box-sizing:border-box}html{background:#f6f8f7;color:var(--ink)}
body{margin:auto;padding:30px 5vw 120px;max-width:1160px;font:16px/1.85 "Segoe UI","Microsoft YaHei",sans-serif;background:white}
header{border-bottom:3px solid var(--teal);margin-bottom:1em}
.title{font-size:1rem;letter-spacing:.12em;margin:0;padding:0 0 .6em;border:0;color:var(--teal)}
nav>ul>li:first-child{grid-column:1/-1}nav>ul{display:grid;grid-template-columns:repeat(2,1fr);gap:10px;padding:0;font-size:.95em}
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
#h1:checked~.p1,#h2:checked~.p2,#h3:checked~.p3,#h4:checked~.p4,#h5:checked~.p5,#h6:checked~.p6{display:block}.row{display:grid;grid-template-columns:9em 1fr 5em;align-items:center;gap:12px;font-variant-numeric:tabular-nums}
.row>:last-child{text-align:right}.axis{color:var(--grey)}.axis>div{display:flex;justify-content:space-between}
.track{height:33px;position:relative;background:linear-gradient(90deg,#fbf3ec 50%,#eaf5f3 50%);border-bottom:1px solid white}
.track:before{content:"";position:absolute;left:50%;height:100%;border-left:1px dashed #47747c}
.track i,.track b{position:absolute;top:50%;background:#126969;height:13px;transform:translateY(-50%)}.track b{transform:translate(-50%,-50%);height:11px;width:11px;border-radius:50%;border:1px solid white}
@media(max-width:650px){body{font-size:15px;padding:16px}nav>ul{grid-template-columns:1fr}h1{font-size:1.45rem}.forest{padding:10px}.row{font-size:.86em;gap:5px;grid-template-columns:7em 1fr 4em}}
@media print{body{font-size:10pt;padding:0}h1:not(.title):not(#results){break-before:page}nav{display:none}tr{break-inside:avoid}th{background:white;color:black}math[display=block]{font-size:9pt}}
</style>'
src <- tempfile(fileext = ".md")
css <- tempfile(fileext = ".html")
writeLines(enc2utf8(unlist(parts)), src, useBytes = TRUE)
writeLines(enc2utf8(style), css, useBytes = TRUE)
dest <- "adaptive-report.html"
rc <- system2("pandoc", c("--standalone","-f","markdown-raw_tex-markdown_in_html_blocks",
             "--math-method=mathml","--syntax-highlighting=none","--toc","--toc-depth=1",
             "-M","title=spatioSDM·扩散核的实测优势与适用条件",
             "-H",shQuote(css),shQuote(src),"-o",dest))
stopifnot(rc == 0)
out <- readLines(dest, encoding = "UTF-8")
out <- sub('<html xmlns=', '<html lang="zh-CN" xmlns=', out, fixed = TRUE)
writeLines(enc2utf8(out), dest, useBytes = TRUE)
stopifnot(sum(grepl("<math ",out)) > 40, any(grepl("class=\"forest\"",out)),
          !any(grepl("class=\"math (inline|display)\"",out)), !any(grepl("<script",out)))
cat("Wrote",dest,"with",sum(grepl("<math ",out)),"lines containing MathML.\n")
