# Run from the package source root with Pandoc 3 on PATH.
# Combines the written evidence, native MathML, and a CSS-only study plot.
options(encoding = "UTF-8")
setwd("docs")
names <- c("front-study","front-proof","front-literature","front-legacy","front-stations","front-design")
anchors <- c("results","theory","evidence","past","parity","plan")
parts <- lapply(seq_along(names), function(i) {
  z <- readLines(paste0(names[i], ".md"), encoding = "UTF-8", warn = FALSE)
  # Display equation numbers in MathML as well as in the TeX source.
  for (j in 1:10) z <- gsub(paste0("\\tag{",j,"}"),paste0("\\qquad (",j,")"),z,fixed=TRUE)
  z <- sub("[打开离线对比图](front-report.html) · ", "", z, fixed = TRUE)
  z[1] <- paste0(z[1], " {#", anchors[i], "}")
  for (j in seq_along(names)) {
    z <- gsub(paste0("(", names[j], ".md)"), paste0("(#", anchors[j], ")"), z, fixed = TRUE)
  }
  c(z, "")
})
d <- read.csv("front-scores.csv")
labs <- c(Rockies="洛基山陆鸟",
          Tennessee="田纳西河鱼类",
          Croche="加拿大林下植物",
          KelloggYear="密歇根昆虫",
          JornadaYear="新墨西哥啮齿类",
          Satochi="日本里地鸟类",
          JPShoreYear="日本滨鸟",
          Skagerrak="挪威沿岸鱼类",
          Estuary="旧金山浮游动物",
          Carpathia="罗马尼亚鸟类",
          Transylvania="罗马尼亚蝴蝶",
          Iowa="艾奥瓦州鱼类",
          WetFlanders="比利时水鸟",
          ABVFlanders="比利时繁殖鸟",
          CzechLSD="捷克繁殖鸟")
titles <- c("组合对官方","独立核对官方","独立核对原生起点","独立核对窗口","同历史比较","西区组合对官方")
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
  ref <- c("mega","mega","mega_native","window","mega_history","mega")[i]
  fit <- c("protected","dual","dual","dual","past_dual","protected")[i]
  sc <- if(i==6)"west"else "east"
  score <- function(m) {
    g <- d[d$model==m & d$cohort=="fresh" & d$area==sc,]
    stopifnot(nrow(g)==60)
    scores <- tapply(g$mse,list(g$project,g$horizon),mean)[names(labs),]
    c(rowMeans(scores),colMeans(scores),mean(scores))
  }
  v <- 1-score(fit)/score(ref)
  paste0('<div class="panel p',i,'">',band(v[1:15],labs,"新增监测项目"),'<hr>',
         band(v[16:17],c("第一期","第二期"),"预测期"),
         '<div class="row summary"><strong>汇总改善</strong><span></span><strong>',
         sprintf("%+.3f%%",100*v[18]),'</strong></div><p>参照 <code>',ref,
         '</code>　候选 <code>',fit,'</code></p></div>')
}
buttons <- paste0('<input id="h',1:6,'" name="split" type="radio"',
                  ifelse(1:6==1,' checked',''),'><label for="h',1:6,'">',titles,'</label>',collapse="")
plot <- paste0('<div class="forest"><div class="label">与对照相比的均方误差降幅</div><br>',buttons,
   paste(vapply(1:6,panel,character(1)),collapse=""),
   '<p>前五组为未调查东区，最后一组为已知西区。绿色向右表示候选误差更低，橙色向左表示参照误差更低。各图横轴随选项调整。汇总按后期、物种和项目逐层等权。除原生起点外均使用共同的实测源。组合预测调用官方分数，独立核仅使用公共适宜度与源数据。</p></div>')
pos <- grep("^## 跨年跨区结果",parts[[1]])[1]
stopifnot(!is.na(pos))
parts[[1]] <- append(parts[[1]],c("", "~~~{=html}",plot,"~~~",""),pos)
alerts <- read.csv("front-alerts.csv")
direct <- read.csv("front-turnover-summary.csv")
visits <- function(i) {
  co <- c("fresh","fresh","relay","atlas","all","all","fresh","fresh")[i]
  zone <- if(i>6)"west"else "east"
  rule <- if(i%in%c(2,6,8))"top75"else "top20"
  which_rows <- function(g) g$area==zone & g$cohort==co & g$rule==rule
  cols <- c("model","alerts","hits","macro_recall","pooled_precision","gains")
  a <- alerts[which_rows(alerts) & alerts$horizon==0,cols]
  b <- direct[which_rows(direct),cols]
  b$model <- paste0("event_",b$model)
  rows <- rbind(a,b)
  key <- c(mega="官方同源",mega_native="官方原生",protected="受限组合",
           dual="独立双尺度",window="窗口指数",mega_history="同历史官方",
           past_dual="历史双尺度",past_window="历史窗口",auto="自动选择",
           event_dual="转移双尺度",event_window="转移窗口")
  g <- rows[match(names(key),rows$model),]
  stopifnot(!anyNA(g),length(unique(g$alerts))==1L,length(unique(g$gains))==1L)
  lines <- sprintf(paste0('<div class="calls"><span>%s</span>',
    '<span class="meter"><i style="width:%.4f%%;background:%s"></i></span>',
    '<strong>%.2f%%</strong><span>%.2f</span><span>%.2f%%</span></div>'),
    key,100*g$macro_recall,ifelse(startsWith(g$model,"event_"),"#92532a","#057268"),
    100*g$macro_recall,g$hits,100*g$pooled_precision)
  paste0('<div class="visits v',i,'"><p>',g$alerts[1],' 个调查名额，实际新增 ',g$gains[1],
    ' 次。并列按入选概率计算。</p><div class="calls axis"><span>方法</span>',
    '<span>0% 至 100%</span><span>平均召回</span><span>命中数</span><span>精确率</span></div>',
    paste(lines,collapse=""),'</div>')
}
choices <- c("新增东区 20%","新增东区 75%","旧 14 项东区 20%","旧 3 项东区 20%",
             "全部东区 20%","全部东区 75%","新增西区 20%","新增西区 75%")
controls <- paste0('<input id="u',1:8,'" name="visits" type="radio"',
  ifelse(1:8==1,' checked',''),'><label for="u',1:8,'">',choices,'</label>',collapse="")
visplot <- paste0('<div class="forest"><div class="label">相同调查名额下的新增检出</div><br>',
   controls,paste(vapply(1:8,visits,character(1)),collapse=""),
   '<p>横条表示逐层等权平均的召回率。精确率按合计命中数计算。棕色两行为看过主结果后增加的直接转移试验。各物种期的名额向上取整。</p></div>')
pos <- grep("^## 新增检出能找回多少",parts[[1]])[1]
stopifnot(!is.na(pos))
parts[[1]] <- append(parts[[1]],c("", "~~~{=html}",visplot,"~~~",""),pos)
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
.visits{display:none;font-size:.93em}.calls{display:grid;grid-template-columns:8em 1fr 5.4em 5em 5em;gap:.6em;align-items:center;text-align:right;font-variant-numeric:tabular-nums;padding:.16em 0}
.calls>:first-child,.calls>:nth-child(2){text-align:left}.meter{background:#e8efef}.meter i{display:block;height:.85em}
#u1:checked~.v1,#u2:checked~.v2,#u3:checked~.v3,#u4:checked~.v4,#u5:checked~.v5,#u6:checked~.v6,#u7:checked~.v7,#u8:checked~.v8{display:block}
@media(max-width:650px){.calls{grid-template-columns:7em minmax(0,1fr) 4.8em 4em 4.5em;gap:.2em;font-size:.85em}.calls.axis>:nth-child(2){visibility:hidden}}
@media(max-width:650px){.curves{grid-template-columns:1fr}body{font-size:15px;padding:16px}nav>ul{grid-template-columns:1fr}h1{font-size:1.45rem}.forest{padding:10px}.row{font-size:.86em;gap:5px;grid-template-columns:7.8em 1fr 6.2em}}
@media print{body{font-size:10pt;padding:0}h1:not(.title):not(#results){break-before:page}nav{display:none}tr{break-inside:avoid}th{background:white;color:black}math[display=block]{font-size:9pt}}
</style>'
src <- tempfile(fileext = ".md")
css <- tempfile(fileext = ".html")
writeLines(enc2utf8(unlist(parts)), src, useBytes = TRUE)
writeLines(enc2utf8(style), css, useBytes = TRUE)
dest <- "front-report.html"
rc <- system2("pandoc", c("--standalone","-f","markdown-raw_tex-markdown_in_html_blocks",
             "--math-method=mathml","--syntax-highlighting=none","--toc","--toc-depth=1",
             "-M",shQuote("title=spatioSDM · 15 项新监测的跨年跨区检验"),
             "-H",shQuote(css),shQuote(src),"-o",dest))
stopifnot(rc == 0)
out <- readLines(dest, encoding = "UTF-8")
out <- sub('<html xmlns=', '<html lang="zh-CN" xmlns=', out, fixed = TRUE)
writeLines(enc2utf8(out), dest, useBytes = TRUE)
stopifnot(sum(grepl("<math ",out)) > 12, any(grepl("class=\"forest\"",out)),
          !any(grepl("class=\"math (inline|display)\"",out)), !any(grepl("<script",out)))
cat("Wrote",dest,"with",sum(grepl("<math ",out)),"lines containing MathML.\n")
