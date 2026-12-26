# Exploratory stress test. Refit both shapes on the same shuffled outer folds.
source("docs/population-evaluation.R",encoding="UTF-8")
run_repeat <- function(workers=2L, iterations=10L) {
  d <- rbind(prepare_population_animal(),prepare_population_plant())
  d$panel <- "new"
  parts <- split(d,combo(d,c("dataset","series")))
  make <- function(i) lapply(parts,function(x) list(d=x,i=i))
  job <- unlist(lapply(seq_len(iterations),make),recursive=FALSE)
  res <- pop_jobs(job,workers)
  dat <- do.call(rbind,lapply(seq_along(job),function(i) {
    z <- res[[i]]
    z$iteration <- job[[i]]$i
    z
  }))
  lst <- lapply(split(dat,dat$iteration),function(x) pop_summary(x,FALSE))
  for(nm in c("sources","summary")) {
    z <- do.call(rbind,lapply(seq_along(lst),function(i) cbind(iteration=i,lst[[i]][[nm]])))
    k <- z[z$model %in% c("gamma","transfer"),]
    write.csv(k[setdiff(names(k),c("lo","hi"))],paste0("docs/population-repeat-",nm,".csv"),
              row.names=FALSE)
    if(nm=="summary") print(k[c("iteration","model","wins","mean","median","min_omit")],digits=4)
  }
}
if(sys.nframe()==0L) run_repeat()
