# Secondary analysis, developed after the main BioTIME and AHM results.
# Unchanged primary forecasts are kept as separate rows.
cc_extension <- function(case, grid=FALSE) {
  z <- if (grid) cc_grid(case$train) else cc_prepare(case$train)
  a <- z$a
  fit <- forecast_patch_panel(a$hits,a$xy,steps=max(a$steps),visits=a$visits,
                              count=a$count,covariates=a$features)
  p <- fit$components
  pick <- function(x) if (!is.null(x)) x[,a$steps,drop=FALSE]
  candidates <- list(panel=cc_bundle(pick(fit$forecast$detection),
                                     pick(fit$forecast$expected_count)),
                     patch=cc_bundle(pick(p$detection$process),pick(p$expected_count$process)),
                     history=cc_bundle(pick(p$detection$history),pick(p$expected_count$history)))
  alerts <- list(panel=cc_bundle(pick(fit$forecast$new_detection)),
                 patch=cc_bundle(pick(p$new_detection$process)),
                 history=cc_bundle(pick(p$new_detection$history)))
  if (!is.null(a$count)) {
    candidates$renewal <- cc_bundle(pick(p$detection$renewal),pick(p$expected_count$renewal))
    alerts$renewal <- cc_bundle(pick(p$new_detection$renewal))
  }
  d <- cc_score(case,candidates)
  for (m in names(alerts)) {
    # Replace the ranking only, never the Brier prediction.
    r <- cc_score(case,alerts[m])
    stopifnot(identical(d[model==m]$zone,r$zone),identical(d[model==m]$year,r$year))
    d[model==m,found_event:=r$found]
  }
  list(scores=d,weights=cbind(cc_identity(case)[rep(1,nrow(fit$weights)),],fit$weights))
}

cc_extended <- function(cases,out,tag) {
  results <- lapply(seq_along(cases),function(i) {
    u <- cases[[i]]
    message(tag," ",i," ",u$key$project," ",u$taxon)
    cc_extension(u,tag=="neon")
  })
  x <- data.table::rbindlist(lapply(results,`[[`,"scores"))
  w <- data.table::rbindlist(lapply(results,`[[`,"weights"))
  fwrite(x,file.path(out,paste0(tag,"-extension.csv")))
  fwrite(w,file.path(out,paste0(tag,"-weights.csv")))
}
