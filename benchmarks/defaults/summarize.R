# Invoked by each release with CACHE RAW OUTPUT.
source("benchmarks/defaults/settings.R", local = TRUE)
# Outputs contain no waveforms, per-trial predictions or fitted models.
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L, all(dir.exists(args)))
splits <- list.files(args[1], "[.]rds$", full.names = TRUE)
paths <- list.files(args[2], "[.]rds$", full.names = TRUE)
stopifnot(length(splits) == 21L, length(paths) == 420L)
save_csv <- function(tbl, file) {
  write.csv(tbl, file.path(args[3], paste0(file, ".csv")), row.names = FALSE, na = "")
}
process_split <- function(path) {
  key <- sub("[.]rds$", "", basename(path))
  d <- readRDS(path)
  y <- d$te$y
  files <- paths[startsWith(basename(paths),paste0(key,"_"))]
  stopifnot(length(files) == 20L)
  do.call(rbind, lapply(files, function(file) {
    z <- readRDS(file)
    r <- z$row
    m <- r$method
    p <- z$predictions
    stopifnot(identical(paste(r$dataset, r$subject, r$fold, sep="_"),key),
              identical(basename(file),paste0(key,"_",m,".rds")),
              length(y)==r$n_test, length(d$tr$y)==r$n_train, !anyNA(p),
              identical(levels(y),levels(p)), length(y)==length(p),
              r$accuracy==mean(p==y), r$warnings==length(z$warnings),
              all(as.vector(t(table(y,p)))==unlist(r[c("c11","c12","c21","c22")])))
    if (r$warnings) message(key," ",m," ",paste(unique(z$warnings),collapse=" / "))
    diag <- z$diagnostics
    if (m=="RW_FBCSP") {
      stopifnot(identical(diag$weighting,"uniform"),diag$order==rw$order,
                identical(diag$frequency_bands,rw$bands),
                diag$ncomps==min(rw$ncomps,ncol(d$tr$x[[1]])),
                r$features==length(rw$bands)*diag$ncomps,
                max(abs(sweep(diag$effective_n,2,as.numeric(table(d$tr$y)),"-")))<1e-8)
    }
    if (m %in% c("TWSB","FB_TS")) {
      stopifnot(length(diag$spec$frequency_bands)==4L, diag$spec$metric=="riemann",
                length(diag$spec$time_windows)==(if (m=="TWSB") 3L else 1L))
      if (m=="TWSB") stopifnot(length(diag$selection$selected_blocks)==6L,
                               length(unique(diag$selection$folds))==5L)
    }
    if (m=="MF") stopifnot(nrow(diag)==22L, all(diag$converged))
    if (m %in% c("MSVAR","MSVAR_direct","CSP_MSVAR")) {
      stopifnot(length(diag)==2L, all(vapply(diag,function(x)
        is.finite(x$loglik[[x$selected]]) && x$iterations<=10, logical(1))))
    }
    r
  }))
}
folds <- do.call(rbind, lapply(splits,process_split))
stopifnot(!anyDuplicated(folds[c("dataset","subject","fold","method")]),
          all(table(folds$method)==21L),all(folds$version==benchmark_version),
          all(tapply(folds$n_test,folds$method,sum)==3440L))
fields <- c("accuracy","BA","train_s","test_s","total_s")
subjects <- aggregate(folds[fields], folds[c("dataset","subject","method")], mean)
groups <- subjects[c("dataset","method")]
avg <- aggregate(subjects[fields], groups, mean)
disp <- aggregate(subjects[fields], groups, sd)
names(disp)[-(1:2)] <- paste0(fields,"_sd")
summary <- merge(avg,disp,by=c("dataset","method"))
summary$n_subjects <- ifelse(summary$dataset=="zhou",4L,9L)
summary$version <- benchmark_version
summary <- summary[order(summary$dataset,-summary$accuracy,summary$method),]
stopifnot(nrow(subjects)==260L,nrow(summary)==40L,all(is.finite(as.matrix(summary[fields]))))
save_csv(folds,"folds")
save_csv(subjects,"subjects")
save_csv(summary,"summary")
message("Checked predictions against held-out labels for ",sum(folds$n_test)," decisions.")
message("Warnings: ",sum(folds$warnings),". MF converged for 462 means.")
print(summary[c("dataset","method","accuracy","accuracy_sd","total_s")],digits=5)
