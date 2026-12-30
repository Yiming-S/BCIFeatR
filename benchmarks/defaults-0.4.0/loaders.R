# Binary, 250 Hz loaders for prepare.R. The hand labels are 1 (left), 2 (right).
epochs <- function(signal, starts, width, high) {
  stopifnot(length(starts) > 0, all(starts >= 1), all(starts + width - 1 <= nrow(signal)))
  bank <- gsignal::butter(5L, c(8, high) / 125, type = "pass")
  filtered <- gsignal::filtfilt(bank, signal)
  colnames(filtered) <- colnames(signal)
  lapply(starts, function(i) filtered[seq.int(i, length.out = width), , drop = FALSE])
}

load_eeg_zhou2016 <- function(subject, sess_index, data_dir, nclass = 2L, verbose = FALSE) {
  stopifnot(nclass == 2L, length(sess_index) == 1L, sess_index %in% 1:3)
  path <- file.path(data_dir, paste0("sub-", subject), paste0("ses-", sess_index - 1L), "eeg")
  files <- list.files(path, "_eeg[.]edf$", full.names = TRUE)
  stopifnot(length(files) == 2L, all(grepl("_run-0_", files[1]), grepl("_run-1_", files[2])))
  channels <- c("Fp1", "Fp2", "FC3", "FCz", "FC4", "C3", "Cz", "C4",
                "CP3", "CPz", "CP4", "O1", "Oz", "O2")
  runs <- lapply(files, function(file) {
    signals <- edfReader::readEdfSignals(edfReader::readEdfHeader(file))
    eeg <- signals[channels]
    stopifnot(all(vapply(eeg, function(s) isTRUE(s$sRate == 250), logical(1))))
    events <- signals[["EDF Annotations"]]$annotations
    labels <- match(events$annotation, c("left_hand", "right_hand"))
    keep <- !is.na(labels)
    list(X = do.call(cbind, lapply(eeg, "[[", "signal")),
         cue = round(events$onset[keep] * 250), y = labels[keep])
  })
  # Concatenate runs within this session before filtering. Retain the
  # benchmark's R start index round(onset * 250) + 250 in each run.
  X <- rbind(runs[[1]]$X, runs[[2]]$X)
  starts <- c(runs[[1]]$cue, nrow(runs[[1]]$X) + runs[[2]]$cue) + 250
  colnames(X) <- paste0("Ch", seq_along(channels))
  list(x = epochs(X, starts, 1250L, 35), y = c(runs[[1]]$y, runs[[2]]$y),
       fs = 250, ch_names = colnames(X))
}

load_eeg_bnci004 <- function(subject, sess_index, data_dir, nclass = 2L) {
  stopifnot(nclass == 2L, identical(sess_index, 1:3) || identical(sess_index, 4:5))
  train <- sess_index[1] == 1L
  path <- file.path(data_dir, paste0(subject, if (train) "T.mat" else "E.mat"))
  sessions <- R.matlab::readMat(path)$data
  stopifnot(length(sessions) == length(sess_index))
  trials <- lapply(sessions, function(cell) {
    s <- cell[[1]][, 1, 1]
    stopifnot(s$fs == 250, all(s$artifacts %in% 0:1), all(s$y %in% 1:2))
    keep <- s$artifacts == 0
    list(x = epochs(s$X[, 1:3], s$trial[keep] + 750, 1125L, 32), y = s$y[keep])
  })
  list(x = do.call(c, lapply(trials, "[[", "x")),
       y = unlist(lapply(trials, "[[", "y")), fs = 250, ch_names = c("C3", "Cz", "C4"))
}
