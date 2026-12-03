# Proposed change to WinKM (L. Mao), pinned commit 18b474c, file winkm_functions.R.
# WinKM carries no licence, so no copy or diff of it is redistributed here.
# This function edits a user-downloaded copy: it neutralises the running
# maximum applied to the two total probabilities in compute_win_loss
# (lines 559-560) and in ipcw_win_loss (lines 1191-1192), leaving every
# other computation, including the per-component running maxima, unchanged.
# Each targeted line is checked before it is changed.
apply_horizon_totals_fix <- function(src, dest) {
  stopifnot(identical(unname(tools::md5sum(src)), "073f1499639287be394795f3cc0e4b22"))
  x <- readLines(src, warn = FALSE)
  edits <- list(
    list(559, "win = cummax(win),", "win = win,"),
    list(560, "loss = cummax(loss)", "loss = loss"),
    list(1191, "win = cummax(win),", "win = win,"),
    list(1192, "loss = cummax(loss)", "loss = loss"))
  for (e in edits) {
    line <- x[[e[[1]]]]
    if (trimws(line) != e[[2]]) stop("unexpected content at line ", e[[1]])
    x[[e[[1]]]] <- sub(e[[2]], e[[3]], line, fixed = TRUE)
  }
  writeLines(x, dest)
  invisible(dest)
}
