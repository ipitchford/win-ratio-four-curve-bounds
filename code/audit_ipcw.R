# Direct rerun of the published WinKM IPCW benchmark. From the bundle root:
# Rscript code/audit_ipcw.R [pinned winkm_functions.R] [folder with rmt R data].
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(tibble)
  library(survival); library(stringr)
})
args <- commandArgs(trailingOnly=TRUE)
scratch <- tempdir()
src <- if (length(args)) args[1] else file.path(scratch,"winkm_functions.R")
data_dir <- if (length(args)>=2) args[2] else scratch
commit <- "18b474ceba470be2b9048bd17b9d5e5b8b675c15"
if (!file.exists(src)) download.file(paste0(
  "https://raw.githubusercontent.com/lmaowisc/winkm/",commit,"/winkm_functions.R"),
  src,quiet=TRUE,mode="wb")
stopifnot(identical(unname(tools::md5sum(src)),"073f1499639287be394795f3cc0e4b22"))
source(src)
files <- c(colon="colon_lev.rda",hfaction="hfaction.rda")
checks <- c(colon="b6ee9309b3b788a1ef99c3de0260fed4",hfaction="d7cefe7f7f96754071f97288a9a3980b")
for (cs in names(files)){
  path <- file.path(data_dir,files[[cs]])
  if (!file.exists(path)) download.file(
    paste0("https://raw.githubusercontent.com/cran/rmt/master/data/",files[[cs]]),
    path,mode="wb",quiet=TRUE)
  stopifnot(identical(unname(tools::md5sum(path)),checks[[cs]]))
  objects <- new.env()
  load(path,envir=objects)
  if (cs=="colon") {
    df <- select(objects$colon_lev,id,rx,status,time)
    ref <- "Control"
    years <- c(1,2,4,7)
  } else {
    df <- transmute(objects$hfaction,id=patid,rx=as.character(trt_ab),
                    status=as.integer(status),time=time)
    ref <- "0"
    years <- 1:4
  }
  # The routine accepts one event of each type per subject.
  df <- df |> group_by(id,status) |> slice_min(time,n=1,with_ties=FALSE) |> ungroup()
  grids <- if (cs=="hfaction") c("landmarks","tenths","boundary") else c("landmarks","tenths")
  for (g in grids) {
    ts <- if (g=="landmarks") years else sort(unique(c(years,seq(0,max(years),by=.1))))
    if (g=="boundary") ts <- sort(unique(c(ts,3.982526423,4 - 1e-9,4 + 1e-9)))
    # Observe arguments supplied to the original calls to base::cummax while
    # returning its values normally. This preserves the original computation.
    instrument <- new.env(parent=environment(ipcw_win_loss))
    instrument$calls <- list()
    instrument$cummax <- function(z){
      instrument$calls[[length(instrument$calls)+1]] <- z
      base::cummax(z)
    }
    f <- ipcw_win_loss
    environment(f) <- instrument
    out <- f(df,ref,time_grid=ts)
    stopifnot(length(instrument$calls)==2)
    out$raw_win <- instrument$calls[[1]]
    out$raw_loss <- instrument$calls[[2]]
    stopifnot(isTRUE(all.equal(out$win,cummax(out$raw_win))),
              isTRUE(all.equal(out$loss,cummax(out$raw_loss))))
    if (g == "tenths") {
      rows <- match(years, out$time)
      reproduced <- round(out$win[rows] / out$loss[rows], 2)
      publication <- if (cs == "colon") c(1.65, 1.47, 1.51, 1.51) else c(1.23, 1.29, 1.21, 1.26)
      # The difference at exact year four in HF-ACTION is a documented result.
      expected_matches <- if (cs == "colon") rep(TRUE, 4) else c(TRUE, TRUE, TRUE, FALSE)
      stopifnot(!anyNA(rows), all((reproduced == publication) == expected_matches))
      if (cs == "hfaction") stopifnot(reproduced[4] == 1.82)
    }
    write.csv(out,paste0("certificates/ipcw_",cs,"_",g,".csv"),row.names=FALSE)
  }
}
