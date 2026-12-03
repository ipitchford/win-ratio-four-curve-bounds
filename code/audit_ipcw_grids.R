# HF-ACTION four-year IPCW benchmark: probe of evaluation grids and
# conventions with the pinned WinKM routine. From the bundle root:
#   Rscript code/audit_ipcw_grids.R   (needs code/fetch_winkm_inputs.py first)
# Writes certificates/ipcw_hfaction_grid_probe.csv.
suppressPackageStartupMessages({library(dplyr);library(tidyr);library(purrr);library(tibble);library(survival);library(stringr)})
td <- tempdir(); src <- file.path(td,"winkm_functions.R")
download.file("https://raw.githubusercontent.com/lmaowisc/winkm/18b474ceba470be2b9048bd17b9d5e5b8b675c15/winkm_functions.R",src,quiet=TRUE,mode="wb")
stopifnot(identical(unname(tools::md5sum(src)),"073f1499639287be394795f3cc0e4b22"))
source(src)
p <- file.path(td,"hfaction.rda"); download.file("https://raw.githubusercontent.com/cran/rmt/master/data/hfaction.rda",p,mode="wb",quiet=TRUE)
stopifnot(identical(unname(tools::md5sum(p)),"d7cefe7f7f96754071f97288a9a3980b"))
e <- new.env(); load(p,envir=e)
df0 <- transmute(e$hfaction,id=patid,rx=as.character(trt_ab),status=as.integer(status),time=time)
df <- df0 |> group_by(id,status) |> slice_min(time,n=1,with_ties=FALSE) |> ungroup()
cap <- function(ts, d=df){ o <- ipcw_win_loss(d,"0",time_grid=ts); o }
out <- list()
rep1 <- function(name, ts, d=df){
  o <- cap(ts,d); r <- o[nrow(o),]; i3 <- which.min(abs(o$time-3))
  out[[length(out)+1]] <<- data.frame(variant=name, grid_points=length(ts), last_time=r$time,
    returned_ratio_last=r$win/r$loss, returned_ratio_at_3=o$win[i3]/o$loss[i3])
  cat(sprintf("%-46s n=%5d last=%.6f ratio_last=%.4f ratio_at3=%.4f\n", name, length(ts), r$time, r$win/r$loss, o$win[i3]/o$loss[i3]))
}
ut <- sort(unique(df$time))
rep1("all observed times <=4, plus 4", sort(unique(c(ut[ut<=4],4))))
rep1("all observed times <4 (horizon just before 4)", sort(unique(ut[ut<4])))
rep1("daily grid (365.25) to 4", seq(0,4,by=1/365.25))
rep1("daily grid (365) to 1460 days", seq(0,1460,by=1)/365)
rep1("monthly grid (1/12) to 4", seq(0,4,by=1/12))
rep1("0.01 grid to 4", seq(0,4,by=0.01))
rep1("0.05 grid to 4", seq(0,4,by=0.05))
rep1("0.5 grid to 4", seq(0,4,by=0.5))
co <- unique(c(read.csv("data/coordinates/hfaction_os.csv")[[1]], read.csv("data/coordinates/hfaction_hfs.csv")[[1]]))
rep1("digitised coordinate times (col1) + 1:4", sort(unique(c(co[co<=4 & co>=0],1:4))))
# time scale: if years were days/365 rather than 365.25
d2 <- df |> mutate(time=time*365.25/365)
rep1("times rescaled days/365, landmarks 1:4", 1:4, d2)
rep1("times rescaled days/365, tenths", sort(unique(c(1:4,seq(0,4,.1)))), d2)
# all hospitalisations (not only the first) retained? routine needs one per type; try dropping first-only restriction impossible; try last instead of first
d3 <- df0 |> group_by(id,status) |> slice_max(time,n=1,with_ties=FALSE) |> ungroup()
rep1("last (not first) event of each type, tenths", sort(unique(c(1:4,seq(0,4,.1)))), d3)
res <- do.call(rbind, out)
stopifnot(!any(abs(res$returned_ratio_last[res$last_time == 4] - 1.26) < 0.005))
write.csv(res, "certificates/ipcw_hfaction_grid_probe.csv", row.names=FALSE)
cat("No tested variant evaluated at four years reproduces the published 1.26.\n")
