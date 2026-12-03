# HF-ACTION at four years: isolate censoring-survival timing in the existing
# IPCW routine. This sensitivity changes one lookup in an in-memory copy.
# Usage from bundle root: Rscript code/audit_censor_ties.R [upstream.R] [hfaction.rda].
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(tibble)
  library(survival); library(stringr)
})
args <- commandArgs(trailingOnly=TRUE)
src <- if (length(args)) args[1] else file.path(tempdir(),"winkm_functions.R")
hx <- if (length(args)>=2) args[2] else file.path(tempdir(),"hfaction.rda")
if (!file.exists(src)) download.file(paste0(
  "https://raw.githubusercontent.com/lmaowisc/winkm/",
  "18b474ceba470be2b9048bd17b9d5e5b8b675c15/winkm_functions.R"),src,mode="wb")
if (!file.exists(hx)) download.file(
  "https://raw.githubusercontent.com/cran/rmt/master/data/hfaction.rda",hx,mode="wb")
stopifnot(unname(tools::md5sum(src))=="073f1499639287be394795f3cc0e4b22",unname(tools::md5sum(hx))=="d7cefe7f7f96754071f97288a9a3980b")
source(src)
load(hx)
df <- hfaction |> transmute(id=patid,rx=as.character(trt_ab),status=as.integer(status),time=time) |>
  group_by(id,status) |> slice_min(time,n=1,with_ties=FALSE) |> ungroup()
ts <- c(3.982526423,4-1e-9,4,4+1e-9)
target <- quote(approx(G_C$time[G_C$trt == trt], G_C$surv[G_C$trt == trt],
                      pmin(X,time), method="constant", f=0,rule=2)$y)
replacement <- quote(censor_lookup(G_C$time[G_C$trt == trt],G_C$surv[G_C$trt == trt],pmin(X,time)))
found <- 0L
rewrite <- function(z) {
  if (identical(z,target)) {
    found <<- found + 1L
    return(replacement)
  }
  if (is.call(z) || is.expression(z)) {
    for (i in seq_along(z)) z[[i]] <- rewrite(z[[i]])
  }
  z
}
basefun <- ipcw_win_loss
body(basefun) <- rewrite(body(basefun))
stopifnot(found==1L)
variants <- c("source_right","only_jump_at_4","right_with_left_tail_one","left_all")
all_modes <- list()
for (mode in variants) {
  local_env <- new.env(parent=environment(ipcw_win_loss))
  local_env$calls <- list()
  local_env$cummax <- function(x) {
    local_env$calls[[length(local_env$calls)+1]] <- x
    base::cummax(x)
  }
  local_env$censor_lookup <- function(grid, surv, x) {
    # source_right reproduces approx(method="constant", f=0, rule=2).
    right <- findInterval(x,grid)
    left <- findInterval(x,grid,left.open=TRUE)
    if (mode=="left_all") return(c(1,surv)[1L+left])
    if (mode=="right_with_left_tail_one") return(c(1,surv)[1L+right])
    base <- surv[pmax(1L,right)]
    if (mode=="only_jump_at_4") {
      keep <- x==4
      base[keep] <- c(1,surv)[1L+left[keep]]
    }
    base
  }
  f <- basefun
  environment(f) <- local_env
  z <- f(df, "0",ts)
  stopifnot(length(local_env$calls)==2)
  z$raw_win <- local_env$calls[[1]]
  z$raw_loss <- local_env$calls[[2]]
  z$mode <- mode
  all_modes[[mode]] <- z
}
ans <- bind_rows(all_modes)
baseline <- read.csv("certificates/ipcw_hfaction_boundary.csv") |>
  filter(time %in% ts) |> arrange(time)
chk <- filter(ans,mode=="source_right") |> arrange(time)
stopifnot(nrow(baseline)==4, max(abs(baseline$raw_win-chk$raw_win))<1e-11,
          max(abs(baseline$raw_loss-chk$raw_loss))<1e-11)
write.csv(ans,"certificates/ipcw_censor_tie_sensitivity.csv",row.names=FALSE)
print(as.data.frame(filter(ans,time==4) |>
  transmute(mode, raw_win,raw_loss,raw_ratio=raw_win/raw_loss)),row.names=FALSE)
