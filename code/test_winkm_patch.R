# Apply the proposed change (code/winkm_patch.R) to a temporary copy; exercise both altered functions.
# Run from the bundle root: Rscript code/test_winkm_patch.R [original winkm_functions.R].
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(purrr)
  library(survival); library(stringr)
})
args <- commandArgs(trailingOnly=TRUE)
src <- if (length(args)) args[1] else tempfile(fileext=".R")
sha <- "18b474ceba470be2b9048bd17b9d5e5b8b675c15"
if (!file.exists(src)) download.file(paste0(
  "https://raw.githubusercontent.com/lmaowisc/winkm/", sha, "/winkm_functions.R"),src,mode="wb")
stopifnot(identical(unname(tools::md5sum(src)), "073f1499639287be394795f3cc0e4b22"))
source("code/winkm_patch.R")
clone <- tempfile(fileext=".R")
apply_horizon_totals_fix(src, clone)
up <- new.env()
fixed <- new.env()
sys.source(src, envir=up)
sys.source(clone, envir=fixed)
toy <- expand_grid(group=c("ctr","trt"),time=c(0,1,2,2.5,3,3.5)) |>
  mutate(os=if_else(group=="ctr" & time>=3,.25,1),
         pfs=as.numeric(if_else(group=="ctr",time<2,time<1)))
inc <- up$compute_increments(toy)
for (th in list(NULL,c(theta_trt=1,theta_ctr=1))) {
  w <- fixed$compute_win_loss(inc,c(NP=4,Ns=4),c(NP=4,Ns=4),ref="ctr",theta=th)
  w <- filter(w,time %in% c(2.5,3.5))
  stopifnot(all.equal(w$win,c(0,.75)),all.equal(w$loss,c(1,.25)))
}
# The censoring times 5 and 6 are later than both evaluation times. The
# upstream routine's left extrapolation can rescale the absolute IPCW values.
# Here the uncapped IPCW ratio still equals the pair-count ratio at both times.
df <- bind_rows(
  tibble(id=1:16,rx=rep(c("ctr","trt"),each=8),status=1L,time=rep(c(2,1),each=8)),
  tibble(id=1:16,rx=rep(c("ctr","trt"),each=8),
         status=c(rep(2L,6),rep(0L,10)),time=c(rep(3,6),5,6,rep(c(5,6),4))))
before <- up$ipcw_win_loss(df,"ctr",c(2.5,3.5))
after <- fixed$ipcw_win_loss(df,"ctr",c(2.5,3.5))
stopifnot(all.equal(after$win / after$loss,c(0,3)),
          all.equal(before$win / before$loss,c(0,.75)))
cat("PASS: both estimation branches and both IPCW comparisons, including reversal 3 vs 0.75.\n")
