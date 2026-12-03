# Reproduce from the bundle root using Rscript code/audit_winkm.R [pinned-source-file].
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
})
args <- commandArgs(trailingOnly=TRUE)
src <- if (length(args)) args[1] else tempfile(fileext=".R")
commit <- "18b474ceba470be2b9048bd17b9d5e5b8b675c15"
if (!file.exists(src)) {
  download.file(paste0("https://raw.githubusercontent.com/lmaowisc/winkm/", commit,
                        "/winkm_functions.R"), src, quiet=TRUE, mode="wb")
}
stopifnot(identical(unname(tools::md5sum(src)), "073f1499639287be394795f3cc0e4b22"))
source(src)
dir.create("certificates", showWarnings=FALSE)

# At 2.5 every pair of treated patients and controls is decided on relapse.
# At 3.5 three quarters of controls have died; the other quarter win on relapse.
toy <- expand_grid(group = c("ctr","trt"), time = c(0,1,2,2.5,3,3.5)) |>
  mutate(os = if_else(group == "ctr" & time >= 3, 0.25, 1),
         pfs = as.numeric(if_else(group == "ctr", time < 2, time < 1)))
example_inputs <- compute_increments(toy)
example_theta <- c(theta_trt=1, theta_ctr=1)
toy_rows <- list()
for (label in c("unadjusted","theta_1")) {
  th <- if (label=="theta_1") example_theta else NULL
  val <- compute_win_loss(example_inputs, c(NP=4,Ns=4), c(NP=4,Ns=4),
                          ref="ctr", theta=th) |>
    filter(time %in% c(2.5,3.5)) |>
    mutate(branch=label, raw_win=win_os + win_pd, raw_loss=loss_os + loss_pd)
  stopifnot(all.equal(val$raw_win, c(0,.75)), all.equal(val$raw_loss,c(1,.25)),
            all.equal(val$win,c(0,.75)), all.equal(val$loss,c(1,1)))
  toy_rows[[label]] <- val
}
write.csv(bind_rows(toy_rows), "certificates/winkm_counterexample.csv",row.names=FALSE)
fig_counts <- list(colon=list(c(ND=122,NP=119,Ns=133),c(ND=167,NP=176,Ns=188)),
                   hfaction=list(c(ND=36,NP=145,Ns=151),c(ND=57,NP=170,Ns=175)))
landmarks <- list(colon=c(1,2,4,7),hfaction=c(1,2,3,4))
all_cases <- list()
for (cs in names(fig_counts)) {
  dir <- "data/coordinates"
  input_km <- function(suffix) {
    z <- read.csv(file.path(dir, paste0(cs,"_",suffix,".csv")),check.names=FALSE)
    prepare_km_data(z, c("time_ctr","time_trt"), c("surv_ctr","surv_trt"), ref="ctr")
  }
  os <- input_km("os")
  efs <- input_km(if (cs=="colon") "rfs" else "hfs")
  rtab <- read.csv(file.path(dir,paste0(cs,"_risk_table.csv")))
  fl <- compute_followup(rtab)
  th <- compute_theta(fig_counts[[cs]][[1]],fig_counts[[cs]][[2]],fl,ref="ctr")
  for (grid_type in c("coordinate_grid","with_years")) {
    extra <- if (grid_type=="coordinate_grid") numeric() else seq(0,max(landmarks[[cs]]))
    merged <- merge_endpoints(os,efs,extra_times=extra)
    raw <- compute_win_loss(compute_increments(merged),fig_counts[[cs]][[1]],
                                  fig_counts[[cs]][[2]], ref="ctr", theta=th)
    # Both OS terms are cumsum of nonnegative summands. The final unmodified
    # loss_pd and win_pd columns are returned directly by the original function.
    raw <- raw |>
      mutate(case=cs, grid=grid_type, raw_win=win_os+win_pd, raw_loss=loss_os+loss_pd)
    stopifnot(max(abs(raw$win - cummax(raw$raw_win)))<1e-12,
              max(abs(raw$loss - cummax(raw$raw_loss)))<1e-12)
    all_cases[[paste(cs,grid_type)]] <- raw
  }
}
tab <- bind_rows(all_cases)
write.csv(tab,"certificates/winkm_case_curves.csv",row.names=FALSE)
year_rows <- bind_rows(lapply(names(landmarks), function(cs) {
  filter(tab,case==cs,grid=="with_years",time %in% landmarks[[cs]]) |>
    transmute(case,time,raw_win,raw_loss,returned_win=win,returned_loss=loss,
              raw_ratio=raw_win/raw_loss,returned_ratio=win/loss)
}))
# Mao (2025), section 3: published adjusted ratios in the two cases.
published_adjusted <- c(1.71, 1.47, 1.53, 1.48, 1.27, 1.27, 1.21, 1.21)
stopifnot(identical(as.character(year_rows$case), rep(names(landmarks), each=4)),
          all(year_rows$time == unlist(landmarks, use.names=FALSE)),
          all(round(year_rows$returned_ratio, 2) == published_adjusted))
write.csv(year_rows,"certificates/winkm_landmarks.csv",row.names=FALSE)
print(as.data.frame(year_rows),digits=8,row.names=FALSE)
print(utils::sessionInfo())
