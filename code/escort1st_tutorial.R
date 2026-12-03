# Run from the bundle root: Rscript code/escort1st_tutorial.R [pinned-source.R]
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(purrr); library(tibble) })
args <- commandArgs(trailingOnly=TRUE)
if (length(args) > 1) stop("Expected at most the pinned WinKM source path")
if (length(args)) {
  src <- args[1]
} else {
  src <- tempfile(fileext=".R")
  download.file(paste0("https://raw.githubusercontent.com/lmaowisc/winkm/",
                       "18b474ceba470be2b9048bd17b9d5e5b8b675c15/winkm_functions.R"),
                src, quiet=TRUE, mode="wb")
}
stopifnot(identical(unname(tools::md5sum(src)), "073f1499639287be394795f3cc0e4b22"))
source(src)
coords <- function(endpoint) {
  x <- read.csv(file.path("data/escort1st", paste0("camrelizumab_", endpoint, ".csv")),
                skip=2, header=FALSE, col.names=c("time_placebo","surv_placebo","time_camr","surv_camr"))
  prepare_km_data(x, c("time_placebo","time_camr"), c("surv_placebo","surv_camr"),
                  ref="placebo", group_labels=c("Placebo", "Camrelizumab"))
}
curves <- merge_endpoints(coords("os"), coords("pfs"))
stopifnot(nrow(curves) == 398)
# Each one-sided repair retains one original marginal. Recover both and verify
# that they agree with the unmodified tutorial inputs on all 199 native knots.
parse_fraction <- function(x) {
  vapply(strsplit(as.character(x), "/", fixed=TRUE), function(s) {
    if (length(s) == 1) as.numeric(s) else as.numeric(s[1])/as.numeric(s[2])
  }, numeric(1))
}
down <- read.csv('data/escort1st/pfs_down.csv', colClasses='character')
up <- read.csv('data/escort1st/os_up.csv', colClasses='character')
stopifnot(identical(down[c('time','arm')], up[c('time','arm')]))
for (arm in c('0','1')) {
  keep <- down$arm == arm & parse_fraction(down$time) < 18
  group_name <- if (arm == '0') 'Placebo' else 'Camrelizumab'
  native <- curves[curves$group == group_name, ]
  stopifnot(nrow(native) == sum(keep),
            max(abs(native$time-parse_fraction(down$time[keep]))) < 1e-12,
            max(abs(native$os-parse_fraction(down$os[keep]))) < 1e-12,
            max(abs(native$pfs-parse_fraction(up$efs[keep]))) < 1e-12)
}
follow <- compute_followup(read.csv('data/escort1st/risk_table.csv'),
                          group_cols=c("placebo_chemo", "camr_chemo"),
                          group_labels=c("Placebo", "Camrelizumab"))
c1 <- c(ND=135,NP=144,Ns=199)
c0 <- c(ND=174,NP=193,Ns=229)
theta <- compute_theta(c1, c0, follow, ref="Placebo")
wins <- compute_win_loss(compute_increments(curves), c1, c0, theta=theta, ref="Placebo")
months <- c(6,12,18)
rows <- do.call(rbind, lapply(months, function(h) tail(wins[wins$time <= h, ], 1)))
rows <- data.frame(month=months, rows, ratio=rows$win/rows$loss)
stopifnot(identical(round(rows$ratio,2),c(1.46,1.55,1.48)))
stopifnot(isTRUE(all.equal(rows$time,c(5.918963218,11.98143371,17.90118087), tolerance=1e-12)))
write.csv(rows,'certificates/escort1st_tutorial.csv',row.names=FALSE)
print(rows[,c('month','time','ratio')]); cat('PASS: pinned source matches tutorial ratios at their reported precision.\n')
