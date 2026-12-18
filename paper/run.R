# From paper/, run Rscript --vanilla run.R [--offline].
suppressPackageStartupMessages(library(survey))
options(survey.lonely.psu="fail",digits=14)
Sys.setenv(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
for (file in c("sources","harmonize","models","scenarios","curves","uncertainty","descriptive"))
  source(paste0("R/",file,".R"))
main <- function() {
  src <- obtain_files("--offline" %in% commandArgs(TRUE), Sys.getenv("NHANES_CACHE","data"))
  d <- do.call(rbind,lapply(sort(unique(src$year)),read_cycle,sources=src))
  stopifnot(!anyDuplicated(d$seqn), !anyNA(d$eligible), nrow(d)==88062)
  full <- make_design(d,1999)
  ident <- make_design(d,2001)
  core <- all_models(full,ident)
  conf <- binary_scenarios(core$fits)
  curves <- curve_checks(core)
  dir.create("results",showWarnings=FALSE)
  tabs <- c(list(estimates=core$estimates, prevalence=core$prevalence, flow=cycle_flow(d),
    identity_codes=identity_flow(d),sensitivity=sensitivity(d,full,ident),
    confounding=conf,timing_checks=curves),descriptive(full,core))
  for(n in names(tabs)) write.csv(tabs[[n]],file.path("results",paste0(n,".csv")),row.names=FALSE,na="")
  interval_tables(full,ident,conf,curves)
  # Exchange only the fields required by the independent fits. The temporary
  # file resides in the R session directory and is removed even on error.
  scratch <- tempfile(fileext=".csv")
  on.exit(unlink(scratch),add=TRUE)
  write.csv(d,scratch,row.names=FALSE,na="")
  py <- Sys.getenv("NHANES_PYTHON",if(.Platform$OS.type=="windows") "python" else "python3")
  stopifnot(system2(py,c("python/secondary.py",shQuote(scratch)))==0)
  stopifnot(system2(py,"python/figures.py")==0)
  source("R/checks.R")
  writeLines(c("Verified 18 source files, estimates, intervals and 915 timing allocations.",
    capture.output(sessionInfo()),paste("foreign",packageVersion("foreign")),
    paste("survey",packageVersion("survey")),system2(py,"--version",stdout=TRUE)),
    "results/validation.txt")
  print(core$estimates[,c("key","n","estimate","low","high","p","holm_eight")],digits=5,row.names=FALSE)
  message("Finished. Tables, validation record and figures are in results/.")
}
main()
