# Reaction-time practice-effect model (Neda's BA-fMRI/getRT.R), original vs label-fix timing.
# rt ~ hasOutpatientScan*sinceFirstScan + (1|SDAN/session), ButtonPress trials. Only ID/session/day columns read.
# Biowulf agent rules: revision_analyses/AGENTS_biowulf.md.
## --- configurable paths: config/paths.R (override roots with environment variables) ---
local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  d <- if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
  r <- d; while (!file.exists(file.path(r, "config", "paths.R")) && dirname(r) != r) r <- dirname(r)
  if (!file.exists(file.path(r, "config", "paths.R"))) r <- Sys.getenv("REVISION_ANALYSES_DIR", "/data/MBDU/ainielsond/BA-fMRI/revision_analyses")
  source(file.path(r, "config", "paths.R"), local = globalenv())
  assign(".rev_script_dir", d, globalenv())   # repo folder of this script (for helper files)
  rev_enter(d, r)   # work in the matching folder under REV_DIR
})
suppressMessages({library(dplyr); library(lmerTest)})
ev <- read.csv(paste0(NEDA_DIR, "/CBT-for-paper/combinedEvents.csv"))[,c("SDAN","session","trial_phase","rt")]
ev <- ev %>% filter(trial_phase=="ButtonPress") %>% mutate(rt=as.numeric(rt))
res <- list()
for (lab in c("original","labelfix")) {
  f <- if (lab=="original") "../../outpatient_deidentified.csv" else "../outpatient_deidentified.csv"
  o <- read.csv(f)[,c("SDAN","session","sinceFirstScan","hasOutpatientScan")]
  d <- inner_join(ev, o, by=c("SDAN","session"))
  m <- lmer(rt ~ hasOutpatientScan*sinceFirstScan + (1|SDAN/session), data=d)
  co <- coef(summary(m)); ci <- confint(m, method="Wald")[rownames(co),]
  cat("\n==", lab, ": obs", nobs(m), " sessions", length(unique(paste(d$SDAN,d$session))), " subjects", length(unique(d$SDAN)), "\n")
  print(signif(cbind(co, ci), 4))
  res[[lab]] <- data.frame(sample=lab, term=rownames(co), est=co[,1], lo=ci[,1], hi=ci[,2], df=co[,3], p=co[,5], nobs=nobs(m))
}
write.csv(do.call(rbind,res), "rt_lme_results.csv", row.names=FALSE)
