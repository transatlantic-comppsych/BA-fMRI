# NZMEAN copy (2026-12-18): inputs re-extracted with 3dROIstats -nzmean (extract_nzmean.py); otherwise unchanged.
# Per Biowulf AGENTS.md guidance (https://hpc.nih.gov/AGENTS.md)
# LABEL-FIX copy (see CHANGES.txt)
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
suppressMessages(library(lmerTest))
args <- commandArgs(TRUE); S <- args[1]
rois <- c("NAc_L","NAc_R","Caudate_L","Caudate_R","Putamen_L","Putamen_R","GP_L","GP_R")
res <- list()
for (con in c("consummatory","anticipatory")) {
  d <- read.delim(file.path(S, paste0("roi7_psc_", con, ".tsv")))
  d$group <- relevel(factor(d$group), ref = "notCBT"); d$Subj <- factor(d$Subj)
  if (con=="consummatory") cat("scans:", nrow(d), " subjects:", nlevels(d$Subj), " BA subj:", length(unique(d$Subj[d$group=="CBT"])), "\n")
  for (r in rois) {
    m <- lmer(as.formula(paste(r, "~ group*sinceFirstScan + (1|Subj)")), data = d, REML = TRUE)
    co <- summary(m)$coefficients["groupCBT:sinceFirstScan", ]
    ci <- confint(m, parm = "groupCBT:sinceFirstScan", method = "Wald")
    sl <- function(g) { dd <- d; dd$group <- relevel(dd$group, ref=g)
      summary(update(m, data=dd))$coefficients["sinceFirstScan", c("Estimate","Pr(>|t|)")] }
    sB <- sl("CBT"); sN <- sl("notCBT")
    res[[length(res)+1]] <- data.frame(contrast=con, roi=r, est=co["Estimate"], lo=ci[1], hi=ci[2],
      df=co["df"], t=co["t value"], p=co["Pr(>|t|)"], slopeBA=sB[1], pBA=sB[2], slopeNon=sN[1], pNon=sN[2])
  }
}
R <- do.call(rbind, res); rownames(R) <- NULL
R$p_holm8  <- ave(R$p, R$contrast, FUN=function(p) p.adjust(p, "holm"))
R$p_bonf16 <- pmin(1, R$p*16)
R$p_holm16 <- p.adjust(R$p, "holm")
R$p_fdr16  <- p.adjust(R$p, "BH")
write.csv(R, file.path(S, "roi_lme_results.csv"), row.names=FALSE)
f <- R; num <- sapply(f, is.numeric); f[num] <- lapply(f[num], signif, 3); print(f)
