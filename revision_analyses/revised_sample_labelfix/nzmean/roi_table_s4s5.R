# NZMEAN copy (2026-12-18): inputs re-extracted with 3dROIstats -nzmean (extract_nzmean.py); otherwise unchanged.
# Supplemental Tables S4/S5 values: per-ROI group x time and group slopes (per 30 days, Wald CI, Satterthwaite p, Holm over 8 ROIs).
# Usage: Rscript roi_table_s4s5.R <dir with roi7_psc_{consummatory,anticipatory}.tsv> <out.csv>. https://hpc.nih.gov/AGENTS.md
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
a <- commandArgs(TRUE); rois <- c("NAc_L","NAc_R","Caudate_L","Caudate_R","Putamen_L","Putamen_R","GP_L","GP_R"); res <- list()
for (con in c("consummatory","anticipatory")) {
  d <- read.delim(file.path(a[1], paste0("roi7_psc_", con, ".tsv"))); d$Subj <- factor(d$Subj)
  for (r in rois) {
    get <- function(ref, term) { dd <- d; dd$group <- relevel(factor(dd$group), ref=ref)
      m <- lmer(as.formula(paste(r, "~ group*sinceFirstScan + (1|Subj)")), data=dd)
      co <- summary(m)$coefficients[term,]; ci <- confint(m, parm=term, method="Wald")
      c(30*c(co["Estimate"], ci[1], ci[2]), co["Pr(>|t|)"]) }
    i <- get("notCBT","groupCBT:sinceFirstScan"); b <- get("CBT","sinceFirstScan"); n <- get("notCBT","sinceFirstScan")
    res[[length(res)+1]] <- data.frame(contrast=con, roi=r, int=i[1], int_lo=i[2], int_hi=i[3], int_p=i[4],
      ba=b[1], ba_lo=b[2], ba_hi=b[3], ba_p=b[4], non=n[1], non_lo=n[2], non_hi=n[3], non_p=n[4])
  }
}
R <- do.call(rbind, res)
for (v in c("int_p","ba_p","non_p")) R[[paste0(v,"_holm")]] <- ave(R[[v]], R$contrast, FUN=function(p) p.adjust(p,"holm"))
write.csv(R, a[2], row.names=FALSE)
