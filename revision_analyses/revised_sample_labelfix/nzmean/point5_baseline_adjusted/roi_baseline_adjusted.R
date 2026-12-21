# NZMEAN copy (2026-12-18): inputs re-extracted with 3dROIstats -nzmean (extract_nzmean.py); otherwise unchanged.
# CLUSTER-MASK copy: Clust_* columns re-extracted with label-fix clusters (R NAc 26 vox, L putamen 18 vox).
# Reviewer point 5: post-baseline PSC as outcome, adjusted for the subject's baseline (day-0) PSC.
# LABEL-FIX copy (see CHANGES.txt)
# Primary:   post ~ group + days + baseline_c + (1|Subj)       -> group = adjusted BA - nonBA difference
# Secondary: post ~ group*days + baseline_c + (1|Subj)        -> group:days = adjusted slope difference
# Subjects without a day-0 scan or without follow-up are excluded. See ../AGENTS_biowulf.md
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
d <- read.delim("roi_clust_psc_consummatory.tsv")
rois <- c("NAc_L","NAc_R","Caudate_L","Caudate_R","Putamen_L","Putamen_R","GP_L","GP_R","Clust_NAc_R","Clust_Put_L")
base <- d[d$sinceFirstScan == 0, ]; post <- d[d$sinceFirstScan > 0 & d$Subj %in% base$Subj, ]
post$group <- relevel(factor(post$group), ref="notCBT"); post$Subj <- factor(post$Subj)
cat("follow-up scans:", nrow(post), " subjects:", nlevels(droplevels(post$Subj)),
    " BA subj:", length(unique(post$Subj[post$group=="CBT"])), "\n")
out <- list()
for (r in rois) {
  post$b <- base[match(post$Subj, base$Subj), r]; post$b <- post$b - mean(post$b)
  post$y <- post[[r]]
  m1 <- lmer(y ~ group + sinceFirstScan + b + (1|Subj), data=post)
  c1 <- summary(m1)$coefficients; ci1 <- confint(m1, parm="groupCBT", method="Wald")
  m2 <- lmer(y ~ group*sinceFirstScan + b + (1|Subj), data=post)
  c2 <- summary(m2)$coefficients
  # unadjusted comparison (same rows, no baseline covariate)
  m0 <- lmer(y ~ group + sinceFirstScan + (1|Subj), data=post); c0 <- summary(m0)$coefficients
  # baseline group difference (day-0 scans only)
  tt <- t.test(base[[r]][base$group=="CBT" & base$Subj %in% post$Subj], base[[r]][base$group=="notCBT" & base$Subj %in% post$Subj])
  out[[r]] <- data.frame(roi=r,
    base_diff=unname(-diff(tt$estimate)), base_p=tt$p.value,
    unadj_diff=c0["groupCBT",1], unadj_p=c0["groupCBT",5],
    adj_diff=c1["groupCBT",1], adj_lo=ci1[1], adj_hi=ci1[2], adj_df=c1["groupCBT","df"], adj_t=c1["groupCBT",4], adj_p=c1["groupCBT",5],
    baseline_coef=c1["b",1], baseline_p=c1["b",5],
    adj_slope_diff_30d=30*c2["groupCBT:sinceFirstScan",1], adj_slope_p=c2["groupCBT:sinceFirstScan",5],
    singular=isSingular(m1))
}
R <- do.call(rbind, out); rownames(R) <- NULL
a <- R$roi %in% rois[1:8]
R$adj_p_holm8 <- NA; R$adj_p_holm8[a] <- p.adjust(R$adj_p[a], "holm")
write.csv(R, "roi_baseline_adjusted_results.csv", row.names=FALSE)
f <- R; n <- sapply(f, is.numeric); f[n] <- lapply(f[n], signif, 3); print(f)
