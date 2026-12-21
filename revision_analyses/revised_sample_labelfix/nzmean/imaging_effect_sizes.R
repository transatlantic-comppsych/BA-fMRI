# NZMEAN copy (2026-12-18): inputs re-extracted with 3dROIstats -nzmean (extract_nzmean.py); otherwise unchanged.
# CLUSTER-MASK copy: Clust_* columns re-extracted with label-fix clusters (R NAc 26 vox, L putamen 18 vox).
# Cohen's d (95% CI) for imaging effects (Reviewer 4 #3 / Reviewer 2 points 2 & 5). See AGENTS_biowulf.md
# LABEL-FIX copy (see CHANGES.txt)
# Same models as roi_lme.R and point5_baseline_adjusted/roi_baseline_adjusted.R; estimates reproduce their CSVs.
# d = estimate / pooled within-group SD of day-0 (baseline) PSC in that region (one day-0 scan per subject).
# Group x time slopes scaled to 91 days (13-week BA course) and 30 days. CI = Wald CI / SD (SD treated as fixed).
# Effects:
#  A  group x time, all scans:      psc ~ group*sinceFirstScan + (1|Subj)            (time uncentred)
#  B  day-0 group difference, same model: groupCBT coefficient (time uncentred => difference at day 0)
#  C  baseline-adjusted follow-up difference: post ~ group + sinceFirstScan + baseline_c + (1|Subj), follow-up scans only
# Cluster means (Clust_*) are not independent of the voxelwise selection: reported for description only.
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
rois8 <- c("NAc_L","NAc_R","Caudate_L","Caudate_R","Putamen_L","Putamen_R","GP_L","GP_R")
pooled_sd <- function(x, g) { s <- tapply(x, g, sd); n <- tapply(x, g, length); sqrt(sum((n-1)*s^2)/(sum(n)-2)) }
wald <- function(m, term) { co <- summary(m)$coefficients; ci <- confint(m, parm=term, method="Wald")
  c(est=co[term,1], lo=unname(ci[1,1]), hi=unname(ci[1,2]), p=co[term,5]) }
out <- list()
add <- function(contrast, roi, effect, e, sd, scale=1) out[[length(out)+1]] <<- data.frame(contrast, roi, effect,
  scale_days=ifelse(scale==1, NA, scale), raw=e["est"]*scale, raw_lo=e["lo"]*scale, raw_hi=e["hi"]*scale, p=e["p"],
  sd_baseline=sd, d=e["est"]*scale/sd, d_lo=e["lo"]*scale/sd, d_hi=e["hi"]*scale/sd, row.names=NULL)
for (con in c("consummatory","anticipatory")) {
  f <- if (con=="consummatory") "point5_baseline_adjusted/roi_clust_psc_consummatory.tsv" else "roi7_psc_anticipatory.tsv"
  d <- read.delim(f); d$group <- relevel(factor(d$group), ref="notCBT"); d$Subj <- factor(d$Subj)
  rois <- intersect(c(rois8, "Clust_NAc_R", "Clust_Put_L"), names(d))
  base <- d[d$sinceFirstScan == 0, ]
  post <- d[d$sinceFirstScan > 0 & d$Subj %in% base$Subj, ]; post$Subj <- droplevels(post$Subj)
  for (r in rois) {
    sd0 <- pooled_sd(base[[r]], base$group)
    m <- lmer(as.formula(paste(r, "~ group*sinceFirstScan + (1|Subj)")), data=d)
    for (s in c(91, 30)) add(con, r, paste0("A group x time over ", s, " days"), wald(m, "groupCBT:sinceFirstScan"), sd0, s)
    add(con, r, "B day-0 group difference", wald(m, "groupCBT"), sd0)
    post$b <- base[match(post$Subj, base$Subj), r]; post$b <- post$b - mean(post$b); post$y <- post[[r]]
    m1 <- lmer(y ~ group + sinceFirstScan + b + (1|Subj), data=post)
    add(con, r, "C baseline-adjusted follow-up difference", wald(m1, "groupCBT"), sd0)
  }
}
R <- do.call(rbind, out)
R$p_holm8 <- NA; i <- R$roi %in% rois8
R$p_holm8[i] <- ave(R$p[i], R$contrast[i], R$effect[i], FUN=function(p) p.adjust(p, "holm"))
write.csv(R, "imaging_effect_sizes.csv", row.names=FALSE)
f <- R[, c("contrast","roi","effect","raw","p","sd_baseline","d","d_lo","d_hi","p_holm8")]
n <- sapply(f, is.numeric); f[n] <- lapply(f[n], signif, 3); print(f, row.names=FALSE)
