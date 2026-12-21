# Reviewer point 4: MFQ-SF sensitivity analyses. See ../AGENTS_biowulf.md
# LABEL-FIX + BASELINE-RULE copy (see baseline_rule.R) (see ../CHANGES.txt): group/timing from ../clinical_table.txt
# Data: ../outpatient_deidentified.csv (MFQ at each scan visit; reproduces manuscript model).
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
d <- read.csv("../outpatient_deidentified.csv")
g <- read.table("../clinical_table.txt", header=TRUE)[,1:4]
d$group <- relevel(factor(g$group[match(paste(d$SDAN,d$sinceFirstScan), paste(g$Subj,g$sinceFirstScan))]), ref="notCBT")
d$mfq <- d$s_mfq_tot_to_use
b <- d[d$sinceFirstScan==0, ]
source(file.path(.rev_script_dir, "baseline_rule.R")); b <- add_base(b, "mfq", src=d)
d$base <- b$mfq[match(d$SDAN, b$SDAN)]; d$base_c <- d$base - mean(b$mfq)
show <- function(lab, m, terms) {
  co <- summary(m)$coefficients; ci <- confint(m, parm=terms, method="Wald")
  cat("\n==", lab, " (n obs", nobs(m), ", subj", ngrps(m), ")\n")
  out <- data.frame(term=terms, est=co[terms,1], lo=ci[terms,1], hi=ci[terms,2], df=co[terms,"df"], t=co[terms,4], p=co[terms,5])
  print(format(out, digits=3), row.names=FALSE); out$model <- lab; out
}
R <- list()
# 1. Manuscript model 1
R[[1]] <- show("M1 manuscript: mfq ~ group*time + (1|subj)", lmer(mfq ~ group*sinceFirstScan + (1|SDAN), data=d), c("groupCBT","groupCBT:sinceFirstScan"))
# 2. Manuscript model 2 (baseline-centered covariate, baseline still in outcome)
R[[2]] <- show("M2 manuscript: + baseline_c, baseline rows kept", lmer(mfq ~ group*sinceFirstScan + base_c + (1|SDAN), data=subset(d, !is.na(base))), c("groupCBT","base_c","groupCBT:sinceFirstScan"))
# Post-baseline only (reviewer suggestion)
p <- subset(d, sinceFirstScan > 0 & !is.na(base))
cat("\nPost-baseline obs:", nrow(p), " subjects:", length(unique(p$SDAN)), " BA:", length(unique(p$SDAN[p$group=="CBT"])),
    "\nmean follow-up days BA:", round(mean(p$sinceFirstScan[p$group=="CBT"]),1), " non-BA:", round(mean(p$sinceFirstScan[p$group=="notCBT"]),1), "\n")
# 3. ANCOVA-style: post ~ group + time + baseline
R[[3]] <- show("S1 reviewer: post ~ group + time + baseline_c + (1|subj)", lmer(mfq ~ group + sinceFirstScan + base_c + (1|SDAN), data=p), c("groupCBT","base_c","sinceFirstScan"))
# 4. With group x time among follow-ups
R[[4]] <- show("S2: post ~ group*time + baseline_c + (1|subj)", lmer(mfq ~ group*sinceFirstScan + base_c + (1|SDAN), data=p), c("groupCBT","groupCBT:sinceFirstScan","base_c"))
# 5. Simple ANCOVA on each subject's last follow-up (one row per subject)
last <- p[order(p$SDAN, -p$sinceFirstScan), ]; last <- last[!duplicated(last$SDAN), ]
m5 <- lm(mfq ~ group + base_c + sinceFirstScan, data=last); co <- summary(m5)$coefficients; ci <- confint(m5)
cat("\n== S3 last follow-up ANCOVA: lm(last ~ group + baseline_c + days), n =", nrow(last), "\n")
print(format(data.frame(term=rownames(co), est=co[,1], lo=ci[,1], hi=ci[,2], t=co[,3], p=co[,4]), digits=3), row.names=FALSE)
R[[5]] <- data.frame(term=rownames(co), est=co[,1], lo=ci[,1], hi=ci[,2], df=m5$df.residual, t=co[,3], p=co[,4], model="S3 last follow-up ANCOVA")
write.csv(do.call(rbind, R), "mfq_sensitivity_results.csv", row.names=FALSE)
# 6. Baseline severity allowed to predict rate of change (baseline x time), all scans
m6 <- lmer(mfq ~ group*sinceFirstScan + base_c*sinceFirstScan + (1|SDAN), data=subset(d, !is.na(base)))
R6 <- show("S4: group*time + baseline_c*time (baseline predicts slope)", m6, c("groupCBT:sinceFirstScan","sinceFirstScan:base_c"))
write.csv(rbind(do.call(rbind, R), R6), "mfq_sensitivity_results.csv", row.names=FALSE)
