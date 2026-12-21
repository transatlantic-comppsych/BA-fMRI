# Point 4 sensitivity, adding BA session MFQ-SF (standard form) to the scan-visit MFQ-SF.
# LABEL-FIX + BASELINE-RULE copy (see baseline_rule.R) (see ../CHANGES.txt): group/timing from ../clinical_table.txt
# Input: ba_session_mfq_aligned_combined.csv (days = questionnaire date - first scan; no dates). See ../AGENTS_biowulf.md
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
d <- read.csv("ba_session_mfq_aligned_combined.csv"); d <- subset(d, version == "mfq" & !is.na(score) & !is.na(days))
d$group <- relevel(factor(d$group), ref = "notCBT")
b <- subset(d, source == "scan" & sinceFirstScan == 0)                # baseline = scan-visit MFQ at first scan
source(file.path(.rev_script_dir, "baseline_rule.R")); b <- add_base(b, "score", "days", src=d)
d$base <- b$score[match(d$SDAN, b$SDAN)]; d$bday <- b$days[match(d$SDAN, b$SDAN)]
d$base_c <- d$base - mean(b$score)
cat("obs by group:\n"); print(table(d$group, d$source))
show <- function(lab, m, terms) {
  co <- summary(m)$coefficients; ci <- confint(m, parm = terms, method = "Wald")
  cat("\n==", lab, " (n obs", nobs(m), ", subj", ngrps(m), ")\n")
  out <- data.frame(term = terms, est = co[terms, 1], lo = ci[terms, 1], hi = ci[terms, 2], df = co[terms, "df"], t = co[terms, 4], p = co[terms, 5])
  print(format(out, digits = 3), row.names = FALSE); out$model <- lab; out }
R <- list()
R[[1]] <- show("W1: all obs, group*days (manuscript model + sessions)", lmer(score ~ group*days + (1|SDAN), data = d), c("groupCBT", "groupCBT:days"))
a <- subset(d, !is.na(base))
R[[2]] <- show("W2: all obs, group*days + baseline_c*days", lmer(score ~ group*days + base_c*days + (1|SDAN), data = a), c("groupCBT:days", "days:base_c"))
p <- subset(a, days > bday)
cat("\npost-baseline obs:", nrow(p), " subjects:", length(unique(p$SDAN)), " BA:", length(unique(p$SDAN[p$group == "CBT"])), "\n")
R[[3]] <- show("W3: post-baseline, group + days + baseline_c", lmer(score ~ group + days + base_c + (1|SDAN), data = p), c("groupCBT", "base_c", "days"))
R[[4]] <- show("W4: post-baseline, group*days + baseline_c", lmer(score ~ group*days + base_c + (1|SDAN), data = p), c("groupCBT", "groupCBT:days", "base_c"))
# W5: restrict to common follow-up window (days <= max non-BA follow-up) to avoid extrapolating BA-only late times
mx <- max(p$days[p$group == "notCBT"]); cat("\nmax non-BA follow-up day:", mx, "\n")
R[[5]] <- show("W5: as W3, days within non-BA range", lmer(score ~ group + days + base_c + (1|SDAN), data = subset(p, days <= mx)), c("groupCBT", "base_c"))
write.csv(do.call(rbind, R), "mfq_sensitivity_with_sessions_results.csv", row.names = FALSE)
