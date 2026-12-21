# Point 4, collaborator suggestion: post-baseline MFQ-SF ~ baseline*time + group*time + (1|subj),
# LABEL-FIX + BASELINE-RULE copy (see baseline_rule.R) (see ../CHANGES.txt): group/timing from ../clinical_table.txt
# with time re-centred so the group coefficient is the BA - non-BA difference at a chosen reference day,
# plus estimated marginal means (EMMs) and group contrasts at several days. See ../AGENTS_biowulf.md
# Datasets: (A) scan-visit MFQ-SF (as S1/S2/S3); (B) + BA weekly-session MFQ-SF (as W3/W4).
# d = contrast / pooled within-group SD of baseline scan-visit MFQ-SF (6.34; same as mfq_effect_sizes.R).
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
suppressMessages({library(lmerTest); library(emmeans)})
emm_options(lmer.df = "satterthwaite")
d <- read.csv("../outpatient_deidentified.csv")
g <- read.table("../clinical_table.txt", header=TRUE)[,1:4]
d$group <- relevel(factor(g$group[match(paste(d$SDAN,d$sinceFirstScan), paste(g$Subj,g$sinceFirstScan))]), ref="notCBT")
d$mfq <- d$s_mfq_tot_to_use
b <- d[d$sinceFirstScan==0, ]
source(file.path(.rev_script_dir, "baseline_rule.R")); b <- add_base(b, "mfq", src=d)
sdg <- tapply(b$mfq, b$group, sd); ng <- table(b$group); sd0 <- sqrt(sum((ng-1)*sdg^2)/(sum(ng)-2))
d$base <- b$mfq[match(d$SDAN, b$SDAN)]; d$base_c <- d$base - mean(b$mfq)
pA <- subset(d, sinceFirstScan > 0 & !is.na(base)); pA$days <- pA$sinceFirstScan; pA$score <- pA$mfq
w <- read.csv("ba_session_mfq_aligned_combined.csv"); w <- subset(w, version == "mfq" & !is.na(score) & !is.na(days))
w$group <- relevel(factor(w$group), ref = "notCBT")
wb <- subset(w, source == "scan" & sinceFirstScan == 0)
wb <- add_base(wb, "score", "days", src=w)
w$base <- wb$score[match(w$SDAN, wb$SDAN)]; w$bday <- wb$days[match(w$SDAN, wb$SDAN)]; w$base_c <- w$base - mean(wb$score)
pB <- subset(w, !is.na(base) & days > bday)
cat(sprintf("pooled baseline SD = %.2f\n", sd0))
days_at <- c(30, 60, 91, 120, 180)
R <- list()
for (ds in list(list("A scan visits", pA), list("B + BA session MFQ", pB))) {
  lab <- ds[[1]]; p <- ds[[2]]
  cat("\n==========", lab, ": obs", nrow(p), " subjects", length(unique(p$SDAN)), "\n")
  cat("follow-up obs per subject by group:\n"); print(table(p$group, pmin(table(p$SDAN)[as.character(p$SDAN)], 4)) )
  cat("follow-up days by group (min, quartiles, max):\n"); print(tapply(p$days, p$group, quantile, c(0,.25,.5,.75,1)))
  ref <- 91
  p$t <- p$days - ref
  m <- lmer(score ~ base_c*t + group*t + (1|SDAN), data = p)
  co <- summary(m)$coefficients; ci <- confint(m, method = "Wald")[rownames(co), ]
  cat("\nmodel: score ~ base_c*t + group*t + (1|SDAN), t = days -", ref, "\n")
  print(signif(cbind(co[, c(1,2,3,5)], lo = ci[,1], hi = ci[,2]), 3))
  m0 <- lmer(score ~ base_c*t + group + (1|SDAN), data = p)   # same, no group x time
  m_ml <- update(m, REML = FALSE); m0_ml <- update(m0, REML = FALSE)
  cat("LRT group x time:"); print(anova(m0_ml, m_ml)[2, c("Chisq","Df","Pr(>Chisq)")])
  # EMMs at baseline_c = 0 (mean baseline) and contrasts BA - non-BA at each day
  e <- emmeans(m, ~ group | t, at = list(t = days_at - ref, base_c = 0))
  em <- as.data.frame(e); em$day <- em$t + ref
  cat("\nEMMs (mean baseline MFQ):\n"); print(format(em[, c("day","group","emmean","SE","df","lower.CL","upper.CL")], digits = 3), row.names = FALSE)
  ct <- as.data.frame(summary(contrast(e, list(BA_minus_nonBA = c(-1, 1))), infer = TRUE)); ct$day <- ct$t + ref
  ct$d <- ct$estimate / sd0; ct$d_lo <- ct$lower.CL / sd0; ct$d_hi <- ct$upper.CL / sd0
  ct$n_nonBA_followups_le_day <- sapply(ct$day, function(x) sum(p$group == "notCBT" & p$days <= x))
  cat("\nBA - non-BA at each day (mean baseline):\n")
  print(format(ct[, c("day","estimate","lower.CL","upper.CL","p.value","d","d_lo","d_hi")], digits = 3), row.names = FALSE)
  # no-interaction comparison (S1/W3 analogue + baseline x time)
  c0 <- summary(m0)$coefficients["groupCBT", ]; ci0 <- confint(m0, parm = "groupCBT", method = "Wald")
  cat(sprintf("\nno group x time version: group diff %.2f [%.2f, %.2f], p = %.3f\n", c0[1], ci0[1], ci0[2], c0[5]))
  R[[length(R)+1]] <- data.frame(dataset = lab, n_obs = nrow(p), n_subj = length(unique(p$SDAN)),
    ct[, c("day","estimate","SE","df","lower.CL","upper.CL","p.value","d","d_lo","d_hi")],
    gxt_per_month = co["t:groupCBT", 1]*30, gxt_p = co["t:groupCBT", 5],
    nogxt_diff = c0[1], nogxt_p = c0[5], row.names = NULL)
}
write.csv(do.call(rbind, R), "mfq_collab_model.csv", row.names = FALSE)
