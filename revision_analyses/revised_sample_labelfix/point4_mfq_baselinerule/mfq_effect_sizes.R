# Standardized effect sizes (Cohen's d, 95% CI) for MFQ-SF original and sensitivity models (Reviewer 4 #3).
# LABEL-FIX + BASELINE-RULE copy (see baseline_rule.R) (see ../CHANGES.txt): group/timing from ../clinical_table.txt
# d = model estimate (group difference, or group x time slope difference x duration) / SD.
# Primary SD: pooled within-group SD of baseline (day-0) scan-visit MFQ-SF (Feingold 2009 approach for growth models).
# Alternative SD: model-implied total SD from M1, sqrt(var(subject intercept) + var(residual)).
# CIs = Wald CI of the estimate divided by the same SD (SD treated as fixed).
# Same data and formulas as mfq_sensitivity.R and mfq_sensitivity_with_sessions.R. See ../AGENTS_biowulf.md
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
# ---- scan-visit data (as mfq_sensitivity.R)
d <- read.csv("../outpatient_deidentified.csv")
g <- read.table("../clinical_table.txt", header=TRUE)[,1:4]
d$group <- relevel(factor(g$group[match(paste(d$SDAN,d$sinceFirstScan), paste(g$Subj,g$sinceFirstScan))]), ref="notCBT")
d$mfq <- d$s_mfq_tot_to_use
b <- d[d$sinceFirstScan==0, ]
source(file.path(.rev_script_dir, "baseline_rule.R")); b <- add_base(b, "mfq", src=d)
d$base <- b$mfq[match(d$SDAN, b$SDAN)]; d$base_c <- d$base - mean(b$mfq)
p <- subset(d, sinceFirstScan > 0 & !is.na(base))
last <- p[order(p$SDAN, -p$sinceFirstScan), ]; last <- last[!duplicated(last$SDAN), ]
# ---- with BA sessions (as mfq_sensitivity_with_sessions.R)
w <- read.csv("ba_session_mfq_aligned_combined.csv"); w <- subset(w, version=="mfq" & !is.na(score) & !is.na(days))
w$group <- relevel(factor(w$group), ref="notCBT")
wb <- subset(w, source=="scan" & sinceFirstScan==0)
wb <- add_base(wb, "score", "days", src=w)
w$base <- wb$score[match(w$SDAN, wb$SDAN)]; w$bday <- wb$days[match(w$SDAN, wb$SDAN)]; w$base_c <- w$base - mean(wb$score)
wa <- subset(w, !is.na(base)); wp <- subset(wa, days > bday); mx <- max(wp$days[wp$group=="notCBT"])

# ---- SDs
sdg <- tapply(b$mfq, b$group, sd); ng <- table(b$group)
sd_pool <- sqrt(sum((ng-1)*sdg^2)/(sum(ng)-2))
m1 <- lmer(mfq ~ group*sinceFirstScan + (1|SDAN), data=d)
vc <- as.data.frame(VarCorr(m1)); sd_tot <- sqrt(sum(vc$vcov))
cat(sprintf("baseline MFQ-SF: BA n=%d SD=%.2f; non-BA n=%d SD=%.2f; pooled SD=%.2f; M1 total SD=%.2f\n",
            ng["CBT"], sdg["CBT"], ng["notCBT"], sdg["notCBT"], sd_pool, sd_tot))

est <- function(m, term) { co <- summary(m)$coefficients
  ci <- if (inherits(m, "lm") && !inherits(m, "merMod")) confint(m)[term, ] else confint(m, parm=term, method="Wald")[1, ]
  c(est=co[term,1], lo=unname(ci[1]), hi=unname(ci[2]), p=co[term, ncol(co)]) }
R <- list()
add <- function(model, effect, data_desc, e, scale=1, units="points") {
  R[[length(R)+1]] <<- data.frame(model, effect, data=data_desc, scale_days=ifelse(scale==1, NA, scale),
    raw=e["est"]*scale, raw_lo=e["lo"]*scale, raw_hi=e["hi"]*scale, p=e["p"],
    d=e["est"]*scale/sd_pool, d_lo=e["lo"]*scale/sd_pool, d_hi=e["hi"]*scale/sd_pool,
    d_totSD=e["est"]*scale/sd_tot, d_totSD_lo=e["lo"]*scale/sd_tot, d_totSD_hi=e["hi"]*scale/sd_tot, row.names=NULL) }
slope <- function(model, data_desc, m, term) for (s in c(30, 91)) add(model, paste0("group x time over ", s, " days"), data_desc, est(m, term), s)

add("M1", "baseline group difference (day 0)", "scan visits, all", est(m1, "groupCBT"))
slope("M1", "scan visits, all", m1, "groupCBT:sinceFirstScan")
m2 <- lmer(mfq ~ group*sinceFirstScan + base_c + (1|SDAN), data=subset(d, !is.na(base)))
slope("M2", "scan visits, all", m2, "groupCBT:sinceFirstScan")
s1 <- lmer(mfq ~ group + sinceFirstScan + base_c + (1|SDAN), data=p)
add("S1", "adjusted follow-up group difference", "scan visits, follow-up only", est(s1, "groupCBT"))
s3 <- lm(mfq ~ group + base_c + sinceFirstScan, data=last)
add("S3", "adjusted last-follow-up group difference", "scan visits, last follow-up", est(s3, "groupCBT"))
s4 <- lmer(mfq ~ group*sinceFirstScan + base_c*sinceFirstScan + (1|SDAN), data=subset(d, !is.na(base)))
slope("S4", "scan visits, all", s4, "groupCBT:sinceFirstScan")
w1 <- lmer(score ~ group*days + (1|SDAN), data=w); slope("W1", "+ BA sessions, all", w1, "groupCBT:days")
w2 <- lmer(score ~ group*days + base_c*days + (1|SDAN), data=wa); slope("W2", "+ BA sessions, all", w2, "groupCBT:days")
w3 <- lmer(score ~ group + days + base_c + (1|SDAN), data=wp)
add("W3", "adjusted follow-up group difference", "+ BA sessions, follow-up only", est(w3, "groupCBT"))
w5 <- lmer(score ~ group + days + base_c + (1|SDAN), data=subset(wp, days <= mx))
add("W5", "adjusted follow-up group difference", "+ BA sessions, follow-up within non-BA range", est(w5, "groupCBT"))

out <- do.call(rbind, R)
out$sd_pooled_baseline <- sd_pool; out$sd_total_M1 <- sd_tot
write.csv(out, "mfq_effect_sizes.csv", row.names=FALSE)
f <- out[, c("model","effect","raw","raw_lo","raw_hi","p","d","d_lo","d_hi","d_totSD")]
n <- sapply(f, is.numeric); f[n] <- lapply(f[n], signif, 3); print(f, row.names=FALSE)
