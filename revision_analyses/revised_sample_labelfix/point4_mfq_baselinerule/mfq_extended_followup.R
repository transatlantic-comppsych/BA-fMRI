# Point 4 extension: add self-report MFQ-SF from later (non-analysed) visits in BIDS sessions.tsv
# LABEL-FIX + BASELINE-RULE copy (see baseline_rule.R) (see ../CHANGES.txt): group/timing from ../clinical_table.txt
# to the scan-visit MFQ-SF, to extend follow-up beyond the last analysed scan. See ../AGENTS_biowulf.md
# Input: sessions_mfq_days.csv (from later_visits_inventory.py: day offsets only, no dates) + ../outpatient_deidentified.csv.
# Later visit = not an analysed scan session, MFQ dated > 14 days after the subject's last analysed scan
# (avoids duplicating scan-visit MFQs). Baseline = scan-visit MFQ at first scan (as in all other Point 4 analyses).
# Models fitted within follow-up windows (<= 365 d, <= 548 d, all), since linear time over ~2 years is a strong assumption.
# d = estimate / pooled within-group SD of baseline MFQ-SF (6.34).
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
d <- data.frame(SDAN=d$SDAN, group=d$group, days=d$sinceFirstScan, mfq=d$s_mfq_tot_to_use, source="scan")
d <- d[!is.na(d$mfq), ]
s <- read.csv("sessions_mfq_days.csv")
lat <- subset(s, !(analysed_scan %in% c(TRUE,"True")) & mfq_day > last_analysed_day + 14 & mfq_day > 0)
lat <- data.frame(SDAN=lat$Subj, group=relevel(factor(lat$group), ref="notCBT"), days=lat$mfq_day, mfq=lat$s_mfq_tot, source="later")
a <- rbind(d, lat)
b <- a[a$source=="scan" & a$days==0, ]
source(file.path(.rev_script_dir, "baseline_rule.R")); b <- add_base(b, "mfq", src=a)
sdg <- tapply(b$mfq, b$group, sd); ng <- table(b$group); sd0 <- sqrt(sum((ng-1)*sdg^2)/(sum(ng)-2))
a$base <- b$mfq[match(a$SDAN, b$SDAN)]; a$base_c <- a$base - mean(b$mfq)
cat(sprintf("pooled baseline SD %.2f; later rows added: %d (BA %d, non-BA %d)\n", sd0, nrow(lat), sum(lat$group=="CBT"), sum(lat$group=="notCBT")))
est <- function(m, term, scale=1) { co <- summary(m)$coefficients; ci <- confint(m, parm=term, method="Wald")
  c(est=co[term,1]*scale, lo=ci[1,1]*scale, hi=ci[1,2]*scale, p=co[term,5]) }
R <- list(); E <- list()
for (win in c(365, 548, Inf)) {
  w <- subset(a, days <= win & !is.na(base)); p <- subset(w, days > 0)
  wl <- ifelse(is.finite(win), paste0("<= ", win, " d"), "all")
  fu <- table(p$group, pmin(table(p$SDAN)[as.character(p$SDAN)], 4))
  cat("\n==========", wl, ": obs", nrow(w), "(post-baseline", nrow(p), ") subjects", length(unique(w$SDAN)),
      " with follow-up", length(unique(p$SDAN)), "\nfollow-ups per subject (rows = obs, cols = 1,2,3,4+):\n"); print(fu)
  print(tapply(p$days, p$group, quantile, c(0,.5,1)))
  # E1 manuscript-type: all obs incl. baseline, group x time
  m1 <- lmer(mfq ~ group*days + (1|SDAN), data=w)
  # E1r: + random slope (now possible: both groups have repeated follow-ups)
  m1r <- lmer(mfq ~ group*days + (1 + days|SDAN), data=transform(w, days=days/30))
  # E2 reviewer ANCOVA: post ~ group + days + base_c
  m2 <- lmer(mfq ~ group + days + base_c + (1|SDAN), data=p)
  # E3 collaborator: post ~ base_c*t + group*t, t = days - 91; EMM contrasts
  p$t <- p$days - 91
  m3 <- lmer(mfq ~ base_c*t + group*t + (1|SDAN), data=p)
  add <- function(model, eff, e) R[[length(R)+1]] <<- data.frame(window=wl, model, effect=eff, n_obs=nobs(get(model)),
       n_subj=ngrps(get(model))[1], est=e["est"], lo=e["lo"], hi=e["hi"], p=e["p"], d=e["est"]/sd0, d_lo=e["lo"]/sd0, d_hi=e["hi"]/sd0, row.names=NULL)
  add("m1", "group x time, per month (30 d)", est(m1, "groupCBT:days", 30))
  add("m1", "group x time, over 91 d", est(m1, "groupCBT:days", 91))
  add("m1", "baseline group difference (day 0)", est(m1, "groupCBT"))
  add("m1r", "group x time, per month (random slopes)", est(m1r, "groupCBT:days"))
  add("m2", "baseline-adjusted follow-up difference", est(m2, "groupCBT"))
  add("m3", "group x time among follow-ups, per month", est(m3, "t:groupCBT", 30))
  at <- c(91, 180, 270, 365, 548); at <- at[at <= min(win, max(p$days))]
  e <- emmeans(m3, ~ group | t, at=list(t=at-91, base_c=0))
  ct <- as.data.frame(summary(contrast(e, list(BA_minus_nonBA=c(-1,1))), infer=TRUE))
  em <- as.data.frame(e)
  E[[length(E)+1]] <- data.frame(window=wl, day=ct$t+91, nonBA_emm=em$emmean[em$group=="notCBT"], BA_emm=em$emmean[em$group=="CBT"],
       diff=ct$estimate, lo=ct$lower.CL, hi=ct$upper.CL, p=ct$p.value, d=ct$estimate/sd0, d_lo=ct$lower.CL/sd0, d_hi=ct$upper.CL/sd0)
}
R <- do.call(rbind, R); E <- do.call(rbind, E)
f <- R; n <- sapply(f, is.numeric); f[n] <- lapply(f[n], signif, 3); cat("\n"); print(f, row.names=FALSE)
f <- E; n <- sapply(f, is.numeric); f[n] <- lapply(f[n], signif, 3); cat("\nCollaborator model EMMs (mean baseline) and BA - non-BA:\n"); print(f, row.names=FALSE)
write.csv(R, "mfq_extended_followup.csv", row.names=FALSE)
write.csv(E, "mfq_extended_followup_emm.csv", row.names=FALSE)
