# Reviewer 4 #3 (MCID): individual-level reliable change on the MFQ-SF (SMFQ-13), baseline -> last scan-visit follow-up.
# LABEL-FIX + BASELINE-RULE copy (see baseline_rule.R) (see ../CHANGES.txt): group/timing from ../clinical_table.txt
# Thresholds from Liu & Adrian 2019 (JAACAP, doi:10.1016/j.jaac.2019.02.011): RCI 6.45 -> use 7 points (child report, conservative value recommended by Liu & Adrian; primary here).
# Clinically significant change (Jacobson-Truax style): reliable improvement AND follow-up below SMFQ cut-off 12.
# Group-level benchmarks (no published SMFQ MCID): ~2-2.5 points (5-point MFQ-33 convention scaled) and 0.5 SD.
# Same data as mfq_sensitivity.R. See ../AGENTS_biowulf.md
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
d <- read.csv("../outpatient_deidentified.csv")
g <- read.table("../clinical_table.txt", header=TRUE)[,1:4]
d$group <- relevel(factor(g$group[match(paste(d$SDAN,d$sinceFirstScan), paste(g$Subj,g$sinceFirstScan))]), ref="notCBT")
d$mfq <- d$s_mfq_tot_to_use
b <- d[d$sinceFirstScan==0, ]
source(file.path(.rev_script_dir, "baseline_rule.R")); b <- add_base(b, "mfq", src=d)
p <- subset(d, sinceFirstScan > 0 & SDAN %in% b$SDAN)
last <- p[order(p$SDAN, -p$sinceFirstScan), ]; last <- last[!duplicated(last$SDAN), ]
last$base <- b$mfq[match(last$SDAN, b$SDAN)]; last$chg <- last$mfq - last$base
last$BA <- last$group == "CBT"
cat("subjects:", nrow(last), " BA:", sum(last$BA), "\n")
cat("baseline MFQ-SF >= 7 (able to improve by 7): BA", sum(last$base[last$BA] >= 7), "/", sum(last$BA),
    " non-BA", sum(last$base[!last$BA] >= 7), "/", sum(!last$BA), "\n")
cat("days to last follow-up, median: BA", median(last$sinceFirstScan[last$BA]), " non-BA", median(last$sinceFirstScan[!last$BA]), "\n")
outc <- list(
  "Reliable improvement (>= 7 points; primary)" = last$chg <= -7,
  "Clinically significant change (>= 7 points and follow-up < 12)" = last$chg <= -7 & last$mfq < 12,
  "Reliable deterioration (>= 7 points worse)" = last$chg >= 7,
  "Reliable improvement (>= 6 points; Liu & Adrian minimum)" = last$chg <= -6,
  "Improved >= 3 points (about 0.5 SD)" = last$chg <= -3)
R <- do.call(rbind, lapply(names(outc), function(n) { y <- outc[[n]]
  ft <- fisher.test(table(factor(last$BA, c(TRUE, FALSE)), factor(y, c(TRUE, FALSE))))
  lg <- tryCatch(summary(glm(y ~ BA + base + sinceFirstScan, family=binomial, data=last))$coefficients["BATRUE", c(1,4)], error=function(e) c(NA, NA))
  data.frame(outcome=n, BA_k=sum(y[last$BA]), BA_n=sum(last$BA), BA_pct=round(100*mean(y[last$BA]),1),
             nonBA_k=sum(y[!last$BA]), nonBA_n=sum(!last$BA), nonBA_pct=round(100*mean(y[!last$BA]),1),
             fisher_OR=unname(ft$estimate), fisher_lo=ft$conf.int[1], fisher_hi=ft$conf.int[2], fisher_p=ft$p.value,
             adj_logOR=lg[1], adj_OR=exp(lg[1]), adj_p=lg[2]) }))
cat("\nmean change (last - baseline): BA", round(mean(last$chg[last$BA]),2), " non-BA", round(mean(last$chg[!last$BA]),2), "\n")
write.csv(R, "mfq_reliable_change.csv", row.names=FALSE)
f <- R; n <- sapply(f, is.numeric); f[n] <- lapply(f[n], signif, 3); print(f, row.names=FALSE)
