# Figure 1 (MFQ-SF over time, BA vs non-BA) regenerated in the style of BA-fMRI/CBT_mfq2.R (sjPlot predicted lines,
# darkgreen/purple, theme_classic(16), xlim 0-200, ylim -2..26; tab_model tables). See ../../AGENTS_biowulf.md
# Change from CBT_mfq2.R: baseline MFQ is taken explicitly from the day-0 visit instead of "first row" (smfq[1]), and the
# manual replacements are kept as named overrides:
# RULE (author decision 2026-12-17): participants without an included baseline scan get their pre-treatment baseline MFQ.
#   23810 = 13 (2-week MFQ at BA intake o0, 16 d before first treatment visit; CBT_mfq2.R used 15, source not found)
#   23544 = 20 (non-BA; MFQ at v1 baseline visit, same day as excluded scan; no physio)
#   24065 = 16 (MFQ at v1 baseline visit, 2 d before BA intake; v1 scan failed fMRIPrep QC)  [label-fix sample only; original used o4 = 14 at "day 0"]
#   22892 dropped (no baseline MFQ)
# Usage: Rscript figure1_mfq.R <datatable_anticipatory.txt> <label> [override_23810]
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
suppressMessages({library(dplyr); library(ggplot2); library(sjPlot); library(lmerTest)})
a <- commandArgs(TRUE); f <- a[1]; lab <- a[2]; o23810 <- if (length(a) > 2) as.numeric(a[3]) else 13
s <- read.table(f, header = TRUE)[, 1:4]
over <- c("23810" = o23810, "23544" = 20)
if (any(s$Subj == 24065 & s$sinceFirstScan > 0) && !any(s$Subj == 24065 & s$sinceFirstScan == 0)) over["24065"] <- 16
s <- subset(s, Subj != 22892)
over <- over[names(over) %in% as.character(s$Subj)]          # public data: overrides only for participants in the sample
b0 <- s %>% filter(sinceFirstScan == 0) %>% select(Subj, base = smfq)
miss <- setdiff(unique(s$Subj), b0$Subj)
stopifnot(setequal(miss, as.numeric(names(over))))            # every participant without a day-0 visit has an override
base <- rbind(b0, data.frame(Subj = as.numeric(names(over)), base = unname(over)))
cat(lab, ": participants", length(unique(s$Subj)), " visits", nrow(s), " overrides:", paste(names(over), over, sep = "=", collapse = ", "), "\n")
mb <- mean(base$base)
df <- s %>% left_join(base, by = "Subj") %>% mutate(firstMFQMinusMeanFirstMFQ = base - mb, Subj = factor(Subj))
df$group[df$group == "notCBT"] <- "aCBT"                       # as in CBT_mfq2.R: non-BA as reference level
df$group <- factor(df$group, levels = c("aCBT", "CBT"))      # explicit: alphabetical order of "aCBT"/"CBT" depends on locale
# manuscript model 1 uses all 153 visits incl. 22892 (as in CBT_mfq2.R lme1)
s1 <- read.table(f, header = TRUE)[, 1:4]; s1$group[s1$group == "notCBT"] <- "aCBT"; s1$group <- factor(s1$group, levels = c("aCBT", "CBT"))
lme1 <- lmer(smfq ~ sinceFirstScan * group + (1 | Subj), data = s1)
lme2 <- lmer(smfq ~ sinceFirstScan * group + firstMFQMinusMeanFirstMFQ + (1 | Subj), data = df)
sty <- function(p) p + xlab("Days since first scan") + ylab("Depressive Symptoms") + xlim(c(0, 200)) + ylim(c(-2, 26)) +
  theme_classic(base_size = 16) + theme(axis.text.x = element_text(angle = 90))
p1 <- sty(plot_model(lme1, type = "pred", terms = c("sinceFirstScan", "group"), colors = c("darkgreen", "purple"), title = ""))
p2 <- sty(plot_model(lme2, type = "pred", terms = c("sinceFirstScan", "group"), colors = c("darkgreen", "purple"), title = ""))
ggsave(paste0("mfq_sincefirstscan_", lab, ".png"), p1, width = 7, height = 7, dpi = 300)
ggsave(paste0("mfq_sincefirstscan_ancova_replace_baseline_mfq_", lab, ".png"), p2, width = 7, height = 7, dpi = 300)
tab_model(lme1, dv.labels = c("Depressive Symptoms"), file = paste0("table_lme1_", lab, ".html"))
tab_model(lme2, dv.labels = c("Depressive Symptoms"), file = paste0("table_lme2_", lab, ".html"))
co <- function(m, mod) { x <- summary(m)$coefficients; ci <- confint(m, method = "Wald")[rownames(x), ]
  data.frame(sample = lab, model = mod, term = rownames(x), est = x[, 1], lo = ci[, 1], hi = ci[, 2], df = x[, "df"], p = x[, 5],
             n_obs = nobs(m), n_subj = ngrps(m), row.names = NULL) }
out <- rbind(co(lme1, "lme1"), co(lme2, "lme2"))
write.csv(out, paste0("figure1_models_", lab, ".csv"), row.names = FALSE)
print(format(out[, c("model", "term", "est", "lo", "hi", "p", "n_obs", "n_subj")], digits = 4), row.names = FALSE)
