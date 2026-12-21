# Manuscript Figure 1 (primary model M1): plot + tab_model table, style from BA-fMRI/CBT_mfq2.R and the current manuscript figure.
# Usage: Rscript figure1_manuscript.R <datatable_anticipatory.txt> <label>
# Biowulf agent rules: revision_analyses/AGENTS_biowulf.md.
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
invisible(Sys.setlocale("LC_CTYPE", "C.UTF-8"))   # table text has an en dash and a multiplication sign; keep UTF-8 output even in a C-locale shell
suppressMessages({library(lmerTest); library(sjPlot); library(ggplot2)})
a <- commandArgs(TRUE); d <- read.table(a[1], header=TRUE); lab <- a[2]
d$group <- factor(ifelse(d$group=="CBT","BA","notBA"), levels=c("notBA","BA")); d$Subj <- factor(d$Subj)
m <- lmer(smfq ~ sinceFirstScan*group + (1|Subj), d)
p <- plot_model(m, type="pred", terms=c("sinceFirstScan","group"), colors=c("darkgreen","purple"), title="") +
  xlab("Days since first scan") + ylab("Depressive Symptoms") + xlim(0,200) + ylim(-2,26) +
  scale_color_manual(values=c("darkgreen","purple"), labels=c("Did not participate in BA","Participated in BA"), name=NULL) +
  scale_fill_manual(values=c("darkgreen","purple"), labels=c("Did not participate in BA","Participated in BA"), name=NULL) +
  theme_classic(base_size=24) + theme(axis.text=element_text(size=15, colour="grey30"), axis.text.x=element_text(angle=90), legend.position=c(0.45,0.15), legend.title=element_blank(), legend.text=element_text(size=24), legend.key.size=unit(1.1,"cm"))
ggsave(paste0("fig1_plot_", lab, ".png"), p, width=7, height=7, dpi=300)
t <- tab_model(m, dv.labels="Depressive Symptoms (MFQ)", pred.labels=c("(Intercept)","sinceFirstScan","group [BA]","sinceFirstScan × BA"),
  show.icc=FALSE, show.re.var=FALSE, show.ngroups=TRUE, file=paste0("fig1_table_", lab, ".html"))
# also write plain values for the composite
co <- summary(m)$coefficients; ci <- confint(m, method="Wald")[rownames(co),]
pz <- 2*pnorm(-abs(co[,1]/co[,2]))
r2 <- performance::r2_nakagawa(m)
out <- data.frame(term=c("(Intercept)","sinceFirstScan","group [BA]","sinceFirstScan × BA"), est=co[,1], lo=ci[,1], hi=ci[,2], p_wald_z=pz, p_satt=co[,5])
write.csv(out, paste0("fig1_table_", lab, ".csv"), row.names=FALSE)
# Figure 1 table: t-based CIs and p on residual df (n obs - 4 fixed effects), as in the published figure
rdf <- nrow(d) - nrow(co); tq <- qt(.975, rdf); f2 <- function(x) sprintf("%.2f", x)
ptd <- 2*pt(-abs(co[,1]/co[,2]), rdf)
tdf <- data.frame(term=out$term, est=f2(co[,1]), ci=paste(f2(co[,1]-tq*co[,2]), "\u2013", f2(co[,1]+tq*co[,2])),
                  p=ifelse(ptd < .001, "<0.001", sprintf("%.3f", ptd)))
write.csv(tdf, paste0("fig1_table_tdf_", lab, ".csv"), row.names=FALSE, fileEncoding="UTF-8")
cat(lab, "N", nlevels(d$Subj), "obs", nrow(d), "R2m", round(r2$R2_marginal,3), "R2c", round(r2$R2_conditional,3), "\n"); print(out, digits=3)
writeLines(c(nlevels(d$Subj), nrow(d), sprintf("%.3f / %.3f", r2$R2_marginal, r2$R2_conditional)), paste0("fig1_meta_", lab, ".txt"))
