# Clinician-rated, functional and process outcomes (Reviewer 4, point 3)
# Biowulf agent instructions: https://hpc.nih.gov/AGENTS.md
# Input: de-identified master databases (day offsets only); writes aggregate results only.
#
# Revision after code review (2026-12-18):
#  - BA treatment window = first to last outpatient treatment session (o1..o#), not first/last CGI
#  - CDRS-R total = sum of items 1-17 (item 18 mood lability excluded), all 17 required
#  - CGI-I = 8-point Pediatric CGI-I (1 completely recovered ... 5 unchanged ... 8 much worse; 0 = not done)
#  - treatment-phase KSADS labelled by timing, with week >= 13 sensitivity
#  - CGI-S LMM: explicit singular-fit check, Satterthwaite t-based CI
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
suppressPackageStartupMessages({library(lmerTest)})
D   <- REV_DIR
OUT <- file.path(D, "clinical_outcomes")
dt  <- read.table(file.path(D,"revised_sample_labelfix/3dlme_rerun/datatable_consummatory.txt"), header=TRUE)
dt$S <- gsub("\\D","",dt$Subj)
grp <- tapply(as.character(dt$group), dt$S, `[`, 1)
C <- read.csv(paste0(CLINICAL_DIR, "/MASTER_DATABASE_CLINICAL_deidentified.csv"), stringsAsFactors=FALSE)
C$S <- sub("\\.0$","",as.character(C$SDAN)); C <- C[C$S %in% names(grp),]; C$g <- grp[C$S]
ba <- names(grp)[grp=="CBT"]
uniq <- function(df, day) df[!is.na(df[[day]]) & !duplicated(df[,c("S",day)]),]
res <- list(); add <- function(...) res[[length(res)+1]] <<- data.frame(..., stringsAsFactors=FALSE)
ci_prop <- function(x,n){b<-binom.test(x,n)$conf.int; sprintf("%d/%d (%.0f%%, 95%% CI %.0f-%.0f%%)",x,n,100*x/n,100*b[1],100*b[2])}
pct <- function(x,n) sprintf("%d/%d (%.0f%%)", x, n, 100*x/n)
sink(file.path(OUT,"clinical_outcomes.log"))

# ---- KSADS records (one per participant x assessment day)
K <- uniq(C,"c_ksadsdx_day"); K <- K[order(K$c_ksadsdx_day),]
rec <- function(v) K[K$c_ksadsdx_visit_type==v,]

# ---- BA treatment window from outpatient session visits (o1, o2, ...; o0 = pre-treatment visit)
ov <- C[C$S %in% ba & grepl("^o[0-9]+[a-z]?$", C$Clinical_Visit_Type), c("S","Clinical_Visit_day","Clinical_Visit_Type")]
ov <- ov[!duplicated(ov[,c("S","Clinical_Visit_day")]),]
ov$num <- as.integer(sub("^o([0-9]+).*","\\1",ov$Clinical_Visit_Type))
sess <- ov[ov$num >= 1,]
tstart <- tapply(sess$Clinical_Visit_day, sess$S, min); tend <- tapply(sess$Clinical_Visit_day, sess$S, max)
ktx <- rec("Outpatient Treatment"); ktx <- ktx[!duplicated(ktx$S, fromLast=TRUE),]
tend_fb <- tend; miss <- setdiff(ktx$S[ktx$S %in% ba], names(tend))
tend_fb[miss] <- ktx$c_ksadsdx_day[match(miss, ktx$S)]
cat("BA participants:",length(ba),"| with session records:",length(tstart),"| end-of-treatment fallback from treatment-phase KSADS:",length(miss),"\n")
cat("Treatment duration (days, first-last session): median",median(tend-tstart),"range",range(tend-tstart),"\n")
nsess <- tapply(sess$num, sess$S, function(x) length(unique(x)))
add(analysis="Process (BA)", measure="Treatment sessions attended (distinct o1+ visits)", n=length(nsess), estimate=sprintf("mean %.1f (SD %.1f), median %.0f, range %d-%d", mean(nsess), sd(nsess), median(nsess), min(nsess), max(nsess)), p=NA)
add(analysis="Process (BA)", measure="Treatment duration, first to last session (days)", n=length(tstart), estimate=sprintf("median %.0f (range %d-%d)", median(tend-tstart), min(tend-tstart), max(tend-tstart)), p=NA)

# ===== 1. KSADS detailed dx: BA baseline vs treatment-phase assessment
k0r <- rec("baseline"); k0r <- k0r[!duplicated(k0r$S, fromLast=TRUE),]
k0 <- setNames(k0r$c_ksadsdx_dx_detailed, k0r$S); k0day <- setNames(k0r$c_ksadsdx_day, k0r$S)
kt <- ktx[ktx$S %in% ba & ktx$S %in% names(k0),]
cat("\n== Treatment-phase KSADS timing: treatment week\n"); print(table(kt$c_ksadsdx_treatment_week_no, useNA="ifany"))
dlast <- kt$c_ksadsdx_day - tend_fb[kt$S]
cat("days from last session: median",median(dlast,na.rm=TRUE),"range",range(dlast,na.rm=TRUE),"\n")
ksads_pair <- function(sub, label){
  f0 <- k0[sub$S]=="Full_MDD"; f1 <- sub$c_ksadsdx_dx_detailed=="Full_MDD"
  b_ <- sum(f0 & !f1); c_ <- sum(!f0 & f1); p <- if (b_+c_>0) binom.test(b_, b_+c_)$p.value else NA
  cat("\n--",label,"(n =",nrow(sub),")\n"); print(table(baseline=k0[sub$S], treatment=sub$c_ksadsdx_dx_detailed))
  n <- nrow(sub)
  add(analysis="KSADS (BA)", measure=paste0(label,": full MDD baseline -> treatment-phase"), n=n, estimate=sprintf("%s -> %s", pct(sum(f0),n), pct(sum(f1),n)), p=p)
  add(analysis="KSADS (BA)", measure=paste0(label,": sub-threshold (Sub_remit) at treatment-phase"), n=n, estimate=ci_prop(sum(sub$c_ksadsdx_dx_detailed=="Sub_remit"),n), p=NA)
  add(analysis="KSADS (BA)", measure=paste0(label,": remitted (Remit_MDD) at treatment-phase"), n=n, estimate=ci_prop(sum(sub$c_ksadsdx_dx_detailed=="Remit_MDD"),n), p=NA)
}
ksads_pair(kt, "All treatment-phase assessments")
ksads_pair(kt[!is.na(kt$c_ksadsdx_treatment_week_no) & kt$c_ksadsdx_treatment_week_no >= 13,], "Week >= 13 only")

# ===== 2. CGI-S (BA)
cg <- uniq(C,"c_cgi_day")
cs <- cg[cg$S %in% names(tstart) & cg$c_cgi_severity %in% 1:7, c("S","c_cgi_day","c_cgi_severity")]
cs$wk <- (cs$c_cgi_day - tstart[cs$S])/7
m <- lmer(c_cgi_severity ~ wk + (1+wk|S), cs)
if (isSingular(m) || length(m@optinfo$conv$lme4$messages)) { cat("random-slope model singular/non-converged -> random intercept\n"); m <- lmer(c_cgi_severity ~ wk + (1|S), cs) }
cat("\n== CGI-S model:", deparse(formula(m)), "| ratings",nrow(cs),"| participants",length(unique(cs$S)),"\n"); print(summary(m)$coefficients)
co <- summary(m)$coefficients["wk",]; tci <- co[1] + c(-1,1)*qt(.975, co["df"])*co[2]
add(analysis="CGI-S (BA)", measure="Change per week since first session (LMM, all ratings)", n=length(unique(cs$S)), estimate=sprintf("%.3f (95%% CI %.3f to %.3f); %d ratings; x13 weeks = %.2f", co[1],tci[1],tci[2],nrow(cs),13*co[1]), p=co[5])
b0 <- cs[cs$wk <= 1,]; b0 <- b0[order(b0$S,b0$c_cgi_day),]; b0 <- b0[!duplicated(b0$S),]
e1 <- cs[abs(cs$c_cgi_day - tend[cs$S]) <= 14,]; e1 <- e1[order(e1$S,-e1$c_cgi_day),]; e1 <- e1[!duplicated(e1$S),]
pr <- merge(b0, e1, by="S", suffixes=c(".0",".1")); pr <- pr[pr$c_cgi_day.1 > pr$c_cgi_day.0,]
x0 <- pr$c_cgi_severity.0; x1 <- pr$c_cgi_severity.1; tt <- t.test(x1,x0,paired=TRUE)
add(analysis="CGI-S (BA)", measure="Start of treatment (<= week 1) vs end (within 14 d of last session)", n=nrow(pr), estimate=sprintf("%.2f (SD %.2f) -> %.2f (SD %.2f); diff %.2f (95%% CI %.2f to %.2f); d = %.2f (baseline SD)", mean(x0),sd(x0),mean(x1),sd(x1),mean(x1-x0),tt$conf.int[1],tt$conf.int[2],mean(x1-x0)/sd(x0)), p=tt$p.value)
add(analysis="CGI-S (BA)", measure="Moderately ill or worse (>= 4): start -> end", n=nrow(pr), estimate=sprintf("%d -> %d", sum(x0>=4), sum(x1>=4)), p=NA)

# ===== 3. Pediatric CGI-I, 8-point (BA): last valid rating
ci_ <- cg[cg$S %in% ba & cg$c_cgi_global %in% 1:8,]; ci_ <- ci_[order(ci_$S,ci_$c_cgi_day),]; li <- ci_[!duplicated(ci_$S,fromLast=TRUE),]
dli <- li$c_cgi_day - tend[li$S]
cat("\n== Pediatric CGI-I last rating (1=completely recovered ... 5=unchanged ... 8=much worse):\n"); print(table(factor(li$c_cgi_global, levels=1:8)))
cat("days from last session: within 14 d:", sum(abs(dli)<=14, na.rm=TRUE), "of", nrow(li), "\n")
n <- nrow(li)
add(analysis="Pediatric CGI-I (BA)", measure="Completely recovered or much improved (1-2) at last rating", n=n, estimate=ci_prop(sum(li$c_cgi_global<=2),n), p=NA)
add(analysis="Pediatric CGI-I (BA)", measure="Improved or better (1-3) at last rating", n=n, estimate=ci_prop(sum(li$c_cgi_global<=3),n), p=NA)
add(analysis="Pediatric CGI-I (BA)", measure="Slightly improved (4) / unchanged (5) / worse (6-8) at last rating", n=n, estimate=sprintf("%d / %d / %d", sum(li$c_cgi_global==4), sum(li$c_cgi_global==5), sum(li$c_cgi_global>=6)), p=NA)

# ===== 4. CDRS-R, items 1-17 (BA)
cd <- uniq(C,"c_cdrs_day"); it17 <- grep("^c_cdrs_([1-9]|1[0-7])_", names(C), value=TRUE)
stopifnot(length(it17)==17)
cd$tot17 <- ifelse(rowSums(is.na(cd[,it17]))==0, rowSums(cd[,it17]), NA)
cd <- cd[cd$S %in% ba & !is.na(cd$tot17), c("S","c_cdrs_day","tot17")]
cdrs_report <- function(pp, label){
  y0 <- pp$y0; y1 <- pp$y1; tt <- t.test(y1,y0,paired=TRUE); n <- nrow(pp)
  add(analysis="CDRS-R 17-item (BA)", measure=paste0(label,": pre vs post"), n=n, estimate=sprintf("%.1f (SD %.1f) -> %.1f (SD %.1f); diff %.1f (95%% CI %.1f to %.1f); d = %.2f (baseline SD)", mean(y0),sd(y0),mean(y1),sd(y1),mean(y1-y0),tt$conf.int[1],tt$conf.int[2],mean(y1-y0)/sd(y0)), p=tt$p.value)
  add(analysis="CDRS-R 17-item (BA)", measure=paste0(label,": response (>= 50% reduction in score - 17)"), n=n, estimate=ci_prop(sum((y0-y1)/(y0-17) >= .5),n), p=NA)
  add(analysis="CDRS-R 17-item (BA)", measure=paste0(label,": remission (<= 28) pre -> post"), n=n, estimate=sprintf("%d -> %d", sum(y0<=28), sum(y1<=28)), p=NA)
  add(analysis="CDRS-R 17-item (BA)", measure=paste0(label,": pre-treatment >= 40"), n=n, estimate=sprintf("%d/%d", sum(y0>=40), n), p=NA)
}
w <- cd[cd$S %in% names(tstart),]; w$rs <- w$c_cdrs_day - tstart[w$S]; w$re <- w$c_cdrs_day - tend[w$S]
pre <- w[w$rs >= -60 & w$rs <= 14,]; pre <- pre[order(pre$S,abs(pre$rs)),]; pre <- pre[!duplicated(pre$S),]
post <- w[w$re >= -28 & w$re <= 60,]; post <- post[order(post$S,abs(post$re)),]; post <- post[!duplicated(post$S),]
pp <- merge(pre, post, by="S", suffixes=c(".0",".1")); pp <- pp[pp$c_cdrs_day.1 > pp$c_cdrs_day.0,]
cat("\n== CDRS-R (17 items): pre in window",nrow(pre),"| post in window",nrow(post),"| paired",nrow(pp),"\n")
cdrs_report(data.frame(y0=pp$tot17.0, y1=pp$tot17.1), "Session-anchored windows")
fl <- cd[order(cd$S,cd$c_cdrs_day),]; two <- names(which(table(fl$S)>=2))
f0 <- fl[fl$S %in% two & !duplicated(fl$S),]; f1 <- fl[fl$S %in% two & !duplicated(fl$S,fromLast=TRUE),]
cat("CDRS-R first vs last record: participants with >= 2 records:",length(two),"\n")
cdrs_report(data.frame(y0=f0$tot17, y1=f1$tot17[match(f0$S,f1$S)]), "First vs last record")

# ===== 5. Process measures (BA)
sr <- uniq(C,"s_srsors_day"); sr <- sr[sr$S %in% ba,]
it <- c("s_srsors_relationship","s_srsors_goals_topics","s_srsors_approach","s_srsors_overall")
sr <- sr[complete.cases(sr[,it]),]; sr$tot <- rowSums(sr[,it])
cat("\n== SRS item ranges:\n"); print(sapply(sr[,it], range))
pm <- tapply(sr$tot, sr$S, mean)
add(analysis="Process (BA)", measure="Session Rating Scale total (4 items rated 1-10; range 4-40): participant means", n=length(pm), estimate=sprintf("%d of %d participants, %d sessions; median %.1f (IQR %.1f-%.1f); %.0f%% of sessions below 36", length(pm), length(ba), nrow(sr), median(pm), quantile(pm,.25), quantile(pm,.75), 100*mean(sr$tot<36)), p=NA)
hw <- uniq(C,"s_baexpout_day"); hw <- hw[hw$S %in% ba,]; nh <- table(factor(hw$S, levels=ba))
add(analysis="Process (BA)", measure="BA activity expectation/outcome forms per participant", n=length(ba), estimate=sprintf("median %.1f (range %d-%d); %d of %d participants with >= 1 form; %d forms", median(nh), min(nh), max(nh), sum(nh>0), length(ba), nrow(hw)), p=NA)
sink()

r <- do.call(rbind, res); r$p <- ifelse(is.na(r$p), "", ifelse(r$p < .001, "< .001", sub("^0","",sprintf("%.3f", r$p))))
write.csv(r, file.path(OUT,"clinical_outcomes_summary.csv"), row.names=FALSE)
