# Interval from the end of BA therapy to the 12-month follow-up KSADS and CGAS, per BA participant
# Biowulf agent instructions: https://hpc.nih.gov/AGENTS.md
# Input: de-identified clinical database (day offsets only). Output: followup_intervals/ba_end_to_12month_intervals.csv
# (one row per BA participant, intervals in days, no dates); prints a summary only.
# End of therapy = last outpatient treatment session (o1..o#); if a participant has no session records, the day of their
# treatment-phase KSADS. 12-month KSADS = "12 month FU" record closest to 365 d after the baseline KSADS.
# 12-month CGAS = CGAS record closest to that KSADS, within 60 d.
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
D <- REV_DIR
D <- REV_DIR
dt <- read.table(file.path(D,"revised_sample_labelfix/3dlme_rerun/datatable_consummatory.txt"), header=TRUE); dt$S <- gsub("\\D","",dt$Subj)
grp <- tapply(as.character(dt$group), dt$S, `[`, 1); ba <- sort(names(grp)[grp=="CBT"])
C <- read.csv(paste0(CLINICAL_DIR, "/MASTER_DATABASE_CLINICAL_deidentified.csv"), stringsAsFactors=FALSE)
C$S <- sub("\\.0$","",as.character(C$SDAN)); C <- C[C$S %in% ba,]
uniq <- function(df, day) df[!is.na(df[[day]]) & !duplicated(df[,c("S",day)]),]
K <- uniq(C,"c_ksadsdx_day"); K <- K[order(K$c_ksadsdx_day),]; rec <- function(v) K[K$c_ksadsdx_visit_type==v,]
ov <- C[grepl("^o[0-9]+[a-z]?$", C$Clinical_Visit_Type), c("S","Clinical_Visit_day","Clinical_Visit_Type")]
ov <- ov[!duplicated(ov[,c("S","Clinical_Visit_day")]),]; ov$num <- as.integer(sub("^o([0-9]+).*","\\1",ov$Clinical_Visit_Type))
sess <- ov[ov$num>=1,]; tend <- tapply(sess$Clinical_Visit_day, sess$S, max); nses <- tapply(sess$num, sess$S, function(x) length(unique(x)))
ktx <- rec("Outpatient Treatment"); ktx <- ktx[!duplicated(ktx$S, fromLast=TRUE),]
k0r <- rec("baseline"); k0r <- k0r[!duplicated(k0r$S, fromLast=TRUE),]; k0day <- setNames(k0r$c_ksadsdx_day, k0r$S)
k12 <- rec("12 month FU"); k12$dd <- abs(k12$c_ksadsdx_day - k0day[k12$S] - 365); k12 <- k12[order(k12$S, k12$dd),]; k12 <- k12[!duplicated(k12$S),]
ga <- uniq(C,"c_cgas_day"); ga <- ga[!is.na(ga$c_cgas_score),]
out <- do.call(rbind, lapply(ba, function(s){
  te <- if (s %in% names(tend)) tend[[s]] else if (s %in% ktx$S) ktx$c_ksadsdx_day[ktx$S==s] else NA
  src <- if (s %in% names(tend)) "last session" else if (s %in% ktx$S) "treatment-phase KSADS" else "none"
  kd <- if (s %in% k12$S) k12$c_ksadsdx_day[k12$S==s] else NA
  g <- ga[ga$S==s,]; cd <- NA
  if (!is.na(kd) && nrow(g)) { i <- which.min(abs(g$c_cgas_day-kd)); if (abs(g$c_cgas_day[i]-kd) <= 60) cd <- g$c_cgas_day[i] }
  data.frame(SDAN=s, sessions=if (s %in% names(nses)) nses[[s]] else 0, end_of_therapy=src,
             ksads12_days_after_end=kd-te, cgas12_days_after_end=cd-te, cgas12_minus_ksads12_days=cd-kd)
}))
dir.create("followup_intervals", showWarnings=FALSE)
write.csv(out, "followup_intervals/ba_end_to_12month_intervals.csv", row.names=FALSE)
x <- out$ksads12_days_after_end
cat("BA participants:", nrow(out), "| with 12-month KSADS:", sum(!is.na(x)), "| of these, before end of therapy:", sum(x <= 0, na.rm=TRUE), "\n")
cat("KSADS days after end of therapy (after end only): median", median(x[x > 0], na.rm=TRUE), "range", range(x[x > 0], na.rm=TRUE), "\n")
