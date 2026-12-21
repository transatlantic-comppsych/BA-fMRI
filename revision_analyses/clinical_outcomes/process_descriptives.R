# Descriptives for the treatment process table (BA group); aggregate output only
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
dt <- read.table(file.path(D,"revised_sample_labelfix/3dlme_rerun/datatable_consummatory.txt"), header=TRUE); dt$S <- gsub("\\D","",dt$Subj)
grp <- tapply(as.character(dt$group), dt$S, `[`, 1); ba <- names(grp)[grp=="CBT"]
C <- read.csv(paste0(CLINICAL_DIR, "/MASTER_DATABASE_CLINICAL_deidentified.csv"), stringsAsFactors=FALSE)
C$S <- sub("\\.0$","",as.character(C$SDAN)); C <- C[C$S %in% ba,]
uniq <- function(df, day) df[!is.na(df[[day]]) & !duplicated(df[,c("S",day)]),]
ov <- C[grepl("^o[0-9]+[a-z]?$", C$Clinical_Visit_Type),]; ov <- ov[!duplicated(ov[,c("S","Clinical_Visit_day")]),]
ov$num <- as.integer(sub("^o([0-9]+).*","\\1",ov$Clinical_Visit_Type)); ov <- ov[ov$num>=1,]
sess <- tapply(ov$num, ov$S, function(x) length(unique(x)))
sr <- uniq(C,"s_srsors_day"); it <- c("s_srsors_relationship","s_srsors_goals_topics","s_srsors_approach","s_srsors_overall")
sr <- sr[complete.cases(sr[,it]),]; srs <- tapply(rowSums(sr[,it]), sr$S, mean)
hw <- uniq(C,"s_baexpout_day"); forms <- as.numeric(table(factor(hw$S, levels=ba)))
d <- function(x, lab) cat(sprintf("%s | n=%d | M=%.1f SD=%.1f | Mdn=%.1f IQR=%.1f-%.1f | range %.1f-%.1f\n", lab, length(x), mean(x), sd(x), median(x), quantile(x,.25), quantile(x,.75), min(x), max(x)))
sink("process_descriptives.log"); d(sess,"sessions"); d(srs,"SRS participant means"); d(forms,"activity forms"); cat("SRS sessions:",nrow(sr)," % <36:",round(100*mean(rowSums(sr[,it])<36)),"\n"); sink()
