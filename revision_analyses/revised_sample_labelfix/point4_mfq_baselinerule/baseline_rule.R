# Author decision 2026-12-17: participants without an included baseline (day-0) scan get their
# pre-treatment baseline MFQ. bday = day of that MFQ on the days-since-first-scan scale.
#   23810 (BA) = 13: 2-week MFQ at BA intake (o0), day 28   [day 0 = excluded v4o1 scan]
#   24065 (BA) = 16: v1 baseline visit, day 0                [v1 scan failed QC]
#   23544 (non-BA) = 20: v1 baseline visit, day 0            [v1 scan lacks physio]
# 22892 has no baseline value -> stays excluded from baseline-adjusted models.
BR <- data.frame(SDAN=c(23810, 24065, 23544), val=c(13, 16, 20), bday=c(28, 0, 0))
add_base <- function(b, valcol, daycol=NULL, src) {   # src: data with SDAN and group
  n <- BR[!(BR$SDAN %in% b$SDAN) & BR$SDAN %in% src$SDAN, ]
  if (!nrow(n)) return(b)
  x <- b[rep(1, nrow(n)), ]; x[] <- NA; x$SDAN <- n$SDAN; x[[valcol]] <- n$val
  if (!is.null(daycol)) x[[daycol]] <- n$bday
  if ("group" %in% names(b)) x$group <- src$group[match(n$SDAN, src$SDAN)]
  message("baseline rule added: ", paste(n$SDAN, n$val, sep="=", collapse=", "))
  rbind(b, x)
}
