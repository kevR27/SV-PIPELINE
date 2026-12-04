# Results-only figures. One row per master SV–gene pair; never a model count.
input <- snakemake@input[["results"]]
mode <- snakemake@params[["mode"]]
top <- as.integer(snakemake@params[["top_n"]])
stopifnot(length(top) == 1L, !is.na(top), top >= 1L)
dt <- read.delim(gzfile(input), colClasses="character", check.names=FALSE,
                 na.strings=c("", ".", "NA", "N/A"), quote="\"", comment.char="")
stopifnot(all(c("SOURCE", "SV_ID", "GENE", "SV_RANK_CATEGORY", "SV_RANK") %in% names(dt)))
dt <- dt[!is.na(dt$SOURCE) & dt$SOURCE == "SV", , drop=FALSE]
dt <- dt[, !startsWith(names(dt), "GENOMISER_"), drop=FALSE]
dt <- unique(dt)
if (anyDuplicated(dt[, c("SV_ID", "GENE")])) stop("Conflicting SV–gene rows")
dt <- dt[!is.na(dt$GENE), , drop=FALSE]
dt <- dt[order(match(dt$SV_RANK_CATEGORY, c("ACMG_CLASSIFIED_CNV", "OTHER_SV")),
               as.numeric(dt$SV_RANK), dt$SV_ID, dt$GENE), , drop=FALSE]
selected <- do.call(rbind, lapply(split(dt, dt$SV_RANK_CATEGORY), head, n=top))
if (is.null(selected)) selected <- dt
field <- function(x, col) if (col %in% names(x)) x[[col]] else rep(NA_character_, nrow(x))
unknown <- function(x) ifelse(is.na(x), "Unavailable", x)
label <- paste(selected$GENE, selected$SV_ID, paste0(selected$SV_RANK_CATEGORY, ":", selected$SV_RANK), sep=" | ")
draw <- function() {
  if (nrow(dt) == 0) {
    plot.new(); text(.5, .5, "No SV–gene associations"); return()
  }
  if (mode == "population") {
    effect <- unknown(field(dt, "SV_GENE_RELATIONSHIP"))
    af <- suppressWarnings(as.numeric(field(dt, "POPULATION_AF")))
    af_group <- ifelse(is.na(af) | af < 0 | af > 1, "Unknown", ifelse(af > .01, ">1%", ifelse(af == 0, "AF=0", "0–1%")))
    af_status <- field(dt, "AF_STATUS")
    af_group[!is.na(af_status) & af_status == "INVALID_AF_REVIEW"] <- "Invalid AF: review"
    af_group[!is.na(af_status) & af_status == "AF_UNKNOWN"] <- "Unknown"
    counts <- table(effect, af_group)
    par(mar=c(13, 5, 3, 1))
    af_colors <- c("AF=0"="#80B1D3", "0–1%"="#B3DE69", ">1%"="#FDB462", "Unknown"="#BDBDBD", "Invalid AF: review"="#CC79A7")
    barplot(t(counts), las=2, legend.text=TRUE, col=unname(af_colors[colnames(counts)]),
            ylab="Distinct SV–gene associations", main="Population AF by SV–gene geometry", cex.names=.65)
  } else if (mode == "phenotype") {
    vals <- suppressWarnings(as.numeric(field(selected, "EXOMISER_HPO_SCORE")))
    status <- field(selected, "EXOMISER_HPO_STATUS")
    vals[is.na(status) | status != "EVALUATED"] <- NA_real_
    scopes <- unique(na.omit(field(selected, "EXOMISER_HPO_QUERY_SCOPE")))
    scope_note <- if (!length(scopes)) "Query provenance unavailable" else if (any(grepl("ASSUMED_OPTIC_ATROPHY_QUERY", scopes, fixed=TRUE))) "Assumed optic atrophy query, not observed" else if (any(grepl("CONFIRMED_OA_COHORT_FALLBACK", scopes, fixed=TRUE))) "Confirmed cohort OA fallback" else if (any(grepl("SHARED_HON_REFERENCE", scopes, fixed=TRUE))) "Shared reference HPO included" else if (all(scopes == "PATIENT_OBSERVED")) "Observed patient HPO" else "See results for query provenance"
    par(mar=c(5, 16, 4, 1))
    plot(vals, seq_along(vals), xlim=c(0,1), ylim=c(length(vals)+.5,.5), yaxt="n",
         xlab="Native Exomiser HPO score", ylab="", pch=19, main=paste("Phenotype query evidence", scope_note, sep="\n"))
    axis(2, at=seq_along(vals), labels=label, las=2, cex.axis=.55)
    if (anyNA(vals)) text(rep(.01, sum(is.na(vals))), which(is.na(vals)), "Unavailable", pos=4, cex=.6)
  } else if (mode == "checks") {
    cols <- c("QUALITY_CHECK", "CLASSIFICATION_CHECK", "POPULATION_CHECK", "GENE_DISEASE_CHECK")
    matrix <- do.call(cbind, lapply(cols, function(col) ifelse(is.na(field(selected,col)), 0, 1)))
    par(mar=c(8, 16, 3, 1))
    image(seq(.5, length(cols)+.5, by=1), seq(.5, nrow(selected)+.5, by=1), t(matrix[nrow(matrix):1,,drop=FALSE]),
          col=c("#D1D5DB", "#377EB8"), breaks=c(-.5,.5,1.5), axes=FALSE,
          xlab="", ylab="", main="Independent review flags (flag reported / no flag recorded)")
    axis(1, at=seq_along(cols), labels=cols, las=2, cex.axis=.7)
    axis(2, at=seq_len(nrow(selected)), labels=rev(label), las=2, cex.axis=.55)
  } else stop("Unknown plot mode")
}
height <- if (mode == "population") 8 else max(5, min(25, .3*nrow(selected)+3))
pdf_file <- snakemake@output[["pdf"]]
png_file <- snakemake@output[["png"]]
svg_file <- snakemake@output[["svg"]]
dir.create(dirname(pdf_file), recursive=TRUE, showWarnings=FALSE)
pdf(pdf_file, width=13, height=height); draw(); dev.off()
png(png_file, width=13, height=height, units="in", res=250); draw(); dev.off()
svg(svg_file, width=13, height=height); draw(); dev.off()
