#' Read a RepeatMasker GFF file
#'
#' Import RepeatMasker GFF output and convert it to a
#' `GenomicRanges::GRanges` object.
#'
#' RepeatMasker's GFF output produced by `rmOutToGFF3.pl` stores
#' repeat-family identity in the ninth GFF field using syntax such as
#' `Target "Motif:family_name" ...`. This is not reliably parsed as a
#' metadata field by `rtracklayer::import()`, so this function first
#' reads the GFF as a tabular file, extracts the repeat-family name,
#' and then constructs a `GRanges` object.
#'
#' @param gff_file Character string giving the path to a RepeatMasker
#'   GFF file.
#'
#' @return A `GenomicRanges::GRanges` object containing one range per
#'   RepeatMasker annotation. Metadata columns include:
#'   \describe{
#'     \item{repeat_family}{Repeat-family identifier parsed from the
#'       `Motif:` field.}
#'     \item{score}{Numeric value from the GFF score column. For the
#'       RepeatMasker GFF files used in this project, this represents
#'       divergence from the repeat consensus.}
#'   }
#'
#' @export
read_repeatmasker_gff <- function(gff_file) {

  if (!is.character(gff_file) || length(gff_file) != 1L) {
    stop("'gff_file' must be a single character string.")
  }

  if (!base::file.exists(gff_file)) {
    stop("GFF file does not exist: ", gff_file)
  }

  gff <- utils::read.delim(
    gff_file,
    header = FALSE,
    sep = "\t",
    quote = "",
    comment.char = "#",
    stringsAsFactors = FALSE
  )

  if (ncol(gff) != 9L) {
    stop("Expected 9 GFF columns but found ", ncol(gff), ".")
  }

  names(gff) <- c(
    "seqname",
    "source",
    "type",
    "start",
    "end",
    "score",
    "strand",
    "phase",
    "attributes"
  )

  motif_found <- base::grepl(
    'Motif:[^"[:space:]]+',
    gff$attributes
  )

  if (any(!motif_found)) {
    stop(
      sum(!motif_found),
      " GFF record(s) did not contain a parsable 'Motif:' identifier."
    )
  }

  gff$repeat_family <- base::sub(
    '.*Motif:([^"[:space:]]+).*',
    '\\1',
    gff$attributes
  )

  score_chr <- base::as.character(gff$score)
  score_chr[score_chr == "."] <- NA_character_

  score_num <- suppressWarnings(
    base::as.numeric(score_chr)
  )

  malformed <- is.na(score_num) & !is.na(score_chr)

  if (any(malformed)) {
    stop(
      sum(malformed),
      " score value(s) could not be converted to numeric."
    )
  }

  repeats_gr <- GenomicRanges::GRanges(
    seqnames = gff$seqname,
    ranges = IRanges::IRanges(
      start = gff$start,
      end = gff$end
    ),
    strand = gff$strand,
    source = gff$source,
    type = gff$type,
    score = score_num,
    repeat_family = gff$repeat_family
  )

  return(repeats_gr)
}
