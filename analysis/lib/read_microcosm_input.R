# Read shared unnormalized counts and metadata without a serialized DESeq2 object.
read_microcosm_input <- function(input_dir) {
  counts <- as.matrix(read.delim(file.path(input_dir, "microcosm_counts.tsv"),
                                row.names=1, check.names=FALSE))
  stopifnot(is.numeric(counts), nrow(counts)==3254L, ncol(counts)==143L,
            !anyDuplicated(rownames(counts)), !anyDuplicated(colnames(counts)),
            all(is.finite(counts)), all(counts >= 0), all(counts == floor(counts)))
  storage.mode(counts) <- "integer"
  md <- read.delim(file.path(input_dir, "microcosm_metadata.tsv"),
                   colClasses="character", check.names=FALSE, fileEncoding="UTF-8",
                   na.strings="__PS115_MISSING__")
  schema <- read.delim(file.path(input_dir, "microcosm_metadata_schema.tsv"),
                       colClasses="character", check.names=FALSE, fileEncoding="UTF-8",
                       na.strings=character())
  samples <- md$sample
  md$sample <- NULL
  stopifnot(length(samples)==143L, !anyDuplicated(samples),
            setequal(samples, colnames(counts)), setequal(names(md), schema$column))
  for (name in names(md)) {
    spec <- schema[schema$column == name, , drop=FALSE]
    type <- unique(spec$type)
    stopifnot(length(type)==1L)
    x <- md[[name]]
    if (type %in% c("factor", "ordered")) {
      stopifnot(all(is.na(x) | x %in% spec$level))
      md[[name]] <- factor(x, levels=spec$level, ordered=type=="ordered")
    } else if (type == "numeric") md[[name]] <- as.numeric(x)
    else if (type == "integer") md[[name]] <- as.integer(x)
    else if (type == "logical") {
      stopifnot(all(is.na(x) | x %in% c("TRUE", "FALSE")))
      md[[name]] <- as.logical(x)
    } else if (type != "character") stop("Unsupported metadata type: ", type)
  }
  rownames(md) <- samples
  md <- md[colnames(counts), , drop=FALSE]
  list(counts=counts, metadata=md)
}
