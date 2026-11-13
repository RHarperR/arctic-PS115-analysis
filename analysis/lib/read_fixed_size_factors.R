# Read the user-approved fixed normalization parameters; never estimate them.
read_fixed_size_factors <- function(path, samples) {
  if (!file.exists(path)) stop("Missing fixed size-factor table: ", path)
  tab <- read.csv(path, stringsAsFactors=FALSE)
  stopifnot(all(c("sample", "size_factor") %in% names(tab)),
            !anyDuplicated(tab$sample), !anyDuplicated(samples),
            setequal(tab$sample, samples), is.numeric(tab$size_factor),
            all(is.finite(tab$size_factor)), all(tab$size_factor > 0))
  setNames(tab$size_factor[match(samples, tab$sample)], samples)
}
