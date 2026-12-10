#________________________________________________________
# mieco's record of how the counts were made.
#
# mieco functions attach a list `.mieco` to the tables they return
# (fn, kind, title, norm, history, auto_title): mieco's methods text, its
# checks on what a table already went through (`norm`), and the history of
# the results made from it all read it. rbiom keeps that record as the
# attribute `.mieco` of the counts matrix, `attr(biom$counts, ".mieco")`:
#
#   * rarefy() keeps the record that mieco::rarefy() made, as though the
#     counts had been given to it with the samples in rows;
#   * biom_rollup() adds the step that mieco::count_rollup(counts, rank)
#     would add;
#   * a subset of the counts (fewer samples or OTUs, the same values) keeps
#     the record;
#   * any other new counts (relativized, rescaled, inflated, or assigned)
#     come without one, as a table changed outside mieco does.
#________________________________________________________


#________________________________________________________
# The record, if it looks like one; else NULL.
#________________________________________________________
mieco_record_ok <- function (record) {
  if (is.list(record) && is.list(record$history)) record else NULL
}


#________________________________________________________
# The record of counts made from counts with record `record` (or none) by
# the mieco function `fn` with arguments `args`, as mieco's own
# mieco_table() writes it.
#________________________________________________________
mieco_record_step <- function (record, fn, args = list(), title = NULL) {

  record <- mieco_record_ok(record)

  step <- list(fn = fn)
  if (length(args) > 0) step$args <- args
  step$omitted <- 'counts'

  info <- list(
    fn         = fn,
    kind       = 'table',
    title      = title,
    norm       = record$norm,
    history    = c(record$history, list(step)),
    auto_title = title )

  info[!vapply(info, is.null, logical(1))]
}


#________________________________________________________
# Whether `new` holds the same counts as `old` for a subset of its OTUs
# and samples (dgCMatrix, zeros not stored).
#________________________________________________________
is_sub_counts <- function (new, old) {

  if (is.null(old) || !inherits(new, 'dgCMatrix') || !inherits(old, 'dgCMatrix')) return (FALSE)

  rn <- rownames(new)
  cn <- colnames(new)
  if (!all(rn %in% rownames(old)) || !all(cn %in% colnames(old))) return (FALSE)

  sub <- Matrix::drop0(old[rn, cn, drop = FALSE])
  identical(sub@p, new@p) && identical(sub@i, new@i) && identical(sub@x, new@x)
}


#________________________________________________________
# The record of an rbiom object's counts: read, and set (by rbiom's own
# functions only; the counts setter never takes one from its value).
#________________________________________________________
mieco_record_get <- function (biom) {
  mieco_record_ok(attr(biom$.__enclos_env__$private$.counts, '.mieco', exact = TRUE))
}

mieco_record_set <- function (biom, record) {
  priv <- biom$.__enclos_env__$private
  attr(priv$.counts, '.mieco') <- mieco_record_ok(record)
  priv$.hash <- NULL
  invisible(biom)
}
