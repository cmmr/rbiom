#' Sum the counts to a taxonomic rank.
#'
#' Replaces the OTUs with the taxa at `rank`: each taxon's counts are the
#' sum of its OTUs' counts, as in [taxa_matrix()]. The result is still an
#' rbiom object, with the same samples and metadata, so it can go on to
#' [rarefy()], the other rbiom functions, or mieco.
#'
#' @inherit documentation_default
#' @inherit documentation_return.biom return
#'
#' @family transformations
#'
#' @param rank   The rank to sum to, such as `"Genus"`: a name from
#'        `biom$ranks` (ignoring case; abbreviations are allowed), or a
#'        position, where `1` is the highest rank and `-1` the lowest.
#'        `".otu"` (or `0`) leaves the counts as they are.
#'
#' @section The result:
#' \itemize{
#'   \item `$counts` has one row per taxon at `rank`, named by the taxon,
#'         in alphabetical order (ignoring case), as in [taxa_matrix()].
#'   \item `$taxonomy` has the ranks from the highest down to `rank`; its
#'         `.otu` column is the taxon's name, as is its `rank` column. A
#'         taxon's higher ranks are those of its first OTU (a name such as
#'         `"Incertae Sedis"` can belong to several higher taxa).
#'   \item `$tree` and `$sequences` are removed, since they describe the
#'         OTUs.
#'   \item `$metadata`, `$id`, `$comment`, and `$date` are kept. Samples
#'         with no counts left (possible with `unc = "drop"`) are removed.
#'   \item The record of the counts that mieco reads (see [rarefy()]) gains
#'         the step that `mieco::count_rollup(counts, rank)` would add, so
#'         mieco's methods text says that the counts were summed.
#' }
#'
#' Unclassified OTUs (no name at `rank`, or a name such as "uncultured") are
#' named as `unc` says, as everywhere in rbiom: with the default,
#' `"singly"`, each stays a taxon of its own, such as `"Unc. OTU123"`.
#' `"grouped"` sums them by their lowest named rank, such as
#' `"Unc. Lachnospiraceae"`.
#'
#' The call is recorded in `biom$code`.
#'
#' @seealso [taxa_matrix()] for the summed counts as a matrix, and
#'   [taxa_map()] for each OTU's taxon.
#'
#' @export
#' @examples
#'     library(rbiom)
#'
#'     biom <- biom_rollup(hmp50, "Phylum")
#'     biom
#'     biom$taxonomy
#'     as.matrix(biom)[1:4, 1:4]
#'
#'     # Each genus's phylum, after summing to genera.
#'     genera <- biom_rollup(hmp50, "Genus")
#'     head(taxa_map(genera, "Phylum"))
#'
biom_rollup <- function (biom, rank, unc = "singly", clone = TRUE) {

  biom <- as_rbiom(biom)
  if (isTRUE(clone)) biom <- biom$clone()

  to_otus <- length(rank) == 1 && isTRUE(if (is.numeric(rank)) rank == 0 else tolower(rank) %in% c('.otu', 'otu'))
  if (biom$n_ranks < 2 && !to_otus)
    cli_abort(c(
      'x' = "Can't sum the counts to a rank: `biom` has no taxonomic ranks.",
      'i' = "Its taxonomy is only the OTU names. Assign one with `biom$taxonomy <- ...`." ))

  validate_rank()
  validate_unc()

  args <- list(quote(biom), rank = rank)
  if (!eq(unc, "singly")) args$unc <- unc
  call <- as.call(c(as.name('biom_rollup'), args))

  if (rank == '.otu')
    return (biom_transform(biom = biom, expr = NULL, call = call, clone = clone))


  #________________________________________________________
  # Each OTU's taxon at `rank`, and the counts summed by taxon.
  #________________________________________________________
  mtx <- taxa_matrix(biom, rank = rank, unc = unc, sparse = TRUE)
  mtx <- as(as(as(mtx, "CsparseMatrix"), "generalMatrix"), "dMatrix")
  for (a in setdiff(names(attributes(mtx)), c('i', 'p', 'Dim', 'Dimnames', 'x', 'factors', 'class')))
    attr(mtx, a) <- NULL


  #________________________________________________________
  # The taxonomy of the taxa: each taxon's lineage is its first OTU's.
  #________________________________________________________
  ranks <- setdiff(biom$ranks, '.otu')
  ranks <- ranks[seq_len(match(rank, ranks))]
  map   <- taxa_map(biom, rank = rank, unc = unc)
  map   <- stats::setNames(as.character(map), names(map))
  first <- names(map)[match(rownames(mtx), map)]

  tax <- tibble::tibble(.otu = rownames(mtx))
  for (r in ranks) {
    m <- if (r == rank) map else taxa_map(biom, rank = r, unc = unc)
    tax[[r]] <- unname(as.character(m[first]))
  }


  #________________________________________________________
  # Replace the counts and taxonomy; the OTUs' tree and sequences go. The
  # counts are loaded as when the object was made (the new rows aren't
  # OTUs that the object has), then the metadata is put back.
  #________________________________________________________
  md     <- biom$metadata
  priv   <- biom$.__enclos_env__$private
  record <- mieco_record_step(mieco_record_get(biom), 'count_rollup', list(feature_groups = rank), 'Summed Counts')

  biom_transform(
    biom = biom,
    expr = {
      priv$.counts    <- NULL
      priv$.tree      <- NULL
      priv$.tree_hash <- NULL
      priv$.sequences <- NULL
      biom$counts     <- mtx
      biom$metadata   <- md[md[['.sample']] %in% biom$samples, ]
      biom$taxonomy   <- tax
      mieco_record_set(biom, record)
    },
    call  = call,
    clone = clone )
}
