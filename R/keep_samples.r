#' Keep or drop samples by conditions on their metadata.
#'
#' The conditions are data: a list named by metadata field, each the values
#' to match or a numeric range. A script or a program can therefore build
#' them from user choices, with any field names, without writing R
#' expressions. For conditions written by hand, [subset()] takes any R
#' expression.
#'
#' @inherit documentation_biom.rbiom
#' @inherit documentation_return.biom return
#' @inherit documentation_default
#'
#' @family transformations
#'
#' @param keep   The samples to keep: `NULL` (the default) keeps all of
#'        them; or a list of conditions, named by metadata field, that a
#'        sample must all meet to be kept. See "Conditions".
#'
#' @param drop   The samples to leave out: `NULL` (the default) for none;
#'        or a list of conditions, named by metadata field. A sample that
#'        meets any of them is left out. See "Conditions".
#'
#' @section Conditions:
#' Each condition in `keep` or `drop` is one of:
#' \itemize{
#'   \item The values to match, such as `c("Saliva", "Stool")`. They are
#'         compared as text, so they work for character, factor, numeric,
#'         and logical fields alike: `1` and `"1"` both match the number 1,
#'         and `TRUE` and `"TRUE"` both match `TRUE`.
#'   \item A range, `list(min = 20, max = 40)`, which matches the values
#'         from `min` to `max`, both included. Either end may be left out.
#'         The field's values are read as numbers; values that aren't
#'         numbers match no range.
#' }
#'
#' A missing value (`NA`) meets no condition: such a sample is left out by
#' `keep`, and not left out by `drop`. So `drop` is the inverse of `keep`
#' that keeps samples without a value: `keep = list(Age = list(min = 20))`
#' keeps the samples aged 20 or more; `drop = list(Age = list(min = 20))`
#' keeps the others, including those whose age is unknown.
#'
#' A sample is kept when it meets every condition in `keep` and none in
#' `drop`.
#'
#' Field names are matched as by the plotting functions: exactly, or else
#' ignoring case, or by an unambiguous abbreviation.
#'
#' @section What changes:
#' Like every function that removes samples, `keep_samples()` removes them
#' from the counts and the metadata alike, drops factor levels that no
#' sample has any more, and drops OTUs that none of the samples kept has
#' (from the counts, taxonomy, sequences, and tree). The call is recorded in
#' `biom$code`.
#'
#' @seealso [subset()] for conditions written as an R expression, `[` for
#'   samples by name, and [na.omit()] for samples with missing values.
#'
#' @export
#' @examples
#'     library(rbiom)
#'
#'     # Two body sites, and ages from 20 to 30.
#'     biom <- keep_samples(hmp50, keep = list(
#'       'Body Site' = c("Saliva", "Stool"),
#'       Age         = list(min = 20, max = 30) ))
#'     biom$metadata
#'     levels(biom$metadata$`Body Site`)
#'
#'     # Every sample except those from the nose.
#'     biom <- keep_samples(hmp50, drop = list('Body Site' = "Anterior nares"))
#'     table(biom$metadata$`Body Site`)
#'
#'     # The conditions can come from variables.
#'     field  <- "Sex"
#'     values <- "Female"
#'     biom   <- keep_samples(hmp50, keep = setNames(list(values), field))
#'     biom$code
#'
keep_samples <- function (biom, keep = NULL, drop = NULL, clone = TRUE) {

  biom <- as_rbiom(biom)
  if (isTRUE(clone)) biom <- biom$clone()

  keep <- sample_conditions(biom, keep, 'keep')
  drop <- sample_conditions(biom, drop, 'drop')

  md <- biom$metadata
  ok <- rep(TRUE, nrow(md))

  for (field in names(keep))
    ok <- ok & meets_condition(md[[field]], keep[[field]])

  for (field in names(drop))
    ok <- ok & !meets_condition(md[[field]], drop[[field]])

  if (!any(ok))
    cli_abort("No samples meet the conditions in `keep` and `drop`.")

  args <- list(quote(biom))
  if (length(keep) > 0) args$keep <- conditions_call(keep)
  if (length(drop) > 0) args$drop <- conditions_call(drop)

  biom_transform(
    biom         = biom,
    expr         = biom$counts <- biom$counts[, md[['.sample']][ok], drop = FALSE],
    call         = as.call(c(as.name('keep_samples'), args)),
    reproducible = TRUE,
    clone        = clone )
}



#________________________________________________________
# Check a list of conditions (`keep` or `drop`) against the metadata.
# Returns the list, named by the fields' full names (NULL for none), with
# each range as list(min, max) of numbers (or NULL ends).
#________________________________________________________
sample_conditions <- function (biom, conds, arg) {

  if (is.null(conds) || (is.list(conds) && length(conds) == 0))
    return (NULL)

  if (!is.list(conds) || is.data.frame(conds))
    cli_abort(c(
      'x' = "`{arg}` must be a list of conditions named by metadata field, not {.type {conds}}.",
      'i' = "For example, `{arg} = list(Sex = \"Female\", Age = list(min = 20, max = 40))`." ))

  fields <- names(conds)
  if (is.null(fields) || anyNA(fields) || !all(nzchar(trimws(fields))))
    cli_abort("Every condition in `{arg}` must be named by a metadata field.")

  for (i in seq_along(conds)) {

    field <- fields[[i]]
    cond  <- conds[[i]]
    what  <- paste0("`", arg, "` condition on '", field, "'")

    # The field's full name, as the plotting functions match it.
    env      <- rlang::env(biom = biom, x = field)
    resolved <- tryCatch(
      expr  = { validate_biom_field('x', env = env, evar = arg); env$x },
      error = function (e) cli_abort(c(
        'x' = "`{arg}` names a field that `biom` doesn't have: {.val {field}}.",
        'i' = "Fields: {.val {setdiff(biom$fields, '.sample')}}." )))
    fields[[i]] <- resolved

    if (is.list(cond)) {

      ends <- names(cond)
      if (length(cond) == 0 || is.null(ends) || !all(ends %in% c('min', 'max')) || anyDuplicated(ends))
        cli_abort("The {what} must be values, or a range: {.code list(min = , max = )}.")

      for (end in ends) {
        b <- cond[[end]]
        if (!(is.numeric(b) && length(b) == 1 && !is.na(b)))
          cli_abort("The {what} has a `{end}` that isn't a single number.")
      }

      if (!is.null(cond$min) && !is.null(cond$max) && cond$min > cond$max)
        cli_abort("The {what} has a `min` ({cond$min}) above its `max` ({cond$max}).")

      conds[[i]] <- list(min = cond$min, max = cond$max)[ends]
      conds[[i]] <- conds[[i]][order(match(ends, c('min', 'max')))]

    } else {

      if (is.factor(cond)) cond <- as.character(cond)
      if (!is.atomic(cond) || length(cond) == 0 || all(is.na(cond)))
        cli_abort("The {what} must be one or more values, or a range: {.code list(min = , max = )}.")

      conds[[i]] <- unname(cond)
    }
  }

  if (anyDuplicated(fields))
    cli_abort("`{arg}` has more than one condition on {.val {unique(fields[duplicated(fields)])}}.")

  names(conds) <- fields
  return (conds)
}



#________________________________________________________
# Which values meet a condition: values (compared as text) or a range
# (compared as numbers). A missing value meets none.
#________________________________________________________
meets_condition <- function (x, cond) {

  if (is.list(cond)) {

    v  <- if (is.numeric(x)) as.numeric(x) else suppressWarnings(as.numeric(as.character(x)))
    ok <- !is.na(v)
    if (!is.null(cond$min)) ok <- ok & v >= cond$min
    if (!is.null(cond$max)) ok <- ok & v <= cond$max
    return (ok & !is.na(ok))
  }

  !is.na(x) & as.character(x) %in% as.character(cond[!is.na(cond)])
}



#________________________________________________________
# A list of conditions as the call that makes it, for the history:
# list(`Body Site` = c("Saliva", "Stool"), Age = list(min = 20, max = 40)).
#________________________________________________________
conditions_call <- function (conds) {
  as.call(c(as.name('list'), lapply(conds, function (cond) {
    if (is.list(cond)) as.call(c(as.name('list'), cond)) else cond
  })))
}
