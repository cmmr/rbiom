#' Subset samples by their metadata.
#'
#' Keeps the samples that meet every condition: each expression in `subset`
#' and `...`, evaluated against the metadata as in [subset()]; and the
#' conditions in `keep` and `drop`, which are data rather than expressions,
#' so that a script or program can build them from user choices, with any
#' field names. [subset_taxa()] does the same for OTUs, by their taxonomy.
#'
#' @inherit documentation_biom.rbiom
#' @inherit documentation_return.biom return
#' @inherit documentation_default
#'
#' @family transformations
#'
#' @param subset   Logical expression for the samples to keep, evaluated
#'        against `x$metadata` as in [subset()]. As with [base::subset()],
#'        `NA` is treated as `FALSE`. Default: `NULL` (no expression).
#'
#' @param ...   More logical expressions, unnamed, which samples must also
#'        meet. A named argument is an error: `Age = 5` is not a condition
#'        (`Age == 5` is).
#'
#' @param keep   A list of conditions, named by metadata field, that a
#'        sample must all meet to be kept. See "Conditions".
#'        Default: `NULL` (none).
#'
#' @param drop   A list of conditions, named by metadata field. A sample
#'        that meets any of them is left out. See "Conditions".
#'        Default: `NULL` (none).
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
#' Field names are matched as by the plotting functions: exactly, or else
#' ignoring case, or by an unambiguous abbreviation.
#'
#' A sample is kept when every expression is `TRUE` for it, and it meets
#' every condition in `keep` and none in `drop`. With none of them given,
#' all samples are kept.
#'
#' @section What changes:
#' Like every function that removes samples, `subset_samples()` removes them
#' from the counts and the metadata alike, drops factor levels that no
#' sample has any more, and drops OTUs that none of the samples kept has
#' (from the counts, taxonomy, sequences, and tree). Since the counts are
#' then a subset, they lose mieco's record of how they were made (see
#' [rarefy()]): select samples before rarefying. The call is recorded in
#' `x$code`.
#'
#' @section Masking:
#' The phyloseq package also exports a `subset_samples()`, for phyloseq
#' objects. Whichever of rbiom and phyloseq is attached last masks the
#' other's. Scripts that attach both should write `rbiom::subset_samples()`.
#'
#' @seealso [subset()] for one expression, `[` for samples by name, and
#'   [na.omit()] for samples with missing values.
#'
#' @export
#' @examples
#'     library(rbiom)
#'
#'     # Expressions, as in subset().
#'     biom <- subset_samples(hmp50, `Body Site` %in% c("Saliva", "Stool"), Age < 30)
#'     biom$metadata
#'     levels(biom$metadata$`Body Site`)
#'
#'     # Conditions as data.
#'     biom <- subset_samples(hmp50,
#'       keep = list('Body Site' = c("Saliva", "Stool"), Age = list(min = 20, max = 30)),
#'       drop = list(Sex = "Male") )
#'     biom$metadata
#'
#'     # Both, and conditions from variables.
#'     field <- "Body Site"
#'     biom  <- subset_samples(hmp50, BMI < 30, keep = setNames(list("Stool"), field))
#'     biom$code
#'
subset_samples <- function (x, subset = NULL, ..., keep = NULL, drop = NULL, clone = TRUE) {

  env  <- parent.frame()


  #________________________________________________________
  # The expressions: `subset` and each unnamed `...`.
  #________________________________________________________
  dots <- as.list(substitute(list(...)))[-1]
  nms  <- names(dots) %||% rep("", length(dots))

  if (any(nzchar(nms))) {
    bad    <- nms[nzchar(nms)][[1]]
    fields <- tryCatch(x$fields, error = function (e) NULL)
    hint   <- if (tolower(bad) %in% c('keep', 'drop', 'clone', 'subset', 'x'))
                "Did you mean `{tolower(bad)} = `? Argument names are lower case."
              else if (tolower(bad) %in% tolower(fields))
                "To compare a field with a value, write `{bad} == ...`."
    cli_abort(c(
      'x' = "`...` takes unnamed expressions, not a named argument: {.code {bad} = }.",
      'i' = hint ))
  }

  biom <- as_rbiom(x)
  if (isTRUE(clone)) biom <- biom$clone()

  exprs <- c(list(substitute(subset)), unname(dots))
  exprs <- exprs[!vapply(exprs, is.null, logical(1))]

  # Nothing to subset by: the object as it is.
  if (length(exprs) == 0 && length(keep) == 0 && length(drop) == 0)
    return (if (isTRUE(clone)) biom else invisible(biom))


  #________________________________________________________
  # Which samples meet every condition.
  #________________________________________________________
  keep <- sample_conditions(biom, keep, 'keep')
  drop <- sample_conditions(biom, drop, 'drop')

  md <- biom$metadata
  ok <- rep(TRUE, nrow(md))

  for (expr in exprs) {

    res <- eval(expr = expr, envir = md, enclos = env)

    if (is.logical(res) && length(res) == 1)
      res <- rep(res, nrow(md))

    if (!is.logical(res) || length(res) != nrow(md))
      cli_abort(c(
        'x' = "Each expression must evaluate to a logical vector with one value per sample.",
        'i' = "{.code {deparse1(expr)}} gave {.type {res}} of length {length(res)}; expected length {nrow(md)}." ))

    ok <- ok & !is.na(res) & res
  }

  for (field in names(keep))
    ok <- ok & meets_condition(md[[field]], keep[[field]])

  for (field in names(drop))
    ok <- ok & !meets_condition(md[[field]], drop[[field]])

  if (!any(ok))
    cli_abort("No samples meet the conditions.")


  #________________________________________________________
  # The call, with free variables in the expressions inlined.
  #________________________________________________________
  reproducible <- TRUE
  args <- lapply(exprs, function (e) {
    pi <- prov_inline(e, env, exclude = biom$fields)
    if (!pi$reproducible) reproducible <<- FALSE
    pi$expr
  })
  args <- c(list(quote(biom)), args)
  if (length(keep) > 0) args$keep <- conditions_call(keep)
  if (length(drop) > 0) args$drop <- conditions_call(drop)

  if (all(ok))
    return (biom_transform(biom = biom, expr = NULL, call = as.call(c(as.name('subset_samples'), args)), reproducible = reproducible, clone = clone))

  biom_transform(
    biom         = biom,
    expr         = biom$counts <- biom$counts[, md[['.sample']][ok], drop = FALSE],
    call         = as.call(c(as.name('subset_samples'), args)),
    reproducible = reproducible,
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
