# cli runs whatever is in braces in a message's template as R code. Text that
# isn't rbiom's own (names in a file, an inner error's message) must be shown
# as it is, and never be run.

NASTY <- "x {stop(\"x\")} {ran()} {{ %s %d `b` }"

# The flag that `{ran()}` sets, if anything runs it.
local_flag <- function (env = parent.frame()) {
  state <- new.env()
  state$ran <- FALSE
  assign('ran', function (...) { state$ran <- TRUE; "RAN" }, envir = globalenv())
  do.call(on.exit, list(quote(rm(list = 'ran', envir = globalenv())), add = TRUE), envir = env)
  state
}

# All that an expression says: warnings, messages, and its error.
heard <- function (expr) {
  said <- character()
  add  <- function (cnd) said <<- c(said, conditionMessage(cnd))
  tryCatch(
    expr  = withCallingHandlers(
      expr    = expr,
      warning = function (w) { add(w); invokeRestart('muffleWarning') },
      message = function (m) { add(m); invokeRestart('muffleMessage') } ),
    error = add )
  gsub("\\s+", " ", paste(cli::ansi_strip(said), collapse = " "))
}


test_that("cli_literal() and cli's values show text as it is", {

  flag <- local_flag()
  expect_match(heard(cli_abort(cli_literal(NASTY))),                  NASTY, fixed = TRUE)
  expect_match(heard(cli_abort(c("a", 'x' = "{NASTY}"))),             NASTY, fixed = TRUE)
  expect_match(heard(cli_warn(c("a", 'x' = "{.val {NASTY}}"))),       "{stop(", fixed = TRUE)
  expect_match(heard(cli_warn(setNames(cli_literal(NASTY), '*'))),    NASTY, fixed = TRUE)
  expect_false(flag$ran)
})


test_that("an inner error's message is shown as it is", {

  flag  <- local_flag()
  fails <- function (...) stop(NASTY)

  # Writing a file.
  file <- tempfile("{ran()}")
  msg  <- heard(write_wrapper(file, fails))
  expect_match(msg, "Can't write to", fixed = TRUE)
  expect_match(msg, NASTY, fixed = TRUE)
  expect_match(msg, "{ran()}", fixed = TRUE)
  expect_false(file.exists(file))

  # Counts that can't be a numeric matrix: a class with such a name.
  cls <- "odd {ran()} class"
  setClass(cls, contains = "Matrix", where = globalenv())
  on.exit(removeClass(cls, where = globalenv()), add = TRUE)
  msg <- heard(as_rbiom(list(counts = new(cls, Dim = c(1L, 1L), Dimnames = list("a", "b")))))
  expect_match(msg, "Can't convert `counts` to a numeric matrix", fixed = TRUE)
  expect_match(msg, "{ran()}", fixed = TRUE)

  # Taxa.
  old <- options(rbiom.cache_dir = "FALSE")
  on.exit(options(old), add = TRUE)
  local({
    local_mocked_bindings(relativize_counts = fails)
    msg <- heard(taxa_matrix(hmp5, rank = 'Phylum', transform = 'percent', taxa = 3))
    expect_match(msg, "Unable to group by taxonomic level", fixed = TRUE)
    expect_match(msg, NASTY, fixed = TRUE)
  })
  local({
    local_mocked_bindings(as.matrix = fails, .package = 'base')
    msg <- heard(taxa_map(hmp5, rank = 'Genus', unc = 'grouped'))
    expect_match(msg, "Error in renaming taxa.", fixed = TRUE)
    expect_match(msg, NASTY, fixed = TRUE)
  })

  # The statistical tests' own messages.
  stats <- data.frame(.p.val = c(0.1, NA), Sex = NASTY)
  msg   <- heard(stats_report(stats, NASTY, 'Sex'))
  expect_identical(lengths(regmatches(msg, gregexpr("{ran()}", msg, fixed = TRUE))), 2L)

  expect_false(flag$ran)
})


test_that("names from a file are shown as they are", {

  flag <- local_flag()

  # A field with such a name, numeric in one dataset but not in the other.
  a <- as_rbiom(list(counts = matrix(1:4, 2, dimnames = list(c("o1", "o2"), c("s1", "s2")))))
  b <- as_rbiom(list(counts = matrix(1:4, 2, dimnames = list(c("o1", "o2"), c("s3", "s4")))))
  a$metadata <- setNames(data.frame(c("s1", "s2"), 1:2),        c(".sample", NASTY))
  b$metadata <- setNames(data.frame(c("s3", "s4"), c("x", "y")), c(".sample", NASTY))
  msg <- heard(m <- biom_merge(a, b))
  expect_match(msg, paste(NASTY, "(numeric, categorical)"), fixed = TRUE)
  expect_identical(m$fields, c(".sample", NASTY))

  # Repeated samples and OTUs.
  otus <- c("o1", "o1", "o2")
  msg  <- heard(import_metadata(setNames(data.frame(c("s1", "s1", "s2"), c(NASTY, "y", "z")), c(".sample", NASTY)), c("s1", "s2")))
  expect_match(msg, "{ran()}", fixed = TRUE)
  msg  <- heard(import_taxonomy(data.frame(.otu = otus, A = c(NASTY, "y", "z")), c("o1", "o2")))
  expect_match(msg, NASTY, fixed = TRUE)

  expect_false(flag$ran)
})


test_that("printing shows the file's id, comment, and date as they are", {

  flag <- local_flag()

  counts <- matrix(1:4, 2, dimnames = list(c("o1", "o2"), c("s1", "s2")))
  biom   <- as_rbiom(list(counts = counts, id = NASTY, comment = paste(NASTY, "[a page](https://example.com)")))
  msg    <- heard(print(biom))
  expect_identical(lengths(regmatches(msg, gregexpr(NASTY, msg, fixed = TRUE))), 2L)
  expect_match(msg, "a page", fixed = TRUE)
  expect_match(msg, "https://example.com", fixed = TRUE)
  expect_no_match(msg, ".href", fixed = TRUE)

  # From a file: its first ten characters are printed.
  file <- tempfile(fileext = ".biom")
  on.exit(unlink(file), add = TRUE)
  json <- jsonlite::read_json(write_biom(biom, file))
  json$date <- "{ran()}"
  writeLines(jsonlite::toJSON(json, auto_unbox = TRUE, null = "null"), file)
  biom <- read_biom(file)
  expect_identical(biom$date, "{ran()}")
  expect_match(heard(print(biom)), "{ran()}", fixed = TRUE)

  expect_false(flag$ran)
})
