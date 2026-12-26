# HDF5 files that take some of their data from other files are refused. See
# inputs/external/README.md for what each of them does.

# In the files' own directory, as they name `other.biom` and `secret.txt`.
local_external <- function (env = parent.frame()) {
  dir <- tempfile("external")
  dir.create(dir)
  file.copy(list.files(test_path('inputs/external'), full.names = TRUE), dir)
  old <- setwd(dir)
  do.call(on.exit, list(bquote({ setwd(.(old)); unlink(.(dir), recursive = TRUE) }), add = TRUE), envir = env)
}

referring <- c(
  'storage-earliest.biom' = "secret.txt",
  'storage-latest.biom'   = "secret.txt",
  'link-earliest.biom'    = "other.biom",
  'link-latest.biom'      = "other.biom",
  'group-earliest.biom'   = "other.biom",
  'group-latest.biom'     = "other.biom",
  'virtual-latest.biom'   = "other.biom" )

# Everything an expression gives: its value or error, warnings, and messages.
outcome <- function (expr) {
  said  <- character()
  value <- withCallingHandlers(
    expr    = tryCatch(expr, error = identity),
    warning = function (w) { said <<- c(said, conditionMessage(w)); invokeRestart('muffleWarning') },
    message = function (m) { said <<- c(said, conditionMessage(m)); invokeRestart('muffleMessage') } )
  list(value = value, said = said)
}

expect_no_secret <- function (x, info) {
  text <- c(x$said, capture.output(str(x$value)), if (inherits(x$value, 'error')) conditionMessage(x$value))
  expect_false(any(grepl("SECRET|priv[1-4]", text)), info = info)
}


test_that("an HDF5 file that takes data from another file is refused", {

  skip_old_h5lite()
  local_external()

  for (file in names(referring)) {

    # Whichever way it is read, and even if the part is one not asked for.
    for (fun in list(
      function (f) read_biom(f),
      function (f) as_rbiom(f),
      function (f) read_biom(f, metadata = NULL),
      function (f) biom_merge(f, "own-latest.biom") )) {

      res <- outcome(fun(file))
      e   <- res$value
      expect_s3_class(e, 'rbiom_external_error')
      expect_identical(res$said, character(0), info = file)
      expect_no_secret(res, file)

      # What refers where, as data and in words.
      expect_identical(e$external$file, referring[[file]], info = file)
      msg <- gsub("\\s+", " ", conditionMessage(e))
      expect_match(msg, "takes some of its data from other files", fixed = TRUE)
      expect_match(msg, basename(file),       fixed = TRUE)
      expect_match(msg, e$external$name,      fixed = TRUE)
      expect_match(msg, referring[[file]],    fixed = TRUE)
      expect_match(msg, e$external$type,      fixed = TRUE)
    }
  }

  # The same if the user lets h5lite follow references, which stays set.
  old <- options(h5lite.external = TRUE)
  on.exit(options(old), add = TRUE)
  for (file in names(referring))
    expect_error(read_biom(file), class = 'rbiom_external_error')
  expect_true(getOption('h5lite.external'))
  expect_null(getOption('h5lite.plugins'))
})


test_that("the same goes for a file inside a QIIME 2 artifact", {

  skip_old_h5lite()
  skip_if(!nzchar(Sys.which('zip')), "zip isn't installed")
  local_external()

  dir.create('uuid/data', recursive = TRUE)
  writeLines(c("uuid: uuid", "type: FeatureTable[Frequency]", "format: BIOMV210DirFmt"), 'uuid/metadata.yaml')
  file.copy('storage-latest.biom', 'uuid/data/feature-table.biom')
  file.copy('secret.txt', 'uuid/data/secret.txt')
  utils::zip('table.qza', 'uuid', flags = '-r9Xq')

  res <- outcome(read_biom('table.qza'))
  expect_s3_class(res$value, 'rbiom_external_error')
  expect_match(conditionMessage(res$value), "table.qza", fixed = TRUE)
  expect_no_secret(res, 'table.qza')
})


test_that("a reference that only shows when read is refused in the same words", {

  skip_old_h5lite()
  local_external()

  # As though the file were replaced after it was checked.
  local_mocked_bindings(check_hdf5_external = function (...) NULL)
  for (file in names(referring)) {
    res <- outcome(read_biom(file))
    expect_s3_class(res$value, 'rbiom_external_error')
    expect_identical(res$value$external$file, referring[[file]], info = file)
    expect_match(conditionMessage(res$value), "takes some of its data from other files", fixed = TRUE)
    expect_no_secret(res, file)
  }

  # Other errors are left as they are.
  local_mocked_bindings(parse_hdf5_counts = function (h5) stop("something else"))
  expect_error(read_biom('own-latest.biom'), "^something else$")
})


test_that("HDF5 files with all of their data in them read as before", {

  skip_old_h5lite()
  local_external()

  for (file in c('own-earliest.biom', 'own-latest.biom', 'other.biom')) {
    biom <- expect_silent(read_biom(file))
    expect_identical(dim(biom$counts), c(3L, 4L))
    expect_length(biom$samples, 4L)
  }
  expect_true(all(grepl("^priv[1-4]$", as.character(biom$metadata$Private))))
  expect_identical(biom$fields, c(".sample", "Age", "Private"))
})


test_that("a file that can't be checked is refused", {

  skip_old_h5lite()
  local_external()
  local_mocked_bindings(h5_external = function (...) stop("bad {stop('evaluated')} heap"), .package = 'h5lite')
  expect_error(read_biom('own-latest.biom'), "bad {stop('evaluated')} heap", fixed = TRUE)
})


test_that("names from the file are shown as they are, and not at any length", {

  ran  <- FALSE
  run  <- function () ran <<- TRUE
  nasty <- c("{run()}", "{{", "%s %n", "`a`", "}{", "\033[31mred\n", strrep("x", 5000), "/h")
  external <- data.frame(
    name   = nasty,
    type   = "external link",
    file   = c(nasty[-8], NA),
    object = nasty )

  for (rows in list(1:5, 6:8, 1:8)) {
    e <- tryCatch(hdf5_external_abort(external[rows, ], src = "{run()} %s.biom"), error = identity)
    expect_s3_class(e, 'rbiom_external_error')
    expect_identical(e$external, external[rows, ])
    msg <- gsub("\\s+", " ", conditionMessage(e))
    expect_match(msg, "{run()} %s.biom", fixed = TRUE)
    expect_lt(nchar(msg), 1500)
    for (x in intersect(nasty[1:5], external$name[rows]))
      expect_match(msg, sprintf("'%s' is in '%s' (external link).", x, x), fixed = TRUE)
    if (identical(rows, 6:8)) {
      expect_match(msg, "\\033[31mred\\n", fixed = TRUE)
      expect_match(msg, "'/h' is in a place that isn't named", fixed = TRUE)
    }
    if (length(rows) == 8) expect_match(msg, "... and 3 more.", fixed = TRUE)
  }
  expect_false(ran)
})


test_that("with an h5lite that follows references, no HDF5 file is read", {

  skip_if_not_installed('h5lite')

  local({
    local_mocked_bindings(installed_version = function (pkg) package_version("2.2.0.0"))
    e <- tryCatch(read_biom(test_path('inputs/external/storage-latest.biom')), error = identity)
    expect_s3_class(e, 'error')
    msg <- gsub("\\s+", " ", conditionMessage(e))
    expect_match(msg, "The h5lite R package is required to read HDF5 formatted BIOM files.", fixed = TRUE)
    expect_match(msg, "Version 2.2.0.2 or later is needed, but version 2.2.0.0 is", fixed = TRUE)
    expect_match(msg, "pak::pkg_install('cmmr/h5lite')", fixed = TRUE)
    expect_error(read_biom(test_path('inputs/external/own-latest.biom')), "2.2.0.2")
  })

  # Really so with the one installed, if it is such a version.
  if (utils::packageVersion('h5lite') < "2.2.0.2") {
    local_external()
    for (file in c(names(referring), 'own-latest.biom')) {
      res <- outcome(read_biom(file))
      expect_match(conditionMessage(res$value), "Version 2.2.0.2 or later is needed", fixed = TRUE)
      expect_no_secret(res, file)
    }
  }
})
