test_that("s3_methods", {

  skip_on_cran()

  df <- expect_silent(stats_table(adiv_table(rare50), stat.by = 'Sex'))
  expect_silent(df$.n)         # $.rbiom_tbl
  expect_output(print(df))     # tbl_sum.rbiom_tbl
  expect_output(print(df$cmd)) # print.rbiom_code
  expect_output(print(df$code))
  expect_s3_class(df$history, 'rbiom_code')
  expect_s3_class(df$methods, 'rbiom_methods')

  expect_silent(as.list(min5))   # as.list.rbiom
  expect_silent(as.matrix(min5)) # as.matrix.rbiom

  expect_silent(pull(min5))             # pull.rbiom
  expect_output(glimpse(min5))          # glimpse.rbiom
  expect_silent(mutate(hmp5, x = 1))    # mutate.rbiom
  expect_silent(rename(hmp5, x = Sex))  # rename.rbiom
  expect_silent(with(hmp5, Age * 2))    # with.rbiom
  expect_silent(within(hmp5, x <- 1))   # within.rbiom
  expect_silent(subset(hmp5, Age > 25)) # subset.rbiom

  expect_silent(hmp5[1:3])      # `[.rbiom`(i)
  expect_silent(hmp5[1:10,1:3]) # `[.rbiom`(i,j)
  expect_silent(hmp5[, 1:3])    # `[.rbiom`(,j)
  expect_silent(hmp5[1:10, ])   # `[.rbiom`(i,)
  expect_silent(na.omit(hmp5))  # na.omit.rbiom

  expect_silent(slice(hmp5, 1:2, 4))         # slice.rbiom
  expect_silent(slice_head(hmp5, n = 2))     # slice_head.rbiom
  expect_silent(slice_tail(hmp5, n = 2))     # slice_tail.rbiom
  expect_silent(slice_min(hmp5, Age, n = 2)) # slice_min.rbiom
  expect_silent(slice_max(hmp5, Age, n = 2)) # slice_max.rbiom
  expect_silent(slice_sample(hmp5, n = 2))   # slice_sample.rbiom

})


test_that("subset() treats NA as FALSE and validates its input", {

  b <- mutate(hmp50, A2 = ifelse(Age > 30, NA, Age))

  s <- subset(b, A2 < 25)
  expect_equal(s$n_samples, sum(b$metadata$A2 < 25, na.rm = TRUE))

  expect_error(subset(b, Age),            "logical")
  expect_error(subset(b, Age > 1000),     "No samples")
  expect_error(subset(b, c(TRUE, FALSE)), "length")
})


test_that("[ validates names and handles NA", {

  expect_error(hmp50["nope"],     "Unknown sample")
  expect_error(hmp50["nope", ],   "Unknown OTU")

  keep <- rep(TRUE, 50); keep[2] <- NA
  expect_equal(hmp50[keep]$n_samples, 49L)

  # clone = FALSE modifies in place
  b <- hmp50$clone()
  hmp50[1:3, clone = FALSE] -> x
  expect_equal(hmp50$n_samples, 3L)
  expect_identical(x, hmp50)
  hmp50 <<- b
})


test_that("transformations are recorded in $history", {

  b <- hmp5$clone()
  n <- length(b$history)

  b <- subset(b, Age > 0)
  b <- mutate(b, x = 1)
  b <- rename(b, y = x)
  b <- within(b, z <- 2)
  b <- slice_head(b, n = 3)
  b <- na.omit(b)
  b <- b[1:2]

  expect_equal(length(b$history), n + 7L)
  expect_true(all(vapply(b$history, is.language, TRUE)))

  # Direct edits are logged as non-reproducible assignments.
  b$id <- "New ID"
  b$metadata <- b$metadata
  code <- b$code
  expect_true(grepl('biom$id <- "New ID"', code, fixed = TRUE))
  expect_true(grepl("not reproducible", code, fixed = TRUE))
})


test_that("select() chooses metadata fields as dplyr::select() does", {

  md  <- hmp50$metadata
  sel <- function (...) select(hmp50, ...)$metadata

  # By name, backticks for spaces, in the order given; .sample stays first.
  expect_identical(names(sel(`Body Site`, Age)), c(".sample", "Body Site", "Age"))
  expect_identical(sel(`Body Site`, Age), md[c(".sample", "Body Site", "Age")])

  # Character vectors, the way generated code writes them.
  expect_identical(
    select(hmp50, dplyr::all_of(c("Body Site", "Age")))$metadata,
    md[c(".sample", "Body Site", "Age")] )
  expect_identical(
    select(hmp50, -dplyr::all_of(c("Body Site", "Age")))$metadata,
    md[c(".sample", "BMI", "Sex")] )
  expect_identical(names(sel(dplyr::any_of(c("Age", "Nope")))), c(".sample", "Age"))

  # Negative selection.
  expect_identical(names(sel(-c(BMI, Sex))), c(".sample", "Age", "Body Site"))
  expect_identical(names(sel(-c(`Body Site`))), c(".sample", "Age", "BMI", "Sex"))
  expect_identical(names(sel(!Age)), c(".sample", "BMI", "Body Site", "Sex"))

  # Helpers.
  expect_identical(names(sel(dplyr::starts_with("B"))), c(".sample", "BMI", "Body Site"))
  expect_identical(names(sel(dplyr::where(is.numeric))), c(".sample", "Age", "BMI"))
  expect_identical(names(sel(Sex, dplyr::everything())), c(".sample", "Sex", "Age", "BMI", "Body Site"))

  # Renaming and reordering.
  b <- sel(Years = Age, Site = `Body Site`)
  expect_identical(names(b), c(".sample", "Years", "Site"))
  expect_identical(b$Years, md$Age)
  expect_identical(b$Site, md$`Body Site`)

  # .sample is always kept, and first.
  expect_identical(names(sel()), ".sample")
  expect_identical(names(sel(Age, .sample)), c(".sample", "Age"))
  expect_identical(names(sel(-.sample)), names(md))
  expect_identical(names(sel(!.sample)), names(md))
  expect_identical(names(sel(-c(.sample, Age))), c(".sample", "BMI", "Body Site", "Sex"))
  expect_identical(select(hmp50)$samples, hmp50$samples)
  expect_error(select(hmp50, id = .sample), "can't be renamed")

  # Unknown fields, as dplyr says.
  expect_error(select(hmp50, Nope))
})


test_that("select() takes positive selections of any field names, as scripts write them", {

  b <- mutate(hmp50, '2nd visit' = Age + 1, 'if' = BMI > 25, 'a-b' = Sex)

  # One field; names that aren't syntactic, in backticks; no .sample.
  expect_identical(rbiom::select(b, Age)$fields, c(".sample", "Age"))
  expect_identical(rbiom::select(b, `Body Site`)$fields, c(".sample", "Body Site"))
  x <- rbiom::select(b, `2nd visit`, `if`, `a-b`, `Body Site`)
  expect_identical(x$fields, c(".sample", "2nd visit", "if", "a-b", "Body Site"))
  expect_identical(x$metadata$`2nd visit`, b$metadata$`2nd visit`)

  # The code it records replays.
  expect_match(x$code, 'select(biom, `2nd visit`, `if`, `a-b`, `Body Site`)', fixed = TRUE)
  env <- new.env(parent = globalenv())
  eval(parse(text = x$code), envir = env)
  expect_equal_rbiom(env$biom, x)
})


test_that("select() leaves the rest of the object, and records itself", {

  r <- rarefy(hmp50, depth = 1000)
  b <- select(r, `Body Site`, Age)

  expect_identical(b$samples, r$samples)
  expect_identical(b$counts, r$counts)                       # with mieco's record
  expect_identical(attr(b$counts, '.mieco'), attr(r$counts, '.mieco'))
  expect_false(is.null(attr(b$counts, '.mieco')))
  expect_identical(b$taxonomy, r$taxonomy)
  expect_identical(b$tree, r$tree)
  expect_identical(b$depth, r$depth)
  expect_identical(levels(b$metadata$`Body Site`), levels(r$metadata$`Body Site`))

  # Not modified in place, unless clone = FALSE.
  expect_identical(r$fields, hmp50$fields)
  x <- r$clone()
  select(x, Age, clone = FALSE)
  expect_identical(x$fields, c(".sample", "Age"))

  # The call, with variables inlined, replays.
  fields <- c("Body Site", "Age")
  b <- select(hmp50, -dplyr::all_of(fields))
  expect_match(b$code, 'biom <- select(biom, -dplyr::all_of(c("Body Site", "Age")))', fixed = TRUE)
  b2 <- select(hmp50, `Body Site`, Years = Age)
  expect_match(b2$code, 'biom <- select(biom, `Body Site`, Years = Age)', fixed = TRUE)
  for (x in list(b, b2)) {
    env <- new.env(parent = globalenv())
    eval(parse(text = x$code), envir = env)
    expect_equal_rbiom(env$biom, x)
  }

  # It doesn't change what the methods say.
  expect_identical(attr(b$methods, 'text'), attr(hmp50$methods, 'text'))

  # rbiom::select() works without dplyr attached.
  expect_identical(rbiom::select(hmp50, `Body Site`, Age)$fields, c(".sample", "Body Site", "Age"))
})
