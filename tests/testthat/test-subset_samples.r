
test_that("subset_samples() keeps samples by expressions, as subset() does", {

  md <- hmp50$metadata

  # `subset`, named or not.
  expect_identical(subset_samples(hmp50, Age > 30)$samples, subset(hmp50, Age > 30)$samples)
  expect_identical(subset_samples(hmp50, subset = Age > 30)$samples, md$.sample[md$Age > 30])

  # Each unnamed `...` is another expression; all must hold.
  b <- subset_samples(hmp50, Age > 22, Sex == "Female", BMI < 30)
  expect_identical(b$samples, md$.sample[md$Age > 22 & md$Sex == "Female" & md$BMI < 30])
  expect_identical(b$samples, subset_samples(hmp50, Age > 22 & Sex == "Female" & BMI < 30)$samples)

  # Field names with spaces, in backticks; .sample; variables from the caller.
  sites <- c("Saliva", "Stool")
  b <- subset_samples(hmp50, `Body Site` %in% sites, .sample != "HMP01")
  expect_identical(b$samples, setdiff(md$.sample[md$`Body Site` %in% sites], "HMP01"))
  expect_identical(levels(b$metadata$`Body Site`), sites)

  # A single TRUE keeps all.
  expect_identical(subset_samples(hmp50, TRUE)$samples, hmp50$samples)

  # NA is FALSE, as in subset().
  na <- mutate(hmp50, Age = ifelse(Age > 30, NA, Age))
  expect_identical(subset_samples(na, Age > 20)$samples, subset(na, Age > 20)$samples)
  expect_false(anyNA(subset_samples(na, Age > 20)$metadata$Age))
  expect_identical(subset_samples(na, is.na(Age))$n_samples, sum(md$Age > 30))
})


test_that("subset_samples() mixes expressions with `keep` and `drop`", {

  md <- hmp50$metadata

  b <- subset_samples(hmp50, BMI < 30, Age >= 20,
    keep = list('Body Site' = c("Saliva", "Stool")),
    drop = list(Sex = "Male", Age = list(min = 35)) )

  expect_identical(b$samples, md$.sample[
    md$BMI < 30 & md$Age >= 20 & md$`Body Site` %in% c("Saliva", "Stool") &
    md$Sex != "Male" & md$Age < 35 ])
})



test_that("subset_samples() keeps samples by values and ranges", {

  md <- hmp50$metadata

  b <- subset_samples(hmp50, keep = list('Body Site' = c("Saliva", "Stool")))
  expect_setequal(b$samples, md$.sample[md$`Body Site` %in% c("Saliva", "Stool")])
  expect_identical(levels(b$metadata$`Body Site`), c("Saliva", "Stool"))

  # Every condition in `keep` must be met; ranges include their ends.
  b <- subset_samples(hmp50, keep = list('Body Site' = "Stool", Age = list(min = 22, max = 30)))
  expect_setequal(b$samples, md$.sample[md$`Body Site` == "Stool" & md$Age >= 22 & md$Age <= 30])
  expect_true(all(b$metadata$Age >= 22 & b$metadata$Age <= 30))

  # Either end may be left out.
  expect_true(all(subset_samples(hmp50, keep = list(Age = list(min = 40)))$metadata$Age >= 40))
  expect_true(all(subset_samples(hmp50, keep = list(Age = list(max = 22)))$metadata$Age <= 22))

  # Values are compared as text: numbers and factors alike.
  expect_identical(subset_samples(hmp50, keep = list(Age = c(22, "23")))$n_samples, sum(md$Age %in% 22:23))
  expect_identical(subset_samples(hmp50, keep = list(Sex = factor("Male")))$n_samples, sum(md$Sex == "Male"))

  # Field names as the plotting functions match them.
  expect_identical(subset_samples(hmp50, keep = list(body = "Stool"))$samples, subset_samples(hmp50, keep = list('Body Site' = "Stool"))$samples)

  # Samples keep their order.
  b <- subset_samples(hmp50, keep = list(Sex = "Female"))
  expect_identical(b$samples, md$.sample[md$Sex == "Female"])
})


test_that("subset_samples() drops samples that meet any `drop` condition", {

  md <- hmp50$metadata

  b <- subset_samples(hmp50, drop = list('Body Site' = "Stool", Sex = "Male"))
  expect_setequal(b$samples, md$.sample[md$`Body Site` != "Stool" & md$Sex != "Male"])

  b <- subset_samples(hmp50, keep = list(Sex = "Female"), drop = list(Age = list(min = 30)))
  expect_setequal(b$samples, md$.sample[md$Sex == "Female" & md$Age < 30])
})


test_that("subset_samples(): a missing value meets no condition", {

  b <- mutate(hmp50, Age = ifelse(Age > 30, NA, Age), Sex = replace(Sex, 1:3, NA))
  md <- b$metadata

  # `keep` leaves them out ...
  k <- subset_samples(b, keep = list(Age = list(min = 25)))
  expect_false(anyNA(k$metadata$Age))
  expect_setequal(k$samples, md$.sample[!is.na(md$Age) & md$Age >= 25])

  # ... and `drop`, its inverse, keeps them.
  d <- subset_samples(b, drop = list(Age = list(min = 25)))
  expect_setequal(d$samples, md$.sample[is.na(md$Age) | md$Age < 25])
  expect_setequal(c(k$samples, d$samples), b$samples)

  expect_identical(subset_samples(b, keep = list(Sex = "Female"))$n_samples, sum(md$Sex == "Female", na.rm = TRUE))
  expect_identical(subset_samples(b, drop = list(Sex = "Female"))$n_samples, sum(md$Sex != "Female" | is.na(md$Sex)))

  # Values that aren't numbers match no range.
  c2 <- mutate(hmp50, Code = ifelse(Age > 30, "old", as.character(Age)))
  expect_identical(subset_samples(c2, keep = list(Code = list(max = 100)))$n_samples, sum(hmp50$metadata$Age <= 30))
})


test_that("subset_samples() updates every part of the object", {

  b <- subset_samples(hmp50, keep = list('Body Site' = "Saliva"), drop = list(Sex = "Male"))

  expect_identical(b$metadata$.sample, b$samples)
  expect_identical(colnames(b$counts), b$samples)
  expect_identical(levels(b$metadata$`Body Site`), "Saliva")
  expect_identical(levels(b$metadata$Sex), "Female")

  # OTUs that none of the samples kept has are gone, from the taxonomy and
  # the tree too.
  expect_true(all(Matrix::rowSums(b$counts) > 0))
  expect_identical(b$taxonomy$.otu, b$otus)
  expect_setequal(b$tree$tip.label, b$otus)
  expect_lt(b$n_otus, hmp50$n_otus)

  # Nothing to subset by: the object as it is, with its history.
  expect_identical(subset_samples(hmp50)$hash, hmp50$hash)
  expect_identical(subset_samples(hmp50)$code, hmp50$code)
  expect_identical(subset_samples(hmp50, keep = list(), drop = NULL)$samples, hmp50$samples)
  expect_identical(subset_samples(hmp50, NULL)$samples, hmp50$samples)

  # The original is untouched, unless clone = FALSE.
  expect_identical(hmp50$n_samples, 50L)
  h <- hmp50$clone()
  subset_samples(h, keep = list(Sex = "Male"), clone = FALSE)
  expect_identical(h$n_samples, sum(hmp50$metadata$Sex == "Male"))
})


test_that("subset_samples() records a call that replays", {

  # Expressions as written, with variables from the caller inlined.
  cutoff <- 30
  b <- subset_samples(hmp50, `Body Site` == "Stool", Age < cutoff, keep = list(Sex = "Female"), drop = list(BMI = list(max = 20)))
  expect_match(b$code, 'subset_samples(biom, `Body Site` == "Stool", Age < 30, keep = list(Sex = "Female"), drop = list(BMI = list(max = 20)))', fixed = TRUE)
  env <- new.env(parent = globalenv())
  eval(parse(text = b$code), envir = env)
  expect_equal_rbiom(env$biom, b)
  expect_match(
    object = as.character(b$methods),
    regexp = "Samples were restricted to those satisfying Body Site == \"Stool\" and Age < 30; samples were kept whose Sex was 'Female'; samples whose BMI was at most 20 were excluded.",
    fixed  = TRUE )

  field <- "Body Site"
  sites <- c("Saliva", "Stool")
  b     <- subset_samples(hmp50, keep = setNames(list(sites, list(min = 20, max = 40)), c(field, "Age")), drop = list(Sex = "Male"))

  expect_match(b$code, 'subset_samples(biom, keep = list(`Body Site` = c("Saliva", "Stool"), Age = list(min = 20, max = 40)), drop = list(Sex = "Male"))', fixed = TRUE)

  env <- new.env(parent = globalenv())
  eval(parse(text = b$code), envir = env)
  expect_equal_rbiom(env$biom, b)

  expect_match(
    object = as.character(b$methods),
    regexp = "Samples were kept whose Body Site was 'Saliva' or 'Stool' and whose Age was between 20 and 40; samples whose Sex was 'Male' were excluded.",
    fixed  = TRUE )
})


test_that("subset_samples() errors", {

  # Named arguments in `...` aren't conditions.
  expect_error(subset_samples(hmp50, Age = 25),                 "write `Age == ...`")
  expect_error(subset_samples(hmp50, Keep = list(Sex = "Male")), "Did you mean `keep = `")
  expect_error(subset_samples(hmp50, Age > 20, foo = TRUE),     "unnamed expressions")

  # Expressions must give one logical value per sample.
  expect_error(subset_samples(hmp50, Age + 1),                  "logical vector with one value per sample")
  expect_error(subset_samples(hmp50, c(TRUE, FALSE)),           "logical vector with one value per sample")
  expect_error(subset_samples(hmp50, Age > 1000),               "No samples meet")

  expect_error(subset_samples(hmp50, keep = "Saliva"),                       "list of conditions")
  expect_error(subset_samples(hmp50, keep = list("Saliva")),                 "named by a metadata field")
  expect_error(subset_samples(hmp50, keep = list(Nope = "x")),               "doesn't have")
  expect_error(subset_samples(hmp50, keep = list(Age = list(lo = 1))),       "a range")
  expect_error(subset_samples(hmp50, keep = list(Age = list(min = "a"))),    "single number")
  expect_error(subset_samples(hmp50, keep = list(Age = list(min = 5, max = 1))), "above its `max`")
  expect_error(subset_samples(hmp50, keep = list(Sex = character(0))),       "one or more values")
  expect_error(subset_samples(hmp50, keep = list(Sex = "M", sex = "F")),     "more than one condition")
  expect_error(subset_samples(hmp50, keep = list(Sex = "Nobody")),           "No samples meet")
  expect_error(subset_samples(hmp50, drop = list(Age = list(min = 0))),      "No samples meet")
})
