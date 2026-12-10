
replay_biom <- function (b) {
  env <- new.env(parent = globalenv())
  eval(parse(text = b$code), envir = env)
  env$biom
}


test_that("rarefy", {

  skip_on_cran()

  mtx <- min5$counts

  expect_error(suppressWarnings(mtx_rarefy(mtx, margin = 2L, depth = 1:2)))
  expect_error(suppressWarnings(mtx_rarefy(mtx, margin = 2L, depth = 1.5)))
  expect_error(suppressWarnings(mtx_rarefy(mtx, margin = 2L, seed = 1.5)))

  expect_warning(mtx_rarefy(mtx, margin = 1L))
  expect_warning(mtx_rarefy(mtx, margin = 2L))

  expect_silent(suggest_rarefy_depth(mtx))

  # The deprecated `upsample` path inflates before rarefying.
  rel <- biom_relativize(min5)$counts
  expect_equal(unname(colSums(suppressWarnings(mtx_rarefy(rel, depth = 500, upsample = 1000)))), rep(500, 5))
})


test_that("rarefy is reproducible and records its depth and seed", {

  h5 <- hmp50[1:5]
  r1 <- rarefy(h5, depth = 1000, seed = 7)
  r2 <- rarefy(h5, depth = 1000, seed = 7)
  r3 <- rarefy(h5, depth = 1000, seed = 8)
  expect_identical(r1$hash, r2$hash)
  expect_false(identical(r1$hash, r3$hash))
  expect_equal(unname(sample_sums(r1)), rep(1000, 5))
  expect_equal(r1$depth, 1000)

  expect_true(grepl("rarefy(biom, depth = 1000L, seed = 7)", r1$code, fixed = TRUE))
  expect_equal_rbiom(replay_biom(r1), r1)

  # Auto-selected depths are written into the history.
  auto <- rarefy(hmp50)
  expect_true(grepl(sprintf("depth = %dL", suggest_rarefy_depth(hmp50)), auto$code, fixed = TRUE))
  expect_equal_rbiom(replay_biom(auto), auto)

  expect_error(rarefy(biom_relativize(hmp5)), "inflate")
})


test_that("biom_relativize / biom_rescale / biom_inflate", {

  h5  <- hmp50[1:5]
  rel <- biom_relativize(h5)
  expect_true(rel$relative)
  expect_null(rel$depth)
  expect_equal(unname(sample_sums(rel)), rep(1, 5))
  expect_equal_rbiom(replay_biom(rel), rel)

  rs <- biom_rescale(h5, range = c(0, 100))
  expect_equal(unname(apply(as.matrix(rs), 2, max)), rep(100, 5))
  expect_true(grepl("biom_rescale(biom, range = c(0, 100))", rs$code, fixed = TRUE))
  expect_equal_rbiom(replay_biom(rs), rs)

  # Integer counts are left alone when no depth is requested.
  inf <- biom_inflate(h5)
  expect_equal(as.matrix(inf), as.matrix(h5))

  inf <- biom_inflate(rel, depth = 1000)
  expect_equal(unname(sample_sums(inf)), rep(1000, 5))
  expect_equal_rbiom(replay_biom(inf), inf)

  inf <- biom_inflate(rel)
  expect_false(any(inf$counts@x %% 1 != 0))
  expect_true(all(sample_sums(inf) > 1))

  inf <- rarefy(rel, depth = 500, inflate = TRUE)
  expect_equal(unname(sample_sums(inf)), rep(500, 5))
  expect_equal_rbiom(replay_biom(inf), inf)
})


test_that("biom_inflate recovers counts divided by a constant, and proportions", {

  # Whole multiples of each sample's smallest value give exact depths, on
  # any scale (the atima report: counts / 4 inflated to a median depth of 3).
  m     <- as.matrix(hmp50$counts)
  depth <- stats::setNames(as.integer(sample_sums(hmp50)), hmp50$samples)

  for (x in list(m / 4, m * 2.5, sweep(m, 2, colSums(m), "/"))) {
    b <- as_rbiom(list(counts = x))
    expect_identical(suggest_inflate_depths(b), depth)
    expect_equal(as.matrix(biom_inflate(b)$counts), m)
  }
  expect_equal(as.matrix(biom_inflate(biom_relativize(hmp50))$counts), m)

  # Otherwise the heuristic estimates depths from proportions, so the scale
  # of the values doesn't matter.
  set.seed(1)
  noisy <- m * (1 + 1e-4 * matrix(stats::runif(length(m)), nrow(m)))
  est   <- suggest_inflate_depths(as_rbiom(list(counts = noisy)))
  expect_identical(suggest_inflate_depths(as_rbiom(list(counts = noisy / 4))), est)
  expect_true(all(est > 10))
  expect_false(identical(est, depth))
})


test_that("suggest_inflate_depths handles uninformative samples", {

  # Integer counts: the current sums.
  expect_equal(unname(suggest_inflate_depths(hmp5)), unname(sample_sums(hmp5)))

  # A sample with a single feature gets a depth too.
  counts <- as.matrix(biom_relativize(hmp5)$counts)
  counts <- cbind(counts, Solo = c(1, rep(0, nrow(counts) - 1)))
  depths <- suggest_inflate_depths(as_rbiom(counts))
  expect_false(anyNA(depths))
  expect_true(all(depths >= 1))

  expect_equal(unname(sample_sums(rarefy(as_rbiom(counts), depth = 100, inflate = TRUE))), rep(100, 6))
})


test_that("rarefy() is mieco::rarefy() applied to the samples", {

  h <- hmp50[1:10]
  r <- rarefy(h, depth = 900, seed = 3)

  # The same counts as mieco gives, samples in rows or in columns.
  ref <- mieco::rarefy(t(as.matrix(h$counts)), depth = 900, seed = 3, warn = FALSE)
  ref <- t(unclass(ref))
  ref <- ref[rowSums(ref) > 0, , drop = FALSE]
  expect_equal(as.matrix(r$counts), ref[rownames(r$counts), colnames(r$counts)], ignore_attr = TRUE)

  # mieco's record of the step is kept with the counts.
  expect_identical(attr(r$counts, '.mieco')$fn, "rarefy")

  # "auto" (the default) and NULL choose mieco's automatic depth.
  sums <- sample_sums(hmp50)
  auto <- suppressMessages(mieco::rarefy(t(as.matrix(hmp50$counts)), depth = "auto", warn = FALSE))
  expect_identical(suggest_rarefy_depth(hmp50), as.integer(unique(rowSums(auto))))
  expect_identical(formals(rarefy)$depth, "auto")
  expect_equal(rarefy(hmp50)$depth, suggest_rarefy_depth(hmp50))
  expect_identical(rarefy(hmp50, depth = NULL)$hash, rarefy(hmp50)$hash)
  expect_identical(rarefy(hmp50, depth = "Auto")$hash, rarefy(hmp50)$hash)
  expect_true(grepl(sprintf("rarefy(biom, depth = %dL)", suggest_rarefy_depth(hmp50)), rarefy(hmp50)$code, fixed = TRUE))

  expect_error(rarefy(hmp50, depth = "most"), '"auto" or an integer')
  expect_error(rarefy(hmp50, depth = 0),      "between 1 and Inf")
  expect_error(rarefy(hmp50, depth = 1e7),    "No sample has 10000000 or more observations")
  expect_error(fn_check("rarefy", list(depth = "most"), hmp50), '"auto" or an integer')
  expect_identical(fn_check("rarefy", list(depth = "auto"), hmp50), list(depth = "auto"))

  # The methods name mieco.
  expect_match(attr(r$methods, 'text'), "mieco", fixed = TRUE)
})


test_that("samples that rarefying leaves out leave the whole object", {

  depth <- 1000
  sums  <- sample_sums(hmp50)
  gone  <- names(sums)[sums < depth]
  expect_true(length(gone) > 0)

  # A field whose "low" level only the samples left out have.
  b <- mutate(hmp50, Group = factor(ifelse(.sample %in% gone, "low", "high"), levels = c("high", "low")))
  expect_identical(levels(b$metadata$Group), c("high", "low"))

  r <- rarefy(b, depth = depth)

  expect_identical(r$samples, setdiff(b$samples, gone))
  expect_identical(colnames(r$counts), r$samples)
  expect_identical(r$metadata$.sample, r$samples)
  expect_equal(unname(sample_sums(r)), rep(depth, r$n_samples))

  # Factor fields keep only the levels that the samples left have, in the
  # same order.
  for (field in c("Body Site", "Sex", "Group")) {
    x <- r$metadata[[field]]
    expect_identical(levels(x), intersect(levels(b$metadata[[field]]), as.character(x)), label = field)
  }
  expect_identical(levels(r$metadata$Group), "high")

  # OTUs that no sample has after rarefying are gone from the taxonomy,
  # sequences, and tree.
  expect_true(all(Matrix::rowSums(r$counts) > 0))
  expect_identical(r$taxonomy$.otu, r$otus)
  expect_setequal(r$tree$tip.label, r$otus)
})
