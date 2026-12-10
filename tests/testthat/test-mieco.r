
# rbiom rarefies with mieco::rarefy(counts, margin = 2): the record lists
# `margin`, which the matrix route (samples in rows) doesn't. Compare the
# records and the methods text without it; all else exactly.
no_margin <- function (rec) {
  if (is.null(rec)) return (NULL)
  drop_m <- function (s) {
    s$args$margin <- NULL
    if (length(s$args) == 0) s$args <- NULL
    s[order(names(s))]
  }
  if (!is.null(rec$history)) rec$history <- lapply(rec$history, drop_m)
  rec[order(names(rec))]
}
text_no_margin <- function (txt) gsub("margin = 2L?(, )?", "", gsub(", margin = 2L?", "", txt))


# A dataset prepared as a generated script prepares one, then handed to
# mieco's functions as their `counts`.
prepared <- function () {
  biom <- subset_samples(
    x    = hmp50,
    keep = list('Body Site' = c("Saliva", "Stool", "Buccal mucosa"), Age = list(max = 35)),
    drop = list(Sex = "Male") )
  rarefy(biom, depth = 1000)
}


test_that("a prepared rbiom object goes straight to mieco", {

  biom <- prepared()
  mtx  <- t(as.matrix(biom$counts))   # samples in rows, as mieco takes them

  # Beta diversity: one distance per pair of the samples kept, labelled by
  # sample, as from the matrix.
  dm <- mieco::bray(biom)
  expect_s3_class(dm, 'dist')
  expect_identical(attr(dm, 'Labels'), biom$samples)
  expect_equal(as.matrix(dm), as.matrix(mieco::bray(mtx)), ignore_attr = TRUE)

  # Alpha diversity: one value per sample, named by sample.
  sh <- mieco::shannon(biom)
  expect_identical(names(sh), biom$samples)
  expect_equal(unname(sh), unname(mieco::shannon(mtx)), ignore_attr = TRUE)

  # The tree comes from the object, pruned to the OTUs left.
  fa <- mieco::faith(biom)
  expect_identical(names(fa), biom$samples)
  expect_equal(fa, mieco::faith(mtx, tree = biom$tree), ignore_attr = TRUE)
  uu <- mieco::unweighted_unifrac(biom)
  expect_identical(attr(uu, 'Labels'), biom$samples)

  # The metadata lines up with the results: its rows are the samples, in
  # order, and its factors have only the groups left.
  md <- biom$metadata
  expect_identical(md$.sample, attr(dm, 'Labels'))
  expect_identical(levels(md$`Body Site`), c("Buccal mucosa", "Saliva", "Stool"))
  expect_identical(levels(md$Sex), "Female")

  kw <- mieco::alpha_kruskal(sh, groups = md$`Body Site`)
  expect_identical(kw$n_groups, 3L)
  expect_identical(kw$n, biom$n_samples)

  pm <- mieco::permanova(dm, groups = md$`Body Site`, permutations = 99)
  expect_s3_class(pm, 'mieco')

  # The metadata by field name, from the object or its table.
  p1 <- mieco::permanova(dm, groups = "Body Site", data = biom,        permutations = 99)
  p2 <- mieco::permanova(dm, groups = "Body Site", data = biom$metadata, permutations = 99)
  expect_equal(as.data.frame(p1), as.data.frame(pm), ignore_attr = TRUE)
  expect_equal(as.data.frame(p2), as.data.frame(pm), ignore_attr = TRUE)
})


test_that("mieco::count_rollup() of a rarefied rbiom object continues its history", {

  biom <- prepared()
  cr   <- mieco::count_rollup(biom, "Phylum")

  # The orientation is mieco's: compare by sample and phylum names.
  mat <- as.matrix(cr)
  if (!setequal(colnames(mat), biom$samples)) mat <- t(mat)
  ref <- taxa_matrix(biom, "Phylum", unc = "asis")
  expect_setequal(colnames(mat), biom$samples)
  expect_setequal(rownames(mat), rownames(ref))
  expect_equal(mat[rownames(ref), biom$samples], unclass(ref)[, biom$samples], ignore_attr = TRUE)

  # The rarefying, then the summing.
  rec <- attr(cr, '.mieco')
  expect_identical(vapply(rec$history, `[[`, "", "fn"), c("rarefy", "count_rollup"))
  expect_identical(rec$history[[1]], attr(biom$counts, '.mieco')$history[[1]])
  expect_identical(rec$history[[2]]$args, list(feature_groups = "Phylum"))
  expect_identical(rec$norm, "rarefy")
  expect_match(
    object = text_no_margin(mieco::methods_text(cr)[["text"]]),
    regexp = "Counts were rarefied to an even sampling depth (rarefy(depth = 1000)). The counts of the features in each group were summed (count_rollup(feature_groups = 'Phylum')).",
    fixed  = TRUE )
})


test_that("rarefy() keeps mieco's record of the step, as mieco::rarefy() makes it", {

  mtx <- t(as.matrix(hmp50$counts))   # samples in rows, as mieco takes them

  r  <- rarefy(hmp50, depth = 1000, seed = 3)
  m  <- mieco::rarefy(mtx, depth = 1000, seed = 3, warn = FALSE)
  expect_identical(no_margin(attr(r$counts, '.mieco')), no_margin(attr(m, '.mieco')))

  # An automatic depth is recorded as mieco records it.
  r <- rarefy(hmp50)
  m <- suppressMessages(mieco::rarefy(mtx, warn = FALSE))
  expect_identical(no_margin(attr(r$counts, '.mieco')), no_margin(attr(m, '.mieco')))
  expect_identical(attr(r$counts, '.mieco')$norm, "rarefy")

  # mieco's results from the counts continue the history: the methods text
  # says how they were rarefied.
  r  <- rarefy(hmp50, depth = 1000, seed = 3)
  m  <- mieco::rarefy(mtx, depth = 1000, seed = 3, warn = FALSE)
  txt <- text_no_margin(mieco::methods_text(mieco::bray(r$counts, margin = 2L))[["text"]])
  expect_match(txt, "Counts were rarefied to an even sampling depth (rarefy(depth = 1000, seed = 3))", fixed = TRUE)
  expect_identical(
    no_margin(list(history = attr(mieco::bray(r$counts, margin = 2L), '.mieco')$history[1])),
    no_margin(list(history = attr(mieco::bray(m), '.mieco')$history[1])) )
})


test_that("the record survives edits that leave the counts alone, and goes when they change", {

  r   <- rarefy(hmp50, depth = 1000, seed = 3)
  rec <- attr(r$counts, '.mieco')

  # Edits that leave the counts as they are.
  expect_identical(attr(mutate(r, Old = Age > 30)$counts, '.mieco'), rec)
  expect_identical(attr(rename(r, Years = "Age")$counts, '.mieco'), rec)
  expect_identical(attr(r$clone()$counts, '.mieco'), rec)
  expect_identical(attr(r[r$samples]$counts, '.mieco'), rec)
  expect_identical(attr(biom_inflate(r)$counts, '.mieco'), rec)

  # A subset of the samples or OTUs, as mieco treats a subset of a table.
  expect_null(attr(subset_samples(r, keep = list(Sex = "Female"))$counts, '.mieco'))
  expect_null(attr(subset(r, Age > 25)$counts, '.mieco'))
  expect_null(attr(r[1:10]$counts, '.mieco'))
  expect_null(attr(r[r$otus[1:100], ]$counts, '.mieco'))

  # Counts changed outside mieco carry no record, so mieco is never told
  # they are rarefied counts.
  x <- r$clone()
  x$counts <- x$counts * 2
  expect_null(attr(x$counts, '.mieco'))
  expect_null(attr(biom_relativize(r)$counts, '.mieco'))

  # Not even when the new counts carry a record of their own.
  x <- hmp50$clone()
  x$counts <- r$counts
  expect_null(attr(x$counts, '.mieco'))
  expect_null(attr(as_rbiom(r$counts)$counts, '.mieco'))

  # Unrarefied data has none.
  expect_null(attr(hmp50$counts, '.mieco'))
  expect_null(attr(subset_samples(hmp50, keep = list(Sex = "Female"))$counts, '.mieco'))
})


test_that("mieco's results from a rarefied rbiom object say what the matrix route says", {

  # mieco takes an rbiom object's history from attr(biom$counts, ".mieco"),
  # as it takes a table's from attr(x, ".mieco").
  mtx <- t(as.matrix(hmp50$counts))
  mt  <- function (x) text_no_margin(mieco::methods_text(x)[["text"]])
  hx  <- function (x) no_margin(list(history = attr(x, '.mieco')$history))$history

  for (seed in c(0, 3)) {

    r <- rarefy(hmp50, depth = 1000, seed = seed)
    m <- mieco::rarefy(mtx, depth = 1000, seed = seed, warn = FALSE)

    expect_identical(mt(mieco::bray(r)),               mt(mieco::bray(m)))
    expect_identical(mt(mieco::pcoa(mieco::bray(r))),  mt(mieco::pcoa(mieco::bray(m))))
    expect_identical(mt(mieco::shannon(r)),            mt(mieco::shannon(m)))
    expect_identical(hx(mieco::bray(r)),               hx(mieco::bray(m)))
    expect_identical(hx(mieco::pcoa(mieco::bray(r))),  hx(mieco::pcoa(mieco::bray(m))))
  }

  expect_match(mt(mieco::bray(r)), "Counts were rarefied to an even sampling depth (rarefy(depth = 1000, seed = 3))", fixed = TRUE)

  # Rarefying again: mieco and rbiom treat it alike, and continue the history.
  again_m <- mieco::rarefy(m, depth = 500, warn = FALSE)
  again_r <- rarefy(r, depth = 500)
  expect_identical(no_margin(attr(again_r$counts, '.mieco')), no_margin(attr(again_m, '.mieco')))
  expect_identical(as.matrix(again_r$counts), t(unclass(again_m))[again_r$otus, again_r$samples], ignore_attr = TRUE)

  # Without a record (a subset of the rarefied counts), only the step itself.
  s <- subset_samples(r, keep = list(Sex = "Female"))
  expect_identical(vapply(hx(mieco::bray(s)), `[[`, "", "fn"), "bray")
})
