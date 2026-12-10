
# A dataset prepared as a generated script prepares one, then handed to
# mieco's functions as their `counts`.
prepared <- function () {
  biom <- keep_samples(
    biom = hmp50,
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


test_that("mieco::count_rollup() of an rbiom object matches biom_rollup()", {

  biom <- prepared()

  cr <- mieco::count_rollup(biom, "Phylum")
  br <- biom_rollup(biom, "Phylum", unc = "asis")

  # Samples stay columns, as in rbiom.
  expect_identical(colnames(cr), biom$samples)
  expect_setequal(rownames(cr), br$otus)
  expect_equal(as.matrix(cr)[br$otus, br$samples], as.matrix(br$counts), ignore_attr = TRUE)

  # And biom_rollup()'s object is itself a table that mieco takes.
  g <- biom_rollup(biom, "Genus")
  expect_identical(attr(mieco::bray(g), 'Labels'), g$samples)
})


test_that("rarefy() keeps mieco's record of the step, as mieco::rarefy() makes it", {

  mtx <- t(as.matrix(hmp50$counts))   # samples in rows, as mieco takes them

  r  <- rarefy(hmp50, depth = 1000, seed = 3)
  m  <- mieco::rarefy(mtx, depth = 1000, seed = 3, warn = FALSE)
  expect_identical(attr(r$counts, '.mieco'), attr(m, '.mieco'))

  # An automatic depth is recorded as mieco records it.
  r <- rarefy(hmp50)
  m <- suppressMessages(mieco::rarefy(mtx, warn = FALSE))
  expect_identical(attr(r$counts, '.mieco'), attr(m, '.mieco'))
  expect_identical(attr(r$counts, '.mieco')$norm, "rarefy")

  # mieco's results from the counts continue the history: the methods text
  # says how they were rarefied.
  r  <- rarefy(hmp50, depth = 1000, seed = 3)
  m  <- mieco::rarefy(mtx, depth = 1000, seed = 3, warn = FALSE)
  txt <- mieco::methods_text(mieco::bray(r$counts, margin = 2L))[["text"]]
  expect_match(txt, "Counts were rarefied to an even sampling depth (rarefy(depth = 1000, seed = 3))", fixed = TRUE)
  expect_identical(
    attr(mieco::bray(r$counts, margin = 2L), '.mieco')$history[[1]],
    attr(mieco::bray(m), '.mieco')$history[[1]] )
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
  expect_null(attr(keep_samples(r, keep = list(Sex = "Female"))$counts, '.mieco'))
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
  expect_null(attr(keep_samples(hmp50, keep = list(Sex = "Female"))$counts, '.mieco'))
})


test_that("biom_rollup() adds mieco::count_rollup()'s step to the record", {

  # As the first step: what mieco::count_rollup(biom, "Phylum") records.
  g <- biom_rollup(hmp50, "Phylum")
  expect_identical(
    attr(g$counts, '.mieco')$history,
    attr(mieco::count_rollup(hmp50, "Phylum"), '.mieco')$history )

  # After rarefying: rarefy's record, then the step; still rarefied counts.
  r   <- rarefy(hmp50, depth = 1000, seed = 3)
  rec <- attr(biom_rollup(r, "Phylum")$counts, '.mieco')
  expect_identical(rec$fn, "count_rollup")
  expect_identical(rec$norm, "rarefy")
  expect_identical(rec$history[[1]], attr(r$counts, '.mieco')$history[[1]])
  expect_identical(rec$history[[2]], list(fn = "count_rollup", args = list(feature_groups = "Phylum"), omitted = "counts"))

  # Rarefying the summed counts continues the history.
  rec <- attr(rarefy(g, depth = 1000)$counts, '.mieco')
  expect_identical(vapply(rec$history, `[[`, "", "fn"), c("count_rollup", "rarefy"))

  txt <- mieco::methods_text(mieco::bray(rarefy(g, depth = 1000)$counts, margin = 2L))[["text"]]
  expect_match(txt, "The counts of the features in each group were summed (count_rollup(feature_groups = 'Phylum')). Counts were rarefied", fixed = TRUE)
})


test_that("mieco's results from a rarefied rbiom object say what the matrix route says", {

  # mieco takes an rbiom object's history from attr(biom$counts, ".mieco"),
  # as it takes a table's from attr(x, ".mieco").
  mtx <- t(as.matrix(hmp50$counts))
  mt  <- function (x) mieco::methods_text(x)[["text"]]
  hx  <- function (x) attr(x, '.mieco')$history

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
  expect_identical(attr(mieco::rarefy(r, depth = 500, warn = FALSE), '.mieco'), attr(again_m, '.mieco'))
  expect_identical(attr(rarefy(r, depth = 500)$counts, '.mieco'), attr(again_m, '.mieco'))

  # Summed to a rank, then rarefied: both steps are described.
  g <- rarefy(biom_rollup(hmp50, "Phylum"), depth = 1000)
  expect_match(mt(mieco::bray(g)), "The counts of the features in each group were summed (count_rollup(feature_groups = 'Phylum')). Counts were rarefied", fixed = TRUE)

  # Without a record (a subset of the rarefied counts), only the step itself.
  s <- keep_samples(r, keep = list(Sex = "Female"))
  expect_identical(vapply(hx(mieco::bray(s)), `[[`, "", "fn"), "bray")
})
