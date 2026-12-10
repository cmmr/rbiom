
test_that("biom_rollup() sums counts to a rank, as taxa_matrix() does", {

  for (unc in c("singly", "grouped", "drop")) {

    g   <- biom_rollup(hmp50, "Genus", unc = unc)
    ref <- taxa_matrix(hmp50, "Genus", unc = unc, sparse = TRUE)
    ref <- ref[, Matrix::colSums(ref) > 0, drop = FALSE]

    expect_s3_class(g, 'rbiom')
    expect_identical(g$otus, rownames(ref))
    expect_equal(as.matrix(g$counts), as.matrix(ref)[rownames(ref), g$samples], ignore_attr = TRUE)
  }

  # No counts are lost unless unclassified OTUs are dropped.
  g <- biom_rollup(hmp50, "Genus")
  expect_equal(sample_sums(g), sample_sums(hmp50))
  expect_identical(g$depth, hmp50$depth)

  # Names and positions, as elsewhere.
  expect_identical(biom_rollup(hmp50, "phy")$otus, biom_rollup(hmp50, 2)$otus)
  expect_identical(biom_rollup(hmp50, -1)$otus, g$otus)
})


test_that("biom_rollup() keeps the metadata and a taxonomy of the ranks summed to", {

  b <- keep_samples(hmp50, keep = list('Body Site' = c("Saliva", "Stool")))
  g <- biom_rollup(b, "Family")

  expect_identical(g$metadata, b$metadata)
  expect_identical(g$samples, b$samples)
  expect_identical(g$id, b$id)
  expect_identical(g$comment, b$comment)

  expect_identical(g$ranks, c(".otu", "Kingdom", "Phylum", "Class", "Order", "Family"))
  expect_identical(as.character(g$taxonomy$Family), g$otus)
  expect_null(g$tree)
  expect_null(g$sequences)

  # Each family's higher ranks are those of its OTUs.
  map <- taxa_map(b, "Phylum")
  fam <- taxa_map(b, "Family")
  for (f in head(g$otus, 20))
    expect_true(as.character(g$taxonomy$Phylum[g$taxonomy$.otu == f]) %in% as.character(map[names(fam)[fam == f]]))

  # Summing further gives the same as summing at once.
  p <- biom_rollup(g, "Phylum")
  expect_equal(as.matrix(p), as.matrix(biom_rollup(b, "Phylum")))

  # taxa_map() gives each taxon's group at a higher rank.
  expect_identical(names(taxa_map(g, "Phylum")), g$otus)

  # The original is untouched.
  expect_identical(b$n_otus, hmp50$n_otus - sum(Matrix::rowSums(hmp50$counts[, b$samples]) == 0))
  expect_false(is.null(b$tree))
})


test_that("biom_rollup(unc = 'drop') removes samples left without counts", {

  b <- hmp50$clone()
  tx <- b$taxonomy
  only <- names(which(b$counts[, "HMP01"] > 0))
  tx$Genus[tx$.otu %in% only] <- NA
  b$taxonomy <- tx

  d <- biom_rollup(b, "Genus", unc = "drop")
  expect_false("HMP01" %in% d$samples)
  expect_false("HMP01" %in% d$metadata$.sample)
  expect_true("HMP01" %in% biom_rollup(b, "Genus")$samples)
})


test_that("biom_rollup() records a call that replays, and describes it", {

  g <- biom_rollup(hmp50, "Phylum", unc = "grouped")
  expect_match(g$code, 'biom_rollup(biom, rank = "Phylum", unc = "grouped")', fixed = TRUE)

  env <- new.env(parent = globalenv())
  eval(parse(text = g$code), envir = env)
  expect_equal_rbiom(env$biom, g)

  expect_match(as.character(g$methods), "OTU counts were summed by Phylum; OTUs without a Phylum name were summed by their lowest named rank.", fixed = TRUE)
  expect_match(as.character(biom_rollup(hmp50, "Genus")$methods), "OTU counts were summed by Genus; OTUs without a Genus name were kept as taxa of their own.", fixed = TRUE)
})


test_that("biom_rollup() to OTUs, and without ranks", {

  o <- biom_rollup(hmp50, ".otu")
  expect_equal(as.matrix(o), as.matrix(hmp50))
  expect_false(is.null(o$tree))

  bare <- as_rbiom(list(counts = hmp50$counts))
  expect_identical(bare$ranks, ".otu")
  expect_error(biom_rollup(bare, "Genus"), "no taxonomic ranks")
  expect_equal(as.matrix(biom_rollup(bare, ".otu")), as.matrix(bare))

  expect_error(biom_rollup(hmp50, "Species"), "Invalid `rank`")
  expect_error(biom_rollup(hmp50, "Genus", unc = "zz"))
})
