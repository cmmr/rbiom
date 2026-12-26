test_that("import_table", {

  file_csv  <- tempfile(fileext = '.csv')
  file_tsv  <- tempfile(fileext = '.tsv')
  on.exit(unlink(c(file_csv, file_tsv)))

  write_delim_file(hmp5$metadata, file_csv, sep = ",")
  expect_equal_tibble(import_metadata(file_csv, sids = hmp5$samples), hmp5$metadata)

  write_delim_file(hmp5$taxonomy, file_tsv, sep = "\t")
  expect_equal_tibble(import_taxonomy(file_tsv, otus = hmp5$otus), hmp5$taxonomy)

  skip_on_cran()


  file_xlsx <- tempfile(fileext = '.xlsx')
  file_json <- tempfile(fileext = '.json')
  on.exit(unlink(c(file_xlsx, file_json)), add = TRUE)

  if (requireNamespace('openxlsx', quietly = TRUE) && requireNamespace('readxl', quietly = TRUE)) {
    openxlsx::write.xlsx(hmp5$metadata, file_xlsx, overwrite = TRUE)
    expect_equal_tibble(import_metadata(file_xlsx, sids = hmp5$samples), hmp5$metadata)
  }

  jsonlite::write_json(hmp5$metadata, file_json)
  expect_equal_tibble(import_metadata(file_json, sids = hmp5$samples), hmp5$metadata)

  # as literal strings of data instead of file names. Not in the
  # variables that unlink() is given above: it then deleted this test file.
  text_csv  <- readChar(file_csv,  file.size(file_csv))
  text_tsv  <- readChar(file_tsv,  file.size(file_tsv))
  text_json <- readChar(file_json, file.size(file_json))
  expect_equal_tibble(import_metadata(text_csv,  sids = hmp5$samples), hmp5$metadata)
  expect_equal_tibble(import_taxonomy(text_tsv,  otus = hmp5$otus),    hmp5$taxonomy)
  expect_equal_tibble(import_metadata(text_json, sids = hmp5$samples), hmp5$metadata)

  # Duplicated column names.
  expect_error(import_table(sub("BMI", "Age", text_csv, fixed = TRUE)))

  # Return tibble with just sample or OTU names.
  expect_equal_tibble(import_metadata(NULL, sids = hmp5$samples), hmp5$metadata[,1])
  expect_equal_tibble(import_taxonomy(NULL, otus = hmp5$otus),    hmp5$taxonomy[,1])

  # Sample / OTU names under a non-standard column name / position.
  x <- relocate(rename(hmp5$metadata, sample = .sample), sample, .after = BMI)
  y <- relocate(rename(hmp5$taxonomy, otu    = .otu),    otu,    .after = Kingdom)
  expect_equal_tibble(import_metadata(x, sids = hmp5$samples), hmp5$metadata)
  expect_equal_tibble(import_taxonomy(y, otus = hmp5$otus),    hmp5$taxonomy)

  # Sample / OTU names in rownames()
  x <- as.data.frame(hmp5$metadata[,-1]); rownames(x) <- hmp5$samples
  y <- as.data.frame(hmp5$taxonomy)[,-1]; rownames(y) <- hmp5$otus
  expect_equal_tibble(import_metadata(x, sids = hmp5$samples), hmp5$metadata)
  expect_equal_tibble(import_taxonomy(y, otus = hmp5$otus),    hmp5$taxonomy)

  # Missing or overabundant row ids.
  x <- as.data.frame(hmp5$metadata); rownames(x) <- rev(x[[1]])
  y <- as.data.frame(hmp5$taxonomy); rownames(y) <- rev(y[[1]])
  expect_error(import_metadata(x, sids = hmp5$samples))
  expect_error(import_taxonomy(y, otus = hmp5$otus))
  expect_error(import_metadata(hmp5$metadata[,-1], sids = hmp5$samples))
  expect_error(import_taxonomy(hmp5$taxonomy[,-1], otus = hmp5$otus))

  # Bad column name.
  x <- rename(hmp5$metadata, .BMI     = BMI)
  y <- rename(hmp5$taxonomy, .Kingdom = Kingdom)
  expect_error(import_metadata(x, sids = hmp5$samples))
  expect_error(import_taxonomy(y, otus = hmp5$otus))

  # No overlap in row ids.
  x <- mutate(hmp5$metadata, .sample = paste0('x', .sample))
  y <- mutate(hmp5$taxonomy,    .otu = paste0('x', .otu))
  expect_error(import_metadata(x, sids = hmp5$samples))
  expect_error(import_taxonomy(y, otus = hmp5$otus))

  # Incomplete overlap in row ids.
  expect_warning(import_metadata(hmp5$metadata, sids = hmp5$samples[-1]))
  expect_warning(import_taxonomy(hmp5$taxonomy, otus = hmp5$otus[-1]))
  expect_warning(import_metadata(hmp5$metadata, sids = c('x', hmp5$samples)))
  expect_warning(import_taxonomy(hmp5$taxonomy, otus = c('x', hmp5$otus)))

  # Duplicate row ids with different metadata.
  x <- hmp5$metadata; x$.sample[[1]] <- x$.sample[[2]]
  y <- hmp5$taxonomy; y$.otu[[1]]    <- y$.otu[[2]]
  expect_warning(import_metadata(x, sids = hmp5$samples[-1]))
  expect_warning(import_taxonomy(y, otus = hmp5$otus[-1]))

  # Duplicate row ids with identical metadata, quietly merged.
  x <- rbind(hmp5$metadata, hmp5$metadata)
  y <- rbind(hmp5$taxonomy, hmp5$taxonomy[1:5,])
  expect_equal_tibble(import_metadata(x,     sids = hmp5$samples), hmp5$metadata)
  expect_equal_tibble(import_taxonomy(y,     otus = hmp5$otus),    hmp5$taxonomy)
  expect_equal_tibble(import_metadata(x[,1], sids = hmp5$samples), hmp5$metadata[,1])
  expect_equal_tibble(import_taxonomy(y[,1], otus = hmp5$otus),    hmp5$taxonomy[,1])

})


test_that("text files: separators, typing, and sample column detection", {

  skip_on_cran()

  f <- tempfile(fileext = ".txt")
  on.exit(unlink(f), add = TRUE)
  sids <- c("1.10", "2.20", "007")

  # Numeric-looking sample IDs stay character; other columns are typed.
  # A UTF-8 BOM, 'Body Site' header, a '#' in a value, and an apostrophe.
  writeLines(c(
    "﻿sample_id\tAge\tBody Site\tflag\twhen\tcode",
    "1.10\t22.0\tStool #1\tTRUE\t2020-01-02\t007",
    "2.20\t31\tO'Neil\tfalse\t2021-12-31\t008",
    "007\tNA\t\tNA\t\t009" ), f, useBytes = TRUE)

  x <- expect_silent(import_metadata(f, sids = sids))
  expect_identical(x$.sample, sids)
  expect_identical(names(x), c(".sample", "Age", "Body Site", "flag", "when", "code"))
  expect_identical(x$Age,  c(22, 31, NA))
  expect_identical(x$flag, c(TRUE, FALSE, NA))
  expect_identical(x$when, as.Date(c("2020-01-02", "2021-12-31", NA)))
  expect_identical(as.character(x$`Body Site`), c("Stool #1", "O'Neil", NA))
  expect_identical(as.character(x$code), c("007", "008", "009"))

  # Comma and semicolon separators; '#SampleID' header; QIIME 2 types line.
  writeLines(c("#SampleID,Age", "1.10,1", "2.20,2", "007,3"), f)
  expect_identical(import_metadata(f, sids = sids)$Age, c(1, 2, 3))

  writeLines(c("sample-id;Age", "#q2:types;numeric", "1.10;1", "2.20;2", "007;3"), f)
  expect_identical(import_metadata(f, sids = sids)$Age, c(1, 2, 3))

  # Quoted fields with embedded separators and doubled quotes.
  writeLines(c('id,Site', '"1.10","a, b"', '"2.20","say ""hi"""', '007,c'), f)
  x <- import_metadata(f, sids = sids)
  expect_identical(as.character(x$Site), c("a, b", 'say "hi"', "c"))

  # The exact-name column wins over an earlier overlapping column.
  df <- data.frame(other = c("1.10", "x", "y"), Sample = sids, v = 1:3, check.names = FALSE)
  expect_identical(import_metadata(df, sids = sids)$.sample, sids)

  # Ambiguous: two unnamed candidates.
  df <- data.frame(a = sids, b = rev(sids), check.names = FALSE)
  expect_error(import_metadata(df, sids = sids), "Candidate")

  # Row names in a header with one fewer field.
  writeLines(c("Age\tSex", "1.10\t5\tF", "2.20\t6\tM", "007\t7\tF"), f)
  x <- expect_silent(import_metadata(f, sids = sids))
  expect_identical(x$.sample, sids)
  expect_identical(x$Age, c(5, 6, 7))
})


test_that("QIIME 2 taxonomy with a single lineage column", {

  otus <- c("asv1", "asv2", "asv3")

  tx <- data.frame(
    'Feature ID' = otus,
    'Taxon'      = c("k__Bacteria; p__Firmicutes; c__Bacilli", "k__Bacteria; p__Bacteroidota", "Unassigned"),
    'Confidence' = c(0.99, 0.8, 0.1),
    check.names  = FALSE )

  x <- expect_silent(import_taxonomy(tx, otus = otus))
  expect_identical(names(x), c(".otu", "Level.1", "Level.2", "Level.3"))
  expect_identical(as.character(x$Level.1), c("k__Bacteria", "k__Bacteria", "Unassigned"))
  expect_identical(as.character(x$Level.2), c("p__Firmicutes", "p__Bacteroidota", NA))
  expect_identical(as.character(x$Level.3), c("c__Bacilli", NA, NA))

  f <- tempfile(fileext = ".tsv")
  on.exit(unlink(f), add = TRUE)
  write_delim_file(tx, f)
  expect_equal_tibble(import_taxonomy(f, otus = otus), x)

  # A lone non-lineage column keeps its name.
  tx <- data.frame(.otu = otus, Genus = c("a", "b", NA))
  expect_identical(names(import_taxonomy(tx, otus = otus)), c(".otu", "Genus"))

  # split_lineages keeps trailing empty ranks and NA rows.
  m <- split_lineages(c("a;b;", "a", NA, "", " a | b "))
  expect_identical(dim(m), c(5L, 3L))
  expect_identical(m[1,], c("a", "b", NA))
  expect_identical(m[3,], c(NA_character_, NA, NA))
  expect_identical(m[5,], c("a", "b", NA))
})


test_that("metadata import names the file and explains mismatches", {

  sids <- c("S1", "S2", "S3")
  f    <- tempfile(pattern = "mdfile", fileext = ".tsv")
  on.exit(unlink(f), add = TRUE)

  # Decimal commas: a warning, and the column stays categorical.
  writeLines(c("sample\tpH\tgrp", "S1\t6,5\ta", "S2\t7,1\tb", "S3\t7\ta"), f)
  expect_warning(x <- import_metadata(f, sids), "decimal commas")
  expect_warning(import_metadata(f, sids), "mdfile")
  expect_s3_class(x$pH, "factor")

  # Lists such as "1,2" mixed with words are not flagged.
  writeLines(c("sample\tarms", "S1\t1,2", "S2\tnone", "S3\t1,3"), f)
  expect_silent(import_metadata(f, sids))

  # No sample names in common.
  writeLines(c("sample\tpH", "s1\t6", "s2\t7", "s3\t7"), f)
  expect_error(import_metadata(f, sids), "No matching sample names")
  expect_error(import_metadata(f, sids), "mdfile")
  expect_error(import_metadata(f, sids), 'differ only by case, whitespace, or punctuation: "S1" vs "s1"')

  # Partial match with a near miss.
  writeLines(c("sample\tpH", "S1\t6", "S-2\t7", "S3\t7"), f)
  w <- capture_warnings(x <- import_metadata(f, sids))
  expect_length(w, 2)
  expect_match(w[[1]], "Dropping 1 sample")
  expect_match(w[[1]], "mdfile")
  expect_match(w[[1]], '"S2" vs "S-2"', fixed = TRUE)
  expect_identical(x$.sample, c("S1", "S3"))

  # Names with braces don't break the message.
  expect_error(import_metadata(data.frame(.sample = "{x}", a = 1), "{X}"), 'vs "{x}"', fixed = TRUE)

  # Unrelated names: no hint.
  err <- tryCatch(import_metadata(data.frame(.sample = "a", z = 1), sids), error = conditionMessage)
  expect_false(grepl("differ only by", err))

  # Files that aren't tables.
  expect_error(import_table(test_path('inputs/biom.hdf5')), "not a table")
  writeBin(as.raw(rep(c(0, 200, 7, 255, 31, 129), 50)), f)
  expect_error(import_metadata(f, sids), "binary file")
})


test_that("a column with no name is named, or dropped when it has no values", {

  sids <- c("S1", "S2", "S3")
  f    <- tempfile(pattern = "mdfile", fileext = ".csv")
  on.exit(unlink(f), add = TRUE)

  # A value in a column whose header cell was left blank, as a spreadsheet
  # saves it: the header ends with a comma.
  writeLines(c("Sample,Type,", "S1,d,", "S2,f,contam", "S3,d,blank"), f)
  expect_warning(x <- import_metadata(f, sids), "Giving the unnamed metadata column in .*mdfile.* the name \"Unnamed\"")
  expect_identical(names(x), c(".sample", "Type", "Unnamed"))
  expect_s3_class(x$Unnamed, "factor")
  expect_identical(as.character(x$Unnamed), c(NA, "contam", "blank"))

  # The rbiom object keeps it (and it can be written and read back; below).
  biom <- hmp50[1:5]
  writeLines(c("Sample,Type,", paste0(biom$samples, ",d,", c("", "contam", "", "", "blank"))), f)
  expect_warning(biom$metadata <- f, "the name \"Unnamed\"")
  expect_identical(biom$fields, c(".sample", "Type", "Unnamed"))
  expect_identical(levels(biom$metadata$Unnamed), c("blank", "contam"))

  # One with no values goes, wherever it is. A header of spaces is no name.
  writeLines(c("Sample, ,Type", "S1,,d", "S2,,f", "S3,,d"), f)
  x <- expect_silent(import_metadata(f, sids))
  expect_identical(names(x), c(".sample", "Type"))

  # From a data frame: a column keeps its type, and the new name does not
  # take one that is in use.
  df <- data.frame(Sample = sids, Unnamed = 1:3, z = c(4, 5, 6))
  names(df)[[3]] <- ""
  expect_warning(x <- import_metadata(df, sids), "the name \"Unnamed.1\"", fixed = TRUE)
  expect_identical(names(x), c(".sample", "Unnamed", "Unnamed.1"))
  expect_identical(x$Unnamed.1, c(4, 5, 6))

  # Two of them.
  df <- data.frame(Sample = sids, a = c("p", "q", "r"), b = c(TRUE, FALSE, NA))
  names(df)[2:3] <- " "
  expect_warning(x <- import_metadata(df, sids), "columns the names \"Unnamed\" and \"Unnamed.1\"", fixed = TRUE)
  expect_identical(names(x), c(".sample", "Unnamed", "Unnamed.1"))

  # An unnamed first column is still the sample names.
  writeLines(c(",Type", "S1,d", "S2,f", "S3,d"), f)
  x <- expect_silent(import_metadata(f, sids))
  expect_identical(names(x), c(".sample", "Type"))
  expect_identical(x$.sample, sids)

  # Taxonomy ranks alike.
  otus <- c("otu1", "otu2")
  tx   <- data.frame(.otu = otus, Genus = c("a", "b"), z = c("p", "q"), e = NA)
  names(tx)[3:4] <- ""
  expect_warning(y <- import_taxonomy(tx, otus), "Giving the unnamed taxonomy column the name \"Unnamed\"", fixed = TRUE)
  expect_identical(names(y), c(".otu", "Genus", "Unnamed"))

  # An rbiom object with one can be written as HDF5, and read back.
  skip_old_h5lite()
  h5 <- tempfile(fileext = ".h5")
  on.exit(unlink(h5), add = TRUE)
  write_biom(biom, h5, format = "hdf5")
  expect_identical(read_biom(h5)$fields, c(".sample", "Type", "Unnamed"))
})


test_that("taxonomy from mothur and comma-separated lineages", {

  otus <- paste0("otu", 1:4)
  f    <- tempfile(fileext = ".tsv")
  on.exit(unlink(f), add = TRUE)

  # mothur cons.taxonomy: 'Size' column, confidence scores, trailing ';'.
  writeLines(con = f, c(
    "OTU\tSize\tTaxonomy",
    "otu1\t10\tBacteria(100);Firmicutes(98);Bacilli(98);",
    "otu2\t9\tBacteria(100);Firmicutes(100);Clostridia(87.5);",
    "otu3\t8\tBacteria(100);Bacteroidetes(99);unclassified;",
    "otu4\t7\tArchaea(100);Euryarchaeota(55);Methanobacteria(50);" ))
  x <- expect_silent(import_taxonomy(f, otus = otus))
  expect_identical(names(x), c(".otu", "Level.1", "Level.2", "Level.3"))
  expect_identical(as.character(x$Level.1), c("Bacteria", "Bacteria", "Bacteria", "Archaea"))
  expect_identical(as.character(x$Level.3), c("Bacilli", "Clostridia", "unclassified", "Methanobacteria"))

  # A 'Size' rank that isn't a count is kept.
  tx <- data.frame(.otu = otus, Size = c("big", "big", "small", "small"), Genus = letters[1:4])
  expect_identical(names(import_taxonomy(tx, otus = otus)), c(".otu", "Size", "Genus"))

  # Parentheses that aren't trailing scores are kept.
  tx <- data.frame(.otu = otus, Taxon = c("A;B (x);C(100)", "A;B;C", "A;B;C", "A;B;D"))
  x  <- import_taxonomy(tx, otus = otus)
  expect_identical(as.character(x$Level.2[[1]]), "B (x)")
  expect_identical(as.character(x$Level.3[[1]]), "C")

  # Comma-separated lineages.
  writeLines(con = f, c(
    "OTU\tTaxonomy",
    "otu1\tBacteria,Firmicutes,Bacilli",
    "otu2\tBacteria, Firmicutes, Clostridia",
    "otu3\tBacteria",
    "otu4\tArchaea,Euryarchaeota,Methanobacteria" ))
  x <- expect_silent(import_taxonomy(f, otus = otus))
  expect_identical(names(x), c(".otu", "Level.1", "Level.2", "Level.3"))
  expect_identical(as.character(x$Level.2), c("Firmicutes", "Firmicutes", NA, "Euryarchaeota"))

  # A single rank with the odd comma is left alone.
  tx <- data.frame(.otu = otus, Genus = c("a, b", "c", "d", "e"))
  expect_identical(names(import_taxonomy(tx, otus = otus)), c(".otu", "Genus"))
})
