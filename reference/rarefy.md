# Rarefy Counts to a Constant Depth

This function reduces the number of observations (reads) in each sample
to a fixed integer value (`depth`). Samples with fewer observations than
the specified depth are discarded.

Rarefaction is a common technique in microbiome analysis used to account
for uneven sequencing effort across samples. By standardizing the
library size, it allows for fair comparisons of alpha and beta diversity
metrics.

The transformation is recorded in the object's history (`biom$code`).

## Usage

``` r
rarefy(
  biom,
  depth = "auto",
  seed = 0L,
  inflate = FALSE,
  clone = TRUE,
  cpus = n_cpus()
)
```

## Arguments

- biom:

  An [rbiom
  object](https://cmmr.github.io/rbiom/reference/rbiom_objects.md), or
  any value accepted by
  [`as_rbiom()`](https://cmmr.github.io/rbiom/reference/as_rbiom.md).

- depth:

  The number of observations to keep per sample: an integer greater than
  0, or `"auto"`.

  - `"auto"` (the default) selects the smallest depth that retains at
    least 10% of the dataset's total abundance, which keeps as many
    samples as possible. See
    [`suggest_rarefy_depth()`](https://cmmr.github.io/rbiom/reference/suggest_rarefy_depth.md)
    for the specific heuristic used. The selected depth is recorded in
    `biom$code`. `NULL` is the same as `"auto"`.

  - Samples with total counts less than `depth` will be dropped from the
    result.

- seed:

  Random seed for selecting which observations to keep. The same `seed`,
  `depth`, and input always give the same result. Must be a non-negative
  integer. Default: `0`

- inflate:

  Logical. Handling for non-integer data (e.g. relative abundances).

  - `FALSE` (Default): The function will error if non-integers are
    detected. Rarefaction requires discrete counts (integers).

  - `TRUE`: The function will automatically rescale (inflate)
    non-integers to integers using
    [`biom_inflate()`](https://cmmr.github.io/rbiom/reference/biom_inflate.md)
    before rarefying. This is useful for 'shoehorning' metagenomic
    relative abundance data into diversity functions that strictly
    require integers.

- clone:

  Create a copy of `biom` before modifying. If `FALSE`, `biom` is
  modified in place as a side-effect. See [speed
  ups](https://cmmr.github.io/rbiom/reference/speed.md) for use cases.
  Default: `TRUE`

- cpus:

  The number of CPUs to use. Set to `NULL` to use all available, or to
  `1` to disable parallel processing. This also bounds R's linear
  algebra library (BLAS): when `cpus` is less than the number of threads
  that library is set to use, it runs on one thread until the call
  returns. See the Multithreading section of
  [rbiom-package](https://cmmr.github.io/rbiom/reference/rbiom-package.md).
  Does not affect results, apart from rounding in the last digits of
  linear algebra (around 1e-15). Default:
  [`ecodive::n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.html)
  (all available cores)

## Value

An [rbiom
object](https://cmmr.github.io/rbiom/reference/rbiom_objects.md).

## Details

Normalizes the library sizes of a dataset by randomly sub-sampling
observations from each sample to a specific depth.

## Engine

The sub-sampling is done by
[`mieco::rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.html),
with the samples as the columns of `biom$counts`: the same `depth` and
`seed` give the same counts as
`mieco::rarefy(t(as.matrix(biom)), depth, seed)`. Its result goes back
into `biom`, so the samples left out by rarefying leave every part of
the object, as for
[`subset()`](https://cmmr.github.io/rbiom/reference/subset.md): the
counts, the rows of `$metadata` (whose factors lose the levels no sample
has any more), and the OTUs that no sample has after rarefying, with
their taxonomy, sequences, and tree tips. The rarefied object can be
handed straight to mieco's functions, which take an rbiom object
wherever they take `counts`.

The counts keep mieco's record of the step,
`attr(biom$counts, ".mieco")`, the same record that
[`mieco::rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.html)
attaches to the table it returns, so that mieco's history and methods
text can say how the counts were rarefied, and mieco's later steps (such
as
[`mieco::count_rollup()`](https://cmmr.github.io/mieco/reference/count_rollup.html))
continue it. Edits that leave the counts as they are (such as
[`mutate()`](https://dplyr.tidyverse.org/reference/mutate.html)) keep
it. Any other change to the counts removes it, including a subset of the
samples or OTUs, as mieco keeps no record on a subset of a table: so
select samples with
[`subset_samples()`](https://cmmr.github.io/rbiom/reference/subset_samples.md)
before rarefying.

## Masking

The mieco package also exports a `rarefy()`, which takes a matrix with
the samples in rows and returns a matrix. Whichever of rbiom and mieco
is attached last masks the other's `rarefy()`. Scripts that attach both
should write `rbiom::rarefy(biom)` to rarefy an rbiom object.

## See also

[`suggest_rarefy_depth()`](https://cmmr.github.io/rbiom/reference/suggest_rarefy_depth.md)
for details on the default depth selection.

Other transformations:
[`biom_inflate()`](https://cmmr.github.io/rbiom/reference/biom_inflate.md),
[`biom_relativize()`](https://cmmr.github.io/rbiom/reference/biom_relativize.md),
[`biom_rescale()`](https://cmmr.github.io/rbiom/reference/biom_rescale.md),
[`modify_metadata`](https://cmmr.github.io/rbiom/reference/modify_metadata.md),
[`slice_metadata`](https://cmmr.github.io/rbiom/reference/slice_metadata.md),
[`subset`](https://cmmr.github.io/rbiom/reference/subset.md),
[`subset_samples()`](https://cmmr.github.io/rbiom/reference/subset_samples.md),
[`with`](https://cmmr.github.io/rbiom/reference/with.md)

## Examples

``` r
    library(rbiom)

    biom <- hmp50[1:5]
    sample_sums(biom)
#> HMP01 HMP02 HMP03 HMP04 HMP05 
#>  1660  1371  1353  1895  3939 

    # Rarefy to the lowest sample depth
    # (All samples are kept, but counts are reduced)
    biom_rare <- rarefy(biom, depth = min(sample_sums(biom)))
    sample_sums(biom_rare)
#> HMP01 HMP02 HMP03 HMP04 HMP05 
#>  1353  1353  1353  1353  1353 

    # Auto-select depth (may drop samples with low coverage)
    biom_auto <- rarefy(biom)
    sample_sums(biom_auto)
#> HMP01 HMP02 HMP03 HMP04 HMP05 
#>  1353  1353  1353  1353  1353 

    biom_auto$code
#> # Generated by rbiom 4.0.0
#> library(rbiom)
#> 
#> biom <- hmp50
#> biom <- biom[1:5]
#> biom <- rarefy(biom, depth = 1353L)
```
