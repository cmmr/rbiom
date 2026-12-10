# Subset samples by their metadata.

Keeps the samples that meet every condition: each expression in `subset`
and `...`, evaluated against the metadata as in
[`subset()`](https://cmmr.github.io/rbiom/reference/subset.md); and the
conditions in `keep` and `drop`, which are data rather than expressions,
so that a script or program can build them from user choices, with any
field names.
[`subset_taxa()`](https://cmmr.github.io/rbiom/reference/subset.md) does
the same for OTUs, by their taxonomy.

## Usage

``` r
subset_samples(x, subset = NULL, ..., keep = NULL, drop = NULL, clone = TRUE)
```

## Arguments

- x:

  An [rbiom
  object](https://cmmr.github.io/rbiom/reference/rbiom_objects.md), such
  as from
  [`as_rbiom()`](https://cmmr.github.io/rbiom/reference/as_rbiom.md).

- subset:

  Logical expression for the samples to keep, evaluated against
  `x$metadata` as in
  [`subset()`](https://cmmr.github.io/rbiom/reference/subset.md). As
  with [`base::subset()`](https://rdrr.io/r/base/subset.html), `NA` is
  treated as `FALSE`. Default: `NULL` (no expression).

- ...:

  More logical expressions, unnamed, which samples must also meet. A
  named argument is an error: `Age = 5` is not a condition (`Age == 5`
  is).

- keep:

  A list of conditions, named by metadata field, that a sample must all
  meet to be kept. See "Conditions". Default: `NULL` (none).

- drop:

  A list of conditions, named by metadata field. A sample that meets any
  of them is left out. See "Conditions". Default: `NULL` (none).

- clone:

  Create a copy of `biom` before modifying. If `FALSE`, `biom` is
  modified in place as a side-effect. See [speed
  ups](https://cmmr.github.io/rbiom/reference/speed.md) for use cases.
  Default: `TRUE`

## Value

An [rbiom
object](https://cmmr.github.io/rbiom/reference/rbiom_objects.md).

## Conditions

Each condition in `keep` or `drop` is one of:

- The values to match, such as `c("Saliva", "Stool")`. They are compared
  as text, so they work for character, factor, numeric, and logical
  fields alike: `1` and `"1"` both match the number 1, and `TRUE` and
  `"TRUE"` both match `TRUE`.

- A range, `list(min = 20, max = 40)`, which matches the values from
  `min` to `max`, both included. Either end may be left out. The field's
  values are read as numbers; values that aren't numbers match no range.

A missing value (`NA`) meets no condition: such a sample is left out by
`keep`, and not left out by `drop`. So `drop` is the inverse of `keep`
that keeps samples without a value: `keep = list(Age = list(min = 20))`
keeps the samples aged 20 or more; `drop = list(Age = list(min = 20))`
keeps the others, including those whose age is unknown.

Field names are matched as by the plotting functions: exactly, or else
ignoring case, or by an unambiguous abbreviation.

A sample is kept when every expression is `TRUE` for it, and it meets
every condition in `keep` and none in `drop`. With none of them given,
all samples are kept.

## What changes

Like every function that removes samples, `subset_samples()` removes
them from the counts and the metadata alike, drops factor levels that no
sample has any more, and drops OTUs that none of the samples kept has
(from the counts, taxonomy, sequences, and tree). Since the counts are
then a subset, they lose mieco's record of how they were made (see
[`rarefy()`](https://cmmr.github.io/rbiom/reference/rarefy.md)): select
samples before rarefying. The call is recorded in `x$code`.

## Masking

The phyloseq package also exports a `subset_samples()`, for phyloseq
objects. Whichever of rbiom and phyloseq is attached last masks the
other's. Scripts that attach both should write
`rbiom::subset_samples()`.

## See also

[`subset()`](https://cmmr.github.io/rbiom/reference/subset.md) for one
expression, `[` for samples by name, and
[`na.omit()`](https://rdrr.io/r/stats/na.fail.html) for samples with
missing values.

Other transformations:
[`biom_inflate()`](https://cmmr.github.io/rbiom/reference/biom_inflate.md),
[`biom_relativize()`](https://cmmr.github.io/rbiom/reference/biom_relativize.md),
[`biom_rescale()`](https://cmmr.github.io/rbiom/reference/biom_rescale.md),
[`modify_metadata`](https://cmmr.github.io/rbiom/reference/modify_metadata.md),
[`rarefy()`](https://cmmr.github.io/rbiom/reference/rarefy.md),
[`slice_metadata`](https://cmmr.github.io/rbiom/reference/slice_metadata.md),
[`subset`](https://cmmr.github.io/rbiom/reference/subset.md),
[`with`](https://cmmr.github.io/rbiom/reference/with.md)

## Examples

``` r
    library(rbiom)

    # Expressions, as in subset().
    biom <- subset_samples(hmp50, `Body Site` %in% c("Saliva", "Stool"), Age < 30)
    biom$metadata
#> # A tibble: 15 × 5
#>    .sample   Age   BMI `Body Site` Sex   
#>  * <chr>   <dbl> <dbl> <fct>       <fct> 
#>  1 HMP03      28    26 Saliva      Male  
#>  2 HMP04      25    23 Saliva      Male  
#>  3 HMP08      27    26 Saliva      Female
#>  4 HMP18      28    24 Saliva      Male  
#>  5 HMP19      28    27 Stool       Female
#>  6 HMP20      27    22 Stool       Female
#>  7 HMP22      29    24 Stool       Male  
#>  8 HMP23      24    21 Stool       Female
#>  9 HMP24      24    23 Stool       Male  
#> 10 HMP27      24    30 Saliva      Female
#> 11 HMP28      23    19 Saliva      Female
#> 12 HMP30      24    21 Saliva      Female
#> 13 HMP35      24    25 Stool       Female
#> 14 HMP36      24    29 Stool       Male  
#> 15 HMP39      27    26 Stool       Female
    levels(biom$metadata$`Body Site`)
#> [1] "Saliva" "Stool" 

    # Conditions as data.
    biom <- subset_samples(hmp50,
      keep = list('Body Site' = c("Saliva", "Stool"), Age = list(min = 20, max = 30)),
      drop = list(Sex = "Male") )
    biom$metadata
#> # A tibble: 9 × 5
#>   .sample   Age   BMI `Body Site` Sex   
#> * <chr>   <dbl> <dbl> <fct>       <fct> 
#> 1 HMP08      27    26 Saliva      Female
#> 2 HMP19      28    27 Stool       Female
#> 3 HMP20      27    22 Stool       Female
#> 4 HMP23      24    21 Stool       Female
#> 5 HMP27      24    30 Saliva      Female
#> 6 HMP28      23    19 Saliva      Female
#> 7 HMP30      24    21 Saliva      Female
#> 8 HMP35      24    25 Stool       Female
#> 9 HMP39      27    26 Stool       Female

    # Both, and conditions from variables.
    field <- "Body Site"
    biom  <- subset_samples(hmp50, BMI < 30, keep = setNames(list("Stool"), field))
    biom$code
#> # Generated by rbiom 4.0.0
#> library(rbiom)
#> 
#> biom <- hmp50
#> biom <- subset_samples(biom, BMI < 30, keep = list(`Body Site` = "Stool"))
```
