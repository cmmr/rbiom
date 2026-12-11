# Create, modify, and delete metadata fields.

mutate() creates new fields in `$metadata` that are functions of
existing metadata fields. It can also modify (if the name is the same as
an existing field) and delete fields (by setting their value to NULL).

## Usage

``` r
# S3 method for class 'rbiom'
mutate(.data, ..., clone = TRUE)

# S3 method for class 'rbiom'
rename(.data, ..., clone = TRUE)

# S3 method for class 'rbiom'
select(.data, ..., clone = TRUE)
```

## Arguments

- .data:

  An [rbiom
  object](https://cmmr.github.io/rbiom/reference/rbiom_objects.md), such
  as from
  [`as_rbiom()`](https://cmmr.github.io/rbiom/reference/as_rbiom.md).

- ...:

  Passed on to
  [`dplyr::mutate()`](https://dplyr.tidyverse.org/reference/mutate.html),
  [`dplyr::rename()`](https://dplyr.tidyverse.org/reference/rename.html),
  or
  [`dplyr::select()`](https://dplyr.tidyverse.org/reference/select.html).

- clone:

  Create a copy of `biom` before modifying. If `FALSE`, `biom` is
  modified in place as a side-effect. See [speed
  ups](https://cmmr.github.io/rbiom/reference/speed.md) for use cases.
  Default: `TRUE`

## Value

An [rbiom
object](https://cmmr.github.io/rbiom/reference/rbiom_objects.md).

## Details

select() keeps only the fields chosen, in the order chosen, as
[`dplyr::select()`](https://dplyr.tidyverse.org/reference/select.html)
chooses columns: by name (backticks for names with spaces), excluded
with `-` or `!`, with helpers such as
[`dplyr::starts_with()`](https://tidyselect.r-lib.org/reference/starts_with.html),
[`dplyr::all_of()`](https://tidyselect.r-lib.org/reference/all_of.html)
(field names in a character vector), or
[`dplyr::where()`](https://tidyselect.r-lib.org/reference/where.html),
and renamed with `new = old`. The `.sample` field is always kept, first,
whether chosen or not; it can't be renamed. The counts, taxonomy, tree,
and sequences are unchanged, and so is the record of the counts that
mieco reads (see
[`rarefy()`](https://cmmr.github.io/rbiom/reference/rarefy.md)).

## See also

Other transformations:
[`biom_inflate()`](https://cmmr.github.io/rbiom/reference/biom_inflate.md),
[`biom_relativize()`](https://cmmr.github.io/rbiom/reference/biom_relativize.md),
[`biom_rescale()`](https://cmmr.github.io/rbiom/reference/biom_rescale.md),
[`rarefy()`](https://cmmr.github.io/rbiom/reference/rarefy.md),
[`slice_metadata`](https://cmmr.github.io/rbiom/reference/slice_metadata.md),
[`subset`](https://cmmr.github.io/rbiom/reference/subset.md),
[`subset_samples()`](https://cmmr.github.io/rbiom/reference/subset_samples.md),
[`with`](https://cmmr.github.io/rbiom/reference/with.md)

## Examples

``` r
    library(rbiom)

    biom <- slice_max(hmp50, BMI, n = 6)
    biom$metadata
#> # A tibble: 7 × 5
#>   .sample   Age   BMI `Body Site`    Sex   
#> * <chr>   <dbl> <dbl> <fct>          <fct> 
#> 1 HMP09      33    32 Saliva         Male  
#> 2 HMP25      33    32 Anterior nares Male  
#> 3 HMP37      38    31 Mid vagina     Female
#> 4 HMP27      24    30 Saliva         Female
#> 5 HMP43      24    30 Mid vagina     Female
#> 6 HMP36      24    29 Stool          Male  
#> 7 HMP48      24    29 Anterior nares Male  

    # Add a new field to the metadata
    biom <- mutate(biom, Obsese = BMI >= 30)
    biom$metadata
#> # A tibble: 7 × 6
#>   .sample   Age   BMI `Body Site`    Sex    Obsese
#> * <chr>   <dbl> <dbl> <fct>          <fct>  <lgl> 
#> 1 HMP09      33    32 Saliva         Male   TRUE  
#> 2 HMP25      33    32 Anterior nares Male   TRUE  
#> 3 HMP37      38    31 Mid vagina     Female TRUE  
#> 4 HMP27      24    30 Saliva         Female TRUE  
#> 5 HMP43      24    30 Mid vagina     Female TRUE  
#> 6 HMP36      24    29 Stool          Male   FALSE 
#> 7 HMP48      24    29 Anterior nares Male   FALSE 

    # Rename a metadata field
    biom <- rename(biom, 'Age (years)' = "Age")
    biom$metadata
#> # A tibble: 7 × 6
#>   .sample `Age (years)`   BMI `Body Site`    Sex    Obsese
#> * <chr>           <dbl> <dbl> <fct>          <fct>  <lgl> 
#> 1 HMP09              33    32 Saliva         Male   TRUE  
#> 2 HMP25              33    32 Anterior nares Male   TRUE  
#> 3 HMP37              38    31 Mid vagina     Female TRUE  
#> 4 HMP27              24    30 Saliva         Female TRUE  
#> 5 HMP43              24    30 Mid vagina     Female TRUE  
#> 6 HMP36              24    29 Stool          Male   FALSE 
#> 7 HMP48              24    29 Anterior nares Male   FALSE 

    # Keep only some fields, or drop some
    biom <- select(hmp50, `Body Site`, Age)
    biom$metadata
#> # A tibble: 50 × 3
#>    .sample `Body Site`      Age
#>  * <chr>   <fct>          <dbl>
#>  1 HMP01   Buccal mucosa     22
#>  2 HMP02   Buccal mucosa     24
#>  3 HMP03   Saliva            28
#>  4 HMP04   Saliva            25
#>  5 HMP05   Buccal mucosa     27
#>  6 HMP06   Saliva            32
#>  7 HMP07   Buccal mucosa     26
#>  8 HMP08   Saliva            27
#>  9 HMP09   Saliva            33
#> 10 HMP10   Anterior nares    22
#> # ℹ 40 more rows

    biom <- select(hmp50, -c(BMI, Sex))
    biom$metadata
#> # A tibble: 50 × 3
#>    .sample   Age `Body Site`   
#>  * <chr>   <dbl> <fct>         
#>  1 HMP01      22 Buccal mucosa 
#>  2 HMP02      24 Buccal mucosa 
#>  3 HMP03      28 Saliva        
#>  4 HMP04      25 Saliva        
#>  5 HMP05      27 Buccal mucosa 
#>  6 HMP06      32 Saliva        
#>  7 HMP07      26 Buccal mucosa 
#>  8 HMP08      27 Saliva        
#>  9 HMP09      33 Saliva        
#> 10 HMP10      22 Anterior nares
#> # ℹ 40 more rows

    # Field names in a character vector
    fields <- c("Body Site", "Age")
    biom   <- select(hmp50, dplyr::all_of(fields))
    biom$code
#> # Generated by rbiom 4.0.0
#> library(rbiom)
#> 
#> biom <- hmp50
#> biom <- select(biom, dplyr::all_of(c("Body Site", "Age")))
```
