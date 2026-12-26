# HDF5 files that take data from other files

Copied from the atima repository (`tests/testthat/fixtures/hdf5/`, commit
ed4c3b7). Each has four samples and three OTUs. "earliest" and "latest" are the
versions of the HDF5 file format.

| File                         | What it does                                                            |
|------------------------------|-------------------------------------------------------------------------|
| `storage-*.biom`             | `/sample/metadata/Leak` is the bytes of `secret.txt` (external storage) |
| `link-*.biom`                | `/sample/metadata/Leak` is a link to a field of `other.biom`            |
| `group-*.biom`               | `/sample/metadata` is a link to all the metadata of `other.biom`        |
| `virtual-latest.biom`        | `/sample/metadata/Leak` is made from a field of `other.biom` (virtual)  |
| `own-*.biom`                 | Nothing: all of its data is in it                                       |
| `other.biom`                 | Nothing: the file that others refer to, whose `Private` field is secret |
| `secret.txt`                 | The text that must never be shown                                       |
