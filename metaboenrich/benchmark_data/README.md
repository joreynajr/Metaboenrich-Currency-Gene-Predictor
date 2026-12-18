# Benchmark data

Untargeted plasma metabolomics z-scores with each sample's confirmed diagnosis, used by
`metaboenrich.benchmark` (inborn errors of metabolism):

| File | Contents |
|---|---|
| `thistlethwaite2020.csv.xz` | Thistlethwaite et al. 2020: metabolites x samples (+ annotations) |
| `miller2015.csv.xz` | Miller et al. 2015: metabolites x samples (+ annotations, diagnosis row) |
| `cohorts_coded.tsv.xz` | cohort -> sample id (Thistlethwaite 2020) |

Source: the datasets of the CTD R package v1.3 on CRAN, exported to CSV by
`benchmarks/get_benchmark_data.py`. CTD is MIT-licensed; its licence is in `LICENSE_CTD`
(copyright Lillian Thistlethwaite, 2020).

The files are xz-compressed without loss; pandas reads them directly
(`pd.read_csv("miller2015.csv.xz")`), and `metaboenrich.benchmark.data_file()` finds them.
SHA-256 of the uncompressed files (checked by `tests/test_benchmark_data.py`):

| File | Bytes | SHA-256 |
|---|---|---|
| `thistlethwaite2020.csv` | 5,077,791 | `129c683f83e25a0facd2f397cb354e751bc3cf68ad0a9da8533d5b7abfb55d9a` |
| `miller2015.csv` | 3,449,727 | `d5ab4c59d8fb15c07caedba504e81db7754acc2f2ab9406ec656eab48bb3c80c` |
| `cohorts_coded.tsv` | 9,777 | `32818c7aeca3e9622a4d3feedcce27d2084e1c06367c7bec15089a819e4310e8` |
