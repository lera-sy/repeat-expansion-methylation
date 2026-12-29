# Results

Written by `analysis/compare_platforms.py`. Do not edit by hand.

## PacBio: 5mC values by sequencing passes (all reads)

| passes | reads | with 5mC values | % |
|---|---|---|---|
| 1-2 | 649 | 2 | 0.3 |
| 3-4 | 571 | 430 | 75.3 |
| 5-7 | 615 | 562 | 91.4 |
| 8 or more | 6536 | 6447 | 98.6 |

## PacBio: reads from copies with a repeat of 900 bp or longer

| locus | reads | median passes | Q20 and 3+ passes | with 5mC values | % with 5mC | Q20, 3+ passes and 5mC |
|---|---|---|---|---|---|---|
| DMPK | 606 | 21 | 576 | 585 | 97 | 573 |
| FMR1 | 181 | 5 | 132 | 151 | 83 | 129 |
| RFC1 | 41 | 17 | 24 | 9 | 22 | 9 |
| FXN | 325 | 2 | 37 | 77 | 24 | 36 |

## FXN expanded copies in NA15850 and NA16215: usable methylation

| platform | reads | usable | % |
|---|---|---|---|
| PacBio | 144 | 24 | 17 |
| Nanopore | 29 | 29 | 100 |

Usable: at least 10 confident CpG calls within 1 kb of the repeat. Fisher's exact test over reads, p = 1.0e-18.

## Mean methylation within 1 kb of the repeat

| cell line | locus | copy | PacBio | Nanopore + | Nanopore - | p, + vs - | large chunks + | large chunks - |
|---|---|---|---|---|---|---|---|---|
| NA06905 | FMR1 | normal | 0.02 (n=175) | 0.03 (n=11) | 0.04 (n=6) | 0.745 | 0.03 | 0.03 |
| NA06905 | FMR1 | expanded | 0.89 (n=182) | 0.83 (n=10) | 0.82 (n=8) | 0.827 | 0.81 | 0.79 |
| NA03697 | DMPK | normal | 0.02 (n=287) | 0.01 (n=10) | 0.02 (n=5) | 0.257 | 0.01 | 0.03 |
| NA03697 | DMPK | expanded | 0.02 (n=250) | 0.03 (n=4) | 0.04 (n=5) | 0.747 | 0.05 | 0.05 |
| NA15850 | FXN | expanded | 0.89 (n=20) | 0.57 (n=14) | 0.80 (n=11) | 0.007 | 0.59 | 0.79 |

p: permutation test over reads, not corrected for the number of rows.

## Nanopore repeat size against PacBio: median error (reads more than 20% off)

| locus | strand | reads | original | v3.3 default | v3.3 large | v3.6 default | v3.6 large |
|---|---|---|---|---|---|---|---|
| DMPK | + | 4 | -1% (2) | -2% (2) | -3% (1) | -2% (1) | -2% (2) |
| DMPK | - | 2 | +12% (1) | +11% (1) | +10% (1) | -2% (0) | +11% (1) |
| FMR1 | + | 9 | -9% (1) | +0% (0) | +0% (0) | -3% (0) | -3% (0) |
| FMR1 | - | 8 | +18% (4) | -1% (0) | -1% (0) | -1% (0) | -1% (0) |
| FXN | + | 11 | +9% (0) | -37% (9) | -1% (1) | -24% (6) | -3% (1) |
| FXN | - | 11 | -0% (0) | -4% (0) | -6% (0) | -12% (0) | -13% (0) |

- FXN, v3.3, strand +: default vs large chunks, paired Wilcoxon on absolute error, p = 0.007 (n = 11)
- FXN, v3.3, strand -: default vs large chunks, paired Wilcoxon on absolute error, p = 0.465 (n = 11)
- FXN, v3.6, strand +: default vs large chunks, paired Wilcoxon on absolute error, p = 0.206 (n = 11)
- FXN, v3.6, strand -: default vs large chunks, paired Wilcoxon on absolute error, p = 0.001 (n = 11)

## C9orf72 carriers: what the genotype says and what the reads hold

| cell line | reads | TRGT median units, by allele | reads ending inside an expansion | longest, bp (lower bound) |
|---|---|---|---|---|
| ND11494 | 28 | 8 / 8 | 0 | - |
| ND14442 | 46 | 2 / 2 | 6 | 2655 |
