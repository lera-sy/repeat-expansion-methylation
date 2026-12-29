# Healthy controls

Written by `analysis/controls.py`. Do not edit by hand.

56 catalog loci. Left out, because the published haplotypes could not be measured: TMEM185A (HG002), ZNF713 (HG002), ZNF713 (KSA001).

## Repeat length against the published haplotypes

| source | person | loci | alleles | same length | within 1 bp | largest difference, bp |
|---|---|---|---|---|---|---|
| TRGT on the reads | HG002 | 54 | 103 | 100 | 101 | 30 |
| TRGT on the reads | KSA001 | 55 | 110 | 106 | 107 | 5 |
| hifiasm, trio | HG002 | 54 | 103 | 100 | 100 | 24 |
| hifiasm, trio | KSA001 | 54 | 108 | 103 | 103 | 6 |
| hifiasm, Hi-C | HG002 | 54 | 103 | 101 | 101 | 21 |
| hifiasm, Hi-C | KSA001 | 55 | 110 | 106 | 106 | 10 |
| hifiasm, HiFi-only | HG002 | 54 | 103 | 101 | 101 | 21 |
| hifiasm, HiFi-only | KSA001 | 54 | 108 | 104 | 104 | 10 |

## Single reads (bin/size_reads.py) against the nearest published allele

| person | spanning reads | exact | within 3 bp |
|---|---|---|---|
| HG002 | 1383 | 82% | 97% |
| KSA001 | 1588 | 80% | 97% |

## Alleles missing from the assemblies

| person | assembly | repeats with two alleles in the reads | both haplotypes got the same allele | which |
|---|---|---|---|---|
| HG002 | trio | 23 | 3 | HTT, LRP12, SAMD12 |
| HG002 | Hi-C | 23 | 2 | HTT, SAMD12 |
| HG002 | HiFi-only | 23 | 2 | HTT, SAMD12 |
| KSA001 | trio | 26 | 3 | RAPGEF2, STARD7, TBP |
| KSA001 | Hi-C | 26 | 4 | CNBP, RAPGEF2, STARD7, TBP |
| KSA001 | HiFi-only | 25 | 4 | CNBP, RAPGEF2, STARD7, TBP |

Two alleles in the reads: the TRGT alleles differ by more than 4 bp, and each has at least 5 spanning reads within 2 bp. Only repeats measured on both haplotypes of that assembly are counted.

## Every disagreement, in bp

| person | locus | published | TRGT | trio | Hi-C | HiFi-only | most common read sizes (reads) |
|---|---|---|---|---|---|---|---|
| HG002 | CNBP | 138 / 143 | 138 / 142 | 138 / 143 | 138 / 143 | 138 / 143 | 143 (4), 138 (3), 142 (3), 141 (2) |
| HG002 | HTT | 84 / 105 | 84 / 105 | 105 / 105 | 105 / 105 | 105 / 105 | 105 (11), 84 (7), 104 (2), 85 (1) |
| HG002 | LRP12 | 10 / 34 | 10 / 34 | 34 / 34 | 10 / 34 | 10 / 34 | 34 (15), 10 (8), 31 (1), 35 (1) |
| HG002 | NOTCH2NLC (*) | 30 / 60 | 60 / 60 | 30 / 60 | 30 / 60 | 30 / 60 | 60 (10), 57 (2), 58 (1), 61 (1) |
| HG002 | RFC1 | 60 / 575 | 60 / 573 | 60 / 575 | 60 / 575 | 60 / 575 | 60 (12), 576 (3), 565 (2), 577 (2) |
| HG002 | SAMD12 | 109 / 114 | 109 / 114 | 109 / 109 | 109 / 109 | 109 / 109 | 109 (14), 114 (9), 110 (3), 107 (1) |
| KSA001 | C11ORF80 | 29 / 32 | 29 / 32 | 32 / 32 | 29 / 32 | 29 / 32 | 32 (14), 29 (13), 33 (2) |
| KSA001 | CNBP | 132 / 142 | 132 / 142 | 132 / 136 | 132 / 132 | 132 / 132 | 142 (8), 132 (7), 130 (3), 140 (2) |
| KSA001 | FMR1 | 87 / 90 | 87 / 90 | 90 | 87 / 90 | 87 / 90 | 87 (17), 90 (17), 89 (2), 91 (2) |
| KSA001 | FXN | 49 / 54 | 48 / 54 | 49 / 54 | 49 / 54 | 49 / 54 | 54 (12), 53 (7), 48 (6), 49 (6) |
| KSA001 | RAPGEF2 | 91 / 91 | 86 / 91 | 91 / 91 | 91 / 91 | 91 / 91 | 91 (11), 86 (8), 88 (2), 90 (2) |
| KSA001 | RFC1 | 50 / 650 | 50 / 654 | 50 / 655 | 50 / 655 | 50 / 655 | 50 (10), 49 (6), 51 (1), 638 (1) |
| KSA001 | STARD7 | 56 / 61 | 56 / 61 | 56 / 56 | 56 / 56 | 56 / 56 | 56 (19), 61 (12), 60 (5), 55 (1) |
| KSA001 | TBP | 111 / 117 | 108 / 117 | 117 / 117 | 117 / 117 | 117 / 117 | 117 (11), 108 (6), 121 (2), 105 (1) |
| KSA001 | XYLT1 (*) | 248 / 257 | 248 / 257 | 248 / 257 | 248 / 257 | 257 | 248 (14), 257 (7), 247 (3), 249 (2) |

(*) a near-identical copy of this locus exists elsewhere in the genome, so reads or contigs may belong to the copy.

## The patients' genes in the two controls, in bp

| locus | HG002 | KSA001 |
|---|---|---|
| AR | 81 | 57 / 81 |
| ATN1 | 51 / 57 | 36 / 36 |
| ATXN1 | 90 / 93 | 93 / 114 |
| ATXN3 | 60 / 72 | 45 / 57 |
| C9ORF72 | 12 / 12 | 12 / 60 |
| DMPK | 33 / 33 | 33 / 39 |
| FMR1 | 93 | 87 / 90 |
| FXN | 52 / 55 | 49 / 54 |
| HTT | 84 / 105 | 84 / 87 |
| PABPN1 | 18 / 18 | 18 / 18 |
| RFC1 | 60 / 575 | 50 / 650 |
