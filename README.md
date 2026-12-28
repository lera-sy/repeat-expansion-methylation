# repeat-expansion-methylation

**Which repeat expansions lose their size or methylation signal in long reads, and is the
sequencing chemistry or the software to blame?**

**Status: work in progress.** The PacBio branch works. Nanopore reads are extracted and sized;
Nanopore methylation comes next. Numbers below are preliminary.

## Preliminary findings
**1. Expanded repeats lose their methylation signal unevenly (PacBio).** Reads with one or two
sequencing passes almost never carry 5mC values (2 of 649); with eight or more, 98.6% do.
Copies with a repeat of 900 bp or longer:

| Locus | Reads | Q20 and 3+ passes | ...and with 5mC values |
|---|---|---|---|
| DMPK | 606 | 576 | 573 (95%) |
| FMR1 | 181 | 132 | 129 (71%) |
| RFC1 | 41 | 24 | 9 (22%) |
| FXN | 325 | 37 | 36 (11%) |

Low HiFi quality at GA-rich repeats was already known (PMC11866944); this measures what it costs
in methylation. The RFC1 loss is not explained by passes and is still open.

**2. A genotype can hide an expansion that is in the reads.** In ND14442 (C9orf72 carrier) both
alleles are called as 2 repeats, while 6 of 46 reads end inside an expansion (at least 2.6 kb in the longest read).
In ND11494 no read shows the expansion at all.

**3. Methylation is not a proxy for repeat length in FMR1 premutation lines.** NA06905 has the
expanded copy methylated (89%), HM06968 the normal one (94%), as skewed X-inactivation would give.

**4. Nanopore and PacBio agree on size in FXN.** NA15850: 1,933 and 3,300 bp on Nanopore (11 and
9 reads), 1,914 and 3,208 bp on PacBio.

## What it does
1. `TRGT` sizes the repeat in every read and assigns the read to an allele, using the sample's karyotype.
2. `modkit` extracts the 5mC call for every CpG in every read.
3. `size_reads.py` sizes the repeat independently of TRGT, with the same code on both platforms, and keeps
   reads that end inside the repeat.
4. `join_reads.py` puts both on one row per molecule: repeat length, methylation of the
   flanks and methylation inside the repeat.

Reads without 5mC calls are reported as `NA`, never as unmethylated.

## Run it
```bash
conda env create -f environment.yml && conda activate repeats
python test/make_toy.py test/data            # simulated reads with known answers
nextflow run main.nf -profile test
python test/check.py results/test/per_read.tsv test/data/truth.tsv

bash scripts/get_reference.sh
nextflow run main.nf --only NA06905-FMR1     # one sample
nextflow run main.nf -resume                 # all 24
```

## Output (`results/pacbio/`)
- `per_read.tsv`: one row per molecule
- `per_allele.tsv`: medians per allele, plus how many reads did not span the repeat

## Data
- PacBio PureTarget, 24 Coriell libraries (Revio, SPRQ chemistry). Only the affected gene is released per sample.
- Nanopore R9.4.1 adaptive sampling, PRJNA786382 (Stevanovski et al. 2022, doi:10.1126/sciadv.abm5386).
- TRGT pathogenic repeat catalog, doi:10.5281/zenodo.8329210 (CC BY 4.0).

## Known limits
- An `MM` tag alone does not mean 5mC was called: it can hold only 6mA. The pipeline checks for 5mC values.
- One cell line per expansion in most cases, and few Nanopore reads per locus.
- CpGs count as "inside the repeat" only when unique sequence is found on both sides of it.
- `modkit extract --mapped-only` drops bases inserted relative to the reference, which is most of an expansion.
- Research code, not for diagnostic use.

## Nanopore branch
```bash
python scripts/list_remote_tars.py NA06905 > resources/ont_archive_contents.tsv   # archive contents, no download
sbatch scripts/ont_batch.sh          # keep on-target reads
bash scripts/size_ont.sh > results/ont/sizes.tsv
sbatch scripts/ont_signal_batch.sh   # keep their raw signal
bash scripts/setup_dorado.sh         # Dorado 0.9.6, the last release for R9.4.1
sbatch scripts/ont_basecall.slurm    # basecall again, with 5mC (GPU)
bash scripts/ont_methylation.sh      # size and 5mC per read, same code as PacBio
```
`list_remote_tars.py` expects the ENA run table and NCBI locator files in `resources/`; a script that
fetches them will follow. The Slurm scripts assume a conda environment in `$VSC_DATA/conda-envs/repeats`
and one with `blue-crab` in `$VSC_DATA/conda-envs/pod5`.
