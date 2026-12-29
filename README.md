# repeat-expansion-methylation

![test](https://github.com/lera-sy/repeat-expansion-methylation/actions/workflows/test.yml/badge.svg)

**Long reads can measure the length of a disease repeat and its methylation on the same DNA molecule.
Which expansions lose one of the two, and at which step: library, sequencing or software?**

I compared PacBio HiFi and Nanopore reads from the same public cell lines, sized with the same code,
for FXN (Friedreich ataxia), FMR1 (fragile X), DMPK (myotonic dystrophy), RFC1 and C9orf72 expansions.

## Findings

**1. PacBio loses methylation on some expansions and not others.** Only 24% of reads from expanded FXN
copies and 22% from expanded RFC1 carry methylation values, against 97% for DMPK and 83% for FMR1. Length
alone does not explain it: the FMR1 expansion (2.6 kb) is longer than most of the FXN ones (1.5-3.2 kb).
FXN reads get a median of 2 sequencing passes, and reads with 1-2 passes almost never have values
(2 of 649). RFC1 has plenty of passes; its loss is unexplained.

**2. Nanopore recovers it for FXN.** In the two cell lines sequenced on both platforms, 29 of 29
Nanopore reads from expanded copies have usable methylation, against 24 of 144 PacBio reads.

![Share of reads with methylation, PacBio and Nanopore](docs/methylation_recovery.png)
*Points: share of reads. Bars: 95% Wilson interval over reads, not over people. Left, numbers are
normal vs expanded copies; no line in the FMR1 group also has a normal copy.*

**3. A basecaller default can shrink an FXN expansion by a quarter to a third.** Dorado reads the signal in
chunks of 10,000 samples, about 1.1 kb of DNA. FXN expansions are longer than that, and on one strand
they came out 37% (model v3.3) or 24% (v3.6) too short. With `--chunksize 80000` the median error is
1-3%, though one read in 11 still collapses. FMR1 premutations fit inside a chunk and are unaffected.

![Repeat size error by basecaller setting](docs/size_by_basecaller.png)
*Each point is one read; black lines are medians. Orange: default chunks, blue: large chunks.*

**4. A genotype can miss an expansion that is in the reads.** ND14442 carries a C9orf72 expansion, but
both copies are called as 2 repeats: 6 of 46 reads end inside the expansion and do not count as spanning.
In ND11494, also a carrier, no read shows it at all.

**5. Methylated does not mean silenced by the repeat.** Of two female FMR1 premutation lines, NA06905 has
the expanded copy methylated and HM06968 the normal one, as skewed X-inactivation would give.

**6. In healthy people the sizing is right, but assemblies can lose an allele.** As controls I sized 56 disease
repeats in HG002 and KSA001 (reads, [my own hifiasm assemblies](https://github.com/lera-sy/hifiasm-vs-truth) and
the published haplotypes). TRGT gives the published length for 206 of 213 alleles. The assemblies do as well on
most repeats, but at 7 of the 49 where the reads show two alleles, at least one assembly mode puts the same allele
on both haplotypes. HTT in HG002 is one: reads and published haplotypes have 84 and 105 bp, all three assemblies
105 and 105. For repeat lengths, go back to the reads.

![Control sizes, and alleles missing from the assemblies](docs/controls.png)
*Right: each small dot is one read. Lengths are relative to the shorter allele.*

**7. Length alone is not enough for RFC1.** Both controls carry one long RFC1 allele (575 and 650 bp), made of the
AAAAG motif. The disease expansion has another motif, AAGGG, on both copies ([Cortese 2019](https://doi.org/10.1038/s41588-019-0372-4)).

All numbers: [docs/results.md](docs/results.md) and, for the controls, [docs/controls.md](docs/controls.md).

## What was known, and what this adds
- HiFi quality drops at GA-rich repeats: [PMC11866944](https://pmc.ncbi.nlm.nih.gov/articles/PMC11866944/).
  Here: what that costs in methylation, per repeat type.
- Small chunks cause basecalling errors in long DMPK repeats: [Han 2026](https://doi.org/10.1038/s12276-026-01683-6).
  Here: the effect on FXN length, by strand, checked against PacBio.
- The two FMR1 copies of NA06905 were compared before: [Stevanovski 2022](https://doi.org/10.1126/sciadv.abm5386),
  the source of the Nanopore data.

- hifiasm giving both haplotypes a short allele where reads also show a long one has been reported for single
  repeats ([PMC11213036](https://pmc.ncbi.nlm.nih.gov/articles/PMC11213036/)). Here: how often, at disease repeats.

I did not find findings 2 and 3 published for FXN, but this was a targeted search, not a full review.

## Limits
- FXN on both platforms rests on two cell lines and 22 spanning Nanopore reads.
- Nanopore data are R9.4.1; current chemistry and models may behave differently.
- In NA15850, Nanopore methylation is lower on the + strand (0.57 vs 0.80; PacBio 0.89). Larger chunks do
  not change this, and it is unclear whether it is error or real variation between molecules.
- Model v3.6 makes FXN about 13% too short on the - strand with either chunk size.
- Chunk size was tested on the v3.3 and v3.6 "sup" models only.
- The controls are for size only: their reads have no methylation tags. The three assembly modes share the same
  corrected reads, so they are not independent. The KSA001 haplotypes were built partly from these reads, and at
  RAPGEF2 and TBP the reads disagree with them.
- Research code, not for diagnostic use.

## Reproduce
The figures and tables, from the per-read tables in `data/` (seconds, no cluster):
```bash
conda env create -f environment.yml && conda activate repeats
python analysis/compare_platforms.py
python analysis/controls.py
```
The pipeline on simulated reads with known answers:
```bash
python test/make_toy.py test/data
nextflow run main.nf -profile test
python test/check.py results/test/per_read.tsv test/data/truth.tsv
```
PacBio from the public BAMs (a few minutes):
```bash
bash scripts/get_reference.sh
bash scripts/get_data_lists.sh
nextflow run main.nf
```
Nanopore from raw signal. The archives total about 1.2 TB, but they are streamed and only the reads that
cover each gene are stored (a few MB). Needs Slurm, plus conda environments in `$VSC_DATA/conda-envs`:
`repeats` (above) and `pod5` (with `blue-crab`).
```bash
mkdir -p logs
sbatch --array=0-5 scripts/ont_batch.sh                     # on-target reads
bash scripts/ont_ontarget.sh SRR17859109 FMR1               # one more run, not in the array
sbatch scripts/ont_signal_batch.sh                          # their raw signal
bash scripts/setup_dorado.sh                                # Dorado 0.9.6, the last release for R9.4.1
sbatch scripts/ont_basecall_cpu.slurm                       # default chunks
sbatch scripts/ont_basecall_cpu.slurm 80000                 # large chunks
bash scripts/ont_methylation.sh; bash scripts/ont_methylation.sh 80000
bash scripts/size_ont.sh > results/ont/sizes.tsv            # original basecalls
```

Controls, from the work folder of `hifiasm-vs-truth` (about an hour on 36 cores):
```bash
sbatch scripts/controls.slurm
```

## How it works
- `main.nf`: TRGT sizes the repeat and assigns each PacBio read to a copy, `modkit` extracts 5mC, and
  `bin/join_reads.py` puts both on one row per molecule.
- `bin/size_reads.py`: finds the 500 bp on each side of the repeat in every read, on either platform.
  It agrees with TRGT within 3 bp on 99.9% of PacBio reads, and keeps reads that end inside a repeat.
- `bin/size_contigs.py`: finds each repeat in an assembly by its flanks and measures it with the same code.
- `scripts/ont_signal.py`: pulls single reads out of BLOW5 files of up to 105 GB over HTTP.

Things that went wrong and are now handled:
- An `MM` tag does not mean 5mC was called: it can hold only 6mA. Reads without 5mC are `NA`, never 0.
- `modkit extract --mapped-only` drops bases inserted relative to the reference, so most of an expansion.
- FXN sits inside an Alu element. A 150 bp anchor also matches other Alu copies; 500 bp does not.
- TRGT lists FXN as `A,GAA`; counting units by the first motif gives three times too many.

## Data
- PacBio PureTarget, 24 Coriell libraries (Revio, SPRQ), from PacBio's public datasets. Only the affected
  gene is released per sample.
- Nanopore R9.4.1 adaptive sampling: PRJNA786382, Stevanovski et al. 2022.
- Controls: HG002 (Q100 v1.1 haplotypes) and KSA001, as in `hifiasm-vs-truth`.
- TRGT pathogenic repeat catalog, [doi:10.5281/zenodo.8329210](https://doi.org/10.5281/zenodo.8329210) (CC BY 4.0).

Code: MIT licence. Built with Claude as a coding partner.
