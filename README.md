# Nigerian colorectal cancer neoantigens

Code and derived tables for my preprint "Predicted neoantigen landscape and HLA coverage of Nigerian colorectal cancers" (29 December 2026).

The paper is in this repository as `Awoyo_2026_Nigerian_CRC_neoantigens_preprint.pdf`, with the source in `manuscript.md` and Figure 1 in `figures/figure1.png`.

## What the analysis does

1. Reads somatic mutations for 64 Nigerian colorectal tumours from cBioPortal study `crc_nigerian_2020`.
2. Builds mutant and wild-type 9-mer and 10-mer peptides for missense mutations.
3. Rebuilds frameshift mutations from Ensembl GRCh37 transcripts with VEP and checks each rebuilt protein against the reported change.
4. Scores peptides against 73 HLA class I alleles with MHCflurry 2.5.45.
5. Calculates predicted HLA coverage with Nigerian frequencies from the Allele Frequency Net Database (AFND) and builds a 12-target shared panel.

## Main results

- 63 of 64 tumours have at least one predicted neoantigen. Median: 24 peptides and 5 mutated genes per tumour.
- Frameshift mutations add predicted neoantigens in 38 tumours.
- Mean predicted coverage: 92.7% with Nigerian HLA frequencies, 78.4% with alleles common in Europe only, 21.4% with HLA-A*02:01 alone.
- 56 mutations recur in two or more tumours.
- A 12-target shared panel with one lead peptide per target covers an expected 47.2% of the cohort, against 21.4% for an A*02:01-only design.

## Files

- `pipeline/01_build_peptides.py` to `pipeline/10_figures.py`: analysis steps in order.
- `pipeline/panel.json`: the 73-allele panel with Nigerian and German frequencies.
- `results/coverage_all.csv`: per-tumour predicted coverage under each HLA set.
- `results/shared_candidates.csv`: recurrent targets with coverage in Nigerians and Germans.
- `results/panel_design.csv`: the 12-target panel with lead peptides.
- `results/panel_curve.csv`: expected patient coverage as targets are added.
- `results/neoantigen_pairs_all.csv.gz`: predicted peptide-allele pairs (columns needed for coverage, panel design and Figure 1).

## How to run

```
pip install -r requirements.txt
```

Put these input files in `data/`:

- `crc_nigerian_2020_mutations.json`: mutations from cBioPortal study crc_nigerian_2020
- `seq/uniprot_human_reviewed.fasta`: reviewed human protein sequences from UniProt
- `afnd_nigeria_all.json`: AFND population 3112 (Nigeria) records

Then run the steps in order from the repository root:

```
python pipeline/01_build_peptides.py
python pipeline/02_score_mut.py
python pipeline/03_score_wt.py
python pipeline/04_coverage.py
python pipeline/05_vep_frameshift.py
python pipeline/05b_fix_insertions.py
python pipeline/06_frameshift_peptides.py
python pipeline/07_score_fs.py
python pipeline/08_coverage_all.py
python pipeline/09_panel_design.py
python pipeline/10_figures.py
```

Steps 05 and 06 call the Ensembl GRCh37 REST service and need a network connection.

## Data sources

- cBioPortal, study crc_nigerian_2020 (Alatise et al., Nat Commun 2021)
- Allele Frequency Net Database (AFND)
- Ensembl GRCh37
- UniProt

## Author

Emmanuel Ifeoluwa Awoyo, independent researcher, Lagos, Nigeria. Contact: awoyoemmanuel12@gmail.com
