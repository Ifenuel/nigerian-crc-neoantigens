# Nigerian colorectal cancer neoantigens

This repository holds the code, derived tables, figures and sequences for our preprint, **"Predicted neoantigen landscape, HLA coverage and a shared mRNA vaccine design for Nigerian colorectal cancers"** (30 December 2026).

We took the 64 Nigerian colorectal tumours in cBioPortal study `crc_nigerian_2020`, predicted which mutated peptides would bind HLA class I, and checked who a neoantigen vaccine built on them would actually reach using Nigerian HLA frequencies. We then picked a shared panel of twelve targets and built an mRNA construct from them, which we call **NCS-12**.

The paper is here as `Awoyo_2026_Nigerian_CRC_neoantigens_preprint.pdf`, with the source in `manuscript.md`.

## What we found

- 63 of the 64 tumours carry at least one predicted neoantigen. The median is 24 peptides and 5 mutated genes per tumour.
- Frameshift mutations add predicted neoantigens in 38 tumours.
- With Nigerian HLA frequencies, mean predicted coverage of a tumour is 92.7%. Using only alleles that are common in Europe, it is 78.4%.
- HLA-A*02:01 presents a predicted neoantigen in 43 of the 63 tumours, but only 31.4% of Nigerians carry any A*02 allele. HLA-A*02:01 is carried by 21.4% of Nigerians, which caps an A*02:01-only design; only 43 of 64 tumours had an A*02:01-presented neoantigen, giving about 14.4% expected cohort coverage under the same model.
- 56 mutations recur in two or more tumours.
- Several shared targets cover far more Nigerians than Germans. KRAS G12D is 66.8% in Nigerians against 32.3% in Germans. TP53 R282W is 38.6% against 0.8%.
- A shared panel of 12 targets, with one lead peptide each, has model-based expected coverage of 47.2% in the same 64 tumours used to choose it; this internal estimate is optimistic.
- NCS-12 is a 161-amino-acid construct: PADRE, a GPGPG linker, and the twelve lead neoepitopes joined by AAY linkers.
- We wrote NCS-12 as a full mRNA. The transcript is 766 nucleotides: the human beta-globin 5' and 3' UTRs, a codon-optimised 489-nucleotide ORF (57.7% GC, CAI 0.903) that starts with ATG, and a 120-adenine tail.

These are model predictions. The construct has not been made or tested in a lab. Section 5 of the manuscript is the laboratory protocol for testing it, with a pass rule for each step.

## Files

- `manuscript.md`: the full preprint text, with references in APA 7th edition style.
- `Awoyo_2026_Nigerian_CRC_neoantigens_preprint.pdf`: the typeset PDF.
- `figures/`: six single-panel figures and the graphical abstract (`graphical_abstract.png`). Fig 1 predicted neoantigens per tumour; Fig 2 coverage per tumour with European-common alleles and the Nigerian panel; Fig 3 top presenting alleles; Fig 4 shared targets in Nigerians and Germans; Fig 5 panel build-up curve; Fig 6 NCS-12 construct map.
- `pipeline/01_build_peptides.py` to `pipeline/13_optimise_mrna.py`: the analysis in order. `pipeline/11_design_construct.py` builds the protein, `pipeline/12_figures.py` draws the six figures, and `pipeline/13_optimise_mrna.py` builds the mRNA with its UTRs, codon optimisation and poly(A) tail.
- `pipeline/panel.json`: the 73-allele panel with Nigerian and German frequencies.
- `results/NCS12_construct.fasta`: the NCS-12 protein sequence (161 aa).
- `results/NCS12_mRNA.fasta`, `results/NCS12_mRNA_features.csv`, `results/NCS12_mRNA_summary.txt`: the full mRNA sequence, the map of its regions, and the GC, CAI and motif checks.
- `mrna/`: the HBB reference record (NM_000518.5), the extracted UTRs, and the human codon usage table used for optimisation.
- `results/construct_parts.csv` and `results/construct_summary.txt`: construct layout, length, mass, charge and GC content.
- `results/coverage_all.csv`: per-tumour predicted coverage under each HLA set.
- `results/shared_candidates.csv`: recurrent targets with coverage in Nigerians and Germans.
- `results/panel_design.csv`: the 12-target panel with lead peptides.
- `results/panel_curve.csv`: expected patient coverage as targets are added.
- `results/neoantigen_pairs_all.csv.gz`: predicted peptide-allele pairs.

## Running it

```
pip install -r requirements.txt
```

Put these input files in `data/`:

- `crc_nigerian_2020_mutations.json`: mutations from cBioPortal study `crc_nigerian_2020`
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
python pipeline/11_design_construct.py
python pipeline/12_figures.py
python pipeline/13_optimise_mrna.py
```

Steps 05 and 06 call the Ensembl GRCh37 REST service and need a network connection.

## Data sources

- cBioPortal, study `crc_nigerian_2020` (Alatise et al., *Nature Communications*, 2021)
- Allele Frequency Net Database (AFND)
- Ensembl GRCh37
- UniProt
- MHCflurry 2.5.45
- Ensembl VEP

## Authors

Emmanuel Ifeoluwa Awoyo and Ogunjemilua Adedoyin Bankole, Epigenetics and Molecular Biology Laboratory, Department of Physiology, Federal University of Technology, Akure, Ondo State, Nigeria.
ORCID: 0009-0008-5052-5389 (Emmanuel Ifeoluwa Awoyo)
Correspondence: Emmanuel Ifeoluwa Awoyo (awoyoemmanuel12@gmail.com)
