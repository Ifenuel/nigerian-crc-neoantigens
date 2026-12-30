# Predicted neoantigen landscape, HLA coverage and a shared mRNA vaccine design for Nigerian colorectal cancers

**Emmanuel Ifeoluwa Awoyo** and **Ogunjemilua Adedoyin Bankole**

Epigenetics and Molecular Biology Laboratory, Department of Physiology, Federal University of Technology, Akure, Nigeria

Emails: Emmanuel Ifeoluwa Awoyo, awoyoemmanuel12@gmail.com; Ogunjemilua Adedoyin Bankole, ogunjemiluaphs187752@futa.edu.ng

Correspondence: Emmanuel Ifeoluwa Awoyo, awoyoemmanuel12@gmail.com

ORCID: 0009-0008-5052-5389 (Emmanuel Ifeoluwa Awoyo)

*30 December 2026*

---

## Abstract

**Background.** Neoantigen vaccines are designed around peptides predicted to bind a person's HLA molecules. Most vaccine targets, and most tools built to choose them, assume HLA types that are common in Europe. We asked what the predicted neoantigen landscape of Nigerian colorectal tumours looks like when Nigerian HLA frequencies are used, and whether that landscape supports a vaccine construct built for Nigerians.

**Methods.** We analysed 64 Nigerian colorectal carcinomas from cBioPortal study crc_nigerian_2020. We mapped missense mutations to UniProt protein sequences and rebuilt frameshift mutations from Ensembl transcript sequences, checking every rebuilt protein against the reported change. We predicted binding of 9-mer and 10-mer peptides to 73 HLA class I alleles with MHCflurry 2.5.45 and computed population coverage with Nigerian and German allele frequencies from the Allele Frequency Net Database. We then chose a shared panel of recurrent targets and assembled them into one mRNA construct.

**Results.** Sixty-three of 64 tumours had at least one predicted neoantigen, with a median of 24 peptides and 5 mutated genes per tumour. Frameshift mutations added predicted neoantigens in 38 tumours. Mean predicted coverage of a tumour was 92.7% with Nigerian HLA frequencies, compared with 78.4% using only alleles common in Europe. HLA-A*02:01 presented a predicted neoantigen in 43 of 63 tumours, yet only 31.4% of Nigerians carry any A*02 allele, and 21.4% carry A*02:01. This frequency caps any A*02:01-only design at about 21.4% of Nigerians. The 47.2% panel figure is a model-based expected coverage of the 64-tumour cohort and is not directly comparable with that carrier ceiling. Fifty-six mutations recurred in two or more tumours. Several shared targets gave much higher predicted coverage in Nigerians than in Germans (KRAS G12D, 66.8% vs 32.3%; TP53 R282W, 38.6% vs 0.8%; TP53 R175H, 27.3% vs 1.4%). A 12-target shared panel with one lead peptide per target had model-based expected coverage of 47.2% in this cohort; this internal estimate is optimistic because the panel was chosen on the same tumours. From this panel we designed **NCS-12**, a 161-amino-acid construct carrying PADRE and the twelve lead neoepitopes separated by AAY linkers. We then wrote it as a full 766-nucleotide mRNA with human beta-globin untranslated regions and a 120-adenine tail, and set out the laboratory protocol that would test it.

**Conclusion.** Nigerian colorectal tumours carry many predicted neoantigens across common Nigerian HLA types. A*02:01-based design leaves most Nigerian patients out. A small shared panel matched to Nigerian HLA frequencies raises model-based coverage of this cohort to 47.2% in the same data used to select it, so that estimate is optimistic and needs external validation. We turn that panel into a candidate mRNA vaccine sequence. To our knowledge this is the first HLA-aware neoantigen analysis of Nigerian tumours and the first vaccine construct designed around Nigerian HLA frequencies. The design is computational and needs laboratory testing, and the protocol for that testing is included.

**Keywords:** colorectal cancer; neoantigens; HLA; Nigeria; cancer vaccine; mRNA construct; frameshift mutations

---

## What this paper contributes

- The first map of predicted neoantigens across Nigerian HLA class I types in any Nigerian tumour cohort, using 64 colorectal cancers.
- An estimate that HLA-A*02:01 is carried by 21.4% of Nigerians, which caps any A*02:01-only vaccine design, while A*02 itself is carried by 31.4%.
- A 12-target shared panel, with lead peptides, with model-based expected coverage of 47.2% in the same 64 tumours used to choose it; this internal estimate is optimistic.
- NCS-12, a 161-amino-acid candidate antigen built from the panel, written as a full mRNA (human beta-globin UTRs, codon-optimised 489-nucleotide ORF, 120-adenine tail) and offered as a candidate construct for synthesis and testing together with a step-by-step laboratory protocol for testing it.

**Graphical abstract.** From 64 Nigerian colorectal tumours to a predicted 12-target panel, the NCS-12 mRNA design and its proposed laboratory test.

![Graphical abstract](figures/graphical_abstract.png)

---

## 1. Introduction

Neoantigens are short peptides produced by mutations that exist only in tumour cells. When an HLA class I molecule carries one of these peptides to the cell surface, T cells can recognise it and kill the tumour cell. This idea has carried personalised cancer vaccines into trials. Personalised RNA and peptide vaccines produced lasting neoantigen-specific T cells in pancreatic cancer (Rojas et al., 2023; Sethna et al., 2025), and responses have been reported in liver cancer (Yarchoan et al., 2024), kidney cancer (Braun et al., 2025) and triple-negative breast cancer (Sahin et al., 2026). In resected melanoma, mRNA-4157/V940 plus pembrolizumab improved recurrence-free and distant-metastasis-free survival (Weber et al., 2024; Khattak et al., 2026), and autogene cevumeran produced T cell responses in advanced solid tumours (Lopez et al., 2025). The earlier personalised RNA vaccine for melanoma already showed that an individual's mutanome can be targeted in the clinic (Sahin et al., 2017).

Choosing targets is a computational step before any patient is enrolled. Software ranks peptides by predicted HLA binding and, in newer pipelines, by features linked to T cell recognition. The ranking is imperfect. In the TESLA consortium, most predicted neoantigens did not trigger a T cell response (Wells et al., 2020), and later work improved prediction by combining immunogenicity data with harmonised datasets (Müller et al., 2023). A 2026 benchmark found that prioritisation tools still disagree and that no single pipeline wins in every cohort (Zyrin et al., 2026), and another review pointed to the gap between predicting peptide binding and predicting what an mRNA vaccine will actually achieve at the population level (Kamaliasl et al., 2026).

HLA is the most variable part of the human genome, and allele frequencies differ widely between populations (Arrieta-Bolaños et al., 2023). African populations carry the highest HLA diversity, with low linkage disequilibrium and many rare alleles (Testi et al., 2015). Yet most shared-antigen therapies are restricted to HLA-A*02, and HLA-driven differences in access to cancer immunotherapy remain an open field (Oseni et al., 2025). A 2026 study of an off-the-shelf colorectal cancer panel reported coverage only for Asian and Caucasian populations (Tran et al., 2026). Nigerian breast and colorectal tumours have their own mutation patterns (Pitt et al., 2018; Ansari-Pour et al., 2021; Alatise et al., 2021), and a 2026 sequencing study of more than 1,000 East and West Africans found 362 HLA alleles, 24 of them new (Rosario et al., 2026). None of the published Nigerian cancer genomics studies reported neoantigen prediction.

We have found no published neoantigen analysis of Nigerian or West African tumours. A search of Europe PMC on 29 December 2026 for neoantigen together with Nigeria, Nigerian, West Africa and sub-Saharan Africa returned no such analysis, and no neoantigen vaccine trial in the ClinicalTrials.gov registry lists a site in Nigeria. The closest work is the colorectal off-the-shelf panel that reported no African coverage (Tran et al., 2026). A 2026 pan-cancer framework has also proposed pre-manufactured, HLA-matched mRNA vaccine libraries built from shared tumour-specific epitopes, and illustrated their reach across broad ancestry groups that include African ancestry (Niazi, 2026). That framework is not tied to any Nigerian cohort and does not use Nigerian HLA frequencies.

This paper therefore does two things. First, it maps predicted neoantigens of Nigerian colorectal cancers across Nigerian and European HLA types, including frameshift mutations, and asks who a vaccine built on typical shared targets would actually reach. Second, it turns the recurrent targets into a concrete mRNA construct, NCS-12, and opens that sequence for synthesis and testing.

---

## 2. Results

### 2.1 Mutations and peptides

The cBioPortal study crc_nigerian_2020 contains 64 Nigerian colorectal tumours and 1,531 somatic mutations. Of these, 988 are missense and 397 are frameshift insertions or deletions. After mapping to UniProt reviewed sequences, 919 missense mutations had the expected wild-type residue at the reported position. We dropped 64 mutations whose protein change did not match the canonical isoform and 5 genes that are not in the reviewed proteome. The kept mutations gave 17,213 mutant 9-mer and 10-mer peptides (16,211 unique), each with its matching wild-type peptide.

We rebuilt the frameshift mutations from transcript sequences. VEP (GRCh37) reported a frameshift consequence for 384 of the 397 mutations. Of these, 364 could be rebuilt and translated, and 338 reproduced the protein change recorded in cBioPortal, with the same altered residue and the same distance to the new stop codon. We dropped 13 mutations that failed this check and 20 that had no new stop. The 338 verified mutations gave 12,118 peptides (9,853 unique).

### 2.2 Predicted neoantigens in each tumour

We ran MHCflurry 2.5.45 on all peptides against 73 HLA class I alleles (O'Donnell et al., 2020). A mutant peptide counted as a neoantigen if its predicted affinity was below 500 nM and its percentile rank below 2. For missense peptides, the matching wild-type peptide also had to be a weak binder (affinity above 500 nM). Frameshift peptides have no wild-type counterpart, so only the mutant peptide was tested. This left 8,463 missense peptide-allele pairs (2,673 peptides, 842 mutations) and 24,232 frameshift pairs (3,781 peptides, 327 mutations).

In total, 63 of the 64 tumours had at least one predicted neoantigen. The median was 24 peptides per tumour (range 1 to 742) and 5 mutated genes per tumour (range 1 to 138). The mean was higher (118.6 peptides and 18.6 genes) because one tumour was hypermutated. Frameshift neoantigens appeared in 38 tumours, with a median of 1 and a mean of 5.2 frameshift mutations per tumour. Figure 1 shows the distribution across tumours, including the single tumour with no predicted neoantigen.

**Figure 1. Predicted neoantigen peptides per tumour.** Each dot is one of the 63 tumours with at least one predicted neoantigen. Grey dots have missense targets only; green dots also have at least one frameshift target. The x-axis is logarithmic. The dashed line marks the median of 24 peptides per tumour.

![Figure 1](figures/fig1_neoantigens_per_tumour.png)

### 2.3 Predicted HLA coverage

Our panel has 53 alleles that represent every Nigerian allele group above 0.3% frequency in the AFND Nigeria data, plus 20 extra alleles from a German donor panel (73 in total). We turned allele frequency into the fraction of people who carry the allele, and we calculated coverage of a tumour as 1 minus the product of (1 − carrier frequency) over the panel alleles that present at least one of its predicted neoantigens. This assumes that alleles are inherited independently.

With Nigerian frequencies, mean predicted coverage of a tumour was 92.7% (median 98.1%). When we kept only alleles common in Europe and scored them with Nigerian frequencies, mean coverage fell to 78.4%. With German frequencies on the same targets it was 85.6%. HLA-A*02:01 alone gave 21.4%. Figure 2 shows the comparison for each tumour; most tumours gain coverage when Nigerian alleles are included.

**Figure 2. Predicted coverage of each tumour with European-common alleles and with the Nigerian allele panel.** Each row is one tumour, sorted by coverage under Nigerian frequencies. Grey dots use only alleles common in Europe, scored with Nigerian carrier frequencies. Green dots use the full Nigerian panel. Dashed lines are means (78.4% and 92.7%).

![Figure 2](figures/fig2_coverage_per_tumour.png)

HLA-A*02:01 presented at least one predicted neoantigen in 43 of the 63 tumours (68%). The problem is the carrier rate: 31.4% of Nigerians carry any A*02 allele, against 48.7% of Germans who carry A*02:01. So even a perfect A*02:01 target list reaches about one in five Nigerian patients. Among the alleles that presented predicted neoantigens in the most tumours were C*16:01 (57 of 63), C*02:02 (53), C*12:03 (53), C*03:04 (51), B*15:03 (49) and A*33:03 (45) (Figure 3).

**Figure 3. Nigerian HLA class I alleles ranked by the number of tumours in which they present a predicted neoantigen.** Amber marks HLA-A*02:01, the allele most shared-antigen vaccines are built around. Only 31.4% of Nigerians carry any A*02 allele.

![Figure 3](figures/fig3_top_alleles.png)

### 2.4 Recurrent targets

Fifty-six mutations appeared in two or more tumours and had at least one predicted neoantigen through a Nigerian allele (59 if alleles outside the Nigerian panel are counted). Table 1 lists the top 12 by number of tumours. KRAS G12D is the most frequent: 13 of the 64 tumours carry it, and its predicted peptides cover 66.8% of Nigerians, against 32.3% of Germans. Figure 4 compares Nigerian and German coverage for these targets. The gap is widest for TP53 R282W and R175H, which go from 0.8% and 1.4% in Germans to 38.6% and 27.3% in Nigerians. The alleles that present them (B*58:01, A*33:03, A*74:01 and A*32:01) are common in Nigeria and rare in Europe.

**Table 1. Recurrent predicted neoantigens in Nigerian colorectal tumours (top 12 by number of tumours).** Coverage uses all predicted peptides of the mutation, in Nigerians and in Germans.

| Gene | Change | Tumours | Peptides | Coverage, Nigeria | Coverage, Germany | Top presenting alleles |
| --- | --- | --- | --- | --- | --- | --- |
| KRAS | G12D | 13 | 4 | 0.668 | 0.323 | C*04:01, C*16:01, C*17:01, C*08:04 |
| RNF43 | G659Vfs*41 | 6 | 29 | 0.996 | 0.989 | C*04:01, B*53:01, C*07:01, A*02:01 |
| KRAS | G13D | 6 | 3 | 0.759 | 0.566 | C*04:01, C*02:02, C*03:04, C*16:01 |
| WDR87 | K2720Rfs*57 | 5 | 17 | 0.993 | 0.983 | C*04:01, C*07:01, A*02:01, B*15:03 |
| BLM | N515Mfs*16 | 5 | 13 | 0.894 | 0.669 | B*15:03, A*30:01, B*58:01, C*02:02 |
| KRAS | G12V | 5 | 6 | 0.701 | 0.662 | A*02:01, C*02:02, C*03:04, C*16:01 |
| PTCH1 | S1203Afs*52 | 4 | 26 | 0.996 | 0.976 | C*04:01, B*53:01, C*07:01, A*02:01 |
| APC | T1556Nfs*3 | 4 | 1 | 0.472 | 0.223 | B*15:03, B*44:03, B*49:01, B*18:01 |
| ASXL1 | G645Vfs*58 | 3 | 21 | 0.993 | 0.949 | C*04:01, C*07:01, A*02:01, B*15:03 |
| HNF1A | P291Qfs*51 | 3 | 18 | 0.981 | 0.958 | C*07:01, A*02:01, B*15:03, A*30:01 |
| IGF1R | G912Lfs*26 | 3 | 17 | 0.981 | 0.958 | C*04:01, C*07:01, B*15:03, A*30:01 |
| MSH6 | F1088Lfs*5 | 3 | 5 | 0.967 | 0.959 | C*04:01, B*53:01, A*02:01, C*02:02 |

**Figure 4. Shared targets reach more Nigerians than Germans.** Each row is one of the twelve most recurrent targets. Grey dots show predicted population coverage with German HLA frequencies; green dots use Nigerian frequencies; fs = frameshift.

![Figure 4](figures/fig4_shared_targets.png)

### 2.5 A shared 12-target panel for Nigerian patients

The coverage numbers in Table 1 count every peptide a mutation can make, and frameshift mutations make many peptides. A vaccine has to pick a small number of peptides, so we built a panel the way a designer would: one lead peptide per target.

For each recurrent mutation we chose the peptide predicted to bind the largest number of Nigerian panel alleles. Then we added targets one at a time, always picking the one that gave the largest gain in expected patient coverage. A patient counts as covered when their tumour carries one of the chosen mutations and their HLA type presents the lead peptide of at least one chosen mutation in that tumour. We used Nigerian carrier frequencies and assumed that HLA type and tumour mutation are independent.

The result is a 12-target panel (Table 2, Figure 5). KRAS G12D adds 13.4 percentage points on its own. Four targets reach 30.6%, six reach 37.5%, and twelve reach 47.2% of the 64 tumours. For comparison, 21.4% of Nigerians carry HLA-A*02:01, which caps an A*02:01-only design at about that level; this is a carrier-frequency ceiling. Only 43 of the 64 tumours had an A*02:01-presented neoantigen, so an all-A*02:01 design would cover about 14.4% of this cohort under the same model. Because the panel was chosen on the same 64 tumours used to score it, the 47.2% figure is an internal, optimistic estimate and needs validation in an independent cohort. Six of the twelve targets are frameshift mutations.

**Table 2. A 12-target shared panel for Nigerian colorectal cancer.** Lead peptide is the peptide that binds the most Nigerian panel alleles; coverage is its predicted Nigerian population coverage; cumulative is the expected share of the 64 patients covered by the panel up to that row.

| Rank | Target | Tumours | Lead peptide | Nigerian alleles | Coverage | Cumulative |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | KRAS G12D | 13 | GADGVGKSAL | 6 | 0.649 | 13.4% |
| 2 | RNF43 G659Vfs*41 | 6 | VPPSPPLAL | 28 | 0.976 | 20.6% |
| 3 | KRAS G13D | 6 | AGDVGKSAL | 6 | 0.701 | 26.2% |
| 4 | WDR87 K2720Rfs*57 | 5 | SSDIQKTAL | 16 | 0.868 | 30.6% |
| 5 | KRAS G12V | 5 | AVGVGKSAL | 5 | 0.480 | 34.4% |
| 6 | ARID1A G276Efs*87 | 2 | LPSPPPPPP | 38 | 0.990 | 37.5% |
| 7 | NF1 I679Dfs*21 | 3 | RSGPVHVSV | 18 | 0.881 | 40.5% |
| 8 | WDR87 R1588Tfs*40 | 2 | NTSPRREEI | 9 | 0.690 | 42.7% |
| 9 | APC T1556Nfs*3 | 4 | QEKEAEKNY | 8 | 0.472 | 44.0% |
| 10 | ATP8B2 A49V | 2 | EYNEKFQYV | 6 | 0.687 | 45.1% |
| 11 | TP53 R282W | 3 | RVCACPGRDW | 3 | 0.281 | 46.2% |
| 12 | TP53 R248Q | 2 | NQRPILTII | 8 | 0.505 | 47.2% |

**Figure 5. Expected share of Nigerian patients covered as targets are added.** The green line is the greedy 12-target panel with one lead peptide per target, scored with Nigerian carrier frequencies. The amber dashed line is the carrier frequency of HLA-A*02:01 in Nigerians (21.4%), the ceiling for an A*02:01-only design. The green curve is fitted on the same 64 tumours used to choose the panel, so it is an internal and optimistic estimate. The tumour with no predicted neoantigen counts as uncovered.

![Figure 5](figures/fig5_panel_curve.png)

### 2.6 From panel to vaccine construct: NCS-12

A target list becomes a vaccine only when it is written as one molecule. We therefore assembled the twelve lead peptides into a single open reading frame, NCS-12. The construct begins with PADRE, a universal CD4 helper epitope that recruits T cell help for a cytotoxic response (Alexander et al., 1994), followed by a GPGPG linker. The twelve neoepitopes follow in panel order, each separated by an AAY cleavage site, a linker commonly used in multi-epitope constructs because it marks the junction for the proteasome so that each peptide is released intact.

NCS-12 is 161 amino acids long, with a calculated mass of 16.7 kDa and a net charge of +4 at pH 7.4. Figure 6 maps the construct and Table 3 gives the position of every epitope. Section 2.7 turns the protein into a complete mRNA transcript, summarised in Table 4.

**Figure 6. Map of the NCS-12 construct.** PADRE (amber) is followed by a GPGPG linker and the twelve lead neoepitopes, numbered as in Table 2 and joined by AAY linkers. The construct is 161 amino acids.

![Figure 6](figures/fig6_construct_map.png)

**Table 3. Organisation of the NCS-12 construct.** Positions are amino acid coordinates in the 161-residue protein.

| Position | Region | Sequence | Purpose |
| --- | --- | --- | --- |
| 1–13 | PADRE | AKFVAAWTLKAAA | Universal CD4 helper epitope |
| 14–18 | GPGPG linker | GPGPG | Separates helper epitope from neoepitopes |
| 19–28 | KRAS G12D | GADGVGKSAL | Shared neoepitope 1 |
| 32–40 | RNF43 G659Vfs*41 | VPPSPPLAL | Shared neoepitope 2 |
| 44–52 | KRAS G13D | AGDVGKSAL | Shared neoepitope 3 |
| 56–64 | WDR87 K2720Rfs*57 | SSDIQKTAL | Shared neoepitope 4 |
| 68–76 | KRAS G12V | AVGVGKSAL | Shared neoepitope 5 |
| 80–88 | ARID1A G276Efs*87 | LPSPPPPPP | Shared neoepitope 6 |
| 92–100 | NF1 I679Dfs*21 | RSGPVHVSV | Shared neoepitope 7 |
| 104–112 | WDR87 R1588Tfs*40 | NTSPRREEI | Shared neoepitope 8 |
| 116–124 | APC T1556Nfs*3 | QEKEAEKNY | Shared neoepitope 9 |
| 128–136 | ATP8B2 A49V | EYNEKFQYV | Shared neoepitope 10 |
| 140–149 | TP53 R282W | RVCACPGRDW | Shared neoepitope 11 |
| 153–161 | TP53 R248Q | NQRPILTII | Shared neoepitope 12 |

The eleven AAY linkers occupy residues 29–31, 41–43, 53–55, 65–67, 77–79, 89–91, 101–103, 113–115, 125–127, 137–139 and 150–152.

**NCS-12 protein sequence (PADRE at the N-terminus):**

```
AKFVAAWTLKAAAGPGPGGADGVGKSALAAYVPPSPPLALAAYAGDVGKSALAAYSSDIQKTALAAYAVG
VGKSALAAYLPSPPPPPPAAYRSGPVHVSVAAYNTSPRREEIAAYQEKEAEKNYAAYEYNEKFQYVAAYR
VCACPGRDWAAYNQRPILTII
```

**NCS-12 coding sequence in the mRNA (489 nt, ATG start and TGA stop included, encoding Met plus the 161-residue antigen):**

```
ATGGCCAAATTTGTGGCCGCTTGGACACTGAAAGCTGCTGCTGGACCTGGACCTGGAGGAGCTGATGGAG
TGGGCAAATCTGCTCTGGCTGCTTATGTGCCTCCTTCTCCTCCTCTGGCTCTGGCTGCTTATGCTGGAGA
TGTGGGCAAATCTGCCCTGGCCGCCTATTCTTCTGATATTCAGAAGACAGCCCTGGCCGCTTATGCCGTG
GGAGTGGGCAAATCTGCCCTGGCCGCCTATCTGCCTTCTCCTCCTCCTCCTCCTCCTGCCGCCTATAGAT
CTGGACCTGTGCACGTGTCTGTGGCCGCCTATAATACCTCTCCTAGAAGAGAGGAGATCGCCGCCTACCA
GGAGAAGGAGGCCGAGAAGAATTACGCCGCCTACGAGTACAATGAGAAGTTCCAGTACGTGGCCGCCTAC
AGAGTGTGCGCCTGCCCTGGCAGAGACTGGGCCGCCTACAACCAGAGACCCATCCTGACCATCATCTGA
```

We checked the construct for internal faults before writing this paper. Each of the twelve lead peptides appears once, in the intended order, and none of the linker junctions creates a stop codon. The coding sequence begins with a start codon ahead of PADRE and ends with the twelfth epitope followed by a single stop codon, so it translates to the 161-residue construct with an initiator methionine. The sequence is a candidate construct for synthesis and testing in the assays described below.


### 2.7 A complete mRNA candidate construct for testing

A protein sequence is not a vaccine. To make the design usable by a laboratory we wrote NCS-12 as a full mRNA transcript. It follows the layout of clinical mRNA vaccines: a 5' cap, a short 5' untranslated region, the coding sequence, a 3' untranslated region and a poly(A) tail.

For the untranslated regions we used the human beta-globin gene (HBB, RefSeq NM_000518.5), because it is a human sequence and it is short. The 50-nucleotide 5' UTR ends in CACC, which gives the AUG a Kozak context (GACACCATGG). The 107-nucleotide 3' UTR is the HBB 3' UTR with its native polyadenylation signal removed, so that the tail is set only by the poly(A) tail at the 3' end. The tail is 120 adenines. The transcript is 766 nucleotides before the cap. A CleanCap AG cap and complete replacement of uridine with N1-methylpseudouridine belong to the manufacturing chemistry, so they are stated in the protocol (section 5) and not written into the sequence.

The ORF is 489 nucleotides and encodes an initiator methionine followed by the 161-residue antigen. We chose codons by dynamic programming over all synonymous codons for each residue, with three constraints: high usage in human genes, GC content near 56%, and no runs of four identical bases, no cryptic polyadenylation signal (AATAAA or ATTAAA) and no GGGG. The resulting ORF has a codon adaptation index of 0.903 against human codon usage and 57.7% GC, and the whole transcript has 54.3% GC (Table 4). The sequence translates back to the intended antigen plus stop, and it contains the twelve epitopes, PADRE and every linker in the intended order.

The first version of this construct used the single most frequent human codon for each residue, which gave 74.5% GC and long GC-rich stretches in the proline-rich epitopes. The redesigned ORF keeps the same protein, lowers and evens the GC, and removes motifs that make a sequence harder to synthesise and more likely to trigger innate RNA sensors. Table 4 lists the regions of the transcript, the sequence is in the repository as `results/NCS12_mRNA.fasta`, and section 5 gives the assays that would test it.

**Table 4. Architecture of the NCS-12 mRNA.** Coordinates are nucleotide positions in the 766-nucleotide transcript before the cap.

| Region | Position | Length (nt) | Feature |
| --- | --- | --- | --- |
| 5' cap | added during manufacture | 1 | CleanCap AG (m7GpppAmG) |
| 5' UTR | 1–50 | 50 | Human HBB 5' UTR (NM_000518.5), ends in CACC before AUG |
| Start codon | 51–53 | 3 | ATG, Kozak context GACACCATGG |
| Antigen coding sequence | 54–536 | 483 | 161 codons, ORF GC 57.7%, CAI 0.903 |
| Stop codon | 537–539 | 3 | TGA |
| 3' UTR | 540–646 | 107 | Human HBB 3' UTR without the AATAAA signal |
| Poly(A) tail | 647–766 | 120 | 120 adenines, encoded in the template |

---

## 3. Discussion

### 3.1 What this study solves

This is a target-discovery and design paper, and its contribution can be stated plainly. The first result is descriptive: 63 of 64 Nigerian colorectal tumours carry predicted neoantigens, with a median of 24 peptides and 5 mutated genes per tumour, and frameshift mutations add candidates in 38 tumours. Neoantigen predictions had not been reported for Nigerian tumours before, and frameshift neoantigens in particular are absent from the earlier Nigerian cancer genomics reports (Alatise et al., 2021).

The second result is a design problem. HLA-A*02:01 presents a predicted neoantigen in 68% of these tumours, so a target list built around A*02:01 looks productive if you only count tumours. Counting people changes the picture: 31.4% of Nigerians carry any A*02 allele, and 21.4% carry A*02:01, so an A*02:01-only vaccine is capped at about one in five Nigerians before any target is chosen. That is a property of HLA frequency in Nigeria, and no amount of better peptide ranking will fix it. The same tumour peptides give mean predicted coverage of 92.7% with Nigerian HLA frequencies and 78.4% with alleles common in Europe.

The third result is the answer to the question a clinician or funder would ask next: what would a Nigerian vaccine actually contain? We built a greedy 12-target panel using one lead peptide per target, which has model-based expected coverage of 47.2% in this cohort. That figure is not like-for-like with the A*02:01 carrier ceiling, and because the panel was selected on the same 64 tumours used to score it, it is optimistic. We then turned the panel into NCS-12, a 161-amino-acid candidate construct that carries PADRE and the twelve neoepitopes with AAY cleavage sites, and we provide it as a candidate mRNA design with a codon-optimised open reading frame and a validation protocol. This is the concrete vaccine design that follows from the analysis: twelve defined epitopes, including three shared KRAS neoepitopes and two TP53 neoepitopes whose predicted coverage in Nigerians is far above their coverage in Germans.

Several of the shared targets are attractive because they are well known drivers or truncating mutations. KRAS G12D, G13D and G12V are canonical oncogenic hotspots, and a vaccine containing all three covers three of the commonest KRAS changes in one construct. RNF43 G659Vfs*41 and WDR87 K2720Rfs*57 are frameshift neoantigens with high predicted coverage in both Nigerians and Germans, which makes them candidates for broader use beyond Nigeria. The recurrence of frameshifts in WDR87, BLM and PTCH1 also needs biological caution. BLM and PTCH1 are established cancer genes, while WDR87 is less clearly a driver. A recurrent frameshift can be a passenger that marks hypermutated or mismatch-repair-deficient tumours, or it can be a driver. Without MSI status and expression data we cannot tell whether these mutations are selected drivers, passengers or markers of MSI. We therefore treat them as candidate targets. WDR87 is included in NCS-12 because of its predicted coverage, not because it is proven to be a driver. TP53 R282W and R175H show the opposite pattern: German coverage is 0.8% and 1.4% against 38.6% and 27.3% in Nigerians, because the presenting alleles (B*58:01, A*33:03, A*74:01 and A*32:01) are common in West Africa. These are exactly the targets a Europe-centred design would discard, and exactly the ones a Nigerian panel should keep. The pan-cancer library framework of Niazi (2026) also matches shared epitopes to HLA, but it reasons from ancestry groups in general and does not measure the gap between European and Nigerian frequencies for a real Nigerian tumour cohort, as we do here.

### 3.2 Proposed experimental validation of NCS-12

The work in this paper stops at a sequence. The next stage is bench work, and the most useful thing we can leave for a laboratory is the order of experiments and the result each one has to produce. We have therefore written the test plan as a protocol (section 5) and summarised it here with a table of decision rules (Table 5). We have not run any of these experiments, and no laboratory results are reported in this paper.

The plan asks six questions in a fixed order, cheapest first. First, does each peptide bind the HLA protein the model says it binds? A competitive binding assay with recombinant HLA and beta-2 microglobulin measures that directly, and a peptide that fails here would also fail in any vaccine. Second, do T cells from people who carry that HLA type recognise the peptide? IFN-gamma ELISpot, before and after a short culture that expands memory cells, answers this with donor blood; peptide-MHC multimer staining then counts the specific CD8 T cells. Third, does the mRNA actually release the twelve epitopes? Transfect HLA-matched cells, pull the HLA class I molecules down, and read the eluted peptides by mass spectrometry against labelled standards for each of the twelve peptides and for the linker junctions. Fourth, do T cells kill the cells that received the mRNA? Fifth, does the mRNA prime CD8 T cells in a living immune system? That needs HLA-transgenic mice. Sixth, do T cells taken from colorectal cancer patients recognise these targets?

The value of a fixed order is that it can stop early. If a peptide does not bind, it is dropped before any animal work. If T cells from carriers do not respond to several peptides, the mRNA is not worth testing in mice. If the transfected cells present the intended peptides at a much lower level than the junctional peptides, the linker design has to be changed before anything else. The threshold for each step is given in Table 5.

What we expect, stated in advance so that the test can prove us wrong, follows from the prediction results. The strongest candidates are RNF43 G659Vfs*41 and KRAS G12D, which entered the panel on many Nigerian alleles, followed by KRAS G13D and WDR87 K2720Rfs*57. The proline-rich ARID1A peptide LPSPPPPPP is the prediction we trust least, despite its high predicted binding, because proline-rich sequences are processed poorly by the proteasome and may not be presented. TP53 R282W and R248Q are predicted to bind alleles common in Nigeria (A*33:03, B*58:01) but their affinity is lower, so their immunogenicity is the most uncertain part of the TP53 pair.

### 3.3 Limitations

The Nigerian HLA data are group-level (two-digit) frequencies from 258 stem cell donors, an unpublished entry in AFND, and we used one common representative subtype per group. Individual subtype frequencies could move the numbers. We had no RNA data, so we did not filter for expression and our candidate counts are higher than an expression-filtered analysis would give. Binding affinity is a proxy, and we used only MHCflurry; we did not compare NetMHCpan or another predictor, so the peptide ranking could change with a different model. In TESLA most predicted neoantigens did not trigger T cells (Wells et al., 2020), and predictor performance on non-European alleles is not well tested (Atkins et al., 2023). Our coverage formula assumes independent alleles and rises toward 100% when a tumour has many peptides, so the absolute values should be read as relative. HLA-C alleles are included in the panel, but HLA-C expression varies between people and tumours, and our model treats all HLA-C alleles as equally expressed; this may overestimate their contribution. The panel was chosen greedily on the same 64 tumours used to estimate its coverage, so 47.2% is an internal, optimistic figure and has not been validated in an independent cohort. Six of the twelve chosen targets are frameshifts. Frameshift mutations can arise in mismatch-repair-deficient tumours and may be passengers or markers of MSI. We had no MSI status, so we could not stratify by MSI or test whether the panel works equally in MSI and non-MSI tumours. The cohort covers one cancer type from one study, and no laboratory work was done.

The construct has its own uncertainties. PADRE is a foreign helper epitope, and whether it helps or distracts in a tumour vaccine in humans is untested here. The ORF codon choices were optimised for human codon usage, GC balance and absence of problematic motifs, and we did not model RNA secondary structure or measure expression. The HBB untranslated regions and the 120-adenine tail are standard choices that a manufacturer would confirm. Nucleoside modification and manufacturing yield were not tested. The linkers were checked to preserve each epitope and avoid stop codons, but junctional peptides could themselves be processed and presented, and the construct could generate peptide fragments beyond the twelve intended ones. Those questions belong to the assays in section 5.

### 3.4 Conclusion

Nigerian colorectal tumours carry a rich predicted neoantigen landscape across common Nigerian HLA class I types. A*02:01-based vaccine design leaves most Nigerian patients out, while a 12-target panel matched to Nigerian HLA frequencies has model-based expected coverage of 47.2% in this cohort, an internal estimate that needs external validation. That panel is now a candidate mRNA construct, NCS-12, with a defined sequence and a clear route to bench testing. To our knowledge this is the first HLA-aware neoantigen analysis of Nigerian tumours and the first vaccine construct designed around Nigerian HLA frequencies. The construct is a candidate for synthesis and testing, and the same approach can be applied to other Nigerian tumours once mutation and HLA data are available.

---

## 4. Methods

**Data sources.** Somatic mutations for 64 Nigerian colorectal tumours came from cBioPortal study crc_nigerian_2020 (Alatise et al., 2021; de Bruijn et al., 2023), downloaded on 29 December 2026. HLA allele and phenotype frequencies for Nigeria (population 3112, n = 258) and Germany (DKMS donors) came from the Allele Frequency Net Database API on the same day (Gonzalez-Galarza et al., 2020). Reviewed human protein sequences came from UniProt (UniProt Consortium, 2025). Transcript sequences and coding sequences came from Ensembl GRCh37.

**Missense peptides.** We kept missense mutations with a single amino acid change and checked the wild-type residue against the UniProt canonical sequence. For each kept mutation we generated all 9-mer and 10-mer peptides that span the mutated residue, and the matching wild-type peptide.

**Frameshift peptides.** We submitted frameshift variants to Ensembl VEP (GRCh37) in region mode (McLaren et al., 2016), with insertions anchored to the base at the end position. We rebuilt the mutant coding sequence from the Ensembl transcript CDS and translated it with the standard code. We kept only reconstructions that reproduced the cBioPortal protein change (altered residue and distance to stop). We kept 9-mer and 10-mer peptides that span the junction or lie within 30 residues of the new tail, unless the peptide also occurs in the wild-type protein.

**Binding prediction.** MHCflurry 2.5.45 (class I affinity and percentile rank) scored every peptide against 73 class I alleles: 53 Nigerian representatives and 20 extra German-panel alleles (O'Donnell et al., 2020). A newer model, NetMHCpan-4.2 (Nilsson et al., 2025), was not used. A mutant peptide was kept if affinity was below 500 nM and percentile rank below 2. For missense peptides the wild-type peptide had to have affinity above 500 nM.

**HLA panel and coverage.** Nigerian AFND allele-group frequencies were mapped to one common African-ancestry representative per group (for example B*53 to B*53:01, C*04 to C*04:01, A*30 to A*30:01). The population coverage approach follows earlier HLA coverage studies (Siame et al., 2026). Carrier frequency was taken from the AFND Nigeria entry where given and otherwise calculated as 1 − (1 − f)². German carrier frequencies were calculated in the same way from allele frequencies. Coverage of a tumour was 1 − Π(1 − p) over the panel alleles that presented at least one of its predicted neoantigens.

**Panel design.** For each mutation present in two or more tumours we chose one lead peptide: the peptide that bound the most Nigerian panel alleles, with ties broken by the lowest median percentile rank. We built the panel greedily. At each step we added the target that gave the largest increase in expected patient coverage, where coverage is the mean over all 64 tumours of 1 − Π(1 − p) over alleles presenting the lead peptide of any chosen mutation present in that tumour. The tumour with no predicted neoantigen counts as uncovered.

**Construct design.** We concatenated PADRE (AKFVAAWTLKAAA; Alexander et al., 1994) with a GPGPG linker and the twelve lead peptides in panel order, joining consecutive neoepitopes with AAY linkers. We calculated the molecular mass from residue masses and the net charge at pH 7.4 from the counts of Lys, Arg, Asp and Glu. We checked that every lead peptide occurs exactly once in order. Scripts are numbered `pipeline/01_build_peptides.py` to `pipeline/13_optimise_mrna.py`, with `pipeline/11_design_construct.py` building the protein and `pipeline/13_optimise_mrna.py` building the transcript.

**mRNA design.** Untranslated regions came from human HBB (RefSeq NM_000518.5): the 50-nucleotide 5' UTR, and the 3' UTR truncated immediately before its AATAAA signal. We added an ATG start codon ahead of PADRE, a TGA stop codon, and a 120-adenine tail encoded in the template. Codons for the 162 residues, including the initiator methionine, were chosen by dynamic programming over all synonymous codons, using Homo sapiens codon usage (Kazusa, 93,487 coding sequences; Nakamura, 2000) as the source of codon fractions. The cost function used the negative log of the codon fraction, a penalty for drift from a 56% GC target, and hard rejection of any codon that created a run of four identical bases, AATAAA, ATTAAA or GGGG. State was the last three bases and the running GC count. We calculated the codon adaptation index as the geometric mean of each used codon's frequency divided by the most used codon for that amino acid, and verified by translation that the ORF reproduces the intended 162 residues plus stop.

**Prior work search.** We queried Europe PMC on 29 December 2026 (title, abstract and full text) for neoantigen terms with Nigeria, Nigerian, West Africa, sub-Saharan Africa and African ancestry. We checked ClinicalTrials.gov for neoantigen vaccine trials and their site countries.

---

## 5. Proposed validation protocol

This section is the laboratory protocol for NCS-12. We wrote it so that a lab could pick it up without further design work. We have not run it, and nothing in this section is a result. The order is deliberate: each step is cheaper than the next and can stop the programme before money is spent. Table 5 gives the decision rule for each step.

**5.1 Reagents.** Twelve neoepitopes and PADRE as synthetic peptides, each above 95% purity and confirmed by mass spectrometry. Controls: the matched wild-type peptide for each of the six missense targets (KRAS G12D, G13D and G12V; ATP8B2 A49V; TP53 R282W and R248Q), a viral epitope restricted by each HLA allele tested (for example CMV pp65 NLVPMVATV for A*02:01), and DMSO as vehicle. mRNA: the 766-nucleotide NCS-12 transcript made by in vitro transcription from a linearised plasmid with T7 RNA polymerase, CleanCap AG cap, complete replacement of uridine with N1-methylpseudouridine, DNase digestion and column or bead purification. Release tests: integrity by capillary electrophoresis, capping efficiency, tail length, double-stranded RNA by dot blot, and endotoxin. Delivery: lipid nanoparticles for animal work, electroporation or nucleofection for cell work.

**5.2 Step 1, direct HLA binding.** Each peptide is tested in a competitive binding assay with recombinant HLA heavy chain, beta-2 microglobulin and a fluorescent reference peptide, at eight peptide concentrations from 1 nM to 100 μM, in two independent experiments. The readout is the IC50 against the HLA allele through which the peptide entered the panel. A peptide passes if its measured IC50 is below 500 nM.

**5.3 Step 2, T cell recognition in human donors.** Blood from healthy donors typed for the presenting alleles. The priority alleles are C*16:01, C*02:02, C*12:03, C*04:01, B*15:03, A*33:03, B*58:01, A*02:01 and B*53:01, with at least six donors per allele. Two assays are run in parallel: direct ex vivo IFN-gamma ELISpot after 18 to 24 hours of peptide exposure, and ELISpot after 10 to 14 days of in vitro sensitisation with peptide-pulsed autologous dendritic cells and IL-2, because neoantigen-specific precursor cells are rare in blood. Peptides are used at 10 μM in triplicate wells, with PHA or a CEF peptide pool as positive control and DMSO as negative control. A response counts when the mean is at least three times the DMSO background and at least 50 spots per million cells. Positive peptides are confirmed by intracellular cytokine staining for IFN-gamma in CD8 and CD4 T cells, and, where a multimer is available, by peptide-MHC multimer staining. A peptide counts as immunogenic if responses are seen in at least two donors of the same HLA type. With six donors per allele, a peptide that truly responds in half of carriers would be missed about 1.6% of the time.

**5.4 Step 3, translation and epitope release.** HLA-typed cells (monocyte-derived dendritic cells, or B-lymphoblastoid lines homozygous for a relevant allele) are transfected with the full NCS-12 mRNA and, in parallel, with an irrelevant mRNA as control. After 24 hours, HLA class I molecules are immunoprecipitated, bound peptides are acid-eluted, and the eluate is analysed by liquid chromatography and tandem mass spectrometry with stable-isotope-labelled synthetic standards for each of the twelve epitopes and for peptides spanning each AAY junction. Readout: each intended epitope detected above its limit of quantification, and the summed signal of the twelve intended peptides compared with junctional and out-of-frame peptides. At least eight of the twelve epitopes should be detected, and the intended signal should exceed the junctional signal.

**5.5 Step 4, recognition of transfected cells.** Cells transfected as in step 3 are co-cultured with T cells that responded in step 2, or with donor PBMC. Readouts are IFN-gamma ELISpot, CD137 upregulation on CD8 T cells, and CD107a degranulation. A response is positive when it is at least twice the response to the irrelevant-mRNA control.

**5.6 Step 5, immunogenicity in vivo.** HLA-transgenic mice, available for A*02:01 and for a limited number of other alleles. Where no transgenic mouse exists for an allele, that target stays in the human ex vivo work. Mice receive 5 μg of NCS-12 mRNA in lipid nanoparticles by intramuscular injection on days 0 and 14, with empty lipid nanoparticles and an irrelevant mRNA as controls, six to eight animals per group. On day 21, splenocytes are restimulated with each peptide in IFN-gamma ELISpot, and peptide-MHC tetramers are used to count antigen-specific CD8 T cells. A response counts when at least two epitopes give at least 0.1% tetramer-positive CD8 T cells. As an optional extension, mice are challenged with a syngeneic tumour line that expresses the epitope or not, and tumour growth is compared.

**5.7 Step 6, patient samples.** Banked tumour digests, tumour-infiltrating lymphocytes or blood from HLA-typed colorectal cancer patients, tested by ELISpot against the twelve peptides and, where possible, by multimer staining. Any positive response is a signal to expand the sample set.

**5.8 Statistics and stopping rules.** Each experiment follows the pass rule fixed in Table 5 before it starts. ELISpot responses are defined above. The programme stops, or the construct is revised, when fewer than three of the twelve peptides pass step 2, or when fewer than eight epitopes are detected in step 3. If the junctional signal dominates, the linkers are the problem and the design returns to construct design. If the mouse study fails while the human ex vivo assays pass, the delivery and the dose are the first things to change, since the mouse immune system does not present the same peptides as a human one.

**5.9 Ethics and biosafety.** Human blood and tissue are collected under institutional ethics approval with written informed consent. Animal work follows institutional animal ethics approval and the ARRIVE guidelines. mRNA work is done at the biosafety level the host institution assigns, and no clinical benefit is claimed at this stage.

**Table 5. Experimental plan and decision rules for NCS-12 validation.**

| Step | Question | Assay and readout | Samples | Pass rule |
| --- | --- | --- | --- | --- |
| 1 | Does each peptide bind its predicted HLA? | Competitive HLA binding, IC50 | 12 peptides, PADRE, wild-type controls, priority alleles | IC50 below 500 nM for the presenting allele |
| 2 | Do T cells from carriers recognise the peptide? | IFN-gamma ELISpot, direct and after 10–14 day sensitisation; multimer | 6 donors per HLA allele | At least 3x background and 50 spots per million cells, in 2 donors |
| 3 | Does the mRNA release the 12 epitopes? | HLA immunopeptidomics with labelled standards | HLA-typed cells, 4–6 lines | At least 8 of 12 epitopes detected; intended signal above junctional signal |
| 4 | Do T cells recognise transfected cells? | Co-culture, IFN-gamma ELISpot, CD137 and CD107a | T cells from step 2 | Response at least 2x the irrelevant-mRNA control |
| 5 | Does the mRNA prime CD8 T cells in vivo? | HLA-transgenic mice, 5 μg mRNA-LNP days 0 and 14, day 21 ELISpot and tetramer | 6–8 mice per group | At least 2 epitopes with 0.1% tetramer-positive CD8 T cells |
| 6 | Do patient T cells recognise the targets? | ELISpot on banked patient TIL or PBMC | HLA-typed colorectal cancer patients | Any positive response |

---

## Data and code availability

All input data are public: cBioPortal study crc_nigerian_2020, the Allele Frequency Net Database, Ensembl and UniProt. The analysis code, derived tables, figures, the NCS-12 protein sequence (`results/NCS12_construct.fasta`), the full mRNA design and feature table (`results/NCS12_mRNA.fasta`, `results/NCS12_mRNA_features.csv`) and a PDF of this preprint are at https://github.com/Ifenuel/nigerian-crc-neoantigens. A copy of the PDF is also available from the corresponding author.

## Ethics statement

This study used only publicly available, de-identified data from published cohorts. No human participants, human tissue or animals were involved in the analysis, and no ethics approval was required for it. The proposed protocol in section 5 states the ethics approvals and consent that any future laboratory work would need.

## Author contributions

Emmanuel Ifeoluwa Awoyo designed the study, built and ran the analysis, designed the NCS-12 construct and its mRNA, wrote the validation protocol and wrote the manuscript. Ogunjemilua Adedoyin Bankole contributed ideas on the study design and discussed the analysis.

## Competing interests

The authors declare no competing interests.

## Funding

This work received no external funding.

## Acknowledgements

We thank the teams behind cBioPortal, the Allele Frequency Net Database, Ensembl, UniProt, MHCflurry and VEP for making their data and tools openly available.

---

## References

Alatise, O. I., Knapp, G. C., Sharma, A., Chatila, W. K., Arowolo, O. A., Olasehinde, O., Famurewa, O. C., Omisore, A. D., Komolafe, A. O., Olaofe, O. O., Katung, A. I., Ibikunle, D. E., Egberongbe, A. A., Olatoke, S. A., Agodirin, S. O., Adesiyun, O. A., Adeyeye, A., Kolawole, O. A., Olakanmi, A. O., ... Kingham, T. P. (2021). Molecular and phenotypic profiling of colorectal cancer patients in West Africa reveals biological insights. *Nature Communications*, *12*(1), 6821. https://doi.org/10.1038/s41467-021-27106-w

Alexander, J., Sidney, J., Southwood, S., Ruppert, J., Oseroff, C., Maewal, A., Snoke, K., Serra, H. M., Kubo, R. T., & Sette, A. (1994). Development of high potency universal DR-restricted helper epitopes by modification of high affinity DR-blocking peptides. *Immunity*, *1*(9), 751–761. https://doi.org/10.1016/S1074-7613(94)80017-0

Ansari-Pour, N., Zheng, Y., Yoshimatsu, T. F., Sanni, A., Ajani, M., Reynier, J. B., Tapinos, A., Pitt, J. J., Dentro, S., Woodard, A., Rajagopal, P. S., Fitzgerald, D., Gruber, A. J., Odetunde, A., Popoola, A., Falusi, A. G., Babalola, C. P., Ogundiran, T., Ibrahim, N., ... Olopade, O. I. (2021). Whole-genome analysis of Nigerian patients with breast cancer reveals ethnic-driven somatic evolution and distinct genomic subtypes. *Nature Communications*, *12*(1), 6946. https://doi.org/10.1038/s41467-021-27079-w

Arrieta-Bolaños, E., Hernández-Zaragoza, D. I., & Barquera, R. (2023). An HLA map of the world: A comparison of HLA frequencies in 200 worldwide populations reveals diverse patterns for class I and class II. *Frontiers in Genetics*, *14*, 866407. https://doi.org/10.3389/fgene.2023.866407

Atkins, T. K., Solanki, A., Vasmatzis, G., Cornette, J., & Riedel, M. (2023). Evaluating NetMHCpan performance on non-European HLA alleles not present in training data. *Frontiers in Immunology*, *14*, 1288105. https://doi.org/10.3389/fimmu.2023.1288105

Braun, D. A., Moranzoni, G., Chea, V., McGregor, B. A., Blass, E., Tu, C. R., Vanasse, A. P., Forman, C., Forman, J., Afeyan, A. B., Schindler, N. R., Liu, Y., Li, S., Southard, J., Chang, S. L., Hirsch, M. S., LeBoeuf, N. R., Olive, O., Mehndiratta, A., ... Choueiri, T. K. (2025). A neoantigen vaccine generates antitumour immunity in renal cell carcinoma. *Nature*, *639*(8054), 474–482. https://doi.org/10.1038/s41586-024-08507-5

de Bruijn, I., Kundra, R., Mastrogiacomo, B., Tran, T. N., Sikina, L., Mazor, T., Li, X., Ochoa, A., Zhao, G., Lai, B., Abeshouse, A., Baiceanu, D., Ciftci, E., Dogrusoz, U., Dufilie, A., Erkoc, Z., Garcia Lara, E., Fu, Z., Gross, B., ... Cerami, E. (2023). Analysis and visualization of longitudinal genomic and clinical data from the AACR Project GENIE Biopharma Collaborative in cBioPortal. *Cancer Research*, *83*(23), 3861–3867. https://doi.org/10.1158/0008-5472.CAN-23-0816

Gonzalez-Galarza, F. F., McCabe, A., Santos, E. J. M. dos, Jones, J., Takeshita, L., Ortega-Rivera, N. D., Cid-Pavon, G. M. del, Ramsbottom, K., Ghattaoraya, G., Alfirevic, A., Middleton, D., & Jones, A. R. (2020). Allele frequency net database (AFND) 2020 update: Gold-standard data classification, open access genotype data and new query tools. *Nucleic Acids Research*, *48*(D1), D783–D788. https://doi.org/10.1093/nar/gkz1029

Kamaliasl, S., Buckley, N. E., Dunne, N. J., & McCarthy, H. O. (2026). Computational immunogenicity prediction for mRNA vaccines: benchmarks, bottlenecks, and the peptide-nucleotide gap. *Briefings in Bioinformatics*, *27*(6), bbag638. https://doi.org/10.1093/bib/bbag638

Khattak, A., Carlino, M. S., Meniawy, T., Ansstas, G., Taylor, M. H., Kim, K. B., McKean, M., Long, G. V., Sullivan, R. J., Faries, M., Tran, T. T., Cowey, C. L., Pecora, A., Medina, T., Atkinson, V., Krepler, C., Jemielita, T., Mao, H., Chow, J., Ojalvo, L. S., Mehnert, J. M., & KEYNOTE-942 Investigators. (2026). Intismeran autogene plus pembrolizumab versus pembrolizumab alone in high-risk resected melanoma: 5-year update of the randomized phase IIb KEYNOTE-942 study. *Journal of Clinical Oncology*, *44*(26), 2482–2489. https://doi.org/10.1200/jco-26-00835

Lopez, J., Powles, T., Braiteh, F., Siu, L. L., LoRusso, P., Friedman, C. F., Balmanoukian, A. S., Gordon, M., Yachnin, J., Rottey, S., Karydis, I., Fisher, G. A., Schmidt, M., Schuler, M., Sullivan, R. J., Burris, H. A., Galvao, V., Henick, B. S., Dirix, L., ... Camidge, D. R. (2025). Autogene cevumeran with or without atezolizumab in advanced solid tumors: a phase 1 trial. *Nature Medicine*, *31*(1), 152–164. https://doi.org/10.1038/s41591-024-03334-7

McLaren, W., Gil, L., Hunt, S. E., Riat, H. S., Ritchie, G. R. S., Thormann, A., Flicek, P., & Cunningham, F. (2016). The Ensembl Variant Effect Predictor. *Genome Biology*, *17*(1), 122. https://doi.org/10.1186/s13059-016-0974-4

Müller, M., Huber, F., Arnaud, M., Kraemer, A. I., Altimiras, E. R., Michaux, J., Taillandier-Coindard, M., Chiffelle, J., Murgues, B., Gehret, T., Auger, A., Stevenson, B. J., Coukos, G., Harari, A., & Bassani-Sternberg, M. (2023). Machine learning methods and harmonized datasets improve immunogenic neoantigen prediction. *Immunity*, *56*(11), 2650–2663.e6. https://doi.org/10.1016/j.immuni.2023.09.002

Nakamura, Y., Gojobori, T., & Ikemura, T. (2000). Codon usage tabulated from international DNA sequence databases: Status for the year 2000. *Nucleic Acids Research*, *28*(1), 292. https://doi.org/10.1093/nar/28.1.292

Niazi, S. K. (2026). Sequence-anchored shared tumor-specific epitopes for pre-manufactured HLA-matched mRNA cancer vaccine libraries: A pan-cancer framework. *Biomolecules*, *16*(7), 1015. https://doi.org/10.3390/biom16071015

Nilsson, J. B., Greenbaum, J., Peters, B., & Nielsen, M. (2025). NetMHCpan-4.2: Improved prediction of CD8+ epitopes by use of transfer learning and structural features. *Frontiers in Immunology*, *16*, 1616113. https://doi.org/10.3389/fimmu.2025.1616113

O'Donnell, T. J., Rubinsteyn, A., & Laserson, U. (2020). MHCflurry 2.0: Improved pan-allele prediction of MHC class I-presented peptides by incorporating antigen processing. *Cell Systems*, *11*(1), 42-48.e7. https://doi.org/10.1016/j.cels.2020.06.010

Oseni, S. O., Wang, Y., & Hwu, P. (2025). Advancing human leukocyte antigen-based cancer immunotherapy: From personalized to broad-spectrum strategies for genetically heterogeneous populations. *Trends in Cancer*, *11*(10), 934–965. https://doi.org/10.1016/j.trecan.2025.08.013

Pitt, J. J., Riester, M., Zheng, Y., Yoshimatsu, T. F., Sanni, A., Oluwasola, O., Veloso, A., Labrot, E., Wang, S., Odetunde, A., Ademola, A., Okedere, B., Mahan, S., Leary, R., Macomber, M., Ajani, M., Johnson, R. S., Fitzgerald, D., Grundstad, A. J., ... Barretina, J. (2018). Characterization of Nigerian breast cancer reveals prevalent homologous recombination deficiency and aggressive molecular features. *Nature Communications*, *9*(1), 4181. https://doi.org/10.1038/s41467-018-06616-0

Rojas, L. A., Sethna, Z., Soares, K. C., Olcese, C., Pang, N., Patterson, E., Lihm, J., Ceglia, N., Guasp, P., Chu, A., Yu, R., Chandra, A. K., Waters, T., Ruan, J., Amisaki, M., Zebboudj, A., Odgerel, Z., Payne, G., Derhovanessian, E., ... Balachandran, V. P. (2023). Personalized RNA neoantigen vaccines stimulate T cells in pancreatic cancer. *Nature*, *618*(7963), 144–150. https://doi.org/10.1038/s41586-023-06063-y

Rosario, Y. V., Geretz, A., Iyer, L. R., Ehrenberg, P. K., Tyson, A., Kibuuka, H., Wabwire-Mangen, F., Maganga, L., Tiamiyu, A., Maswai, J., Kosgei, J., Sawe, F., Matyas, G. R., Robb, M. L., Ake, J. A., & Thomas, R. (2026). Full-length next-generation sequencing of 11 HLA loci of more than 1000 individuals from clinical cohorts in East and West Africa. *HLA*, *108*(1), e70814. https://doi.org/10.1111/tan.70814

Sahin, U., Derhovanessian, E., Miller, M., Kloke, B. P., Simon, P., Löwer, M., Bukur, V., Tadmor, A. D., Luxemburger, U., Schrörs, B., Omokoko, T., Vormehr, M., Albrecht, C., Paruzynski, A., Kuhn, A. N., Buck, J., Heesch, S., Schreeb, K. H., Müller, F., ... Türeci, Ö. (2017). Personalized RNA mutanome vaccines mobilize poly-specific therapeutic immunity against cancer. *Nature*, *547*(7662), 222–226. https://doi.org/10.1038/nature23003

Sahin, U., Schmidt, M., Derhovanessian, E., Cortini, A., Vogler, I., Omokoko, T., Godehardt, E., Attig, S., Newrzela, S., Grützner, J., Bidmon, N., Bolte, S., Brachtendorf, S., Stuhlmann, T., Langer, D., Brüne, D., Blake, J., Feldner, A., Lindman, H., ... Türeci, Ö. (2026). Individualized mRNA vaccines evoke durable T cell immunity in adjuvant TNBC. *Nature*, *651*(8107), 1088–1096. https://doi.org/10.1038/s41586-025-10004-2

Sethna, Z., Guasp, P., Reiche, C., Milighetti, M., Ceglia, N., Patterson, E., Lihm, J., Payne, G., Lyudovyk, O., Rojas, L. A., Pang, N., Ohmoto, A., Amisaki, M., Zebboudj, A., Odgerel, Z., Bruno, E. M., Zhang, S. L., Cheng, C., Elhanati, Y., ... Balachandran, V. P. (2025). RNA neoantigen vaccines prime long-lived CD8+ T cells in pancreatic cancer. *Nature*, *639*(8056), 1042–1051. https://doi.org/10.1038/s41586-024-08508-4

Siame, C., Abdul-Mumin, R., Agyekum, G., Akuffo, L., Afari, E., Yankey, C. A. B., & Kusi, K. A. (2026). Population HLA coverage of experimentally characterized *P. falciparum* CD8+ T cell epitopes as potential components of a multi-epitope malaria vaccine construct: An *in silico* insight. *Frontiers in Bioinformatics*, *6*, 1722563. https://doi.org/10.3389/fbinf.2026.1722563

Testi, M., Battarra, M., Lucarelli, G., Isgro, A., Morrone, A., Akinyanju, O., Wakama, T., Nunes, J. M., Andreani, M., & Sanchez-Mazas, A. (2015). HLA-A-B-C-DRB1-DQB1 phased haplotypes in 124 Nigerian families indicate extreme HLA diversity and low linkage disequilibrium in Central-West Africa. *Tissue Antigens*, *86*(4), 285–292. https://doi.org/10.1111/tan.12642

Tran, D. T., Nguyen, B. Q. T., Nguyen, H. T., Pham, T. M. Q., Nguyen, D. V. L., Nguyen, T. N., Ho, T. K. C., Nguyen, V., Nguyen, P. T. D., Tran, D. H., Tran, T. S., Pham, T. N., Le, M. T., Giang, H., Nguyen, H. N., Phan, M. D., & Tran, L. S. (2026). Identification of public neoantigens with broad HLA class I coverage as candidates for off-the-shelf cancer vaccine development in colorectal cancer. *Frontiers in Immunology*, *17*, 1686224. https://doi.org/10.3389/fimmu.2026.1686224

UniProt Consortium. (2025). UniProt: The Universal Protein Knowledgebase in 2025. *Nucleic Acids Research*, *53*(D1), D609–D617. https://doi.org/10.1093/nar/gkae1010

Weber, J. S., Carlino, M. S., Khattak, A., Meniawy, T., Ansstas, G., Taylor, M. H., Kim, K. B., McKean, M., Long, G. V., Sullivan, R. J., Faries, M., Tran, T. T., Cowey, C. L., Pecora, A., Shaheen, M., Segar, J., Medina, T., Atkinson, V., Gibney, G. T., ... Zaks, T. (2024). Individualised neoantigen therapy mRNA-4157 (V940) plus pembrolizumab versus pembrolizumab monotherapy in resected melanoma (KEYNOTE-942): a randomised, phase 2b study. *The Lancet*, *403*(10427), 632–644. https://doi.org/10.1016/s0140-6736(23)02268-7

Wells, D. K., van Buuren, M. M., Dang, K. K., Hubbard-Lucey, V. M., Sheehan, K. C. F., Campbell, K. M., Lamb, A., Ward, J. P., Sidney, J., Blazquez, A. B., Rech, A. J., Zaretsky, J. M., Comin-Anduix, B., Ng, A. H. C., Chour, W., Yu, T. V., Rizvi, H., Chen, J. M., Manning, P., ... Defranoux, N. A. (2020). Key parameters of tumor epitope immunogenicity revealed through a consortium approach improve neoantigen prediction. *Cell*, *183*(3), 818–834.e13. https://doi.org/10.1016/j.cell.2020.09.015

Yarchoan, M., Gane, E. J., Marron, T. U., Perales-Linares, R., Yan, J., Cooch, N., Shu, D. H., Fertig, E. J., Kagohara, L. T., Bartha, G., Northcott, J., Lyle, J., Rochestie, S., Peters, J., Connor, J. T., Jaffee, E. M., Csiki, I., Weiner, D. B., Perales-Puchalt, A., & Sardesai, N. Y. (2024). Personalized neoantigen vaccine and pembrolizumab in advanced hepatocellular carcinoma: a phase 1/2 trial. *Nature Medicine*, *30*(4), 1044–1053. https://doi.org/10.1038/s41591-024-02894-y

Zyrin, V., Mozheiko, E., Valiev, I., Lazarev, A., Gevorkyan, T., Murashko, M., & Okonechnikov, K. (2026). Evaluation of computational neoantigen prioritization strategies for personalized cancer vaccines. *Vaccines*, *14*(10), 857. https://doi.org/10.3390/vaccines14100857
