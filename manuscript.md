# Predicted neoantigen landscape and HLA coverage of Nigerian colorectal cancers

**Emmanuel Ifeoluwa Awoyo**

Independent researcher, Lagos, Nigeria

Correspondence: awoyoemmanuel12@gmail.com

*29 December 2026*

## Abstract

**Background.** Neoantigen vaccines are now in clinical trials, and some have shown stronger immune responses and longer recurrence-free survival. The choice of targets depends on HLA binding predictions and on reference data from populations that are mostly of European ancestry. I asked whether these predictions hold for Nigerian tumours and Nigerian HLA types.

**Methods.** I analysed 64 Nigerian colorectal carcinomas from cBioPortal study crc_nigerian_2020. I mapped missense mutations to UniProt protein sequences and rebuilt frameshift mutations from Ensembl transcript sequences, checking each rebuilt protein against the reported change. I predicted binding of 9-mer and 10-mer peptides to 73 HLA class I alleles with MHCflurry 2.5.45. Nigerian HLA frequencies came from the Allele Frequency Net Database (258 donors). German frequencies were used for comparison.

**Results.** Sixty-three of 64 tumours had at least one predicted neoantigen, with a median of 24 peptides and 5 mutated genes per tumour. Frameshift mutations added predicted neoantigens in 38 tumours. With Nigerian HLA frequencies, the mean predicted coverage of a tumour was 92.7%, compared with 78.4% when only alleles common in Europe were used. HLA-A*02:01, which most shared-antigen therapies target, presented a predicted neoantigen in 43 of 63 tumours, but only 31.4% of Nigerians carry any A*02 allele. An A*02:01-only design would therefore reach about 21.4% of Nigerian patients. Fifty-six mutations recurred in two or more tumours. Several shared targets gave higher predicted coverage in Nigerians than in Germans (KRAS G12D 66.8% vs 32.3%; TP53 R282W 38.6% vs 0.8%; TP53 R175H 27.3% vs 1.4%). From the recurrent targets I built a 12-target shared panel with one lead peptide per target. Its expected coverage of the cohort is 47.2%.

**Conclusion.** Nigerian colorectal tumours carry many predicted neoantigens across common Nigerian HLA types. A*02:01-based design leaves most Nigerian patients out, and a small shared panel tailored to Nigerian HLA frequencies would cover more than twice as many. To my knowledge this is the first neoantigen analysis of Nigerian tumours. The targets reported here need laboratory testing.

## 1. Introduction

Neoantigens are short peptides made by mutations that occur only in tumour cells. When an HLA molecule on the cell surface shows such a peptide, T cells can recognise the tumour cell and kill it. This is the idea behind personalised cancer vaccines, and it has moved from theory into trials. Personalised RNA and peptide vaccines produced lasting neoantigen-specific T cells in pancreatic cancer (1, 2), and responses in liver cancer (3), kidney cancer (4) and triple-negative breast cancer (5). In resected melanoma, mRNA-4157/V940 plus pembrolizumab improved recurrence-free and distant-metastasis-free survival at 5 years (6, 7), and autogene cevumeran produced T cell responses in advanced solid tumours (23).

All of these studies depend on software to choose the targets. The software ranks peptides by how well they bind HLA and how likely they are to trigger T cells. That ranking is far from perfect. In the TESLA study, most predicted neoantigens did not produce a T cell response (8), and later work improved the ranking by adding immunogenicity data (9). A 2026 benchmark showed that different tools still disagree and that no single pipeline works best in every cohort (10, 24).

HLA is the most variable part of the human genome, and allele frequencies differ a lot between populations (11). African populations carry the highest HLA diversity, with low linkage disequilibrium and many rare alleles (12). Most shared-antigen therapies are restricted to HLA-A*02. A 2025 review lists HLA-driven differences in access to cancer immunotherapy as an open field (13). A 2026 study of an off-the-shelf colorectal cancer panel reported coverage only for Asian and Caucasian populations (14). Nigerian breast and colorectal tumours have their own mutation patterns (15–17), and a 2026 sequencing study of 1,023 East and West Africans found 362 HLA alleles, 24 of them new (18). None of the published Nigerian cancer genomics studies reported neoantigen prediction.

I searched Europe PMC on 29 December 2026 for neoantigen together with Nigeria, Nigerian, West Africa and sub-Saharan Africa. The search returned no analysis of neoantigens in Nigerian or West African tumours. No neoantigen vaccine trial registry entry lists a site in Nigeria.

In this paper I map predicted neoantigens in Nigerian colorectal cancers across Nigerian and European HLA types. I include frameshift mutations because they create new peptide sequences. Then I test whether a small panel of shared targets can cover a useful share of Nigerian patients.

## 2. Results

### 2.1 Mutations and peptides

The cBioPortal study crc_nigerian_2020 contains 64 Nigerian colorectal tumours and 1,531 somatic mutations. Of these, 988 are missense and 397 are frameshift insertions or deletions. After mapping to UniProt reviewed sequences, 919 missense mutations had the expected wild-type residue at the reported position. I dropped 64 mutations whose protein change did not match the canonical isoform and 5 genes that are not in the reviewed proteome. The kept mutations gave 17,213 mutant 9-mer and 10-mer peptides (16,211 unique), each with its matching wild-type peptide.

I rebuilt the frameshift mutations from transcript sequences. VEP (GRCh37) reported a frameshift consequence for 384 of the 397 mutations. Of these, 364 could be rebuilt and translated, and 338 reproduced the protein change recorded in cBioPortal, with the same altered residue and the same distance to the new stop codon. I dropped 13 mutations that failed this check and 20 that had no new stop. The 338 verified mutations gave 12,118 peptides (9,853 unique).

### 2.2 Predicted neoantigens in each tumour

I ran MHCflurry 2.5.45 (20) on all peptides against 73 HLA class I alleles. A mutant peptide counted as a neoantigen if its predicted affinity was below 500 nM and its percentile rank below 2. For missense peptides, the matching wild-type peptide also had to be a weak binder (affinity above 500 nM). Frameshift peptides have no wild-type counterpart, so only the mutant peptide was tested. This left 8,463 missense peptide-allele pairs (2,673 peptides, 842 mutations) and 24,232 frameshift pairs (3,781 peptides, 327 mutations).

In total, 63 of the 64 tumours had at least one predicted neoantigen. The median was 24 peptides per tumour (range 1 to 742) and 5 mutated genes per tumour (range 1 to 138). The mean was higher (118.6 peptides and 18.6 genes) because one tumour was hypermutated. Frameshift neoantigens appeared in 38 tumours, with a median of 1 and a mean of 5.2 frameshift mutations per tumour.

### 2.3 Predicted HLA coverage

My panel has 53 alleles that represent every Nigerian allele group above 0.3% frequency in the AFND Nigeria data, plus 20 extra alleles from a German donor panel (73 in total). I turned allele frequency into the fraction of people who carry the allele, and I calculated the coverage of a tumour as 1 minus the product of (1 − carrier frequency) over the panel alleles that present at least one of its predicted neoantigens. This assumes that the alleles are inherited independently.

With Nigerian frequencies, the mean predicted coverage of a tumour was 92.7% (median 98.1%). When I kept only alleles that are common in Europe and scored them with Nigerian frequencies, mean coverage fell to 78.4%. With German frequencies on the same targets it was 85.6%. HLA-A*02:01 alone gave 21.4%. Figure 1a shows the per-tumour comparison; most tumours gain coverage when Nigerian alleles are included.

HLA-A*02:01 presented at least one predicted neoantigen in 43 of the 63 tumours (68%). The problem is the carrier rate: 31.4% of Nigerians carry any A*02 allele, against 48.7% of Germans who carry A*02:01. So even a perfect A*02:01 target list reaches only about one in five Nigerian patients. Among the alleles that presented predicted neoantigens in the most tumours were C*16:01 (57 of 63), C*02:02 (53), C*12:03 (53), C*03:04 (51), B*15:03 (49) and A*33:03 (45) (Figure 1b).

### 2.4 Recurrent targets

Fifty-six mutations appeared in two or more tumours and had at least one predicted neoantigen through a Nigerian allele (59 if alleles outside the Nigerian panel are counted). Table 1 lists the top 12 by number of tumours. KRAS G12D is the most frequent: 13 of the 64 tumours carry it, and its predicted peptides cover 66.8% of Nigerians, against 32.3% of Germans. Figure 1c compares Nigerian and German coverage for these targets. The gap is widest for TP53 R282W and R175H, which go from 0.8% and 1.4% in Germans to 38.6% and 27.3% in Nigerians. The alleles that present them (B*58:01, A*33:03, A*74:01, A*32:01) are common in Nigeria and rare in Europe.

**Table 1. Recurrent predicted neoantigens in Nigerian colorectal tumours (top 12 by number of tumours). Coverage uses all predicted peptides of the mutation, in Nigerians and in Germans.**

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

### 2.5 A shared 12-target panel for Nigerian patients

The coverage numbers in Table 1 count every peptide a mutation can make, and frameshift mutations make many peptides. A vaccine has to pick a small number of peptides, so I built a panel the way a designer would: one lead peptide per target.

For each recurrent mutation I chose the peptide predicted to bind the largest number of Nigerian panel alleles. Then I added targets one at a time, always picking the one that gave the largest gain in expected patient coverage. A patient counts as covered when their tumour carries one of the chosen mutations and their HLA type presents the lead peptide of at least one chosen mutation in that tumour. I used Nigerian carrier frequencies and assumed that HLA type and tumour mutation are independent.

The result is a 12-target panel (Table 2, Figure 1d). KRAS G12D adds 13.4 percentage points on its own. Four targets reach 30.6%, six reach 37.5%, and twelve reach 47.2% of the 64 tumours. For comparison, an A*02:01-only design reaches 21.4%. Six of the twelve targets are frameshift mutations.

**Table 2. A 12-target shared panel for Nigerian colorectal cancer. Lead peptide is the peptide that binds the most Nigerian panel alleles; coverage is its predicted Nigerian population coverage; cumulative is the expected share of the 64 patients covered by the panel up to that row.**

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

## 3. Discussion

I mapped predicted neoantigens in Nigerian colorectal cancers and asked how much of the landscape a Nigerian HLA type would see. To my knowledge, this is the first such analysis for Nigerian tumours. Three results matter.

First, the tumours carry many predicted neoantigens across common Nigerian HLA types. Every tumour except one had at least one, and frameshift mutations added candidates in 38 of 64 tumours. Frameshift peptides are appealing because they are entirely new to the immune system, and earlier Nigerian cancer genomics reports did not report them.

Second, the HLA background changes who a vaccine can reach. A*02:01 presents a predicted neoantigen in most of these tumours, yet only 31.4% of Nigerians carry any A*02 allele. A shared panel or trial that recruits only A*02:01 patients misses three out of four Nigerians before any target is chosen. This is not a property of the target list. It is a property of HLA frequency in Nigeria.

Third, several shared targets look better in Nigerians than in Germans, and some are poor in Germans. KRAS G12D covers 66.8% of Nigerians and 32.3% of Germans. TP53 R282W and R175H cover under 2% of Germans and 27–39% of Nigerians, because the presenting alleles (B*58:01, A*33:03, A*74:01) are common in Nigeria and rare in Europe. Table 1 contains the rest.

A practical question is whether a small shared panel can cover a useful share of patients in Nigeria. My greedy design reaches 47.2% of the cohort with 12 targets, about twice the reach of an A*02:01-only approach. That number is a model estimate. It assumes that peptide binding predicts presentation, that proteins are expressed, and that HLA and mutation act independently. The panel has not been tested in cells.

Limitations. The Nigerian HLA data are group-level (two-digit) frequencies from 258 stem cell donors, an unpublished entry in AFND, and I used one common representative subtype per group. Individual subtype frequencies could move the numbers. I had no RNA data, so I did not filter for expression and my candidate counts are higher than an expression-filtered analysis would give. Binding affinity is a proxy. In TESLA most predicted neoantigens did not trigger T cells (8), and predictor performance on non-European alleles is not well tested (22). My coverage formula assumes independent alleles and rises toward 100% when a tumour has many peptides, so the absolute values should be read as relative. The cohort covers one cancer type from one study, and no laboratory work was done.

What I would do next. The 12 targets in Table 2 and the 56 recurrent mutations are short enough to order as peptides. Binding assays with common Nigerian HLA alleles and T cell assays with donor cells are the next step. The same pipeline can be applied to other Nigerian tumours once mutation and HLA data are available.

## 4. Methods

**Data sources.** Somatic mutations for 64 Nigerian colorectal tumours came from cBioPortal study crc_nigerian_2020 (MSK 2020), downloaded on 29 December 2026. HLA allele and phenotype frequencies for Nigeria (population 3112, n = 258) and Germany (DKMS donors) came from the Allele Frequency Net Database API on the same day. Reviewed human protein sequences came from UniProt. Transcript sequences and coding sequences came from Ensembl GRCh37.

**Missense peptides.** I kept missense mutations with a single amino acid change and checked the wild-type residue against the UniProt canonical sequence. For each kept mutation I generated all 9-mer and 10-mer peptides that span the mutated residue, and the matching wild-type peptide.

**Frameshift peptides.** I submitted frameshift variants to Ensembl VEP (GRCh37) in region mode, with insertions anchored to the base at the end position. I rebuilt the mutant coding sequence from the Ensembl transcript CDS and translated it with the standard code. I kept only reconstructions that reproduced the cBioPortal protein change (altered residue and distance to stop). I kept 9-mer and 10-mer peptides that span the junction or lie within 30 residues of the new tail, unless the peptide also occurs in the wild-type protein.

**Binding prediction.** MHCflurry 2.5.45 (class I affinity and percentile rank) (20) scored every peptide against 73 class I alleles: 53 Nigerian representatives and 20 extra German-panel alleles. A newer model, NetMHCpan-4.2 (21), was not used. A mutant peptide was kept if affinity was below 500 nM and percentile rank below 2. For missense peptides the wild-type peptide had to have affinity above 500 nM.

**HLA panel and coverage.** Nigerian AFND allele-group frequencies were mapped to one common African-ancestry representative per group (for example B*53 to B*53:01, C*04 to C*04:01, A*30 to A*30:01). The population coverage approach follows earlier HLA coverage studies (19). Carrier frequency was taken from the AFND Nigeria entry where given and otherwise calculated as 1 − (1 − f)². German carrier frequencies were calculated in the same way from allele frequencies. Coverage of a tumour was 1 − Π(1 − p) over the panel alleles that presented at least one of its predicted neoantigens.

**Panel design.** For each mutation present in two or more tumours I chose one lead peptide: the peptide that bound the most Nigerian panel alleles, with ties broken by the lowest median percentile rank. I built the panel greedily. At each step I added the target that gave the largest increase in expected patient coverage, where coverage is the mean over all 64 tumours of 1 − Π(1 − p) over alleles presenting the lead peptide of any chosen mutation present in that tumour. The tumour with no predicted neoantigen counts as uncovered.

**Prior work search.** I queried Europe PMC on 29 December 2026 (title, abstract and full text) for neoantigen terms with Nigeria, Nigerian, West Africa, sub-Saharan Africa and African ancestry. I checked ClinicalTrials.gov for neoantigen vaccine trials and their site countries.

## Data and code availability

All input data are public: cBioPortal study crc_nigerian_2020, the Allele Frequency Net Database, Ensembl and UniProt. The analysis code, derived tables and Figure 1 are at https://github.com/Ifenuel/nigerian-crc-neoantigens. A PDF of this preprint is in the same repository.

## Figure 1

![Figure 1](figures/figure1.png)

**Figure 1. Predicted neoantigen landscape and HLA coverage of Nigerian colorectal cancers.** (a) Predicted coverage of each of the 63 tumours with at least one neoantigen, using only alleles common in Europe (grey) or the full Nigerian allele panel (green); dashed lines are the means. (b) Nigerian HLA class I alleles that present predicted neoantigens in the most tumours; A*02:01 is shown in amber. (c) The 12 most frequent recurrent targets; dots show population coverage with German and Nigerian HLA frequencies. (d) Expected share of the 64 patients covered as targets are added to the greedy panel; the dashed line is the reach of an A*02:01-only design.

## References

1. Rojas LA, et al. Personalized RNA neoantigen vaccines stimulate T cells in pancreatic cancer. Nature. 2023. doi:10.1038/s41586-023-06063-y
2. Sethna Z, et al. RNA neoantigen vaccines prime long-lived CD8+ T cells in pancreatic cancer. Nature. 2025. doi:10.1038/s41586-024-08508-4
3. Yarchoan M, et al. Personalized neoantigen vaccine and pembrolizumab in advanced hepatocellular carcinoma: a phase 1/2 trial. Nat Med. 2024. doi:10.1038/s41591-024-02894-y
4. Braun DA, et al. A neoantigen vaccine generates antitumour immunity in renal cell carcinoma. Nature. 2025. doi:10.1038/s41586-024-08507-5
5. Sahin U, et al. Individualized mRNA vaccines evoke durable T cell immunity in adjuvant TNBC. Nature. 2026. doi:10.1038/s41586-025-10004-2
6. Weber JS, et al. Individualised neoantigen therapy mRNA-4157 (V940) plus pembrolizumab versus pembrolizumab monotherapy in resected melanoma (KEYNOTE-942). Lancet. 2024. doi:10.1016/S0140-6736(23)02268-7
7. Khattak A, et al. Intismeran autogene plus pembrolizumab versus pembrolizumab alone in high-risk resected melanoma: 5-year update of KEYNOTE-942. J Clin Oncol. 2026. doi:10.1200/JCO-26-00835
8. Wells DK, et al. Key parameters of tumor epitope immunogenicity revealed through a consortium approach improve neoantigen prediction. Cell. 2020. doi:10.1016/j.cell.2020.09.015
9. Müller M, et al. Machine learning methods and harmonized datasets improve immunogenic neoantigen prediction. Immunity. 2023. doi:10.1016/j.immuni.2023.09.002
10. Zyrin V, et al. Evaluation of computational neoantigen prioritization strategies for personalized cancer vaccines. Vaccines. 2026. doi:10.3390/vaccines14100857
11. Arrieta-Bolaños E, et al. An HLA map of the world. Front Genet. 2023. doi:10.3389/fgene.2023.866407
12. Testi M, et al. HLA-A-B-C-DRB1-DQB1 phased haplotypes in 124 Nigerian families indicate extreme HLA diversity and low linkage disequilibrium. Tissue Antigens. 2015. doi:10.1111/tan.12642
13. Oseni SO, Wang Y, Hwu P. Advancing HLA-based cancer immunotherapy. Trends Cancer. 2025. doi:10.1016/j.trecan.2025.08.013
14. Tran DT, et al. Identification of public neoantigens with broad HLA class I coverage for off-the-shelf cancer vaccine development in colorectal cancer. Front Immunol. 2026. doi:10.3389/fimmu.2026.1686224
15. Alatise OI, et al. Molecular and phenotypic profiling of colorectal cancer patients in West Africa. Nat Commun. 2021. doi:10.1038/s41467-021-27106-w
16. Pitt JJ, et al. Characterization of Nigerian breast cancer. Nat Commun. 2018. doi:10.1038/s41467-018-06616-0
17. Ansari-Pour N, et al. Whole-genome analysis of Nigerian patients with breast cancer. Nat Commun. 2021. doi:10.1038/s41467-021-27079-w
18. Rosario YV, et al. Full-length next-generation sequencing of 11 HLA loci of more than 1000 individuals from East and West Africa. HLA. 2026. doi:10.1111/tan.70814
19. Siame C, et al. Population HLA coverage of experimentally characterized P. falciparum CD8+ T cell epitopes as potential components of a multi-epitope malaria vaccine construct. Front Bioinform. 2026. doi:10.3389/fbinf.2026.1722563
20. O'Donnell TJ, Rubinsteyn A, Laserson U. MHCflurry 2.0. Cell Syst. 2020. doi:10.1016/j.cels.2020.06.010
21. Nilsson JB, et al. NetMHCpan-4.2. Front Immunol. 2025. doi:10.3389/fimmu.2025.1616113
22. Atkins TK, et al. Evaluating NetMHCpan performance on non-European HLA alleles not present in training data. Front Immunol. 2023. doi:10.3389/fimmu.2023.1288105
23. Lopez J, et al. Autogene cevumeran with or without atezolizumab in advanced solid tumors: a phase 1 trial. Nat Med. 2025. doi:10.1038/s41591-024-03334-7
24. Kamaliasl S, et al. Computational immunogenicity prediction for mRNA vaccines: benchmarks, bottlenecks, and the peptide-nucleotide gap. Brief Bioinform. 2026. doi:10.1093/bib/bbag638
