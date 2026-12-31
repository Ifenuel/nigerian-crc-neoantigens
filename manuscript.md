# Predicted Neoantigen Landscape, HLA Coverage, and a Shared mRNA Vaccine Design for Nigerian Colorectal Cancers

**Emmanuel Ifeoluwa Awoyo and Ogunjemilua Adedoyin Bankole**

Epigenetics and Molecular Biology Laboratory, Department of Physiology, Federal University of Technology, Akure, Ondo State, Nigeria

ORCID: 0009-0008-5052-5389 (Emmanuel Ifeoluwa Awoyo)

Correspondence: Emmanuel Ifeoluwa Awoyo, awoyoemmanuel12@gmail.com

---

## Abstract

**Background.** Colorectal cancer is the fourth most common cancer in Nigeria and the second most common in Nigerian men, yet neoantigen vaccine design remains anchored to European human leukocyte antigen (HLA) allele frequencies, particularly HLA-A*02:01. Nigerian colorectal carcinomas also exhibit a 28.1% rate of microsatellite instability-high (MSI-H) disease, nearly twice the rate in The Cancer Genome Atlas, which generates recurrent coding frameshift mutations that are well suited to shared, off-the-shelf vaccines. This study maps the predicted class I neoantigen landscape of Nigerian colorectal tumours under Nigerian HLA frequencies and translates the recurrent targets into a candidate mRNA vaccine construct.

**Methods.** Somatic mutations from 64 Nigerian colorectal carcinomas in cBioPortal study `crc_nigerian_2020` (sequenced with the targeted MSK-IMPACT panel) were analysed. Missense variants were mapped to canonical UniProt protein sequences, and frameshift variants were reconstructed from Ensembl GRCh37 transcript coding sequences and verified against reported protein changes. Binding of 9-mer and 10-mer peptides to 73 HLA class I alleles (53 Nigerian group representatives and 20 additional German-panel alleles) was predicted with MHCflurry 2.5.45. Population coverage was estimated with Nigerian group-level carrier frequencies (Allele Frequency Net Database, population 3112, n = 258) and German donor frequencies, supplemented by high-resolution Nigerian HLA-A*02:01 sequencing data from Rosario et al. (2026). A greedy algorithm selected a 12-target shared panel (one lead peptide per recurrent mutation), which was assembled into a codon-optimised mRNA construct.

**Results.** Sixty-three of 64 tumours carried at least one predicted neoantigen, with a median of 24 peptides (range 1 to 742; mean 118.6) and 5 neoantigen-generating mutations per tumour (range 1 to 138; mean 18.6). Frameshift mutations contributed predicted neoantigens in 38 of 63 tumours. Mean predicted tumour-level coverage reached 92.7% (median 98.1%) with Nigerian HLA frequencies, compared with 78.4% when restricted to alleles common in Europe (scored with Nigerian weights) and 85.6% under German frequencies. HLA-A*02:01 presented at least one predicted neoantigen in 43 of 63 neoantigen-bearing tumours (68.3%). However, only 31.4% of Nigerians carry any HLA-A*02 allele in the AFND group-level dataset, giving an HLA-A*02:01-only mean predicted coverage of 21.4% across the 63 neoantigen-bearing tumours (43/63 x 31.4%) and 21.1% across all 64 sequenced tumours (43/64 x 31.4%). Using the independent high-resolution Nigerian HLA-A*02:01 carrier frequency of approximately 19.7% (allele frequency 0.104; Rosario et al., 2026), mean predicted coverage of an A*02:01-only design falls further to 13.5% across the 63 tumours and 13.3% across all 64 tumours. Fifty-six mutations recurred in two or more tumours with predicted presentation on Nigerian alleles, and several showed much wider predicted reach in Nigerians than in Germans (KRAS G12D, 66.8% vs 32.3%; TP53 R282W, 38.6% vs 0.8%; TP53 R175H, 27.3% vs 1.4%). A 12-target shared panel (six missense and six frameshift targets) achieved an internal, model-based expected coverage of 47.2% across the 63 neoantigen-bearing tumours (46.4% across all 64 sequenced tumours); because the panel was selected and scored on the same cohort, this estimate is optimistic. The twelve lead epitopes were assembled with PADRE and AAY linkers into a 161-amino-acid candidate antigen, **NCS-12**, and encoded as a 766-nucleotide mRNA transcript with human beta-globin untranslated regions, a codon-optimised 489-nucleotide open reading frame (GC 57.7%, codon adaptation index 0.903), and a 120-adenine tail.

**Conclusion.** Nigerian colorectal carcinomas harbour extensive predicted class I neoantigens across common West African HLA alleles, whereas HLA-A*02:01-restricted designs exclude most Nigerian patients because of low allele carriage rather than lack of tumour peptides. A compact 12-target panel matched to Nigerian HLA frequencies raises internal model-based cohort coverage to 47.2% (46.4% across all 64 tumours) and yields a defined candidate mRNA sequence (NCS-12) for experimental synthesis and testing. All findings are computational and require laboratory confirmation of binding, processing, and T-cell immunogenicity.

**Keywords:** colorectal cancer; neoantigens; HLA; Nigeria; shared cancer vaccine; mRNA construct; frameshift mutations

---

## 1. Introduction

Colorectal cancer imposes a substantial and growing clinical burden in Nigeria. According to GLOBOCAN 2024 estimates from the International Agency for Research on Cancer, Nigeria recorded 10,212 new colorectal cancer cases and 5,754 deaths in 2024, making colorectum the fourth most frequently diagnosed cancer overall (6.7% of all cases) and the second most common cancer in Nigerian men (5,964 cases, 9.5%) (Sung et al., 2026). Clinical and genomic profiling shows that Nigerian colorectal cancer patients present at younger ages and with a higher proportion of rectal tumours than cohorts in North America and Europe (Alatise et al., 2021). Crucially, targeted sequencing of 64 Nigerian colorectal carcinomas using the MSK-IMPACT assay revealed that 28.1% were microsatellite instability-high (MSI-H), nearly double the 14.2% prevalence in The Cancer Genome Atlas (TCGA) and more than triple the 8.5% rate in the Memorial Sloan Kettering Cancer Center cohort (Alatise et al., 2021). That molecular profile has direct consequences for immunotherapy design: mismatch repair deficiency generates recurrent insertion and deletion mutations in coding microsatellites, yielding shared frameshift peptides that lack wild-type self-counterparts and are therefore attractive targets for T-cell recognition.

Cancer vaccines targeting somatic neoantigens have progressed rapidly from proof of concept to clinical trials. Individualised mRNA vaccines, such as mRNA-4157 (V940) plus pembrolizumab in resected melanoma (Weber et al., 2024) and autogene cevumeran in resected pancreatic ductal adenocarcinoma (Rojas et al., 2023), have demonstrated durable neoantigen-specific T-cell responses and encouraging recurrence-free survival signals. However, individualised manufacturing requires tumour biopsy sequencing, bespoke bioinformatics, and rapid single-patient synthesis, which creates severe cost and logistical barriers in low- and middle-income health systems. Off-the-shelf vaccines built from recurrent, shared neoantigens offer a practical alternative where per-patient sequencing is not routine. Two clinical trials illustrate the viability of this strategy in gastrointestinal and mismatch-repair-deficient tumours: Nous-209, a heterologous viral-vector vaccine encoding 209 shared frameshift peptides, elicited neoantigen-specific T-cell responses in all 37 evaluable Lynch syndrome carriers in a phase 1b/2 trial (D'Alise et al., 2026), and ELI-002 2P, an off-the-shelf lymph-node-targeted amphiphile vaccine against mutant KRAS G12D and G12R, induced T-cell responses in 21 of 25 minimal residual disease-positive pancreatic and colorectal cancer patients in the phase 1 AMPLIFY-201 trial (Pant et al., 2024).

Despite this clinical momentum, existing shared-neoantigen work does not serve West African patients. Human leukocyte antigen (HLA) genes are the most polymorphic loci in the human genome, and allele frequencies diverge sharply across continental ancestries (Arrieta-Bolaños et al., 2023). African populations carry the highest HLA diversity worldwide, characterised by low linkage disequilibrium and high frequencies of alleles that are rare in Europe (Testi et al., 2015). A recent full-length next-generation sequencing study of 1,023 East and West Africans, including 139 Nigerians, identified 362 unique alleles across 11 HLA loci, 24 of them novel (Rosario et al., 2026). Yet most shared-antigen immunotherapies remain built around HLA-A*02:01 (Oseni et al., 2025), and a 2026 off-the-shelf colorectal cancer neoantigen panel reported population coverage exclusively for Asian and Caucasian groups (Tran et al., 2026). Computational target selection also carries inherent uncertainty: in the TESLA consortium, most predicted binders did not elicit T-cell reactivity (Wells et al., 2020), prioritisation pipelines still show substantial disagreement across cohorts (Müller et al., 2023; Zyrin et al., 2026), and prediction accuracy remains less thoroughly benchmarked on non-European HLA alleles and at the peptide-to-mRNA translation interface (Atkins et al., 2024; Kamaliasl et al., 2026).

A structured literature and registry check on 29 December 2026 (Europe PMC and ClinicalTrials.gov) found no published HLA-aware neoantigen analysis of Nigerian or West African tumours and no registered neoantigen vaccine trial listing a clinical site in Nigeria. Within sub-Saharan Africa, the closest published study is Wagutu et al. (2024), who used whole-exome and RNA sequencing to profile patient-specific neoantigens in 23 Kenyan breast cancers with individual HLA typing. That East African breast cancer study did not address colorectal carcinoma, West African HLA distributions, or population-level shared vaccine design. Similarly, a 2026 pan-cancer framework proposed pre-manufactured, HLA-matched mRNA vaccine libraries across broad continental ancestry groups (Niazi, 2026), but it did not analyse Nigerian tumour mutation cohorts or Nigerian HLA frequencies.

This study therefore pursues two aims. First, it maps predicted HLA class I missense and frameshift neoantigens across 64 Nigerian colorectal carcinomas using Nigerian and European HLA frequency distributions, quantifying whom an HLA-A*02:01-centred design versus a Nigeria-matched shared panel would actually reach. Second, it translates the resulting 12-target shared panel into a concrete, codon-optimised candidate mRNA vaccine sequence, NCS-12, offered openly for synthesis and experimental evaluation.

---

## 2. Results

### 2.1 Mutations and peptides

The cBioPortal study `crc_nigerian_2020` contains 64 Nigerian colorectal carcinomas and 1,531 somatic mutations detected by the targeted MSK-IMPACT panel. Of these, 988 are missense substitutions and 397 are frameshift insertions or deletions. After mapping to reviewed canonical UniProt sequences, 919 missense mutations matched the expected wild-type residue at the reported coordinate; 64 mutations with isoform mismatches and 5 genes absent from the reviewed proteome were excluded. The retained 919 missense mutations yielded 17,213 mutant 9-mer and 10-mer peptides (16,211 unique), each paired with its wild-type counterpart.

Frameshift mutations were reconstructed directly from Ensembl GRCh37 transcript coding sequences. Ensembl Variant Effect Predictor (VEP) returned a frameshift consequence for 384 of the 397 variants. Of those, 364 could be rebuilt and translated, and 338 exactly reproduced the cBioPortal protein annotation (identical altered residue and distance to the premature stop codon); 13 variants failed the verification check and 20 lacked an in-frame stop codon. The 338 verified frameshift mutations generated 12,118 mutant 9-mer and 10-mer peptides (9,853 unique).

### 2.2 Predicted neoantigens in each tumour

All peptides were scored with MHCflurry 2.5.45 against 73 HLA class I alleles (O'Donnell et al., 2020). A mutant peptide qualified as a predicted neoantigen if its predicted binding affinity was below 500 nM and its percentile rank was below 2. For missense peptides, the matched wild-type peptide also had to be a weak binder (predicted affinity above 500 nM). Because frameshift tails lack wild-type counterparts, only the mutant peptide threshold applied. Filtering retained 8,463 missense peptide-allele pairs (2,673 unique peptides across 842 tumour-mutation instances in 62 tumours) and 24,232 frameshift peptide-allele pairs (3,781 unique peptides across 327 tumour-mutation instances in 38 tumours).

Overall, 63 of the 64 tumours carried at least one predicted class I neoantigen. Among those 63 neoantigen-bearing tumours, the median burden was 24 predicted peptides (range 1 to 742; mean 118.6) and 5 neoantigen-generating mutations (range 1 to 138; mean 18.6; corresponding to a median of 5 and mean of 16.3 mutated genes per tumour). Means exceeded medians because one hypermutated tumour contributed 742 predicted peptides. Frameshift neoantigens occurred in 38 of the 63 tumours, with a median of 1 and a mean of 5.2 frameshift mutations across all 63 neoantigen-bearing tumours (median 2, mean 8.6 among the 38 frameshift-positive tumours). Figure 1 displays the per-tumour distribution.

**Figure 1. Predicted neoantigen peptides per tumour.** Each point represents one of the 63 tumours with at least one predicted neoantigen (one tumour had none). Grey points have missense targets only; green points also carry at least one frameshift target. The horizontal axis is logarithmic, and the vertical dashed line marks the median of 24 peptides per tumour.

![Figure 1](figures/fig1_neoantigens_per_tumour.png)

### 2.3 Predicted HLA coverage

The 73-allele scoring panel combined 53 representative alleles covering every Nigerian two-digit allele group above 0.3% frequency in AFND (population 3112, n = 258 donors) with 20 additional alleles from a German donor panel (38 German-panel alleles in total, 18 overlapping with Nigeria). Allele frequencies were converted to carrier frequencies (using AFND phenotype frequencies for Nigeria where available, and Hardy-Weinberg expectation 1 - (1 - f)^2 otherwise), and tumour-level population coverage was calculated as 1 minus the product of (1 - carrier frequency) across all panel alleles presenting at least one predicted neoantigen in that tumour, assuming allelic independence.

Under Nigerian carrier frequencies, mean predicted tumour-level coverage across the 63 neoantigen-bearing tumours was 92.7% (median 98.1%), with 87.3% of tumours reaching at least 80% coverage and 96.8% reaching at least 50%. When scoring was restricted to alleles common in Europe (the German panel subset) weighted by Nigerian carrier frequencies, mean coverage dropped by 14.3 percentage points to 78.4%. Under German carrier frequencies on the same tumour peptides, mean coverage was 85.6%. Figure 2 compares per-tumour coverage with European-common alleles versus the full Nigerian allele panel.

**Figure 2. Predicted coverage of each tumour with European-common alleles versus the Nigerian allele panel.** Each row is one of the 63 neoantigen-bearing tumours, ordered by Nigerian coverage. Grey dots use only alleles common in Europe, scored with Nigerian carrier frequencies; green dots use the full 53-allele Nigerian panel. Vertical dashed lines show cohort means (78.4% and 92.7%).

![Figure 2](figures/fig2_coverage_per_tumour.png)

A sharp divergence emerged between tumour-level presentation and population-level reach for HLA-A*02:01. Although HLA-A*02:01 presented at least one predicted neoantigen in 43 of the 63 neoantigen-bearing tumours (68.3%), only 31.4% of Nigerians carry any HLA-A*02 group allele in the AFND dataset (compared with 48.7% of Germans carrying HLA-A*02:01 alone, based on an allele frequency of 0.284). Consequently, assigning the 31.4% AFND A*02 group carrier frequency to the 43 A*02:01-presenting tumours and 0% to the remaining tumours yields a mean predicted coverage for an HLA-A*02:01-only design of **21.4%** across the 63 neoantigen-bearing tumours (43/63 x 31.4%) and **21.1%** across all 64 sequenced tumours (43/64 x 31.4%). Because the AFND Nigeria entry reports two-digit group frequencies and cannot isolate A*02:01 from other A*02 subtypes, the 31.4% figure is an upper bound on A*02:01 carriage. Independent full-length HLA sequencing of 139 Nigerians by Rosario et al. (2026) measured an HLA-A*02:01:01 allele frequency of 0.104, corresponding under Hardy-Weinberg equilibrium to a carrier frequency of approximately **19.7%**. Substituting this 19.7% carrier frequency gives an HLA-A*02:01-only mean predicted coverage of **13.5%** across the 63 neoantigen-bearing tumours and **13.3%** across all 64 sequenced tumours.

By contrast, multiple non-A*02 Nigerian panel alleles presented predicted neoantigens in a larger share of tumours, led by C*16:01 (57 of 63), C*02:02 (53), C*12:03 (53), C*17:01 (52), C*03:04 (51), B*27:05 (50), B*51:01 (50), B*15:03 (49), and A*33:03 (45) (Figure 3).

**Figure 3. Nigerian panel HLA class I alleles ranked by the number of tumours in which they present a predicted neoantigen.** Green bars show the top 11 Nigerian panel alleles by tumour count; amber highlights HLA-A*02:01 (43 of 63 tumours). In Nigeria, 31.4% carry any HLA-A*02 group allele (AFND) and approximately 19.7% carry HLA-A*02:01 (Rosario et al., 2026).

![Figure 3](figures/fig3_top_alleles.png)

### 2.4 Recurrent targets

Fifty-six somatic mutations recurred in two or more tumours and generated at least one predicted neoantigen restricted by a Nigerian panel allele (59 if non-Nigerian alleles are also included). Table 1 lists the 12 most recurrent targets by tumour count. KRAS G12D was the most frequent shared mutation (13 of 64 tumours, 20.3%), with predicted peptides covering 66.8% of Nigerians versus 32.3% of Germans. Figure 4 compares predicted Nigerian and German population coverage across the 12 most recurrent targets. The largest ancestry gaps appeared in recurrent TP53 missense mutations (not in the top 12 by tumour count, each occurring in 3 tumours): TP53 R282W rose from 0.8% predicted coverage in Germans to 38.6% in Nigerians, and TP53 R175H rose from 1.4% in Germans to 27.3% in Nigerians, driven by alleles common in West Africa and rare in Europe (B*58:01, A*33:03, B*57:03, A*32:01, A*74:01, A*34:02, and A*66:01).

**Table 1. Recurrent predicted neoantigens in Nigerian colorectal tumours (top 12 by tumour count).** Population coverage uses all predicted neoantigen peptides for each mutation under Nigerian and German carrier frequencies.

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

**Figure 4. Shared targets reach more Nigerians than Germans.** Each row shows one of the 12 most recurrent mutations. Grey dots indicate predicted population coverage with German HLA frequencies; green dots use Nigerian frequencies; fs = frameshift.

![Figure 4](figures/fig4_shared_targets.png)

### 2.5 A shared 12-target panel for Nigerian patients

Because Table 1 pools every predicted peptide from each mutation, frameshift tails with dozens of peptides appear near-universal. A practical vaccine construct must encode a compact set of defined peptides. Therefore, one lead peptide was selected per recurrent mutation (the peptide predicted to bind the largest number of Nigerian panel alleles, breaking ties by lowest median percentile rank), and targets were added greedily to maximise expected cohort coverage. Under this model, a patient is covered if their tumour carries at least one selected mutation and their HLA class I genotype presents its lead peptide, assuming independence between somatic mutation status and host HLA type.

The greedy search produced a 12-target panel comprising six missense and six frameshift mutations (Table 2, Figure 5). Scored across the 63 neoantigen-bearing tumours, KRAS G12D alone contributed 13.4% expected coverage (13.2% across all 64 sequenced tumours). Four targets reached 30.6% (30.1% of all 64), six reached 37.5% (37.0% of all 64), and all twelve reached **47.2%** of the 63 neoantigen-bearing tumours, corresponding to **46.4%** across all 64 sequenced tumours when the single tumour without predicted neoantigens is counted as uncovered. By comparison, an HLA-A*02:01-only design yields a mean predicted coverage of 21.4% across the 63 tumours (21.1% across all 64) under the 31.4% AFND A*02 group carriage rate, or 13.5% across the 63 tumours (13.3% across all 64) under the 19.7% high-resolution Nigerian A*02:01 carrier frequency from Rosario et al. (2026). Because the 12-target panel was selected and scored on the same cohort, the 47.2% (46.4% of all 64) figure is an internal, optimistic estimate that requires validation in an independent Nigerian cohort.

**Table 2. A 12-target shared panel for Nigerian colorectal cancer.** Lead peptide is the peptide predicted to bind the largest number of Nigerian panel alleles; coverage is the lead peptide's predicted Nigerian population coverage; cumulative is the expected share of the 63 neoantigen-bearing tumours covered up to that rank (multiplying by 63/64 gives coverage across all 64 sequenced tumours, reaching 46.4% at rank 12).

| Rank | Target | Tumours | Lead peptide | Nigerian alleles | Coverage | Cumulative (63 tumours) |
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

**Figure 5. Expected share of Nigerian patients covered as targets are added.** The green curve shows the greedy 12-target panel (one lead peptide per target) scored on the 63 neoantigen-bearing tumours with Nigerian carrier frequencies, reaching 47.2% (46.4% across all 64 sequenced tumours). The amber dashed line marks the mean predicted coverage of an HLA-A*02:01-only design using the AFND A*02 group carriage of 31.4% (21.4% across 63 tumours; 21.1% across all 64). The grey dotted line marks the corresponding A*02:01-only mean coverage using the Rosario et al. (2026) Nigerian HLA-A*02:01 carrier frequency of 19.7% (13.5% across 63 tumours; 13.3% across all 64). Because the panel was fitted and scored on the same tumours, the green curve is an internal, optimistic estimate.

![Figure 5](figures/fig5_panel_curve.png)

### 2.6 From panel to vaccine construct: NCS-12

To translate the panel into a single synthesizable candidate antigen, the twelve lead peptides were concatenated into one open reading frame designated **NCS-12**. The construct begins at the N-terminus with PADRE (AKFVAAWTLKAAA), a universal HLA-DR-restricted CD4+ helper epitope intended to provide T-cell help for cytotoxic priming (Alexander et al., 1994), followed by a GPGPG spacer. The twelve neoepitopes follow in panel rank order, separated by eleven AAY proteasomal cleavage linkers designed to promote intact epitope release.

The resulting mature NCS-12 antigen is 161 amino acids long, with a calculated molecular mass of 16.72 kDa and a net charge of +4 at pH 7.4. Figure 6 maps the construct architecture, and Table 3 lists the exact residue coordinates. Sequence verification confirmed that all twelve lead epitopes occur exactly once in panel order and that no linker junction introduces a premature stop codon.

**Figure 6. Map of the NCS-12 protein construct.** PADRE (amber) is followed by a GPGPG linker and the twelve lead neoepitopes (green blocks, numbered as in Table 2) separated by eleven AAY linkers. Total mature length is 161 amino acids.

![Figure 6](figures/fig6_construct_map.png)

**Table 3. Organisation of the NCS-12 protein construct.** Coordinates refer to amino acid positions in the 161-residue mature antigen (excluding the initiator methionine). Eleven AAY linkers occupy positions 29-31, 41-43, 53-55, 65-67, 77-79, 89-91, 101-103, 113-115, 125-127, 137-139, and 150-152.

| Position | Region | Sequence | Purpose |
| --- | --- | --- | --- |
| 1-13 | PADRE | AKFVAAWTLKAAA | Universal CD4+ helper epitope |
| 14-18 | GPGPG linker | GPGPG | Separates helper epitope from neoepitopes |
| 19-28 | KRAS G12D | GADGVGKSAL | Shared neoepitope 1 |
| 32-40 | RNF43 G659Vfs*41 | VPPSPPLAL | Shared neoepitope 2 |
| 44-52 | KRAS G13D | AGDVGKSAL | Shared neoepitope 3 |
| 56-64 | WDR87 K2720Rfs*57 | SSDIQKTAL | Shared neoepitope 4 |
| 68-76 | KRAS G12V | AVGVGKSAL | Shared neoepitope 5 |
| 80-88 | ARID1A G276Efs*87 | LPSPPPPPP | Shared neoepitope 6 |
| 92-100 | NF1 I679Dfs*21 | RSGPVHVSV | Shared neoepitope 7 |
| 104-112 | WDR87 R1588Tfs*40 | NTSPRREEI | Shared neoepitope 8 |
| 116-124 | APC T1556Nfs*3 | QEKEAEKNY | Shared neoepitope 9 |
| 128-136 | ATP8B2 A49V | EYNEKFQYV | Shared neoepitope 10 |
| 140-149 | TP53 R282W | RVCACPGRDW | Shared neoepitope 11 |
| 153-161 | TP53 R248Q | NQRPILTII | Shared neoepitope 12 |

**NCS-12 mature protein sequence (161 amino acids):**

```
AKFVAAWTLKAAAGPGPGGADGVGKSALAAYVPPSPPLALAAYAGDVGKSALAAYSSDIQKTALAAYAVG
VGKSALAAYLPSPPPPPPAAYRSGPVHVSVAAYNTSPRREEIAAYQEKEAEKNYAAYEYNEKFQYVAAYR
VCACPGRDWAAYNQRPILTII
```

### 2.7 A complete mRNA candidate construct for testing

NCS-12 was encoded as a complete 766-nucleotide mRNA transcript (before 5' capping) following standard clinical mRNA architecture: a 5' untranslated region (UTR), a 489-nucleotide coding sequence (ATG start codon, 161 antigen codons, and TGA stop codon), a 3' UTR, and a 120-adenine poly(A) tail (Table 4). Untranslated regions were drawn from human beta-globin (HBB, RefSeq NM_000518.5): the 50-nucleotide 5' UTR terminates in CACC to provide a Kozak initiation context (GACACCATGG), and the 107-nucleotide 3' UTR is truncated immediately upstream of its native AATAAA polyadenylation motif so that cleavage and tail length remain controlled by the encoded 120-adenine tract.

Synonymous codons across the 162-codon open reading frame were selected by dynamic programming against human codon usage (Kazusa table; Nakamura et al., 2000) under three constraints: high human codon frequency, GC content near 56%, and hard exclusion of homopolymer runs of four or more identical bases, cryptic polyadenylation signals (AATAAA, ATTAAA), and GGGG quadruplex motifs. Compared with an initial most-frequent-codon draft (74.5% GC with long GC-rich stretches in the proline-rich epitopes), the optimised coding sequence achieves 57.7% GC (54.3% across the full transcript before the poly(A) tail), a codon adaptation index (CAI) of 0.903, and a maximum homopolymer run of 3 nucleotides. Back-translation confirms exact recovery of the initiator methionine, PADRE, all eleven AAY linkers, all twelve epitopes in order, and the terminal stop codon. The full transcript is deposited in the public repository as `results/NCS12_mRNA.fasta`.

**NCS-12 optimised coding sequence (489 nucleotides, ATG start to TGA stop):**

```
ATGGCCAAATTTGTGGCCGCTTGGACACTGAAAGCTGCTGCTGGACCTGGACCTGGAGGAGCTGATGGAG
TGGGCAAATCTGCTCTGGCTGCTTATGTGCCTCCTTCTCCTCCTCTGGCTCTGGCTGCTTATGCTGGAGA
TGTGGGCAAATCTGCCCTGGCCGCCTATTCTTCTGATATTCAGAAGACAGCCCTGGCCGCTTATGCCGTG
GGAGTGGGCAAATCTGCCCTGGCCGCCTATCTGCCTTCTCCTCCTCCTCCTCCTCCTGCCGCCTATAGAT
CTGGACCTGTGCACGTGTCTGTGGCCGCCTATAATACCTCTCCTAGAAGAGAGGAGATCGCCGCCTACCA
GGAGAAGGAGGCCGAGAAGAATTACGCCGCCTACGAGTACAATGAGAAGTTCCAGTACGTGGCCGCCTAC
AGAGTGTGCGCCTGCCCTGGCAGAGACTGGGCCGCCTACAACCAGAGACCCATCCTGACCATCATCTGA
```

**Table 4. Architecture of the NCS-12 mRNA transcript.** Coordinates are nucleotide positions in the 766-nucleotide transcript prior to enzymatic or co-transcriptional 5' capping.

| Region | Position | Length (nt) | Feature |
| --- | --- | --- | --- |
| 5' cap | added during synthesis | 1 | CleanCap AG (m7GpppAmG) |
| 5' UTR | 1-50 | 50 | Human HBB 5' UTR (NM_000518.5), ends in CACC before AUG |
| Start codon | 51-53 | 3 | ATG, Kozak context GACACCATGG |
| Antigen coding sequence | 54-536 | 483 | 161 codons, ORF GC 57.7%, CAI 0.903 |
| Stop codon | 537-539 | 3 | TGA |
| 3' UTR | 540-646 | 107 | Human HBB 3' UTR truncated upstream of AATAAA |
| Poly(A) tail | 647-766 | 120 | 120 adenines, template-encoded |

---

## 3. Discussion

### 3.1 Interpretation of the main findings

The central conclusion of this analysis is that the barrier to off-the-shelf colorectal cancer vaccination in Nigeria is allele selection, not an absence of targetable somatic mutations. Counting tumours alone produces a misleading picture: HLA-A*02:01 presents a predicted neoantigen in 68.3% of neoantigen-bearing Nigerian tumours, which would appear productive in any Europe-centred screening pipeline. Counting people reverses that conclusion. Because only 31.4% of Nigerians carry any HLA-A*02 group allele in AFND and approximately 19.7% carry HLA-A*02:01 itself in full-length NGS data (Rosario et al., 2026), an HLA-A*02:01-only vaccine is mathematically capped at 13.5% to 21.4% mean coverage across the 63 neoantigen-bearing tumours (13.3% to 21.1% across all 64 tumours) before any immunological attrition occurs. No refinement in peptide-binding software can overcome a population carriage ceiling. Replacing European-common alleles with Nigerian HLA frequencies lifts mean tumour-level coverage from 78.4% to 92.7% on the exact same tumour peptides, demonstrating that West African populations require population-matched HLA weighting at the earliest stage of target prioritisation.

Integrating the neoantigen screen with the NCS-12 construct design highlights how Nigerian colorectal tumour biology shapes a shared vaccine. Half of the twelve targets selected by the greedy algorithm are frameshift mutations (RNF43 G659Vfs*41, WDR87 K2720Rfs*57, ARID1A G276Efs*87, NF1 I679Dfs*21, WDR87 R1588Tfs*40, and APC T1556Nfs*3), directly reflecting the 28.1% MSI-H prevalence documented in this Nigerian cohort (Alatise et al., 2021). Pairing those six frameshifts with three canonical KRAS oncogenic hotspots (G12D, G13D, and G12V) and two Nigeria-enriched TP53 missense mutations (R282W and R248Q) allows one compact 161-residue mRNA to bridge both microsatellite-stable and MSI-H colorectal biology. At the same time, biological caution is essential when interpreting recurrent frameshifts. While RNF43, ARID1A, NF1, and APC are established colorectal cancer genes, WDR87 is less clearly a functional driver; its two frameshifts entered NCS-12 strictly because of predicted multi-allele coverage rather than proven oncogenic dependency. Without per-tumour MSI labels and RNA expression data, recurrent frameshifts in WDR87, BLM, or PTCH1 may act as MSI-associated passengers that are vulnerable to immunoediting or expression loss.

The TP53 missense results expose a second blind spot of Europe-centred selection. TP53 R282W and R175H achieve negligible predicted coverage in Germans (0.8% and 1.4%) but reach 38.6% and 27.3% in Nigerians because they are presented by alleles such as B*58:01, A*33:03, A*74:01, and A*34:02 that are prevalent in West Africa. A pipeline tuned to European or North American donor registries would discard both mutations at the first filter, stripping away clonal driver targets that are genuinely informative for West African patients. Designing NCS-12 as a single codon-optimised 766-nucleotide mRNA rather than an unlinked peptide list makes these trade-offs concrete: optimising GC balance (from 74.5% down to 57.7%) and removing homopolymer runs is immediately necessary when proline-rich frameshift epitopes such as ARID1A LPSPPPPPP are encoded in nucleic acid form.

### 3.2 Comparison with published shared-antigen vaccines and panels

Placing NCS-12 alongside shared-neoantigen vaccines already tested in people clarifies both what this computational design adds and what it does not yet have. For microsatellite-unstable disease, **Nous-209** (a heterologous GAd20/MVA viral-vector vaccine encoding 209 shared frameshift peptides) established clinical proof of concept in a phase 1b/2 trial of 45 Lynch syndrome carriers: vaccination was safe with no treatment-related serious adverse events and induced neoantigen-specific IFN-gamma T-cell responses in 100% (37 of 37) of evaluable participants, with a mean peak response of approximately 1,100 spot-forming cells per million PBMCs (D'Alise et al., 2026). For KRAS-driven disease, **ELI-002 2P** (an off-the-shelf lymph-node-targeted amphiphile vaccine encoding KRAS G12D and G12R peptides with Amph-CpG-7909 adjuvant) was evaluated in the phase 1 AMPLIFY-201 trial of 25 minimal residual disease-positive patients (20 pancreatic and 5 colorectal): direct ex vivo mutant-KRAS T-cell responses occurred in 21 of 25 patients (84%), tumour biomarker reductions in 21 of 25 (84%), biomarker clearance in 6 of 25 (24%, including 3 of 5 colorectal patients), and median relapse-free survival reached 16.33 months, with superior outcomes in patients above the median T-cell fold expansion (hazard ratio 0.14, P = 0.0167) (Pant et al., 2024).

These two trials validate the core biological premise behind NCS-12: shared frameshift peptides and shared KRAS G12D epitopes can prime functional human T cells off the shelf without patient-specific sequencing. However, the differences are equally instructive. Nous-209 achieves broad HLA coverage by brute-force payload scale (209 frameshift peptides), whereas NCS-12 compresses its payload to 12 epitopes (six frameshifts plus KRAS and TP53 hotspots) specifically weighted to Nigerian HLA frequencies. ELI-002 2P targets only two KRAS substitutions (G12D and G12R), whereas NCS-12 incorporates KRAS G12D, G13D, and G12V alongside MSI-associated frameshifts and TP53 variants. Crucially, both Nous-209 and ELI-002 2P have human safety, immunogenicity, and clinical biomarker data; NCS-12 has none.

At the computational-to-translational interface, **Tran et al. (2026)** recently built an off-the-shelf colorectal cancer panel of 73 recurrent mutations from TCGA across 68 HLA class I alleles covering more than 90% of Asian and Caucasian populations, matching 58% of 67 Vietnamese colorectal cancer patients and functionally validating CD8+ T-cell reactivity against TP53 R273H in seven patients. Tran et al. achieved functional T-cell validation in patient cells, which the present study lacks, whereas the present study supplies Nigerian tumour mutations and West African HLA frequencies absent from their Asian and Caucasian panel. Similarly, compared with the pan-cancer theoretical HLA-matched library framework of **Niazi (2026)**, which reasons from broad ancestry categories without Nigerian tumour cohorts, this work quantifies exact coverage shifts on sequenced Nigerian carcinomas. Finally, in the only prior sub-Saharan African tumour neoantigen study, **Wagutu et al. (2024)** profiled 23 Kenyan breast cancers using whole-exome and RNA sequencing with individual HLA typing and found that HLA-C*06:01, A*30:01, A*02:01, and B*58:01 accounted for the majority of predicted neoantigens. Although that study examined a different cancer type in East Africa using patient-specific profiling rather than shared vaccine design, the prominence of HLA-C and B*58:01 aligns with the non-A*02 presentation pattern observed here in Nigeria.

### 3.3 Limitations

This study is purely computational and carries important methodological and biological limitations. First, the somatic mutation data derive from a single Nigerian cohort of 64 tumours sequenced with the targeted MSK-IMPACT gene panel rather than whole-exome or whole-genome sequencing (Alatise et al., 2021). Targeted panel sequencing restricts variant discovery to cancer-associated genes, so per-tumour neoantigen counts are systematically lower than and not directly comparable with whole-exome studies, and the modest sample size limits precision for rare recurrent mutations. Second, several reference inputs rely on non-African or under-resolved data: the Nigerian AFND entry (population 3112, n = 258 stem cell donors) provides only two-digit allele-group frequencies, which prevents separating HLA-A*02:01 from other A*02 subtypes within AFND and required mapping each group to a single representative four-digit allele; the comparator HLA panel (German DKMS donors), the human codon usage table (Kazusa), and the training data underlying MHCflurry 2.5.45 and TESLA benchmarks are predominantly non-African.

Third, critical biological filters could not be applied. No matched RNA sequencing data were available to confirm that mutated transcripts are expressed, and frameshift transcripts in particular are subject to nonsense-mediated decay (NMD), which can sharply reduce peptide supply even when predicted binding is strong. Similarly, per-tumour MSI status was unavailable in the public cBioPortal clinical table, preventing stratification of the 12-target panel across MSI-H versus microsatellite-stable tumours. Mutation clonality (truncal versus subclonal architecture) and tumour-intrinsic immune escape mechanisms, especially somatic HLA class I loss of heterozygosity or downregulation, were not modelled. Within the coverage model itself, assuming independent inheritance across loci causes tumour-level coverage to saturate near 100% when many peptides are present, and treating all HLA-C alleles as equally expressed likely overestimates HLA-C's contribution because HLA-C surface expression is lower and more variable than HLA-A and HLA-B. Moreover, because the 12-target panel was selected greedily and evaluated on the same 63 neoantigen-bearing tumours (64 total), the 47.2% (46.4% overall) expected coverage figure is an in-sample, optimistic estimate that will shrink in an independent cohort.

Fourth, all predicted binders require experimental immunogenicity confirmation before NCS-12 can be considered a functional vaccine candidate. Specific uncertainties include the limited accuracy of in silico binding predictors (particularly for under-represented West African alleles, unbenchmarked single-predictor rankings using MHCflurry without NetMHCpan comparison, and poorly processed motifs such as the proline-rich ARID1A peptide LPSPPPPPP), incomplete four-digit HLA allele-frequency resolution across diverse Nigerian and West African subpopulations, and the complete absence of patient blood or tumour samples to test epitope processing, junctional peptide competition across AAY linkers, PADRE helper activity, mRNA translation, and human CD8+ T-cell recognition.

### 3.4 Conclusion

Nigerian colorectal carcinomas carry an abundant predicted class I neoantigen repertoire across prevalent West African HLA alleles, including recurrent frameshift targets linked to the high MSI-H prevalence in this population. Vaccine strategies anchored to HLA-A*02:01 exclude most Nigerian patients because of low allele carriage (approximately 19.7% for A*02:01 and 31.4% for the A*02 group), capping mean predicted cohort coverage at 13.5% to 21.4% across neoantigen-bearing tumours. Matching a compact 12-target shared panel to Nigerian HLA frequencies raises internal model-based cohort coverage to 47.2% across the 63 neoantigen-bearing tumours (46.4% across all 64 sequenced tumours), an optimistic estimate requiring external validation. Translating this panel into the codon-optimised 766-nucleotide mRNA construct NCS-12 provides an open, defined sequence for synthesis and experimental immunogenicity testing, and establishes a reproducible template for population-matched neoantigen design in West African oncology.

---

## 4. Methods

**Data sources.** Somatic mutations for 64 Nigerian colorectal carcinomas were obtained from cBioPortal study `crc_nigerian_2020` (Alatise et al., 2021; de Bruijn et al., 2023), downloaded on 29 December 2026. HLA allele and phenotype frequencies for Nigeria (population 3112, n = 258) and Germany (DKMS donors) were retrieved from the Allele Frequency Net Database API on the same date (Gonzalez-Galarza et al., 2020). High-resolution Nigerian HLA-A*02:01:01 allele frequency data (n = 139, allele frequency 0.104) were taken from Rosario et al. (2026). Reviewed canonical human protein sequences were obtained from UniProt (UniProt Consortium, 2025), and transcript coding sequences were retrieved from Ensembl GRCh37.

**Missense peptides.** Single-amino-acid missense substitutions were verified against the canonical UniProt sequence at the annotated position. For each verified mutation, all 9-mer and 10-mer mutant peptides spanning the altered residue and their matched wild-type peptides were generated.

**Frameshift peptides.** Frameshift insertions and deletions were annotated with Ensembl VEP (GRCh37) in region mode (McLaren et al., 2016), anchoring insertions to the end-position base. Mutant coding sequences were reconstructed from Ensembl transcript sequences and translated under the standard genetic code. Only reconstructions matching both the cBioPortal altered residue and distance to the new stop codon were retained. All 9-mer and 10-mer peptides spanning the frameshift junction or lying within 30 residues of the novel C-terminal tail were extracted, excluding any peptide also present in the wild-type protein.

**Binding prediction.** MHCflurry 2.5.45 (class I affinity and percentile rank) scored all mutant and wild-type peptides against 73 HLA class I alleles: 53 Nigerian allele-group representatives and 20 additional German-panel alleles (O'Donnell et al., 2020). Newer models such as NetMHCpan-4.2 (Nilsson et al., 2025) were not run. A mutant peptide was classified as a predicted neoantigen if its affinity was below 500 nM and its percentile rank was below 2; missense peptides additionally required wild-type affinity above 500 nM.

**HLA panel and coverage.** Nigerian AFND two-digit allele-group frequencies above 0.3% were mapped to one common African-ancestry four-digit representative per group (for example, B*53 to B*53:01, C*04 to C*04:01, A*30 to A*30:01, and A*02 to A*02:01), following established population coverage methodology (Siame et al., 2026). Nigerian carrier frequencies were taken directly from AFND phenotype frequencies where reported (such as 31.4% for the A*02 group) and otherwise computed as 1 - (1 - f)^2. German carrier frequencies were computed as 1 - (1 - f)^2 from allele frequencies. Tumour-level coverage was calculated as 1 - prod(1 - p_a) over all panel alleles a presenting at least one predicted neoantigen in that tumour. Sensitivity analysis for HLA-A*02:01-only coverage was additionally performed using the Hardy-Weinberg carrier frequency (1 - (1 - 0.104)^2 = 19.7%) from Rosario et al. (2026).

**Panel design.** For every mutation present in at least two tumours with Nigerian-allele presentation (56 targets), one lead peptide was chosen as the peptide binding the largest number of Nigerian panel alleles, with ties broken by lowest median percentile rank. Targets were added greedily up to 12 to maximise mean expected patient coverage across the 63 neoantigen-bearing tumours, defined as the mean of 1 - prod(1 - p_a) over Nigerian alleles presenting the lead peptide of any selected mutation carried by each tumour. Cohort-wide coverage across all 64 sequenced tumours was obtained by scaling by 63/64 to score the single tumour with no predicted neoantigens as uncovered.

**Construct and mRNA design.** PADRE (AKFVAAWTLKAAA; Alexander et al., 1994), a GPGPG spacer, and the twelve lead peptides in panel rank order were concatenated with eleven AAY linkers (`pipeline/11_design_construct.py`). Molecular mass was calculated from residue masses and net charge at pH 7.4 from Lys, Arg, Asp, and Glu counts. Human HBB untranslated regions (RefSeq NM_000518.5; 50-nt 5' UTR and 107-nt 3' UTR truncated upstream of AATAAA), an ATG start codon, a TGA stop codon, and a 120-adenine tail were added (`pipeline/13_optimise_mrna.py`). Codons across the 162-codon ORF were selected by dynamic programming against human codon usage (Kazusa, 93,487 coding sequences; Nakamura et al., 2000), minimising negative log codon frequency plus a drift penalty from 56% GC while rejecting runs of four identical bases, AATAAA, ATTAAA, or GGGG. Back-translation verified exact recovery of the intended 162-residue polypeptide plus stop codon.

**Prior work search.** Europe PMC was queried on 29 December 2026 across titles, abstracts, and full texts for neoantigen terms combined with Nigeria, Nigerian, West Africa, and sub-Saharan Africa, and ClinicalTrials.gov was searched for neoantigen vaccine trials and clinical site countries.

---

## Data and Code Availability

All input data are publicly accessible through cBioPortal (`crc_nigerian_2020`), the Allele Frequency Net Database, Ensembl GRCh37, and UniProt. All analysis scripts (`pipeline/01_build_peptides.py` through `pipeline/13_optimise_mrna.py`), derived result tables, figures, the NCS-12 protein sequence (`results/NCS12_construct.fasta`), and the full mRNA design (`results/NCS12_mRNA.fasta`, `results/NCS12_mRNA_features.csv`) are openly available at https://github.com/Ifenuel/nigerian-crc-neoantigens and on request from the corresponding author (Emmanuel Ifeoluwa Awoyo).

## Ethics Statement

This study analysed only publicly available, de-identified genomic and immunogenetic datasets from published studies and open repositories. No human participants, clinical specimens, or experimental animals were involved, and institutional ethics approval was not required.

## Author Contributions

Emmanuel Ifeoluwa Awoyo designed the study, performed the computational analyses, prepared the figures and wrote the manuscript; Ogunjemilua Adedoyin Bankole contributed to the conception of the study and reviewed the manuscript. Both authors read and approved the final manuscript.

## Competing Interests

The authors declare no competing interests.

## Funding

This work received no external funding.

## Acknowledgements

The authors thank the teams behind cBioPortal, the Allele Frequency Net Database, Ensembl, UniProt, MHCflurry, and VEP for making their data and software openly available.

---

## References

Alatise, O. I., Knapp, G. C., Sharma, A., Chatila, W. K., Arowolo, O. A., Olasehinde, O., Famurewa, O. C., Omisore, A. D., Komolafe, A. O., Olaofe, O. O., Katung, A. I., Ibikunle, D. E., Egberongbe, A. A., Olatoke, S. A., Agodirin, S. O., Adesiyun, O. A., Adeyeye, A., Kolawole, A. O., Olakanmi, A. O., ... Kingham, T. P. (2021). Molecular and phenotypic profiling of colorectal cancer patients in West Africa reveals biological insights. *Nature Communications*, *12*(1), 6821. https://doi.org/10.1038/s41467-021-27106-w

Alexander, J., Sidney, J., Southwood, S., Ruppert, J., Oseroff, C., Maewal, A., Snoke, K., Serra, H. M., Kubo, R. T., & Sette, A. (1994). Development of high potency universal DR-restricted helper epitopes by modification of high affinity DR-blocking peptides. *Immunity*, *1*(9), 751-761. https://doi.org/10.1016/S1074-7613(94)80017-0

Arrieta-Bolaños, E., Hernández-Zaragoza, D. I., & Barquera, R. (2023). An HLA map of the world: A comparison of HLA frequencies in 200 worldwide populations reveals diverse patterns for class I and class II. *Frontiers in Genetics*, *14*, 866407. https://doi.org/10.3389/fgene.2023.866407

Atkins, T. K., Solanki, A., Vasmatzis, G., Cornette, J., & Riedel, M. (2024). Evaluating NetMHCpan performance on non-European HLA alleles not present in training data. *Frontiers in Immunology*, *14*, 1288105. https://doi.org/10.3389/fimmu.2023.1288105

D'Alise, A. M., Willis, J., Duzagac, F., Hall, M. J., Cruz-Correa, M., Idos, G. E., Thirumurthi, S., Ballester, V., Leoni, G., Garzia, I., Antonucci, L., De Marco, L., Micarelli, E., Deng, N., Seclì, L., Gogov, S., Dong, W., Lee, J. J., Bowen, C. M., ... Vilar, E. (2026). Nous-209 neoantigen vaccine for cancer prevention in Lynch syndrome carriers: a phase 1b/2 trial. *Nature Medicine*, *32*(3), 1002-1011. https://doi.org/10.1038/s41591-025-04182-9

de Bruijn, I., Kundra, R., Mastrogiacomo, B., Tran, T. N., Sikina, L., Mazor, T., Li, X., Ochoa, A., Zhao, G., Lai, B., Abeshouse, A., Baiceanu, D., Ciftci, E., Dogrusoz, U., Dufilie, A., Erkoc, Z., Garcia Lara, E., Fu, Z., Gross, B., ... Cerami, E. (2023). Analysis and visualization of longitudinal genomic and clinical data from the AACR Project GENIE Biopharma Collaborative in cBioPortal. *Cancer Research*, *83*(23), 3861-3867. https://doi.org/10.1158/0008-5472.CAN-23-0816

Gonzalez-Galarza, F. F., McCabe, A., Santos, E. J. M. dos, Jones, J., Takeshita, L., Ortega-Rivera, N. D., Cid-Pavon, G. M. del, Ramsbottom, K., Ghattaoraya, G., Alfirevic, A., Middleton, D., & Jones, A. R. (2020). Allele frequency net database (AFND) 2020 update: Gold-standard data classification, open access genotype data and new query tools. *Nucleic Acids Research*, *48*(D1), D783-D788. https://doi.org/10.1093/nar/gkz1029

Kamaliasl, S., Buckley, N. E., Dunne, N. J., & McCarthy, H. O. (2026). Computational immunogenicity prediction for mRNA vaccines: benchmarks, bottlenecks, and the peptide-nucleotide gap. *Briefings in Bioinformatics*, *27*(6), bbag638. https://doi.org/10.1093/bib/bbag638

McLaren, W., Gil, L., Hunt, S. E., Riat, H. S., Ritchie, G. R. S., Thormann, A., Flicek, P., & Cunningham, F. (2016). The Ensembl Variant Effect Predictor. *Genome Biology*, *17*(1), 122. https://doi.org/10.1186/s13059-016-0974-4

Müller, M., Huber, F., Arnaud, M., Kraemer, A. I., Altimiras, E. R., Michaux, J., Taillandier-Coindard, M., Chiffelle, J., Murgues, B., Gehret, T., Auger, A., Stevenson, B. J., Coukos, G., Harari, A., & Bassani-Sternberg, M. (2023). Machine learning methods and harmonized datasets improve immunogenic neoantigen prediction. *Immunity*, *56*(11), 2650-2663.e6. https://doi.org/10.1016/j.immuni.2023.09.002

Nakamura, Y., Gojobori, T., & Ikemura, T. (2000). Codon usage tabulated from international DNA sequence databases: Status for the year 2000. *Nucleic Acids Research*, *28*(1), 292. https://doi.org/10.1093/nar/28.1.292

Niazi, S. K. (2026). Sequence-anchored shared tumor-specific epitopes for pre-manufactured HLA-matched mRNA cancer vaccine libraries: A pan-cancer framework. *Biomolecules*, *16*(7), 1015. https://doi.org/10.3390/biom16071015

Nilsson, J. B., Greenbaum, J., Peters, B., & Nielsen, M. (2025). NetMHCpan-4.2: Improved prediction of CD8+ epitopes by use of transfer learning and structural features. *Frontiers in Immunology*, *16*, 1616113. https://doi.org/10.3389/fimmu.2025.1616113

O'Donnell, T. J., Rubinsteyn, A., & Laserson, U. (2020). MHCflurry 2.0: Improved pan-allele prediction of MHC class I-presented peptides by incorporating antigen processing. *Cell Systems*, *11*(1), 42-48.e7. https://doi.org/10.1016/j.cels.2020.06.010

Oseni, S. O., Wang, Y., & Hwu, P. (2025). Advancing human leukocyte antigen-based cancer immunotherapy: From personalized to broad-spectrum strategies for genetically heterogeneous populations. *Trends in Cancer*, *11*(10), 934-965. https://doi.org/10.1016/j.trecan.2025.08.013

Pant, S., Wainberg, Z. A., Weekes, C. D., Furqan, M., Kasi, P. M., Devoe, C. E., Leal, A. D., Chung, V., Basturk, O., VanWyk, H., Tavares, A. M., Seenappa, L. M., Perry, J. R., Kheoh, T., McNeil, L. K., Welkowsky, E., DeMuth, P. C., Haqq, C. M., & O'Reilly, E. M. (2024). Lymph-node-targeted, mKRAS-specific amphiphile vaccine in pancreatic and colorectal cancer: the phase 1 AMPLIFY-201 trial. *Nature Medicine*, *30*(2), 531-542. https://doi.org/10.1038/s41591-023-02760-3

Rojas, L. A., Sethna, Z., Soares, K. C., Olcese, C., Pang, N., Patterson, E., Lihm, J., Ceglia, N., Guasp, P., Chu, A., Yu, R., Chandra, A. K., Waters, T., Ruan, J., Amisaki, M., Zebboudj, A., Odgerel, Z., Payne, G., Derhovanessian, E., ... Balachandran, V. P. (2023). Personalized RNA neoantigen vaccines stimulate T cells in pancreatic cancer. *Nature*, *618*(7963), 144-150. https://doi.org/10.1038/s41586-023-06063-y

Rosario, Y. V., Geretz, A., Iyer, L. R., Ehrenberg, P. K., Tyson, A., Kibuuka, H., Wabwire-Mangen, F., Maganga, L., Tiamiyu, A., Maswai, J., Kosgei, J., Sawe, F., Matyas, G. R., Robb, M. L., Ake, J. A., & Thomas, R. (2026). Full-length next-generation sequencing of 11 HLA loci of more than 1000 individuals from clinical cohorts in East and West Africa. *HLA*, *108*(1), e70814. https://doi.org/10.1111/tan.70814

Siame, C., Abdul-Mumin, R., Agyekum, G., Akuffo, L., Afari, E., Yankey, C. A. B., & Kusi, K. A. (2026). Population HLA coverage of experimentally characterized *P. falciparum* CD8+ T cell epitopes as potential components of a multi-epitope malaria vaccine construct: An *in silico* insight. *Frontiers in Bioinformatics*, *6*, 1722563. https://doi.org/10.3389/fbinf.2026.1722563

Sung, H., Filho, A. M., Laversanne, M., Ferlay, J., Siegel, R. L., Soerjomataram, I., Jemal, A., & Bray, F. (2026). Global cancer statistics 2024: GLOBOCAN estimates of incidence and mortality worldwide for 34 cancers in 186 countries. *CA: A Cancer Journal for Clinicians*, *76*(4), e70090. https://doi.org/10.3322/caac.70090

Testi, M., Battarra, M., Lucarelli, G., Isgro, A., Morrone, A., Akinyanju, O., Wakama, T., Nunes, J. M., Andreani, M., & Sanchez-Mazas, A. (2015). HLA-A-B-C-DRB1-DQB1 phased haplotypes in 124 Nigerian families indicate extreme HLA diversity and low linkage disequilibrium in Central-West Africa. *Tissue Antigens*, *86*(4), 285-292. https://doi.org/10.1111/tan.12642

Tran, D. T., Nguyen, B. Q. T., Nguyen, H. T., Pham, T. M. Q., Nguyen, D. V. L., Nguyen, T. N., Ho, T. K. C., Nguyen, V., Nguyen, P. T. D., Tran, D. H., Tran, T. S., Pham, T. N., Le, M. T., Giang, H., Nguyen, H. N., Phan, M. D., & Tran, L. S. (2026). Identification of public neoantigens with broad HLA class I coverage as candidates for off-the-shelf cancer vaccine development in colorectal cancer. *Frontiers in Immunology*, *17*, 1686224. https://doi.org/10.3389/fimmu.2026.1686224

UniProt Consortium. (2025). UniProt: The Universal Protein Knowledgebase in 2025. *Nucleic Acids Research*, *53*(D1), D609-D617. https://doi.org/10.1093/nar/gkae1010

Wagutu, G., Gitau, J., Mwangi, K., Murithi, M., Melly, E., Harris, A. R., Sayed, S., Ambs, S., & Makokha, F. (2024). Whole exome-seq and RNA-seq data reveal unique neoantigen profiles in Kenyan breast cancer patients. *Frontiers in Oncology*, *14*, 1444327. https://doi.org/10.3389/fonc.2024.1444327

Weber, J. S., Carlino, M. S., Khattak, A., Meniawy, T., Ansstas, G., Taylor, M. H., Kim, K. B., McKean, M., Long, G. V., Sullivan, R. J., Faries, M., Tran, T. T., Cowey, C. L., Pecora, A., Shaheen, M., Segar, J., Medina, T., Atkinson, V., Gibney, G. T., ... Zaks, T. (2024). Individualised neoantigen therapy mRNA-4157 (V940) plus pembrolizumab versus pembrolizumab monotherapy in resected melanoma (KEYNOTE-942): a randomised, phase 2b study. *The Lancet*, *403*(10427), 632-644. https://doi.org/10.1016/s0140-6736(23)02268-7

Wells, D. K., van Buuren, M. M., Dang, K. K., Hubbard-Lucey, V. M., Sheehan, K. C. F., Campbell, K. M., Lamb, A., Ward, J. P., Sidney, J., Blazquez, A. B., Rech, A. J., Zaretsky, J. M., Comin-Anduix, B., Ng, A. H. C., Chour, W., Yu, T. V., Rizvi, H., Chen, J. M., Manning, P., ... Defranoux, N. A. (2020). Key parameters of tumor epitope immunogenicity revealed through a consortium approach improve neoantigen prediction. *Cell*, *183*(3), 818-834.e13. https://doi.org/10.1016/j.cell.2020.09.015

Zyrin, V., Mozheiko, E., Valiev, I., Lazarev, A., Gevorkyan, T., Murashko, M., & Okonechnikov, K. (2026). Evaluation of computational neoantigen prioritization strategies for personalized cancer vaccines. *Vaccines*, *14*(10), 857. https://doi.org/10.3390/vaccines14100857
