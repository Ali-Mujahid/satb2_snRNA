# SATB2 beyond pyramidal neurons across mammalian brains

## Abstract

Cortical projection neurons and hippocampal CA1 pyramidal cells express SATB2. We asked which other brain populations reproducibly contain SATB2 RNA and whether chromatin measurements clarify its origin. We reanalysed processed atlases spanning 18 mammalian taxon labels and examined the hypothalamus in greater detail. Two mouse hypothalamic clusters exceeded their transmitter class references in all 40 control mice. After excluding profiles with detectable dopamine markers or Dlx1, the median difference remained 48.6 percentage points in a glutamatergic cluster and fell to 7.6 points in an inhibitory cluster. Matching glutamatergic subtypes reduced the apparent Nr5a1 association from 31.9 to 2.8 points. Human and rhesus data supported additional neuronal expression but provided limited evidence for a shared within-subtype association. Three mouse hypothalamic contact maps placed Satb2 in similar domains, with four candidate partner bins averaging 0.96–1.13 times the expected contact signal. Their resolution could not distinguish a repeat-containing candidate regulatory interval from an adjacent interval. Across four species in motor cortex, median correlation of RNA detection fell from 0.81 across 20 classes to 0.20 across ten interneuron and glial classes. In 152 human prefrontal donors, SATB2-positive astrocytes showed 4.43 percentage points greater adjusted promoter accessibility. In 5XFAD mice, removing a disease-enriched microglial state reduced the genotype contrast from 3.27 to 0.18 points. These results identify extracortical neuronal populations and show how cell composition affects comparisons across regions, species and disease states.

Keywords include SATB2, hypothalamus, neuronal identity, astrocytes, single-nucleus RNA sequencing, chromatin accessibility, chromosome conformation and transposable elements.

## Introduction

SATB2 regulates callosal projection neuron identity and contributes to hippocampal circuit development and memory [1, 2, 3]. These functions explain why SATB2 is often used to identify cortical projection neurons. They do not establish where else a detectable transcript originates. Adult mouse immunohistochemistry localised Satb2 outside cortex and CA1, including hypothalamus and brainstem [4]. Parabrachial Satb2 neurons participate in taste processing [5, 6]. Genetic work also links Satb2 to the development of arcuate dopaminergic neurons [7]. The outstanding question is whether enrichment in particular transmitter-defined populations recurs across individual animals.

Single-cell data change the scale of that question. A transcript assigned to a glial nucleus could arise from local transcription, co-isolated neuronal material or ambient RNA [8]. Repeated observations from one preparation share many sources of variation [9]. A rare cell state can also dominate a group comparison if its abundance changes in disease. We distinguished the fraction of profiles with a detectable transcript from the distribution of values among positive profiles, and compared the same populations within donors wherever possible.

Comparative atlases provide a second test. Prefrontal cortex and motor cortex studies resolve related cell classes across species [10, 11]. A high correlation across all classes could arise largely from the separation of excitatory neurons from other populations. Restricting the comparison to interneurons and glia tests how much agreement remains within that narrower range. An association that survives restriction still requires scrutiny of dissection, developmental stage, marker compatibility and donor representation.

Chromatin measurements can help localise a signal if their resolution is respected. RNA and promoter accessibility in the same nucleus bear directly on the transcriptional state of that nucleus. A contact map aggregated over a class places the locus in a broader genomic setting. SATB2 can itself influence neuronal genome organisation [12]. Its occupancy at a distant site, however, cannot identify the cell that produced an RNA molecule. We asked whether contacts at the SATB2 locus overlap accessible regulatory sequences and which transposable element (TE) bases, if any, coincide with those sequences [13, 14]. We distinguished this question from the genome-wide distribution of SATB2 binding sites.

The hypothalamus provides an anatomical test of this distinction. In developing mice, Satb2 loss impairs arcuate dopaminergic differentiation, and targeted assays implicate regulatory sequences at Dlx1 [7]. This result leaves open whether Satb2 also marks a separate glutamatergic population. We therefore compared transmitter classes within hypothalamic regions and asked how much an association with Nr5a1 depends on the mixture of neuronal subtypes. We analysed chromatin at both the gene encoding SATB2 and the target locus Dlx1, keeping evidence of occupancy separate from the spatial organisation of each locus.

## Results

### Regional variation within the reference populations

We analysed nine focused human and mouse views comprising 4,783,309 human and 3,270,762 mouse input profiles. An overlapping comparative collection comprised 39 views covering 18 taxon labels, of which 17 supported detection fractions. The totals describe input rows. Shared donors, subsets and repeated releases preclude a single independent sample count.

Among 48 paired human donors [15], median detection in excitatory nuclei was 88.61% in prefrontal cortex (PFC) and 38.17% in hippocampus. The median paired difference was −47.74 percentage points (pp, 95% bootstrap interval −57.99 to −38.17, q = 3.55 × 10⁻¹⁴). Anterior thalamus had the lowest paired regional median, 0.86% in 45 donors. Within hippocampus, CA1 pyramidal cells had 56.07% median detection compared with 1.95% in dentate granule cells (31 pairs, q = 2.79 × 10⁻⁹). The combined CA2/CA3 pyramidal group also had lower detection than CA1 (23 pairs). Thus a pyramidal annotation alone gave limited information about abundance (Fig. S1A–C).

In mouse cortex [16], layer 2/3 intratelencephalic (IT) neurons had median detection of 92.85% compared with 7.18% in Pvalb-labelled cells from the same 47 source units (q = 2.23 × 10⁻¹⁴). Mouse CA1–prosubiculum exceeded dentate gyrus in all five eligible pairs (65.04% versus 3.00%). The smallest attainable two-sided sign-test P with five pairs is 0.0625 (Fig. S1D,E).

### Two mouse hypothalamic groups retain enrichment within transmitter lineages

In the AD-BXD hypothalamic atlas [17], eight of 55 eligible cluster contrasts showed higher detection than the remainder of their respective source groups in non-transgenic mice at q < 0.05. Cluster 23-2, labelled by Slc17a6 and Fam237a, had 56.37% median detection compared with 6.62% among other Slc17a6-labelled groups. Cluster 59, labelled by Slc32a1 and Grp, had 34.69% compared with 1.81% in the remaining Slc32a1 groups. The median paired differences were +48.66 pp (95% interval 45.48 to 52.94) and +32.06 pp (30.95 to 34.03). Every one of 40 mice showed both directions (each P = 1.82 × 10⁻¹², q = 4.35 × 10⁻¹²). Both remained positive in ten strain-level summaries (each q = 0.00195, Fig. 1A,C,D).

Of 3,366 Satb2-positive cluster 59 profiles, 79.4% contained Gad2, 73.9% contained Gad1 and 99.9% contained Snap25. Th and Slc6a3 occurred in 31.5% and 20.6%. This heterogeneity makes the arcuate lineage described previously [7] relevant, although the data cannot map the cluster to that nucleus. Requiring compatible transmitter markers retained paired differences of +51.75 and +32.68 pp in clusters 23-2 and 59, respectively (both q = 4.11 × 10⁻¹²). An additional post hoc screen excluding P2ry12, Mbp or Aqp4 detection retained positive differences in 22 of 22 and 39 of 39 eligible mice. The first screen lost nearly half its animals under this restriction. In HypoMap [18], 411 of 839 and 181 of 887 inhibitory-marker-compatible profiles in two Satb2-named groups had detectable RNA. The marker contributed to their names, which limits independent replication.

### Dopamine-associated markers distinguish two hypothalamic signals

Among profiles passing the transmitter screens, excluding detection of Th, Slc6a3, Ddc, Slc18a2 or Dlx1 reduced the median enrichment of cluster 59 from 32.68 to 7.63 pp (95% interval 6.13 to 9.18, 39 eligible mice). The corresponding difference in 23-2 remained 48.60 pp (45.48 to 53.74, 38 mice). Both differences were positive in every eligible control and across all ten strain medians (Fig. 5A,B and Supplementary Fig. S8). A negative marker screen cannot exclude sparse transcripts.

The regional pattern differed between transmitter classes in mouse HypoMap [18]. Of 823 profiles with Snap25, Th and Slc6a3, all 355 Satb2 detections occurred among 681 arcuate profiles. Of these 355, 301 also contained Dlx1. In contrast, glutamatergic profiles contained Satb2 in 15 of 3,238 arcuate profiles (0.46%) and 1,820 of 16,263 ventromedial profiles (11.19%, Fig. 5C). These anatomical labels come from a different resource and cannot locate cluster 23-2 precisely.

### The Nr5a1 association depends on glutamatergic subtype composition

Satb2 was detected in 2,896 of 7,824 Nr5a1-positive and 7,258 of 128,547 Nr5a1-undetected glutamatergic profiles in AD-BXD controls [17]. The within-animal median difference was 31.88 pp (30.06 to 34.29, 40 of 40 positive, q = 4.55 × 10⁻¹²). Weighting the comparison cells to match the source cluster distribution reduced the difference to 2.76 pp (0.96 to 3.71, 30 of 40 positive, q = 0.0022). Nine of ten genetic backgrounds retained a positive median (2.17 pp, q = 0.0215). Excluding the five dopamine-associated markers before matching gave a difference of 2.50 pp. Only 3.3% of Satb2-positive profiles in 23-2 had detectable Nr5a1. The cluster and marker screens therefore identify partly different populations (Fig. 5D–F and Supplementary Fig. S11).

The direction of the pooled comparison recurred in mouse HypoMap, human HYPOMAP [49] and rhesus hypothalamus [50]. Within the mouse ventromedial hypothalamus (VMH), detection was similar with and without Nr5a1 (11.54% and 11.12%). In rhesus, a pooled difference of 10.91 pp fell to 4.32 pp within VMH classes and to −0.27 pp after matching their subclass composition. In humans, 21 of 60 NR5A1-positive glutamatergic profiles contained SATB2, compared with 291 of 5,431 without detectable NR5A1. Only two donors met the marker comparison threshold. These contrasts do not establish conservation within homologous subtypes.

### Human and rhesus neuronal signals remain at higher count thresholds

Among 311,964 primary HYPOMAP nuclei from eight donors [49], 290 of 465 in the predicted periventricular group C3-41 contained SATB2. Among 252 meeting the inhibitory marker screen, 191 were positive, 162 had at least two inferred molecules and 90 had at least five. Only 50 of the 191 also showed TH. Standardising the inhibitory reference to RNA depth left a median difference of 73.0 pp in three eligible donors. Predicted preoptic C3-80 and VMH C3-120 had 84 of 162 and 134 of 580 detections, respectively. We treated SATB2-named C3-79 as a descriptive reference (Supplementary Fig. S9).

After excluding source-flagged doublets, 457 of 978 rhesus LEPR-class and 352 of 788 ESR1_2-class nuclei contained SATB2. At least two counts were present in 336 and 259, respectively. Both aliquots came from one animal. In the pig hypothalamus [51], only 27 of 17,903 profiles contained at least two counts. Sparse marker detection limits this comparison (Supplementary Fig. S10).

### Multiple SATB2 molecules in human pontine neurons

In the human parabrachial dissection [19], 290 of 1,117 nuclei in cluster 374 and 136 of 465 in cluster 381 had detectable SATB2. Among 783 cluster 374 profiles passing the glutamatergic screen, 225 had at least one unique molecular identifier (UMI) and 208 had at least two. Among 425 inhibitory-marker-compatible cluster 381 profiles, 125 and 109 met these thresholds. Two donors contributed 181 and 27 multi-UMI nuclei in cluster 374, and 94 and 15 in cluster 381 (Fig. 1B,E,F). The second donor supports recurrence. The strong imbalance and small donor count prevent estimates of population prevalence or exact correspondence with the mouse neurons described by anatomical studies [5, 6].

### Cortical enrichment is more consistent than the ordering of other classes

In primate dorsolateral PFC [10], all 16 donors had higher detection in excitatory than inhibitory profiles. The median paired difference was 86.55 pp (range 79.39 to 90.47, q = 3.05 × 10⁻⁵). The four donors in each species yield a minimum two-sided exact P of 0.125 (Figs. 2A,B and S1F). In 157,424 motor cortex (M1) nuclei [11], layer 2/3 IT detection ranged from 83.6% to 91.8% across human, rhesus macaque, common marmoset and mouse. PVALB detection ranged from 2.8% to 17.7% (Fig. 2C).

Across six species pairs, median Spearman correlation for detection was 0.806 across 20 shared classes and 0.200 within ten interneuron and glial classes. At an expected depth of 500 counts the corresponding medians were 0.838 and 0.291 (Fig. 2D,E). Restriction changes both the dynamic range and the number of ranks. To compare modalities on common labels, we further required coverage of all four measurements. Thirteen classes qualified, including nine interneuron and glial classes. Within those nine, median correlations were 0.742 for promoter signal in the assay for transposase-accessible chromatin (ATAC), 0.158 for RNA detection, 0.175 after thinning and 0.158 for promoter contact observed/expected (O/E). The species pairs share species and provide descriptive comparisons.

Marker selection exposed substantial source dependence. Rhesus SST detection fell from 34.3% to 161/1,051 (15.3%) after requiring GAD1 and SNAP25 without detected SLC17A7 or SLC17A6. A single source accounted for 146 positives. Marmoset SNCG retained 24/131 (18.3%), including 18 profiles with at least two counts. Among developing medial ganglionic eminence (MGE) CRABP1/MAF profiles [20], the same screen retained 103/412 in ferret and 4/727 in mouse. Collection stages and anatomical coverage differ (Fig. S2A–D).

Among 626,863 striatal profiles [21], 18,377 had detectable SATB2. Astrocyte detection ranged from 0/5,759 in mouse to 7.91% in human. Marker restriction retained 0/3,042 in mouse and 9.87% in human. In a separate cortical multiome dataset of 43,925 nuclei [22], joint detection of RNA and promoter accessibility ranged from 17.11% to 39.78% in excitatory populations. In horse inhibitory profiles, RNA detection fell from 42.72% to 19/326 after marker screening. Two of these 326 had RNA and an accessible promoter, and only one also had two or more RNA counts. The large change raises concern about mixed profiles (Fig. S2E,F). Preparation also mattered in sheep, where two preparations from the same animal gave 31.86% and 0.33% detection. Mouse lemur cortex and brainstem contained 165/3,646 and 46/2,298 positives [23].

### A prefrontal astrocyte signal persists across promoter definitions

PsychAD [24] provided 1,420,957 matched human nuclei from 247 donors across PFC, superior temporal gyrus (STG) and parahippocampal gyrus (PHG). Of 38,313 PFC astrocyte profiles, 28,975 contained AQP4 or ALDH1L1 without four neuronal exclusion markers. Within this subset, 5,275 (18.2%) contained SATB2 RNA. At least one of eight promoter peaks was accessible in 2,291/5,275 RNA-positive nuclei (43.4%) and 8,708/23,700 RNA-zero nuclei (36.7%). A peak with at least 50% TE coverage was accessible in 228 RNA-positive profiles (Fig. 3A–C).

After adjustment for depth and transcription start site (TSS) enrichment, the median within-donor promoter difference was +4.43 pp. The coefficient was positive in 106 of 152 donors (P = 1.26 × 10⁻⁶, q = 5.78 × 10⁻⁵ across 184 comparisons). Estimates in STG (+2.97 pp, q = 0.271) and PHG (+1.88 pp, q = 0.153) did not pass correction. PFC microglia and oligodendrocytes showed smaller differences of +0.45 and +0.58 pp, respectively (Fig. 3D,E). Before marker selection, 162 PFC donors contributed an adjusted median difference of +3.70 pp at the promoter (q = 0.0000777) and +0.32 pp at neighbouring non-genic peaks (q = 0.740). The original 30-test marker analysis gave q = 0.0000377 for the same +4.43 pp estimate. These analyses reuse donors.

A post hoc analysis changed the promoter window while preserving the original donor models. The six peaks overlapping ±1 kb of any annotated start retained +4.35 pp (107/152 donors positive, q = 1.90 × 10⁻⁵ across 36 tests). The two peaks around the central start gave +1.49 pp (93/150 non-ties, q = 0.033). The two peaks confined to the broader definition gave +2.62 pp (q = 0.217). No individual PFC peak had a corrected positive association. The peak beginning at hg38 chr2 position 199,470,524 showed more negative than positive coefficients in PFC and STG, with small or zero medians and many ties. These results support a regional association without identifying a single activating peak.

The most frequently accessible PFC astrocyte promoter peak before marker selection covered chr2 199,459,146–199,459,646 (21.46%). It contained the maximum human M1 astrocyte ATAC bin in a 20 kb comparison. For layer 2/3 IT cells the corresponding PFC peak and M1 maximum instead coincided at 199,471,379–199,471,879. This positional agreement persisted across ten bin-width and offset settings. These settings reuse the same track. Peak position alone does not establish transcription initiation.

For non-promoter peaks with any TE overlap the PFC association was +1.31 pp (q = 0.038). Requiring ≥50% TE coverage gave −0.75 pp (q = 0.117), while the TE-free set gave +5.08 pp. The median within-donor difference between the ≥50% and TE-free coefficients was −4.74 pp (q = 2.56 × 10⁻⁷ across three secondary tests). The sets contained eight and 39 peaks, so their detection opportunities differed. No age or pathology comparison for local TE-overlapping accessibility passed correction across 111 tests (minimum q = 0.511, Fig. 3F,G).

Across PsychAD regions, none of 333 age or pathology comparisons of RNA, promoter accessibility or joint detection passed correction. In a separate mouse lateral ventricular choroid plexus study [25], 308 of 37,992 matched nuclei showed both measurements. In epithelial cells the P60 minus P11 difference in joint detection was −0.42 pp across three pools per age (P = 0.10, q = 0.60). The small number of pools leaves the age effect uncertain.

### Developmental and disease associations depend on the comparison

In developing human cortex [26], the estimated adult difference from the second trimester was +1.27 pp in excitatory neurons (95% interval −4.03 to 6.56, q = 0.630) after adjustment for sex and source series. Inhibitory neurons, astrocytes, microglia, oligodendrocyte precursors and vascular cells had lower detection in adults (−28.80 to −42.83 pp, all q < 0.0001). A coordinated change across lineages could reflect shifts in background or tissue composition. The accompanying developmental ATAC measurements came from separate profiles. In mouse visual cortex [27], seven of 17 classes differed between postnatal days 0–6 and 21–28. Layer 5 near-projecting neurons increased from 34.98% to 89.98% (+55.00 pp, exact P = 0.00117, q = 0.00396). Requiring two UMIs retained +54.10 pp. No comparison across six and 14 months met correction in 84 control hypothalamic tests (Fig. S3A–D).

In the independent developing-brain comparison [28], detection among SNAP25-positive rhombic-lip granule-lineage profiles was 485/5,624 in human, 477/3,175 in rhesus and 24/777 in mouse. Marker-selected microglial profiles differed more sharply, with 931/5,783 positives in rhesus, 33/6,370 in human and 7/2,488 in mouse. In a separate rhesus lifespan series [29], three of 72 age associations survived correction. Cerebellar detection decreased (ρ = −0.71), whereas mediodorsal thalamic ependymal and entorhinal oligodendroglial detection increased (ρ = 0.51 and 0.43). At a two-count threshold the correlations weakened to −0.29, 0.36 and 0.08 (Fig. S3E,F).

In 37 strain-, sex- and age-matched mouse pairs, the 5XFAD microglial difference was +3.27 pp (95% interval 2.26 to 3.81). Microglia-4 (MG4) accounted for 3,182 profiles in 5XFAD animals and eight in controls. Excluding MG4 reduced the contrast to +0.18 pp (−0.26 to 1.23, q = 0.682). After marker selection the corresponding estimates were +1.52 pp with MG4 and +0.02 pp without it (q = 0.00151 and 1.00). Pooled detection within 5XFAD was 16.18% in MG4 and 3.85% in other microglia. Among positive profiles the respective median source values were 5.82 and 5.76. Similar conditional medians do not establish equivalence. There were too few control MG4 nuclei for a within-state comparison (Fig. S4A–C).

In the Seattle Alzheimer’s Disease Brain Cell Atlas (SEA-AD) [30], one of 47 pathology contrasts met the initial family criterion. Middle temporal layer 5/6 near-projecting neurons differed by −8.00 pp for high versus no or low Alzheimer’s disease neuropathological change (ADNC, 39 versus 21 donors, q = 0.0285). Including median UMI depth reduced the estimate to −0.44 pp (q = 0.938). We found no corrected positive glial association. In marmosets [31], 12 of 14 listed tissue-by-class contrasts had adequate experimental autoimmune encephalomyelitis (EAE) and control groups. None passed correction (minimum q = 0.536). Neither did 37 cocaine-index comparisons in rat amygdala [32] (minimum q = 0.978, Fig. S4D–F).

### Development and genotype in hypothalamic populations

Among 140,880 developmental profiles with a hypothalamic region label [28], the arcuate glutamatergic subset contained 89 of 1,651 mouse, 14 of 378 macaque and 16 of 1,008 human detections. The E12 mouse sample alone contributed 68 detections and 1,039 profiles. Uneven coverage limits estimates of developmental onset (Supplementary Fig. S12). In AD-BXD mice, the 5XFAD differences in clusters 23-2 and 59 were +1.08 and +1.36 pp (36 and 37 matched pairs, both q = 0.996). Differences at 14 versus 6 months in controls were +0.26 and +2.53 pp (20 pairs each, q = 1.00). The estimates leave small effects unresolved (Supplementary Fig. S13).

In a human stem cell model [52], median SATB2 RNA declined from 2.79 to 2.40 to 1.58 transcripts per million across embryonic stem cells, hypothalamic progenitors and neurons. Promoter accessibility relative to the local mean fell from 12.48 to 11.23 to 5.65. DLX1 RNA rose from 0.052 to 16.39 and then fell to 7.83 transcripts per million. Its promoter was already accessible at the first stage (Supplementary Fig. S14). In human hypothalamic tissue [53], positive SATB2 RNA contrasts in two astrocyte subclasses and an accessible promoter interval in a broader astrocyte group were reported separately. These summaries cannot establish joint detection in the same nuclei.

### Local repeat composition depends on the interval and the comparison sequence

In 12 reference assemblies [33], the SATB2 gene span contained 12.18% to 32.02% TE bases. All 12 selected central starts had no annotated TE within 1 kb. Four of 43 windows around distinct starts overlapped repeats, including AluSc, AluSx1 and MIR in calJac3, X17_LINE in calJac4, L1ME4a and MIR in equCab3, and MIR in panTro5. Different marmoset assemblies contributed two of these four windows. Of 31 promoter-overlapping sorted ATAC peak calls, none touched a TE, compared with 65 of 164 other local peaks (Fig. S5A,B).

Across 600 kb M1 windows, mean ATAC signal was lower over TE bases in all 80 class tracks. The same direction held in 75/80 RNA coverage tracks. The median ratio of LINE-1 (L1) to non-TE ATAC signal was 0.317 in human, 0.302 in rhesus, 0.376 in marmoset and 0.328 in mouse. Weighting non-TE positions within 25 kb bins by L1 coverage raised these medians to 0.599, 0.705, 0.808 and 0.642, respectively. The ratio remained below one in 79 of 80 tracks. For human AluSz (22 fragments, 6,353 bp) and mouse B1_Mus1 (12 fragments, 1,655 bp), ratios moved from 0.790 and 0.729 to 1.044 and 1.043. Genomic location thus accounts for part of the unadjusted contrast (Fig. S5C,D and accompanying TE tables).

Genome-wide, 17,166 of 47,548 human and 11,163 of 24,714 mouse SATB2 binding calls overlapped at least one TE base [12, 13, 34]. Requiring half the binding interval reduced the counts to 6,545 and 1,096. Among 725 human and mouse accessibility intervals at the locus [35, 36, 37, 38, 39], none shared a base with both an annotated TE and a SATB2 binding call. The mouse forebrain fraction with accessible local TE peaks rose from 21/1,213 at embryonic day 11.5 to 75/1,055 at day 16.5 amid changing cellular composition (Fig. S5E,F).

### A common local edge occurs in different compartments

We analysed 78 pooled M1 methyl-3C maps [11]. At the selected start, layer 2/3 IT neurons had consensus A calls in all four species. Astrocytes had B calls in all four despite measurable promoter accessibility. Oligodendrocytes had A calls in three species and an unresolved rhesus call. Of 24 inhibitory maps, 20 were B and four unresolved. In human M1, mean promoter ATAC signal and promoter O/E were 31.23 and 0.92 in layer 2/3 IT, compared with 13.66 and 0.71 in astrocytes. Even frequent RNA detection can coexist with a contact ratio below one (Figs. 4 and S6).

Sixty-two maps passed local coverage criteria and resolved a pair of flanking insulation minima. In human layer 2/3 IT neurons the interval was 198.650–199.475 Mb on hg38 chromosome 2. In astrocytes it was 198.325–199.475 Mb. The shared edge was 9,893 bp from the selected start. A separate human PFC catalogue placed the start inside a 40 kb-resolution topologically associating domain (TAD) spanning 198.400–199.960 Mb [40]. These boundaries depend on assay and resolution.

A post hoc inspection of the other species showed that layer 2/3 IT and astrocytes also shared the nearest stable edge within each native grid. Genomic offsets were +18,335 bp in rhesus, +22,996 bp in marmoset and −3,649 bp in mouse. Across classes, 40 of 62 qualifying maps had an edge within one 25 kb bin of the start. The median contrast between edge TE coverage and circularly shifted controls was −2.79 pp, with no corrected association (minimum q = 0.886). Chromosome-wide median rank correlations between 250 kb PC1 and repeat coverage ranged from −0.05 in human to −0.62 in mouse. We cannot separate chromosome identity from species in this comparison.

### Resolving contacts to enhancer and repeat bases

Among 68 local conventional Hi-C loop records [40, 41, 42, 43, 44], 12 touched a promoter window. Two occurred in rhesus fetal cortical plate and none in germinal zone. Two occurred in human Wernicke NeuN-positive tissue and none in its NeuN-negative fraction. Four occurred in each of sham and six-hour ischaemic mouse cortex. The mouse cerebellar lists contained two local wild-type and one knockout record, with no promoter hit. These are counts in deposited call sets, without a test of differential looping. Eleven of 12 opposite anchors overlapped a TE. Their broad spans increase the chance of overlap.

We aligned independent loop coordinates to human and mouse M1 maps. Five human and 33 mouse distinct bin pairs qualified. Aggregate centre O/E in projection, inhibitory and glial classes was 7.32, 5.08 and 4.54 in human and 4.39, 4.37 and 3.02 in mouse. The enrichment localises to the selected coordinates, although the sets contain loops near the gene as well as direct promoter contacts (Fig. S7A–F).

In human cortical proximity ligation-assisted chromatin immunoprecipitation (PLAC-seq) [14], 13 of 29 NeuN-associated contacts met the promoter–enhancer criteria. They implicated eight distal bins, six containing enhancer sequence that intersected a TE. One of five OLIG2 contacts and none of three PU.1 contacts qualified. The OLIG2 contact reached hg19 chr2 200,465,000–200,470,000 (15 observed, 3.79 expected, source false discovery rate 0.000161). The bin contained 475 repeat bases across AluY, L2b, AluJb and MIRb. Only 98 bp of AluJb overlapped the 2,073 bp enhancer. The ATAC peak began 531 bp beyond the AluJb fragment. No qualifying contact shared a base among enhancer, ATAC and TE within the same fraction (Fig. S7G,H).

In promoter-capture Hi-C [45], one cortical-neuron and one dentate-like partner passed the proximity criterion. The latter point fell in L1PA8. No qualifying point was present in the motor-neuron or fetal astrocyte lists. Capture points represent larger fragments, which prevents assigning a contact to a specific repeat base.

### Targeted binding and hypothalamic chromosome contacts resolve different scales

The three published embryonic Satb2 ChIP amplicons at Dlx1 [7] mapped to mouse chromosome 2 and intersected no annotated TE bases. In adult cluster 59, Satb2 detection was 68.69 pp higher in Th-positive than Th-undetected profiles and 19.46 pp higher with detectable Dlx1. The latter difference persisted among profiles lacking detectable Th and Slc6a3 (+14.86 pp, 37 of 40 positive, q = 2.43 × 10⁻⁸). Adult ATAC, histone and CTCF peaks and a treated UTX CUT&Tag track [54, 55, 56, 57] provide separate measurements of the locus (Fig. 6A,B and Supplementary Fig. S15).

Three pooled hypothalamic GABA classes in processed mouse methyl-3C maps [58] shared a left insulation minimum at 55.9 Mb on chromosome 1. The right minimum occurred at 57.3 or 57.4 Mb. All three Satb2 start bins were B-like at both compartment resolutions. In the pooled anterior hypothalamic group, Dlx1 occupied an A-like segment on chromosome 2 between minima at 71.2 and 72.0 Mb (Fig. 6C,D and Supplementary Fig. S17). These adult classes do not isolate arcuate dopamine neurons or cluster 23-2.

TEs covered 13.0%, 18.9% and 25.2% of the Satb2 or SATB2 gene span in mouse, human and cattle, respectively. The three species had no TE bases in the tested start windows. A pooled bovine hypothalamus ATAC peak [59] intersected two such windows. Of 60 whole-brain mouse co-accessibility predictions [60], 18 intersected a TE. Moving the interval set together by up to 25 kb gave a median of 30 overlaps (central 95% range 22 to 37, empirical lower-tail P = 0.0051). This local comparison does not account for mappability or the genomic distribution of accessible peaks.

A predicted partner approximately 246 kb from the Satb2 start included a 259 bp MLT1I fragment of the ERVL-MaLR family. One arcuate ATAC call intersected its last 70 bases. A second began 34 bases beyond it. H3K27ac peaks intersected the full predicted interval in three of 41 libraries and the repeat itself in two. Neither the repeat-containing interval nor its adjacent partner passed correction for 60 treatment comparisons (both q = 0.338). Both fall in one 100 kb bin with contacts of 1.07, 1.46 and 1.21 times expected in the three GABA maps. The focal screen did not identify this bin in any of them (Fig. 6E,F and Supplementary Fig. S16).

### Domain structure and focal enrichment in the hypothalamus

We used GENOVA [61] to ask whether the pooled mouse maps could recover shared structure on chromosome 1 (Supplementary Fig. S17 and companion analysis G1). We fixed domain and focal coordinates in a layer 5 cortical reference before measuring hypothalamic signals. The 83 aggregate domains showed greater contact signal inside their boundaries. Across 152 candidate domains, the mean ratio of within-domain to between-domain contact weight at matched distances was 2.20 in AHN, 2.15 in SCH and 2.19 in PVR. At 100 focal pairs selected in cortex, central signals were 3.33, 3.10 and 3.19 times the surrounding signal. These pairs were selected for high contact intensity and have no independent loop validation.

Twenty of the 60 co-accessibility predictions mapped to four distinct partner bins at least 200 kb from the Satb2 start bin. The aggregate centre averaged 1.130, 1.135 and 0.957 times the distance-specific expectation in AHN, SCH and PVR, respectively. Omitting one bin at a time gave a combined range of 0.87–1.25. The small number of partners, shared start bin and 100 kb resolution limit the inference possible at this locus.

The pooled matrices we audited lacked interchromosomal pixels. We therefore analysed the published contact totals for 11,180 hypothalamic nuclei [58] separately (companion analysis G2). Of 3.300 billion long-range cis and trans contacts, 37.25% joined different chromosomes. The median nuclear trans fraction was 37.15% (interquartile range 34.55–40.08%). The median varied from 34.96% to 40.39% across four sample labels. These measurements describe the genome-wide distribution of contacts. They cannot identify interactions between Satb2 on chromosome 1 and Dlx1 on chromosome 2.

## Discussion

The most reproducible feature of SATB2 across these datasets is its enrichment in cortical excitatory classes. It provides a useful prior for interpreting an unfamiliar brain sample. It cannot serve as an exclusive label for pyramidal cells. Independent anatomical and functional work already established Satb2 expression in mouse parabrachial neurons and a role in hypothalamic development [4, 5, 6, 7]. The additional evidence here is the repeated within-animal enrichment of two hypothalamic populations with different transmitter signatures. Human pontine RNA is consistent with a broader neuronal distribution, although two informative donors and a dissected region cannot establish homology.

The hypothalamus illustrates how a regional association can appear to be a cell-intrinsic relationship. Across the tissue, Nr5a1-positive glutamatergic profiles often contained Satb2. The much smaller differences within mouse clusters and the near-zero matched rhesus estimate favour a contribution from the distribution of subtypes. Matching on transcriptional identity could also remove a biologically meaningful component of differentiation. The strongest extension of the arcuate model is therefore a candidate glutamatergic population in the VMH. Demonstrating a developmental requirement there would require independent localisation and a population-specific functional test.

Binding of SATB2 protein at Dlx1 does not require the two genes to make physical contact. The two cis maps describe separate chromosomes. Likewise, a B-like compartment in an adult pooled class cannot exclude expression in a minority of cells. At the distal MLT1I candidate the adjacent non-repeat interval shares an ATAC peak and has broader histone support. A specific regulatory contribution from the repeat remains unresolved.

The cortical reference provides a check on the ability of these maps to recover shared chromosome structure. It favours features common to cortex and hypothalamus and could miss hypothalamus-specific domains. The modest aggregate signal at Satb2 neither establishes a promoter loop nor excludes an interaction restricted to rarer cells. SATB2 protein can act at Dlx1 without physical proximity between the two genes.

The fall in RNA rank agreement after removing projection classes deserves particular attention. A comparison spanning abundant and rare transcripts rewards separation of broad cell classes. Within a smaller expression range, donor composition and background can change ranks substantially. The higher rank agreement of promoter accessibility in nine shared interneuron and glial classes suggests that a broadly permissive regulatory landscape can persist even when RNA detection varies. Range restriction, incomplete taxonomic correspondence and assay depth also explain part of the divergence. The present analysis cannot reconstruct an ancestral state or establish equal expression across mammals.

Human PFC astrocytes provide the strongest glial lead because the association occurs within marker-selected nuclei and recurs across donors. The narrower-window analysis shows that the result survives removal of two outer peaks. The absence of a positive single-peak result limits finer localisation. The high frequency of an accessible peak near one alternative start in two cortical regions suggests a site for further investigation, without showing which transcript initiates there. A shared ambient RNA burden, co-isolation or unmeasured cell quality could still couple RNA and ATAC detection. Direct identification of nascent SATB2 RNA in astrocyte nuclei, together with independent protein localisation, would provide stronger evidence.

Disease and developmental contrasts are especially sensitive to the denominator. The 5XFAD shift is explained in large part by the presence of MG4. Its positive-profile distribution overlaps that of other microglia. Engulfed neuronal material, background, doublets and state-specific transcription remain plausible. Exclusion of MG4 changes the population being compared and cannot determine the mechanism within that state. Likewise, the loss of the temporal cortical pathology association after depth adjustment is a sensitivity result. Depth may reflect biological as well as technical change. The developmental granule-lineage observations merit anatomical localisation at matched stages before they can support a conserved developmental programme.

Our working model separates chromosomal context, promoter accessibility and transcript detection. A local boundary can recur near the same gene in cells with different compartment calls. A promoter can remain accessible in a broad B compartment, and a class in A can show little RNA. Close agreement between two 25 kb edges is limited by the shared grid, cellular averaging and the dependence of neighbouring bins. The class maps lack the donor structure needed for an inferential test of conserved folding. PFC astrocyte RNA and M1 contacts come from different samples.

The TE analysis illustrates why genomic resolution changes interpretation. Broad contact anchors frequently include repeats. The OLIG2 example reduces a 5 kb partner to 98 bp shared with an enhancer, then to zero bases shared with its accessible peak. Similarly, matching nearby sequence largely removes the apparent AluSz and B1_Mus1 accessibility deficits. The persistent L1 contrast motivates testing repeat age, sequence composition and mappability. Neither a low coverage ratio nor a positional intersection demonstrates repeat-mediated repression. No assay in this analysis quantifies autonomous TE transcription.

The study is exploratory. The public releases differ in collection method, age, sex balance, pathology, anatomy and available markers. We selected some examples after examining the data. A strict marker screen can discard genuine profiles, and a negative RNA measurement can reflect low capture efficiency. These limits favour a graded conclusion. The hypothalamic enrichments are reproducible neuronal signals. Human pontine clusters and prefrontal astrocytes are priorities for localisation. A generalised glial induction in disease or a conserved TE-dependent mechanism remains unsupported.

## Methods

### Processed data and study selection

This exploratory secondary analysis used processed single-cell or single-nucleus RNA measurements, annotations and existing embeddings. We did not process sequencing reads. The parent catalogue covered 248 human and 41 mouse views with nonnegative values from CELLxGENE, the UCSC Cell Browser, Allen Brain Cell Atlas and additional public releases. Six signed views were excluded from detection analyses. Catalogue entries can describe overlapping regions, alternate releases or subsets of the same experiment. The inventory records source links, versions where available, retained row counts and the role of each view. It is a catalogue of retrieved material and has no claim to exhaustive coverage of every public sample.

We selected studies with region or subclass information, informative developmental or disease labels and usable source identifiers. Data from the UCSC Cell Browser supplied human regional [15] and developmental [26] comparisons. CELLxGENE supplied the mouse isocortical series [16], human parabrachial dissection [19], mouse hypothalamus [17], HypoMap [18] and two SEA-AD views [30]. The Allen Brain Cell Atlas supplied mouse visual development [27]. The two Seattle regions share donors and were modelled separately. HypoMap and the pontine dissection were descriptive. Selection was purposive and was informed by inspection of the data. Unannotated biopsies could not support a cell-specific comparison.

We screened public processed matrices, Cell Browser views, CELLxGENE datasets, GEO supplementary files and CATlas tracks. The source manifest records the accessible subset. We counted a taxon once across overlapping views, collapsed generic macaque labels conservatively into the macaque entry and kept pig-tailed macaque separate. Bonobo had signed scores only. We did not assign a cat feature without a verified orthologue in the supplied annotation. For detection, we excluded signed releases [46], bulk RNA, raw reads and unmatched genome assemblies. This is a targeted survey. No global census of mammalian datasets was available.

### RNA detection, classes and paired populations

We used SATB2 or Satb2 gene symbols or their Ensembl identifiers ENSG00000119042 and ENSMUSG00000038331. We retained the tissue and primary-data filters of the parent extraction where those flags were available. Additional CELLxGENE fields were aligned by original row position and checked against the existing donor vector. Multi-gene retrievals were checked against the retained target vector. The Allen expression and coordinate records were joined by barcode, library and alignment identifier. Source labels were preserved in the tables.

The primary outcome for each unit and population was 100 times the number of positive values divided by all retained profiles. The secondary outcome was the arithmetic mean of source values including zeros. Unverified integer-valued matrices were treated as source values. In the initial human and mouse screen we used explicit UMI thresholds only for the Allen visual series and the human pontine dissection. Nonnegative transformed values support a comparison of observed positivity within a study. They do not provide calibrated transcript abundance across studies. We applied no common rescaling across assays or species.

For the initial atlas screen we required at least 20 profiles per unit and population for inferential comparisons. Matched regional and cell-class tests required at least five pairs. Mouse hypothalamic analyses required at least eight pairs, apart from the ten-strain summaries. For tests of cluster enrichment, we pooled the other clusters of the same marker-defined class within each animal before applying the 20-profile threshold to that reference. A zero count of a microglial state was retained in the composition analysis whenever the denominator contained at least 20 microglia. Descriptive maps and marker counts retained small groups.

We used source assignments as evidence of cell identity. For the mouse hypothalamic comparisons, names containing Slc17a6 or Slc32a1 defined two groups. We omitted dual-labelled names from both and compared microglial clusters with other microglia. These operational groups do not encompass every excitatory or inhibitory neuron. The glutamatergic screen required Snap25 and Slc17a6 with no detected Gad1, Gad2 or Slc32a1. The inhibitory screen required Snap25 and either Gad1 or Gad2 with neither Slc17a6 nor Slc17a7 detected. We used corresponding upper-case human genes. The microglial screen required C1qa and Csf1r with no detected Snap25, Slc17a6, Slc17a7, Gad1 or Gad2. Screens were applied to both comparison groups. Absence of marker detection can reflect dropout.

The human regional reference was prefrontal excitatory nuclei. We separately compared hippocampal subgroups with CA1. The mouse CA1–prosubiculum label was retained as a combined population.

To assess possible admixture we repeated the mouse comparisons after also excluding profiles with P2ry12, Aqp4 or Mbp. For the comparative RNA screen we required GAD1 and SNAP25 without SLC17A6 or SLC17A7 for inhibitory groups and SLC17A7 and SNAP25 without GAD1 for projection groups. Glia required their corresponding marker (AQP4, P2RY12 or MBP) without any of the four neuronal markers. Developing neuronal groups required SNAP25. The screens used available features. We did not impute missing markers or apply the joint screen to rabbit.

### Development, pathology and age

In SEA-AD, the primary comparison included high versus no or low ADNC, excluding intermediate and designated reference donors. We fitted one linear model per region and subclass to donor percentages with indicator terms for pathology, sex, age-at-death band and postmortem interval band. Sensitivity models included log median UMIs per donor and subclass, then repeated the analysis among nuclei with no detected SLC17A7. The clinical comparison used dementia versus normal labels across non-reference donors including intermediate ADNC, with depth adjustment. We used HC3 heteroscedasticity-consistent covariance estimates [47], residual degrees of freedom and two-sided t tests. Models required at least five units per arm, six residual degrees of freedom, full rank, finite values, estimable variance and leverage below 0.99999.

In the AD-BXD hypothalamic study, 40 non-transgenic and 39 5XFAD animals spanned ten genetic backgrounds, both sexes and two ages [17]. We matched different animals by age, sex and strain for genotype comparisons and by sex and strain for age comparisons among controls. For selected contrasts, we collapsed differences to a median within each strain. Follow-up analyses compared broad cell types, microglial state shares, other marker transcripts and the influence of removing MG4. These analyses were motivated by the observed imbalance in MG4 representation.

For human cortical development, we excluded ganglionic eminence labels and the source OUT class. We used donor identifiers scoped to each component study. Adult versus second-trimester models included sex and the combination of component study and assay, retaining only combinations represented at both endpoints. We also screened stages using unadjusted Kruskal–Wallis tests when at least three stages contained three eligible units each. Mouse developmental analyses were restricted to the common VIS dissection. Postnatal days 0–6 and 21–28 were compared by enumerating every allocation of pooled midranks to groups of the observed sizes and counting absolute deviations at least as large as observed. The effect was the later median minus the earlier median. The P56 dissections differed and were omitted from these tests. For two exploratory contrasts, we subtracted the unit’s microglial detection percentage from its neuronal percentage before repeating the endpoint test. This calculation cannot remove cell-type-specific background.

For age analyses [29], we computed the percentage positive per animal and population, retaining at least 20 nuclei per animal and at least ten animals per test. Spearman tests used two-sided asymptotic P values. We repeated them after removing sex-specific means from the ranks and adjusting degrees of freedom. Secondary checks used at least two counts or excluded SLC17A7- or SLC17A6-positive profiles. Cross-sectional age associations do not measure longitudinal change. In developing brain [20, 28], native timepoint codes were retained. Sampling dates, developmental stage, brain region and contributing study were not independently balanced.

For EAE [31] and the rat exposure study [32], we calculated equal-weight differences between animal means within label and tissue. We enumerated group allocations for a two-sided absolute-difference test, retaining at least 20 profiles per animal and two animals per marmoset group or three per rat group. Within-animal marmoset lesion comparisons used paired sign flips. We applied Benjamini–Hochberg correction separately within each study and test family, including separate primary and sex-adjusted age screens. Small samples and uncontrolled differences in tissue composition limit interpretation. These comparative families are separate from the human and mouse analyses in the initial catalogue.

### Inference and comparison of motor cortex classes

In the initial human and mouse screen, paired comparisons used two-sided exact sign tests of equal probabilities of positive and negative differences. We removed differences within 10⁻¹⁰ of zero for the test and retained all pairs in median estimates. If all differences were tied, P was set to 1. We calculated 95% percentile bootstrap intervals for median differences from 5,000 resamples of entire pairs or, for unpaired contrasts, of units within each group. The initial atlas analysis used random seed 20261214. These intervals are descriptive and can be unstable for small samples. Sign tests address direction, and rank tests address distributions. Bootstrap intervals for medians need not agree with the corresponding exact tests.

We applied the Benjamini–Hochberg procedure [48] within each named question and outcome family. Both Seattle regions shared a correction family for each model specification. Mouse transmitter and microglial cluster comparisons were corrected together within genotype. The stage screen combined species. The threshold was q < 0.05. We also computed a single adjustment across 1,166 initial primary, secondary and exploratory tests as a sensitivity check. All tested contrasts, family labels and exclusions are provided in the accompanying tables. The broader correction can yield smaller adjusted values in families with few small P values because the rank distribution changes. Neither adjustment addresses selection before analysis or dependence among related source views.

In the prefrontal series [10], exact two-sided paired Wilcoxon tests compared excitatory and comparator percentages in donors with at least 20 profiles per class. We adjusted across three pooled tests and separately across 12 species-specific tests. For motor cortex [11], we aligned exact subclass labels after punctuation standardisation and mapping ODC to OGC. The mouse samples are pooled. We calculated the probability of at least one target molecule in a sample of 500 counts without replacement from each eligible nucleus by the hypergeometric distribution, then averaged probabilities. We calculated descriptive Spearman correlations between species across classes passing the threshold in all four species. We required at least 20 nuclei for RNA, 20 eligible nuclei for depth-standardised RNA or 20 observed contacts for the contact analysis.

We repeated the six pairwise correlations among interneurons and glia and on classes with all four measurements in all species. The latter restriction left 13 classes overall and nine interneuron or glial classes. We summarised these correlated coefficients by their median and did not calculate an independent-pairs P value.

### Paired RNA and chromatin measurements

For GSE303115 [22], each library matched one metadata suffix by barcode sequence. RNA depth agreed for every retained barcode. Broad classes were taken from predicted.id. We compared RNA alone with RNA plus any promoter feature, then required two or more counts and applied the comparative marker screen. Source peak definitions varied across libraries.

We analysed two further public multiome releases, PsychAD [24] and mouse lateral ventricular choroid plexus [25]. We required unique matching barcodes and concordance of the available donor or pool, age, region and class labels. In PsychAD all matched records also agreed on sex and source pathology category. The mouse samples were tissue pools. Three pools per age were available, with one adult identifier carrying a TTR designation. We used the released P11 and P60 labels. RNA detection required a positive source value. For the assay for transposase-accessible chromatin (ATAC), we required a positive value in any deposited feature intersecting a promoter. Eight intervals qualified in PsychAD and one in choroid plexus.

Within each human region and subclass, donors needed at least ten nuclei per RNA group. We fitted a linear probability model per donor for accessibility as a function of RNA detection, log-transformed total RNA counts and ATAC fragments after adding one, and transcription start site enrichment. We retained full-rank models and tested the direction of donor coefficients with two-sided exact sign tests, requiring ten donors. A separate model used local non-genic flanking features. We corrected 56 promoter and flank tests jointly, including unadjusted differences. We repeated adjusted promoter tests with lineage markers required, neuronal markers excluded, or both, correcting 30 tests together. Astrocytes required AQP4 or ALDH1L1, microglia P2RY12 or C1QA, oligodendrocytes MBP or PLP1 and precursors PDGFRA or CSPG4. The exclusion screen removed any detection of SNAP25, RBFOX3, SLC17A7 or GAD1.

We compared early and late source pathology groups separately with controls, and ages 89 years or older with ages below 70. Two-sided Mann–Whitney tests used donor percentages, at least 20 profiles per donor and ten donors per group. When both groups had the same constant value, we assigned P = 1. These 333 comparisons were unadjusted for covariates and shared a Benjamini–Hochberg correction. Mouse comparisons required 20 nuclei per pool and all six pools. We permuted the age assignments over all 20 allocations and corrected six two-sided tests of differences in means.

In the extended analysis, we used both glial screens and partitioned 64 non-promoter features into 25 with TE overlap and 39 with none. Eight of the 25 were at least half covered. We corrected 184 tests of promoter, regional and repeat subsets together. We tested the within-donor difference between the half-covered and TE-free estimates separately across three contrasts. The age and pathology screen for TE accessibility used the same donor criteria and rank tests with a separate adjustment over 111 comparisons.

For a post hoc sensitivity analysis we retained the astrocyte nuclei, donor inclusion criteria and covariates. We refitted the original model for the eight-peak union, six peaks intersecting symmetric 1 kb flanks of any start, two intersecting the central window, two confined to the extended definition and each of the eight peaks separately. Coefficients were expressed as percentage point differences. We excluded ties within 10⁻⁹ pp from sign tests and adjusted across 12 definitions in three regions. The original eight-peak coefficients agreed with the archived estimates to within 10⁻⁶ pp.

### Coordinates, ATAC and SATB2 occupancy

We intersected adult human and mouse candidate cis-regulatory elements [35, 36] with human brain SATB2 chromatin immunoprecipitation peaks [13], mouse E17.5 cortical peaks (GSM6063610), mouse cortical neuronal CUT&RUN intervals [12] and two mouse ReMap datasets [34]. We retained primary numbered and sex chromosomes. We counted each source peak separately. The human release included bulk tissue and neuronal fractions. No SATB2-labelled intervals were present in the released OLIG or NEG collections. They were treated as unavailable.

Developmental sources included the human cortical series [26], mouse forebrain single-nucleus ATAC [37], conservative ENCODE tissue peaks from forebrain, midbrain and hindbrain [38] and a broad juvenile mouse interval [39]. For human stage comparisons, we calculated separate RNA and ATAC medians across eligible source individuals in each lineage, requiring 20 profiles per unit. The mouse forebrain matrix supplied one promoter feature across eight stages. We treated age-specific tissue and cell catalogues as descriptive references.

For these screens and the original matched multiome analysis we used hg38 and mm10 separately, with zero-based half-open coordinates. Promoters comprised the union of curated UCSC RefSeq start sites with 2 kb upstream and 1 kb downstream. The locus included the outer transcript span plus 25 kb on each side. RepeatMasker classes included LINE, SINE, LTR, DNA and rolling-circle elements. We merged overlapping bases within each feature set and required a common base for three-way overlap. Sensitivity analyses required half the binding peak for two-way TE coverage or at least 50 shared bases for three-way overlap. These are descriptive counts without a matched genomic null. File identifiers, tissue labels, interval counts and marker screens are in the atlas source tables.

For comparative analyses we defined promoters as the merged union of ±1,000 bases around distinct RefSeq starts (2,001 bases per start). Coordinates are zero-based, end-exclusive. We selected the lower middle distinct start for a single contact anchor, retained all alternatives in the tables and used species-specific assemblies. Motor cortex tracks used hg38, rheMac10, calJac4 and mm10. We integrated signal over covered bases and divided by total window length, counting gaps in otherwise present tracks as zero signal. Coverage is reported separately. Prefrontal accessibility used hg38, panTro5, rheMac8 and calJac3 (GSE130871). Additional cortical peak analyses used bosTau9, equCab3, oryCun2 and rn7. No coordinates were transferred between assemblies.

We compared the position of maximal ATAC signal in a 20 kb human M1 window with the most frequently accessible of the eight corresponding prefrontal peaks. We repeated the spatial comparison across ten bin sizes and offsets. These checks used all profiles in the respective source classes. Peak concordance across studies does not imply matching nuclei.

### Compartments, insulation and domains

We read aggregate single-nucleus methyl-3C matrices from CATlas [11] at 25 kb in a 3 Mb interval. Each available matrix reproduced the independent 50 kb stored resolution off the diagonal. The summary divides observed contacts at 50–500 kb by summed local expectations from the same genomic separations, excluding pairs that involve the anchor. We excluded two unavailable chromosome matrices. These ratios do not call loops.

To assign compartments we analysed the SATB2 chromosome at 250 and 500 kb. We removed separations below two bins and masked bins outside 0.15 to 5 times the median positive coverage. After symmetric balancing, we divided by the mean at each separation, capped ratios at 10 and extracted the first eigenvector of Pearson correlations between rows. We scaled PC1 by the square root of the number of valid bins and oriented it towards higher RefSeq gene density using one representative start per gene. We required an absolute Spearman correlation of at least 0.20, absolute scaled PC1 of at least 0.10 at the selected start, less than 1% residual imbalance and identical signs at both resolutions. Positive and negative signs yielded A and B. Other cases remained unresolved.

Each 3 Mb map comprised 120 bins of 25 kb. After excluding the main and adjacent diagonals, we required at least 10,000 contacts, a valid start bin and 80% valid bins. Valid coverage was at least five and at least 10% of the local median. At each edge we counted contacts crossing between windows of 100, 200 or 300 kb per side, requiring 80% valid bins. Insulation was the base-two logarithm of the crossing count relative to its local median after adding 0.5 to both. The median had to reach ten contacts. Negative minima separated by at least four bins required prominence of 0.30 and a complete five-position neighbourhood.

We retained 200 kb minima recurring within 50 kb in either other window and recorded the closest flanking pair. These operational edges differ from the published TADs [40, 41]. For each map we compared TE coverage at the edges with 105 circular shifts over the interior grid, preserving spacing, and adjusted across 62 maps. We summarised distance-normalised matrices around starts and boundaries by class group, masking invalid bins in the start-centred aggregates.

### Loops and promoter partners

For published Hi-C lists, we counted each cis loop once if either anchor overlapped a promoter, gene body or extended locus (500 kb either side of the gene). We used GSE163177 (rheMac8), GSE213693 (human hg38 only), GSE229816 (hg38), GSE138822 and GSE294767 (mm10). Shared cerebellar calls contributed to both groups. We excluded the custom rheMac10Plus coordinates without a verified conversion. Different loop callers and resolutions preclude direct comparisons of counts between studies.

For aggregate analysis we placed both anchor midpoints on native M1 grids. We deduplicated bin pairs within maps, required at least 150 kb separation and retained complete 5 × 5 neighbourhoods. We computed the expected value at each pixel from the remaining pixels at the same separation. We divided sums of observed counts by sums of expected counts. These profiles quantify signal around preselected coordinates.

We examined human cortical PLAC-seq contacts in hg19 [14]. The promoter bin had to intersect a promoter window and same-fraction H3K4me3 peak. The distal bin had to intersect a same-fraction enhancer and exclude annotated starts within the bin and 1 kb on either side. We required at least 10 kb separation and source false discovery rate ≤0.01. We counted distinct distal bins separately from contacts, then intersected the actual enhancer, ATAC and repeat intervals. For human promoter-capture Hi-C [45] we used the released score-cutoff-five files and a 2 kb proximity rule for the reported point.

### TE landscape and local sequence controls

We summarised RepeatMasker [33] by class, family, named repeat and annotated fragment in each native assembly. Overlapping bases within a category contributed once. Category totals need not add to union coverage. For the gene span we used the outer RefSeq transcript limits. For M1 signal we used 600 kb windows centred on the start with the largest genomic coordinate. This can differ from the central contact anchor. Assemblies of the same species remained separate. No cross-species alignment established orthology of individual repeats.

For each class track we divided integrated signal per category base by mean signal outside all five TE classes. For positional sensitivity analyses we partitioned the same window into 25 or 50 kb bins and weighted the non-TE mean in each bin by the number of bases of the repeat in that bin. Undefined ratios were left missing. We checked fragment means and whole-window signal against the source summaries. This procedure controls coarse genomic position. Sequence composition, repeat age and mappability remain uncontrolled. RNA signal over a repeat can arise from host-gene transcription.

### Hypothalamic extension and reference standardisation

We analysed the primary human HYPOMAP subset [49] and matched 15,546 of 16,246 rhesus matrix barcodes to source annotations [50]. We excluded 319 flagged rhesus doublets for the VMH and marker analyses. For pig we used GSM7421579 [51]. In HYPOMAP we verified that expm1 of the normalised SATB2 value times library size divided by 10,000 recovered integral counts within 0.001. Depth adjustment weighted reference fractions within donor RNA count deciles to the distribution of the target group, retaining bins with at least ten reference nuclei. The dopamine marker gate required Snap25, Th and Slc6a3. The five-gene exclusion removed profiles with detectable Th, Slc6a3, Ddc, Slc18a2 or Dlx1. Neither rule provides a lineage trace.

For the additional mouse cluster screens, each group required 20 profiles per animal. Within-cluster contrasts required five per side. Marker-based and human contrasts required ten. In the standardised GLU analysis, each stratum required at least one NR5A1-positive and ten NR5A1-undetected profiles. We weighted the latter detection fractions by the positive-marker counts within each animal and required at least ten positive-marker profiles overall. For control mice we used the original cluster, for humans the C3 group and for rhesus the source VMH subclass or neuronal cluster. We repeated the analysis after the five-gene exclusion and using the median per mouse genetic background. Comparisons used two-sided sign tests, 5,000 paired bootstrap resamples with seed 20261217 and separate Benjamini–Hochberg families for the focused marker, standardisation, strain and demographic screens. Primary mouse comparisons required eight units, exploratory marker and human screens five. Pooled atlases, aliquots and smaller groups are descriptive.

### Hypothalamic chromatin and sequence analysis

We mapped the published paired primers [7] as exact matches in the mm10 chromosome 2 interval from 71,429,000 to 71,634,000. Each forward primer and reverse-complemented partner matched once in the slice. Intervals are zero-based and end-exclusive. We merged overlapping windows extending 1,000 bases on either side of annotated starts. Human culture ATAC tracks [52] were divided by the per-sample mean across hg19 chromosome 2 from 200.0 to 200.6 Mb for SATB2 or 172.85 to 173.15 Mb for DLX1. We displayed 250 bp means and retained base-level promoter values. We used reported cluster contrasts [53] with positive log₂ fold change and adjusted P below 0.05 for interval overlays. Sorted arcuate RNA and peak counts were divided by the corresponding column total and multiplied by one million. The UTX track is from one treated preparation. Unreported bases were displayed at baseline.

We intersected native RepeatMasker fragments of the LINE, SINE, LTR, DNA and RC classes with the transcript span, promoter windows and predicted partners on mm10, hg38 or bosTau9 using interval unions. We retained the published positive co-accessibility endpoints [60] and used 10,000 shared random displacements per range within 10, 25 or 50 kb in either direction. Tail probabilities include a plus-one correction. Two-sided Fisher tests compared peak presence in ten combined morphine and lipopolysaccharide libraries with the other 31 libraries, correcting across 60 partners. Variable peak depth, unequal sex composition and possible dependence among libraries limit inference.

We screened the first 45 complete members of the processed NeMO mouse 100 kb contact archive [58] in archive order. Eight chromosome 1 maps were analysed, including three hypothalamic GABA groups. Two chromosome 2 maps were analysed from the first four cached records. Distance expectations excluded the diagonal, adjacent bins and bins outside 0.15 to 5 times median positive coverage. Focal screening required weight at least 5, observed to expected ratio at least 2 and at least twice the mean of eight or more eligible neighbours in a 5 by 5 square excluding the central row and column. This screen yields candidate contacts without loop P values.

Insulation used crossing weights excluding the adjacent pair at 300, 500 and 800 kb per side. We calculated log₂ ratios to the 6 Mb regional median with 0.5 added. Candidate 500 kb minima below zero required prominence at least 0.2 and support within one bin at either other size. At 500 kb and 1 Mb we symmetrically balanced eligible cis matrices, capped observed to expected values at 10 and oriented the leading component of the row correlation matrix by curated gene start density. We required absolute Spearman correlation of at least 0.2, absolute scaled PC1 of at least 0.1, balance error below 1% and concordant signs. The analysis used processed single-nucleus methyl-3C aggregates, separately from the conventional Hi-C datasets.

### Aggregate domains, candidate peaks and interchromosomal contacts

We analysed weighted, upper-triangular 100 kb mouse chromosome 1 matrices [58]. We retained 1,916 bins with non-self coverage between 0.15 and 5 times the positive median in each of eight pools. In the cortical L5 IT reference we used 500 kb insulation minima (prominence ≥0.2, spacing ≥400 kb, score ≤0 relative to the chromosome median) supported within one bin at 300 or 800 kb. Adjacent supported boundaries defined fully covered candidate domains of 0.6–3 Mb. GENOVA 1.0.1 [61] rescaled 83 domains at least 1 Mb wide, with complete flanks, to 20 by 20 matrices spanning twice their width. We exported GENOVA intra- and inter-domain totals separately. For distance matching we used all 152 domains and included implicit zeros. We divided the mean within-domain weight by the mean between-domain weight among assigned pairs at each of nine separations (200 kb to 1 Mb) and averaged the ratios equally.

We normalised each distance by its mean across eligible chromosome 1 bin pairs. Reference peak pairs 0.8–2 Mb apart required weight ≥5, observed over expected ≥2 and a local maximum at least twice the mean of the 16 off-axis neighbours in a five by five square. GENOVA averaged seven by seven windows without clipping. The flank comparison excluded the central row and column. For Satb2, we averaged three by three windows on four ordered bin pairs, counting each partner bin once. We report sensitivity to omitting individual bins. The cohorts differ in separation and ascertainment and were analysed descriptively.

For trans contacts we selected QC-passing HY nuclei in Supplementary Table 3 of Liu et al. [58]. We divided trans counts by the sum of trans and long-range cis counts (separation >2,500 bp) per nucleus and after pooling. We retained the original dissection, sample and subclass labels. We did not assume independent animals from sample labels or pair these nuclei with the RNA profiles.

### Figures and interpretation

All UMAP panels use the deposited uniform manifold approximation and projection coordinates. Positions have no common scale between studies. Panels display observed detection or the indicated count threshold. In the original marker plots dot area encodes detection and colour scales detection within each gene. Figure 5F distinguishes SATB2 from the other markers by colour, with area proportional to detection. Boxes show median and quartiles, with whiskers extending to the most extreme observations within 1.5 interquartile ranges. We label results as descriptive when pooled profiles or class tracks preclude donor-level inference.

In the accompanying findings report we plotted positive RNA values separately from the fraction detected, using 0.02-unit bins and a Gaussian smoothing kernel with standard deviation 0.14 on the original scale. For 24 M1 groups we standardised detection within each marker and used Ward clustering with Euclidean distance. Each group carried equal weight. These displays helped assess heterogeneity and did not define statistical tests.

## Data and code availability

The mammalian atlas provides the source inventory, interactive maps, data tables, analysis scripts, figure files and independent findings report at https://ali-mujahid.github.io/satb2_snRNA/mammalian-brain/#manuscript

The hypothalamus report, interactive plots and additional tables are available at https://ali-mujahid.github.io/satb2_snRNA/mammalian-brain/#hypothalamus

Versioned analysis products and supplementary tables are available at https://github.com/Ali-Mujahid/satb2_snRNA/tree/main/mammalian_brain_data

We used Python with NumPy, pandas, SciPy and Matplotlib and R with GenomicRanges. Original files remain subject to the conditions of each source repository. This secondary analysis involved no new recruitment or animal procedures. Author contributions, funding, competing interests and institutional declarations require confirmation by the authors before submission.

## References

1. Alcamo EA, Chirivella L, Dautzenberg M, et al. Satb2 Regulates Callosal Projection Neuron Identity in the Developing Cerebral Cortex. Neuron 57, 364-377 (2008). https://doi.org/10.1016/j.neuron.2007.12.012

2. Jaitner C, Reddy C, Abentung A, et al. Satb2 determines miRNA expression and long-term memory in the adult central nervous system. eLife 5, e17361 (2016). https://doi.org/10.7554/eLife.17361

3. Hanson MA, Bibi N, Safa A, et al. Development of Differential Sublaminar Feedforward Inhibitory Circuits in CA1 Hippocampus Requires Satb2. The Journal of Neuroscience 45, e0737242024 (2025). https://doi.org/10.1523/JNEUROSCI.0737-24.2024

4. Huang Y, Song N, Lan W, et al. Expression of Transcription Factor Satb2 in Adult Mouse Brain. The Anatomical Record 296, 452-461 (2013). https://doi.org/10.1002/ar.22656

5. Fu O, Iwai Y, Kondoh K, et al. SatB2-Expressing Neurons in the Parabrachial Nucleus Encode Sweet Taste. Cell Reports 27, 1650-1656.e4 (2019). https://doi.org/10.1016/j.celrep.2019.04.040

6. Jarvie BC, Chen JY, King HO, et al. Satb2 neurons in the parabrachial nucleus mediate taste perception. Nature Communications 12, 224 (2021). https://doi.org/10.1038/s41467-020-20100-8

7. Zhang Q, Zhang L, Huang Y, et al. Satb2 regulates the development of dopaminergic neurons in the arcuate nucleus by Dlx1. Cell Death Dis 12, 879 (2021). https://doi.org/10.1038/s41419-021-04175-9

8. Caglayan E, Liu Y, Konopka G. Neuronal ambient RNA contamination causes misinterpreted and masked cell types in brain single-nuclei datasets. Neuron 110, 4043-4056.e5 (2022). https://doi.org/10.1016/j.neuron.2022.09.010

9. Zimmerman KD, Espeland MA, Langefeld CD. A practical solution to pseudoreplication bias in single-cell studies. Nature Communications 12, 738 (2021). https://doi.org/10.1038/s41467-021-21038-1

10. Ma S, Skarica M, Li Q, et al. Molecular and cellular evolution of the primate dorsolateral prefrontal cortex. Science 377 (2022). https://doi.org/10.1126/science.abo7257

11. Zemke NR, Armand EJ, Wang W, et al. Conserved and divergent gene regulatory programs of the mammalian neocortex. Nature 624 (2023). https://doi.org/10.1038/s41586-023-06819-6

12. Wahl N, Espeso-Gil S, Chietera P, et al. SATB2 organizes the 3D genome architecture of cognition in cortical neurons. Molecular Cell 84, 621-639.e9 (2024). https://doi.org/10.1016/j.molcel.2023.12.024

13. Loupe JM, Anderson AG, Rizzardi LF, et al. Multiomic profiling of transcription factor binding and function in human brain. Nature Neuroscience 27, 1387-1399 (2024). https://doi.org/10.1038/s41593-024-01658-8

14. Nott A, et al. Brain cell type-specific enhancer-promoter interactome maps and disease risk association. Science 366, 1134–1139 (2019). https://doi.org/10.1126/science.aay0793

15. Mathys H, Boix CA, Akay LA, et al. Single-cell multiregion dissection of Alzheimer’s disease. Nature 632, 858-868 (2024). https://doi.org/10.1038/s41586-024-07606-7

16. Yao Z, van Velthoven CT, Nguyen TN, et al. A taxonomy of transcriptomic cell types across the isocortex and hippocampal formation. Cell 184, 3222-3241.e26 (2021). https://doi.org/10.1016/j.cell.2021.04.021

17. Algoo J, Kaczorowski C, Dunn AR, et al. Linking Molecular Changes in the Hypothalamus to Alzheimer’s Disease Phenotypes. bioRxiv [preprint] (2026). https://doi.org/10.64898/2026.11.24.768969

18. Steuernagel L, Lam BYH, Klemm P, et al. HypoMap—a unified single-cell gene expression atlas of the murine hypothalamus. Nature Metabolism 4, 1402-1419 (2022). https://doi.org/10.1038/s42255-022-00657-y

19. Siletti K, Hodge R, Mossi Albiach A, et al. Transcriptomic diversity of cell types across the adult human brain. Science 382, eadd7046 (2023). https://doi.org/10.1126/science.add7046

20. Corrigan EK, DeBerardine M, Poddar A, et al. Conservation, alteration, and redistribution of mammalian striatal interneurons. bioRxiv preprint (2024). https://doi.org/10.1101/2024.07.29.605664

21. Buyukkahraman G, Caglayan E, Hörpel SG, et al. Comparative analysis of the cellular landscape in mammalian striatum. Nature Communications 17 (2026). https://doi.org/10.1038/s41467-026-73305-8

22. Anderson AG, Rogers BB, Barinaga EA, et al. Single-cell multiomics across nine mammals reveals cell-type-specific regulatory conservation in the brain. Cell Genomics 6 (2026). https://doi.org/10.1016/j.xgen.2026.101367

23. The Tabula Microcebus Consortium, de Morree A, De Vlaminck I, et al. A molecular cell atlas of mouse lemur, an emerging model primate. Nature 644 (2025). https://doi.org/10.1038/s41586-025-09113-9

24. Roussos P, Dong P, Cao X, et al. Coordinated cellular responses track cognitive outcomes in Alzheimer’s disease. Research Square [preprint] (2026). https://doi.org/10.21203/rs.3.rs-11296978/v1

25. Fernandes M, Andersson-Li L, Correia E, et al. Multi-omics Profiling of the Lateral Ventricle Choroid Plexus Reveals Developmental Cellular Remodeling, Early Immune Gene Activation, and a Novel Epithelial Subtype. bioRxiv [preprint] (2025). https://doi.org/10.1101/2025.08.25.671514

26. Velmeshev D, Perez Y, Yan Z, et al. Single-cell analysis of prenatal and postnatal human cortical development. Science 382, eadf0834 (2023). https://doi.org/10.1126/science.adf0834

27. Gao Y, van Velthoven CTJ, Lee C, et al. Continuous cell-type diversification in mouse visual cortex development. Nature 647, 127-142 (2025). https://doi.org/10.1038/s41586-025-09644-1

28. Schmitz MT, Ding JW, Nolbrant S, et al. ANTIPODE Provides a Global View of Cell Type Homology and Transcriptomic Divergence in the Developing Mammalian Brain. bioRxiv preprint (2025). https://doi.org/10.1101/2025.10.18.683238

29. Yang W, Watkins KL, DeCasien AR, et al. Single-cell, multi-region profiling of the macaque brain across the lifespan. Cell 189 (2026). https://doi.org/10.1016/j.cell.2026.09.014

30. Gabitto MI, Travaglini KJ, Rachleff VM, et al. Integrated multimodal cell atlas of Alzheimer’s disease. Nature Neuroscience 27, 2366-2383 (2024). https://doi.org/10.1038/s41593-024-01774-5

31. Lin JP, Brake A, Donadieu M, et al. 4D marmoset brain map reveals MRI and molecular signatures for onset of multiple sclerosis–like lesions. Science 387 (2025). https://doi.org/10.1126/science.adp6325

32. Zhou JL, de Guglielmo G, Ho AJ, et al. Single-nucleus genomics in outbred rats with divergent cocaine addiction-like behaviors reveals changes in amygdala GABAergic inhibition. Nature Neuroscience 26 (2023). https://doi.org/10.1038/s41593-023-01452-y

33. UCSC Genome Browser. RepeatMasker and RefSeq gene tracks, native assemblies. https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=rmsk

34. Hammal F, de Langen P, Bergon A, et al. ReMap 2022: a database of Human, Mouse, Drosophila and Arabidopsis regulatory regions from an integrative analysis of DNA-binding sequencing experiments. Nucleic Acids Research 50, D316-D325 (2021). https://doi.org/10.1093/nar/gkab996

35. Li YE, Preissl S, Miller M, et al. A comparative atlas of single-cell chromatin accessibility in the human brain. Science 382, eadf7044 (2023). https://doi.org/10.1126/science.adf7044

36. Li YE, Preissl S, Hou X, et al. An atlas of gene regulatory elements in adult mouse cerebrum. Nature 598, 129-136 (2021). https://doi.org/10.1038/s41586-021-03604-1

37. Preissl S, Fang R, Huang H, et al. Single-nucleus analysis of accessible chromatin in developing mouse forebrain reveals cell-type-specific transcriptional regulation. Nature Neuroscience 21, 432-439 (2018). https://doi.org/10.1038/s41593-018-0079-3

38. Gorkin DU, Barozzi I, Zhao Y, et al. An atlas of dynamic chromatin landscapes in mouse fetal development. Nature 583, 744-751 (2020). https://doi.org/10.1038/s41586-020-2093-3

39. Bartosovic M, Castelo-Branco G. Multimodal chromatin profiling using nanobody-based single-cell CUT&Tag. Nature Biotechnology 41, 794-805 (2022). https://doi.org/10.1038/s41587-022-01535-4

40. NCBI Gene Expression Omnibus. Human prefrontal cortex Hi-C loop and domain calls. GSM6592101. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6592101

41. NCBI Gene Expression Omnibus. Fetal rhesus cortical plate and germinal zone contact maps. GSE163177. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE163177

42. Pletenev IA, et al. Extensive long-range polycomb interactions and weak compartmentalization are hallmarks of human neuronal 3D genome. Nucleic Acids Res 52, 6234–6252 (2024). GSE229816. https://doi.org/10.1093/nar/gkae271

43. NCBI Gene Expression Omnibus. Mouse cerebellar Hi-C data. GSE138822. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138822

44. NCBI Gene Expression Omnibus. Sham and post-ischaemic mouse cortex chromatin contacts. GSE294767. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294767

45. Song M, et al. Mapping cis-regulatory chromatin contacts in neural cells links neuropsychiatric disorder risk variants to target genes. Nat Genet 51 (2019). GSE113481. https://doi.org/10.1038/s41588-019-0472-1

46. Schmitz MT, Sandoval K, Chen CP, et al. The development and evolution of inhibitory neurons in primate cerebrum. Nature 603 (2022). https://doi.org/10.1038/s41586-022-04510-w

47. MacKinnon JG, White H. Some heteroskedasticity-consistent covariance matrix estimators with improved finite sample properties. Journal of Econometrics 29, 305-325 (1985). https://doi.org/10.1016/0304-4076(85)90158-7

48. Benjamini Y, Hochberg Y. Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. Journal of the Royal Statistical Society Series B: Statistical Methodology 57, 289-300 (1995). https://doi.org/10.1111/j.2517-6161.1995.tb02031.x

49. Tadross JA, et al. A comprehensive spatio-cellular map of the human hypothalamus. Nature (2025). https://doi.org/10.1038/s41586-024-08504-8

50. NCBI Gene Expression Omnibus. Macaque ventromedial and dorsomedial hypothalamus single-nucleus RNA atlas. GSE172203. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE172203

51. NCBI Gene Expression Omnibus. Multi-tissue pig cell atlas, hypothalamus sample GSM7421579. GSE233285. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE233285

52. Pahl MC, et al. Cis-regulatory architecture of human ESC-derived hypothalamic neuron differentiation aids in variant-to-gene mapping of relevant complex traits. Nature Communications (2021). https://doi.org/10.1038/s41467-021-27001-4

53. Chan CSY, et al. Single-cell multiomic analysis of the hypothalamus identifies obesity associated cell-type specific regulatory elements. iScience (2026). https://doi.org/10.1016/j.isci.2026.118249

54. NCBI Gene Expression Omnibus. AgRP neuron epigenomes across hunger states. GSE240484. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE240484

55. NCBI Gene Expression Omnibus. Hypothalamic Mc4r regulators, ATAC-seq. GSE244790. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE244790

56. NCBI Gene Expression Omnibus. Chromatin and transcriptomic remodelling after perinatal morphine exposure. GSE332794. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE332794

57. NCBI Gene Expression Omnibus. Hypothalamic proteostasis and epigenetics, UTX CUT&Tag sample GSM9959234. GSE343655. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE343655

58. Liu H, et al. Single-cell DNA methylome and 3D multi-omic atlas of the adult mouse brain. Nature (2023). https://doi.org/10.1038/s41586-023-06805-y

59. NCBI Gene Expression Omnibus. Chromatin accessibility and regulatory vocabulary across indicine cattle tissues. GSE182909. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE182909

60. NCBI Gene Expression Omnibus. Mouse brain regulatory elements and positive co-accessibility predictions. GSE246791. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246791

61. van der Weide RH, et al. Hi-C analyses with GENOVA: a case study with cohesin variants. NAR Genomics and Bioinformatics 3, lqab040 (2021). https://doi.org/10.1093/nargab/lqab040

## Figure legends

### Figure 1. Hypothalamic and pontine populations

![Figure 1](figures/Figure_1.png)

A, Mouse hypothalamus. Coloured points mark Satb2-positive profiles in clusters 23-2 and 59 in non-transgenic animals. B, Human pons. Colour marks at least two SATB2 UMIs in clusters 374 and 381. Grey shows the rest of each source embedding, including positives in other populations. C and D, Lines pair each cluster with other clusters of the same transmitter group in 40 mice. Boxes show medians and quartiles. The two-sided sign tests include correction across eligible cluster contrasts. E, Percentages with at least two UMIs among marker-compatible nuclei in each of two donors. F, Source populations before filtering, including 5XFAD microglia. Area shows percent detected. Colour scales to each gene maximum. Dashes denote missing markers.

### Figure 2. Cortical enrichment and cross-species agreement

![Figure 2](figures/Figure_2.png)

A, SATB2-positive excitatory and inhibitory profiles in the human prefrontal embedding. B, Each line links the two classes within one donor. Four donors contributed per species. The pooled paired Wilcoxon result cannot resolve a difference within each species. C, Motor cortex detection in human (Hu), rhesus (Rh), marmoset (Ma) and mouse (Ms). ASC, MGC and OGC denote astrocytes, microglia and oligodendrocytes. D, Each dot represents one of six species pairs. Black ticks show medians. Rows compare RNA, expected detection after thinning to 500 counts, promoter ATAC and promoter contact observed/expected (O/E). Restricted rows retain interneurons and glia. Eligible classes can differ between measurements. E, Human M1 marker detection, with area and within-gene colour as in Fig. 1.

### Figure 3. RNA and accessibility in human prefrontal astrocytes

![Figure 3](figures/Figure_3.png)

A to C, Identical PsychAD coordinates. Among 28,975 marker-selected astrocytes, colour indicates SATB2 RNA alone as a criterion (A), joint RNA and promoter accessibility (B) or joint RNA and accessibility at a non-promoter peak with at least half its bases in a TE (C). Categories can overlap. D, Each point is an adjusted difference in percentage points (pp) between RNA-positive and RNA-zero nuclei in one of 152 donors. E, Median promoter differences by class and region. F, Medians and interquartile ranges for four peak sets. Filled symbols indicate q < 0.05 across 184 tests. G, Each point is one contrast of donor medians for age 89 or older versus under 70, or early or late pathology versus controls. None passed correction across 111 tests.

### Figure 4. Chromosome organisation at SATB2 in human motor cortex

![Figure 4](figures/Figure_4.png)

A and B, Layer 2/3 intratelencephalic neurons and astrocytes on the same hg38 chromosome 2 grid. Each 25 kb pixel shows the natural logarithm of one plus the pooled methyl-3C count. The blue cross marks the representative transcription start. Outlined squares extend between the nearest stable insulation minima on either side. Below each matrix, gene-density-oriented PC1 is shown at 250 and 500 kb. The crossing-contact tracks use three window sizes per side. Dotted vertical lines mark stable edges. The bottom track gives the fraction of each 25 kb bin occupied by repeats. Both classes share the 199.475 Mb edge despite different compartment assignments. The map resolution limits spatial precision.

### Figure 5. Hypothalamic glutamatergic and inhibitory populations

![Figure 5](figures/Figure_5.png)

A, Source UMAP of 590,202 control nuclei. Colour marks Satb2-positive profiles in 23-2 and 59. B, Within-animal difference from other clusters of the same transmitter class, before and after the five-gene exclusion. C, Mouse HypoMap percentages for dopamine (DA), inhibitory (GABA) and glutamatergic (GLU) gates. The VMH DA gate contained one profile and is omitted. D, Pooled GLU percentages by NR5A1 detection. E, Control differences before and after standardisation, after marker exclusion with standardisation, and across ten backgrounds after standardisation. F, Marker detection in mouse, human and rhesus classes. Intervals use 5,000 paired resamples.

### Figure 6. Dlx1 occupancy and chromosome organisation at two loci

![Figure 6](figures/Figure_6.png)

A, Published embryonic Dlx1 amplicons [7] and the adult arcuate metabolic-state ATAC peak set on mm10. B, Satb2 differences in inhibitory-marker profiles within 59 by Th or Dlx1 detection, including Dlx1 after excluding Th and Slc6a3. C, D, Pooled AHN-SBPV-PVHd methyl-3C at 100 kb. The square marks the nearest stable insulation minima. E, Distance-normalised Satb2 contacts in the indicated GABA groups. F, Boundaries of two whole-brain co-accessibility predictions, the MLT1I fragment and two arcuate ATAC calls. Overlap with one peak covers 70 bp. Neither interval can be resolved individually in the contact map.

### Supplementary Figure S1. Regional and cellular reference contrasts

![Figure S1](figures/Figure_S1.png)

A to D, Each estimate is the median paired difference in detection (listed group minus reference) in percentage points. Numbers following labels count eligible donor or source-unit pairs. Lines show 95% percentile bootstrap intervals. Filled points indicate family-adjusted q < 0.05 by exact sign test. A compares human excitatory groups with prefrontal cortex. B compares hippocampal groups with CA1. C compares prefrontal classes with excitatory neurons. D compares mouse cortical classes with layer 2/3 IT neurons. E, Mouse CA1-prosubiculum and dentate medians in five pairs. F, Primate prefrontal median detection in excitatory, inhibitory, glial and other non-neuronal source classes.

### Supplementary Figure S2. Marker sensitivity across mammalian brain datasets

![Figure S2](figures/Figure_S2.png)

A and B, Original embeddings with RNA-positive human striatal astrocytes and developing ferret medial ganglionic eminence (MGE) CRABP1/MAF profiles highlighted before marker selection. C, Source-labelled striatal detection in D1 and D2 spiny projection neurons and two glial classes. D, Grey marks all labelled profiles and teal marks the neuronal screen. Numbers count retained profiles. E, Cortical multiome RNA detection before filtering. F, Percentage of marker-compatible profiles with at least two counts and accessibility in at least one promoter peak. The denominator and endpoint both differ from E. Required markers were unavailable for the rabbit screen. Dashes indicate missing measurements.

### Supplementary Figure S3. Developmental stage and count thresholds

![Figure S3](figures/Figure_S3.png)

A and B, Human cortical medians by stage for RNA and promoter accessibility in separately measured profiles. T2 and T3 denote trimesters. Postnatal ranges are in years. Dashes indicate unavailable estimates. C, Adjusted adult minus second-trimester differences with HC3 intervals. D, Mouse visual cortex median differences for postnatal days 21 to 28 versus days 0 to 6, with bootstrap intervals. Intervals are 95%. Filled points indicate q < 0.05 in the respective families. E, Developing profiles requiring SNAP25 for neuronal groups, AQP4 for astrocytes, P2RY12 for microglia and MBP for Schwann cells. RL denotes rhombic lip. F, Three rhesus associations selected from 72 age tests and repeated at a higher count threshold.

### Supplementary Figure S4. Pathology, cell composition and sequencing depth

![Figure S4](figures/Figure_S4.png)

A, Mouse hypothalamic embedding with Satb2-positive microglia in 5XFAD. B, Matched differences in percentage points after excluding MG4, applying a microglial marker screen or both. Numbers count matched animals per arm. C, Pooled detection within 5XFAD microglial states. D, High versus no or low neuropathological change in middle temporal gyrus (MTG) and dorsolateral prefrontal cortex (DLPFC), before and after adding depth. Intervals are 95% paired bootstrap (B) or HC3 (D). Filled symbols indicate q < 0.05. E, Animal-level differences in marmoset grey and white matter. Two of 14 contrasts lacked sufficient units. F, Each dot represents a rat amygdala population contrast. Neither animal study in E or F yielded a corrected association.

### Supplementary Figure S5. Repeat composition and SATB2 binding

![Figure S5](figures/Figure_S5.png)

A, Percent of the annotated gene span occupied by each RepeatMasker class. Assemblies can represent the same species. Class-specific union lengths can overlap. B, Four of 43 start windows with repeat overlap. Labels report intersecting base pairs within 1 kb either side of the start. C and D, Mean ATAC and RNA track signal over annotated TE bases versus remaining sequence within the same 600 kb window. Each point is one of 80 species and cell-class tracks per assay. The diagonal marks equality. E, Percentage of genome-wide SATB2 binding calls touching a TE or with at least half their length covered. F, Pooled mouse forebrain accessibility at TE-overlapping features and a promoter feature across eight stages.

### Supplementary Figure S6. Compartment and insulation measurements in four species

![Figure S6](figures/Figure_S6.png)

A, Agreement at 250 and 500 kb for the compartment at the selected start. A question mark indicates an unresolved call and a dash indicates no estimate. B, Distance in kb between stable minima flanking the start. These spans are local estimates. C, Difference in TE coverage in percentage points between stable edges and circularly shifted controls. No map passed correction. D, Absolute distance from the representative start to the nearest stable edge. The dashed line marks one 25 kb bin. E, Spearman correlation of 250 kb PC1 with repeat coverage along the chromosome. Each point in D and E is an eligible pooled class map. Species follow Fig. 2.

### Supplementary Figure S7. From Hi-C loops to exact enhancer intersections

![Figure S7](figures/Figure_S7.png)

A, Local conventional loop counts with promoter hits in teal. CP and GZ denote cortical plate and germinal zone. B, Aggregate centre O/E by M1 class group, using five human and 33 mouse bin pairs. C and D, Mean O/E near human projection-class starts and boundaries. Grey indicates unavailable values. E and F, Projection-class loop pileups in human and mouse. Matrix offsets are in kb. The scales differ between the two panel pairs. G, Human cortical PLAC-seq arcs. Teal indicates candidate promoter-enhancer contacts. Rust dots mark enhancer sequence overlapping a repeat. H, The OLIG2 partner bin at hg19 chr2 200,465,000. The enhancer shares 98 bp with AluJb. The ATAC peak shares none.


### Supplementary Figure S8. Transmitter restriction in mouse hypothalamus

![Figure S8](figures/Figure_S8.png)

A, B, Nested overlays in the original AD-BXD UMAP. Grey-blue denotes the source cluster, teal marks Satb2 detection and orange additionally requires Snap25, Th and Slc6a3. C, Within-mouse differences among eligible pairs of screens for each cluster. The diagonal marks no change after excluding profiles with detectable Th, Slc6a3, Ddc, Slc18a2 or Dlx1. D, Median differences within ten genetic backgrounds after exclusion. Labels refer to rank in this display.

### Supplementary Figure S9. Human hypothalamic thresholds and donor coverage

![Figure S9](figures/Figure_S9.png)

A, Positive nuclei in two predicted regional groups. B, Percent reaching one, two or five inferred counts after inhibitory (41, 79, 80), excitatory (120) or neuronal-marker exclusion (12, 14) screens. C, Numbers in each source group before marker filtering. D, Difference from the corresponding transmitter reference after depth standardisation. Points show individual eligible donors. The SATB2 label of C3-79 limits independent validation.

### Supplementary Figure S10. Rhesus and pig count sensitivity

![Figure S10](figures/Figure_S10.png)

A, The same rhesus VMH groups in two aliquots after removing barcodes flagged as doublets. B, Percent with any count, at least two counts or any count within the GLU subset. C, Three neuronal clusters in the same source after exclusion. D, Pig marker gate percentages and profile totals. The aliquots and single pig matrix cannot establish population replication.

### Supplementary Figure S11. Marker and subtype sensitivity of the mouse signal

![Figure S11](figures/Figure_S11.png)

A, B, Detection difference between marker-positive and marker-undetected GLU or GABA profiles. Whiskers show paired 95% bootstrap intervals when enough mice were eligible. C, Differences in the same 40 mice before and after standardising to the Nr5a1-positive source-cluster distribution. D, Matched differences by genetic background before and after the five-gene restriction, ordered by the unrestricted estimate.

### Supplementary Figure S12. Developmental coverage by hypothalamic class

![Figure S12](figures/Figure_S12.png)

A, Pooled percentages in source classes from the developing brain atlas [28]. B to D, Arcuate GLU profiles by source age, annotated with sample sizes. Grey marks fewer than 50 profiles. The native source ages are unequally spaced. E denotes embryonic day and P denotes postnatal day. The human labels are the original numerical time codes. They should not be aligned directly to mouse or macaque stages.

### Supplementary Figure S13. Age, sex and genotype in mouse hypothalamus

![Figure S13](figures/Figure_S13.png)

A, Matched 5XFAD versus non-transgenic controls. B, The same contrasts summarised within background before testing. C, D, Age and sex differences among controls. Numbers indicate eligible matched pairs or genetic backgrounds. Orange indicates q below 0.05 after correction within each family. Whiskers are percentile intervals from 5,000 resamples. Non-significance does not establish equivalence.

### Supplementary Figure S14. RNA and accessibility in human differentiation

![Figure S14](figures/Figure_S14.png)

A, B, Processed hg19 ATAC tracks across SATB2 and DLX1 transcript starts in four embryonic stem cell, four progenitor and six neuronal preparations. The scales show log₂ of one plus local mean-normalised signal in 250 bp bins. C, D, Median RNA and promoter ATAC values divided by the respective progenitor medians. RNA has three profiles per stage. Assay comparisons are unpaired.

### Supplementary Figure S15. Chromatin measurements in the mouse hypothalamus

![Figure S15](figures/Figure_S15.png)

A, B, Pooled peak locations from AgRP CTCF CUT&RUN, paraventricular hypothalamus (PVH) ATAC and whole-hypothalamus H3K27ac, with a separate linear UTX CUT&Tag track in 100 bp bins. Unreported bases are plotted at baseline. Shading indicates the published Dlx1 amplicons or Satb2 start windows. C, D, Processed counts per million across sorted AgRP and POMC libraries by fasting, feeding or leptin condition. Horizontal lines mark medians.

### Supplementary Figure S16. Promoter partners and direct repeat intersections

![Figure S16](figures/Figure_S16.png)

A, Whole-brain positive co-accessibility scores for 60 Satb2 partners ordered by distance. B, Observed repeat bases summed across partners and the distribution after 10,000 shared displacements at three scales. C, Repeat subfamilies with direct ATAC or histone peak overlap. D, Fraction of 10 MOR-LPS, 12 MOR-SAL, 11 SAL-LPS and 8 SAL-SAL libraries with an overlapping peak. MOR denotes perinatal morphine, LPS denotes adult lipopolysaccharide and SAL denotes saline.

### Supplementary Figure S17. Boundary and compartment sensitivity in methyl-3C maps

![Figure S17](figures/Figure_S17.png)

A, Gene-density oriented PC1 at the Satb2 start, with positive values in red. B, Observed over expected contacts in distinct bins containing resolvable predictions. AHN abbreviates the AHN-SBPV-PVHd group. SCH and PVR denote suprachiasmatic and periventricular groups. STN+ is a pooled STN-PSTN comparison. C, D, Insulation for both gene regions in the AHN group. Vertical dotted lines mark flanking candidate boundaries. Scales are shown separately for each chromosome. Companion analyses G1 and G2 show GENOVA aggregates and genome-wide cis and trans counts.
