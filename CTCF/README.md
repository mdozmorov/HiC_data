# CTCF notes

- CTCF is an insulator protein strongly enriched at TAD boundaries. Enrichment is typically assessed within +/- 20kb around the boundary ([Dixon et al., 2012](https://doi.org/10.1038/nature11082)).

- Considering the linear genome, two convergent CTCF binding sites are very likely to outline a chromatin loop ([de Wit et al., 2015](#dewit2015), [Vietri Rudan et al., 2015](#vietrirudan2015)).

- CTCF binding is cell type-specific, and this specificity is linked to DNA methylation. <details>
    <summary>Paper</summary>
    Wang, Hao, Matthew T. Maurano, Hongzhu Qu, Katherine E. Varley, Jason Gertz, Florencia Pauli, Kristen Lee, et al. “Widespread Plasticity in CTCF Occupancy Linked to DNA Methylation.” *Genome Research* 22, no. 9 (September 2012): 1680–88. https://doi.org/10.1101/gr.136101.111.
</details>

# How to find genomic coordinates and orientation of CTCF binding?

## Scanning genomic sequence for CTCF motifs

- <a name="t2tctcf">[T2T_CTCF](https://github.com/Georgakopoulos-Soares-lab/T2T_CTCF)</a> - computational analysis of potential CTCF binding sites (FIMO) using the telomere-to-telomere (T2T) human genome and across non-human primates. Characterization of CTCF motifs in centromeric satellites, rDNA arrays, and acrocentric short arms. Concentrated in hypomethylated and accessible regions of rDNA arrays and in composite beta satellites. Conservation and divergence across human and other ape genomes. Association with repeat elements and segmental duplications. <details>
    <summary>Paper</summary>
    Bochalis, Eleftherios, Dionysios V. Chartoumpekis, and Ilias Georgakopoulos-Soares. “Comprehensive Landscape of Potential CTCF-Binding Sites across the Complete Telomere-to-Telomere Human Genome.” *Genome Biology*, December 21, 2026. https://doi.org/10.1186/s13059-026-04394-3.
</details>

- <a name="ctcfbsdb">[CTCFBSDB 2.0](https://insulatordb.uthsc.edu/)</a> - database of experimentally identified and predicted CTCF binding sites and genome organization, available for download. [CTCFBSDB_PWM.mat](CTCFBSDB_PWM.mat) - position weight matrices for variants of CTCF motifs, [described here](https://insulatordb.uthsc.edu/help_new.php). <details>
    <summary>Paper</summary>
    Ziebarth, Jesse D., Anindya Bhattacharya, and Yan Cui. “CTCFBSDB 2.0: A Database for CTCF-Binding Sites and Genome Organization.” *Nucleic Acids Research* 41, no. D1 (January 2013): D188–94. https://doi.org/10.1093/nar/gks1165.
</details>

- Motif finder-identified CTCF sites: Potential CTCF motifs across genomes are available at `http://hicfiles.s3.amazonaws.com/internal/motifs/GENOME_ID.motifs.txt` (e.g., [hg19](http://hicfiles.s3.amazonaws.com/internal/motifs/hg19.motifs.txt)). hg19, hg38, mm9, and mm10 are supported.

- CTCF binds to the consensus sequence CCGCGNGGNGGCAG, from [Wikipedia](https://en.wikipedia.org/wiki/CTCF). A FASTA file can be scanned for it with [FIMO](https://meme-suite.org/meme/tools/fimo).

- Example of scanning settings: The position frequency matrix of CTCF for human was downloaded from [JASPAR](https://jaspar.elixir.no/) 2016. CTCF motif occurrences were identified by the FIMO package (v4.11.1) with a p-value < 1e-5. In total, 110,879 motif occurrences were identified.

- [Biostars discussion](https://www.biostars.org/p/278267/) on finding the genomic coordinates and orientation of CTCF binding sites.

## Predicting CTCF motifs

- <a name="akitav2">[AkitaV2](https://github.com/calico/basenji/tree/master/manuscripts/akita/v2)</a> - deep learning model predicting genome folding from DNA sequence, an update of [Akita](https://github.com/mdozmorov/HiC_tools#akita) trained on human and mouse data. In silico analysis of the CTCF sequence grammar. Only a small fraction of CTCF sites affect folding individually, their impact strongly depends on sequences flanking the core motif. Boundary strength depends on the number of CTCF sites in a cluster, folding patterns depend on site orientation and spacing. [akita_utils](https://github.com/Fudenberg-Research-Group/akita_utils) - utilities, [akitaV2-analyses](https://github.com/Fudenberg-Research-Group/akitaV2-analyses) - code to reproduce the analyses. <details>
    <summary>Paper</summary>
    Smaruj, Paulina N., Fahad Kamulegeya, David R. Kelley, and Geoffrey Fudenberg. “Interpreting the CTCF-Mediated Sequence Grammar of Genome Folding with AkitaV2.” *PLOS Computational Biology* 21, no. 2 (February 4, 2025): e1012824. https://doi.org/10.1371/journal.pcbi.1012824.
</details>

- <a name="loop-extrusion-model">[Loop-Extrusion-Model](https://github.com/wangxi001/Loop-Extrusion-Model)</a> - a mathematical model of CTCF-mediated loop formation. Four features - CTCF binding intensity, motif orientation, distance between CTCF binding events, and loop competition. Competition between overlapping loops is a critical determinant of loop specificity, distance is less important. <details>
    <summary>Paper</summary>
    Xi, Wang, and Michael A. Beer. “Loop Competition and Extrusion Model Predicts CTCF Interaction Specificity.” *Nature Communications* 12, no. 1 (February 16, 2021): 1046. https://doi.org/10.1038/s41467-021-21368-0.
</details>

- Investigation of CTCF loops in multiple tissues. Maximum size - 200kb. Loops enclose regulatory domains of enhancer-regulated genes. Within loops - enrichment in enhancer-related marks. On the boundaries - histone marks and [housekeeping genes](#housekeeping-genes). Prediction of CTCF loops from ChIP-seq peaks, CTCF motifs should be oriented into the loop. [Predicted CTCF sites](https://zenodo.org/records/29423):
    - `fimo_ctcfmotifs_MA0139_hg19_2.5e-4.bed` - genome-wide CTCF motifs in the human genome (hg19) detected by FIMO. 1,310,708 CTCF motifs. Columns: chromosome, start, end, name, score, strand, p-value, q-value, sequence.
    - `ctcf_predictedloops_ENCODE_chipseq_datasets.tar.gz` - predicted CTCF loops for 100 ENCODE ChIP-seq datasets. 100 files named like `predictedloops_wgEncodeAwgTfbsBroadGm12878CtcfUniPk_prop04.bed`. BED12 format, columns: chromosome, start, end, paired coordinates and score, score, strand as dot, start coordinate of the first in pair, end coordinate of the second in pair, color (16711680), number of CTCF sites (2), comma-separated widths of CTCF sites, comma-separated starts of CTCF sites relative to the start coordinate.

    <details>
    <summary>Paper</summary>

    Oti, Martin, Jonas Falck, Martijn A. Huynen, and Huiqing Zhou. “CTCF-Mediated Chromatin Loops Enclose Inducible Gene Regulatory Domains.” *BMC Genomics* 17, no. 1 (March 22, 2016): 252. https://doi.org/10.1186/s12864-016-2516-6.
    </details>

## Experimentally obtained ChIP-seq data

- CTCF footprinting with MNase HiChIP in K562. Short (<80bp) CTCF-protected fragments and longer (>120bp) nucleosome-protected fragments, alignment with upstream (16bp) and core (19bp) motif parts. Region Capture Micro-C in mESCs to identify CTCF-cohesin occupancy, cohesin depletion with auxin. Fully extruded loops are rare. Active chromatin impedes extrusion. Integration with other ChIP-seq and Hi-C datasets. <a name="camel">CTCF Analyzer (with) Multinomial Estimation (CAMEL)</a>, a tool to detect significant CTCF footprints at near base-pair resolution. [GitHub](https://github.com/aryeelab/cohesin_extrusion_reproducibility) with detailed scripts for all preprocessing and analyses. PAIRS data at [GSE285087](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE285087). <details>
    <summary>Paper</summary>
    Sept, Corriene E., Y. Esther Tak, Viraat Goel, Mital S. Bhakta, Christian G. Cerda-Smith, Haley M. Hutchinson, Marco Blanchette, et al. “High-Resolution CTCF Footprinting Reveals Impact of Chromatin State on Cohesin Extrusion.” *Nature Communications* 16, no. 1 (May 15, 2025): 4506. https://doi.org/10.1038/s41467-025-57775-w.
</details>

- CTCF clusters at TAD boundaries, over extended genomic intervals, CTCF clusters correlate with insulation score. Nano-C and 4C-seq on mESCs, detailed dissection of CTCF clustering and contribution to domain boundary formation. [Processed ChIP-seq, Nano-C, 4C-seq data](https://data.mendeley.com/datasets/g7b4z8957z/1). [Supplementary material](https://www.biorxiv.org/content/10.1101/2021.04.15.440007v1.supplementary-material) (preprint version): CTCF ChIP-seq peaks in mESCs, over 83K peaks with at least one significant CTCF binding motif, mm10, Extended Data Table 1. Coordinates of TADs, genome-wide insulation scores, and genome-wide derivative insulation scores are provided in Extended Data Tables 3-5. <details>
    <summary>Paper</summary>
    Chang, Li-Hsin, Sourav Ghosh, Andrea Papale, Jennifer M. Luppino, Mélanie Miranda, Vincent Piras, Jéril Degrouard, et al. “Multi-Feature Clustering of CTCF Binding Creates Robustness for Loop Extrusion Blocking and Topologically Associating Domain Boundaries.” *Nature Communications* 14, no. 1 (September 12, 2023): 5615. https://doi.org/10.1038/s41467-023-41265-y.
</details>

- Classification of 61,079 human CTCF sites by the relative orientation of neighboring sites (same, convergent, divergent, convergent+divergent). Divergent sites are enriched at TAD boundaries, convergent sites separate the left and right parts of TADs. CTCF site strength is best described by combining ChIP-seq signal and motif score. [GitHub](https://github.com/lucananni93/CTCF_Spatial_Patterns). [Supplementary material](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-020-02108-x#Sec25): Table S1 - CTCF sites with orientation and other annotations, Table S2 - metadata for 33 ENCODE CTCF ChIP-seq datasets, Table S3 - consensus TAD boundaries across seven primary blood cell types. <details>
    <summary>Paper</summary>
    Nanni, Luca, Stefano Ceri, and Colin Logie. “Spatial Patterns of CTCF Sites Define the Anatomy of TADs and Their Boundaries.” *Genome Biology* 21, no. 1 (August 12, 2020): 197. https://doi.org/10.1186/s13059-020-02108-x.
</details>

- "Persistent" CTCF sites that resist RNAi knockdown of CTCF (LNCaP prostate cancer and IMR90 cells) show stronger binding, are shared across cell types, and are enriched at constitutive TAD boundaries and chromatin loops. CTCF depletion leads to TAD merging, but boundaries with persistent sites are maintained. Constitutive TAD boundaries are enriched in housekeeping genes. CRISPR deletion of two persistent sites at the KLK locus activates all eight silenced KLK genes. ChIP-seq (LNCaP and IMR90), Hi-C, and expression array data (LNCaP) at [GSE125641](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125641). <details>
    <summary>Paper</summary>
    Khoury, Amanda, Joanna Achinger-Kawecka, Saul A. Bert, Grady C. Smith, Hugh J. French, Phuc-Loi Luu, Timothy J. Peters, et al. “Constitutively Bound CTCF Sites Maintain 3D Chromatin Architecture and Long-Range Epigenetically Regulated Domains.” *Nature Communications* 11, no. 1 (January 7, 2020): 54. https://doi.org/10.1038/s41467-019-13753-7.
</details>

- CTCF ChIP-seq peaks in livers of five closely related mouse species (Mus musculus domesticus, M. musculus castaneus, M. spretus, M. caroli, M. pahari). Mus-conserved sites are among the most common categories, others are species-specific. CTCF sites at TAD boundaries are conserved, LINEs are underrepresented. Clusters of evolutionarily old and young CTCF sites at TAD boundaries, colocalize with cohesin. [E-MTAB-8014](https://www.ebi.ac.uk/arrayexpress/experiments/E-MTAB-8014/) <details>
    <summary>Paper</summary>
    Kentepozidou, Elissavet, Sarah J. Aitken, Christine Feig, Klara Stefflova, Ximena Ibarra-Soria, Duncan T. Odom, Maša Roller, and Paul Flicek. “Clustered CTCF Binding Is an Evolutionary Mechanism to Maintain Topologically Associating Domains.” *Genome Biology* 21, no. 1 (January 7, 2020): 5. https://doi.org/10.1186/s13059-019-1894-x.
</details>

- CTCF and RNAPII ChIA-PET in GM12878, HeLa, K562, and MCF7 cells. Haplotype-specific interactions. Among CTCF loops with uniquely oriented motifs, 64.5% are convergent and 33.1% are tandem, most tandem loops lie within convergent loops. CTCF/cohesin foci organize constitutive genes, RNAPII draws cell type-specific genes toward them. Data at [GSE72816](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE72816). <details>
    <summary>Paper</summary>
    Tang, Zhonghui, Oscar Junhong Luo, Xingwang Li, Meizhen Zheng, Jacqueline Jufen Zhu, Przemyslaw Szalaj, Pawel Trzaskoma, et al. “CTCF-Mediated Human 3D Genome Architecture Reveals Chromatin Topology for Transcription.” *Cell* 163, no. 7 (December 2015): 1611–27. https://doi.org/10.1016/j.cell.2015.11.024.
</details>

- CTCF in human (ENCODE GM12878 and K562 cells) and mouse (MEL and CH12 cells), data in Table S2 ([supplementary files](https://pmc.ncbi.nlm.nih.gov/articles/PMC4343047/)). <details>
    <summary>Paper</summary>
    Cheng, Yong, Zhihai Ma, Bong-Hyun Kim, Weisheng Wu, Philip Cayting, Alan P. Boyle, Vasavi Sundaram, et al. “Principles of Regulatory Information Conservation between Mouse and Human.” *Nature* 515, no. 7527 (November 20, 2014): 371–75. https://doi.org/10.1038/nature13985.
</details>

- CTCF code, characterization of CTCF motifs at ~50,000 sites in mouse primary B lymphocytes. Zinc fingers (ZFs) 4-7 anchor CTCF to ~80% of targets containing the core motif. Nonconserved flanking sequences are recognized by ZFs 1-2 and ZFs 8-11 clusters, which also stabilize CTCF. ZFs 9-11 associate with a second conserved upstream motif at ~15% of sites. A conserved downstream motif destabilizes CTCF occupancy. [mm9 coordinates of the core and auxiliary motifs](https://figshare.com/articles/dataset/CTCF_core_and_auxiliary_motives_described_in_Nakahashi_et_al_A_genome-wide_map_of_CTCF_multivalency_redefines_the_CTCF_code_/7228733). [GSE33819](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE33819) <details>
    <summary>Paper</summary>
    Nakahashi, Hirotaka, Kyong-Rim Kieffer Kwon, Wolfgang Resch, Laura Vian, Marei Dose, Diana Stavreva, Ofir Hakim, et al. “A Genome-Wide Map of CTCF Multivalency Redefines the CTCF Code.” *Cell Reports* 3, no. 5 (May 2013): 1678–89. https://doi.org/10.1016/j.celrep.2013.04.024.
</details>

- CTCF binding sites across 38 ENCODE cell lines, cell type-specific (found in one cell line), common (2-37), and ubiquitous (all 38). In K562, 6% are cell type-specific, 66% are common, and 28% are ubiquitous. CTCF binding correlates with strong enhancers, active promoters, and gene expression, sites cluster together, are highly conserved, unmethylated, colocalize with open chromatin, are enriched at euchromatin and TAD boundaries, and correlate with replication timing. <details>
    <summary>Paper</summary>
    Chen, Hebing, Yao Tian, Wenjie Shu, Xiaochen Bo, and Shengqi Wang. “Comprehensive Identification and Annotation of Cell Type-Specific and Ubiquitous CTCF-Binding Sites in the Human Genome.” *PLoS ONE* 7, no. 7 (July 19, 2012): e41374. https://doi.org/10.1371/journal.pone.0041374.
</details>

- ChIP-seq data for CTCF from mouse, macaque, and dog livers. <details>
    <summary>Paper</summary>
    Schmidt, Dominic, Petra C. Schwalie, Michael D. Wilson, Benoit Ballester, Ângela Gonçalves, Claudia Kutter, Gordon D. Brown, Aileen Marshall, Paul Flicek, and Duncan T. Odom. “Waves of Retrotransposon Expansion Remodel Genome Organization and CTCF Binding in Multiple Mammalian Lineages.” *Cell* 148, no. 1–2 (January 2012): 335–48. https://doi.org/10.1016/j.cell.2011.11.058.
</details>

- Oriented CTCF sites for GM12878, `GM12878_CTCF_orientation.bed`, from [Aiden lab](https://aidenlab.org/data.html). The [direct link](https://hicfiles.s3.amazonaws.com/external/GM12878_CTCF_orientation.bed) currently denies access.

- Mouse ENCODE/LICR ChIP-seq data, including mESCs: CTCF and other transcription factors, [GSE36027](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE36027), and histone modifications, [GSE31039](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE31039).

- Mouse Hi-C and CTCF data from the [Ren lab](https://web.archive.org/web/20210806025227/http://chromosome.sdsc.edu/mouse/download.html) (archived copy).

- [Cistrome DB](https://cistrome.org/db/) - all available CTCF datasets. Need to select relevant tissue-specific marks.

# Other transcription factors

- Comparison of CTCF and its paralog CTCFL (BORIS), aberrantly expressed in many cancers. Auxin-inducible degron mESCs expressing CTCF, CTCFL, both, or CTCF-CTCFL chimeras. CTCF and CTCFL sites partially overlap. CTCF-only sites have a preference for intronic and intergenic regions, while CTCFL-only sites favor promoters. CTCFL sites have less of a requirement for the "A" base in the triplet bound by ZF7 and more for "C" in the triplet bound by ZF4. The N terminus of CTCF interacts with cohesin, explaining the convergence rule, while CTCFL does not interact with cohesin (RAD21) and does not form TAD boundaries. ChIP-seq, RNA-seq, Hi-C (Arima), [GSE140363](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE140363). <details>
    <summary>Paper</summary>
    Nishana, Mayilaadumveettil, Caryn Ha, Javier Rodriguez-Hernaez, Ali Ranjbaran, Erica Chio, Elphege P. Nora, Sana B. Badri, et al. “Defining the Relative and Combined Contribution of CTCF and CTCFL to Genomic Regulation.” *Genome Biology* 21, no. 1 (May 11, 2020): 108. https://doi.org/10.1186/s13059-020-02024-0.
</details>

- Combinations of histone marks, {H3K36me3, H3K4me1, H3K4me3, H3K9me3} and {H3K4me3, H3K79me2, H3K27ac, H3K9me3, H3K36me3, H4K20me1}, are predictive of TADs across cell types and species, without the use of Hi-C data. nTDP, a semi-nonparametric model based on Bernstein polynomials. <details>
    <summary>Paper</summary>
    Sefer, Emre, and Carl Kingsford. “Semi-Nonparametric Modeling of Topological Domain Formation from Epigenetic Data.” *Algorithms for Molecular Biology* 14, no. 1 (March 5, 2019): 4. https://doi.org/10.1186/s13015-019-0142-y.
</details>

- YY1 is a structural regulator of enhancer-promoter loops, analogous to CTCF. It binds active enhancers and promoters and forms dimers. Deletion of YY1 binding sites or depletion of YY1 disrupts enhancer-promoter loops and gene expression. YY1 HiChIP in three human cell types, H3K27ac HiChIP in mESCs before and after YY1 depletion. Data at [GSE99521](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE99521). <details>
    <summary>Paper</summary>
    Weintraub, Abraham S., Charles H. Li, Alicia V. Zamudio, Alla A. Sigova, Nancy M. Hannett, Daniel S. Day, Brian J. Abraham, et al. “YY1 Is a Structural Regulator of Enhancer-Promoter Loops.” *Cell* 171, no. 7 (December 2017): 1573–1588.e28. https://doi.org/10.1016/j.cell.2017.11.008.
</details>

- Histone mark overlap at boundaries - expected enrichment in H3K4me3, depletion in H3K4me1, Figure 3B in the HiTAD paper. Dixon's observations of H3K4me3, H3K27ac enrichment at TAD boundaries, depletion of H3K9me3, H3K27me3 enriched across resolutions. Genes, especially housekeeping, are enriched near TAD boundaries. High- and extreme occupancy target regions (TF binding) are also enriched. CTCF enrichment is general. See also [Malik and Patro, 2019](https://doi.org/10.1109/TCBB.2018.2851200). <details>
    <summary>Paper</summary>
    Wang, Xiao-Tao, Wang Cui, and Cheng Peng. “HiTAD: Detecting the Structural and Functional Hierarchies of Topologically Associating Domains from Chromatin Interactions.” *Nucleic Acids Research* 45, no. 19 (November 2, 2017): e163. https://doi.org/10.1093/nar/gkx735.
</details>

- In addition to CTCF, domain boundaries are associated with ZNF143, YY1, DNase, H3K36me3, TSSs, RNA Pol II, SP1, ZNF274, and SIX5. <details>
    <summary>Paper</summary>
    Hong, Seungpyo, and Dongsup Kim. “Computational Characterization of Chromatin Domain Boundary-Associated Genomic Elements.” *Nucleic Acids Research* 45, no. 18 (October 13, 2017): 10403–14. https://doi.org/10.1093/nar/gkx738.
</details>

- CEBPB, CMYC, CTCF, JUND, MAFK, P300, POL2, POLR2A, RAD21, SMC3, TAF1, and TBP for hESCs, and CEBPB, CTCF, MAFK, POLR2A, and RAD21 for IMR90, ENCODE narrow peaks used in the Arboretum-Hi-C paper. <details>
    <summary>Paper</summary>
    Fotuhi Siahpirani, Alireza, Ferhat Ay, and Sushmita Roy. “A Multi-Task Graph-Clustering Approach for Chromosome Conformation Capture Data Sets Identifies Conserved Modules of Chromosomal Interactions.” *Genome Biology* 17, no. 1 (May 27, 2016): 114. https://doi.org/10.1186/s13059-016-0962-8.
</details>

- Four members of the cohesin complex: STAG2, SMC3, SMC1A, and RAD21. <details>
    <summary>Paper</summary>
    Corces, M. Ryan, and Victor G. Corces. “The Three-Dimensional Cancer Genome.” *Current Opinion in Genetics & Development* 36 (February 2016): 1–7. https://doi.org/10.1016/j.gde.2016.01.002.
</details>

# Housekeeping genes

- Stably expressed (housekeeping) genes from single-cell RNA-seq, human and mouse. The [scHK](http://shiny.maths.usyd.edu.au/scHK/) web app is currently not responding, the gene lists are available as `segList` in the [scMerge](https://bioconductor.org/packages/scMerge/) R package. <details>
    <summary>Paper</summary>
    Lin, Yingxin, Shila Ghazanfar, Dario Strbenac, Andy Wang, Ellis Patrick, David M. Lin, Terence Speed, Jean Y. H. Yang, and Pengyi Yang. “Evaluating Stably Expressed Genes in Single Cells.” *GigaScience* 8, no. 9 (September 2019): giz106. https://doi.org/10.1093/gigascience/giz106.
</details>

- Human housekeeping genes, [downloadable lists](https://www.tau.ac.il/~elieis/HKG/), [HK_genes.txt](https://www.tau.ac.il/~elieis/HKG/HK_genes.txt). <details>
    <summary>Paper</summary>
    Eisenberg, Eli, and Erez Y. Levanon. “Human Housekeeping Genes, Revisited.” *Trends in Genetics* 29, no. 10 (October 2013): 569–74. https://doi.org/10.1016/j.tig.2013.05.010.
</details>

# References

- LATS kinases (LATS1/2, Hippo pathway) phosphorylate CTCF in the zinc finger (ZF) linkers and disable its DNA binding activity. Cellular stress induces CTCF ZF linker phosphorylation, leading to dissociation of CTCF from specific sites containing LATS signaling (YAP) target genes. YAP is required for both CTCF phosphorylation and the loss of binding at YAP target genes. Overall model in Figure 6. Knockdown of CTCF, LATS1/2, YAP, CRISPR deletion of a CTCF binding site, 3C experiments, HEK293 and MCF7 cells. CUT&RUN data at [GSE114319](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE114319). <details>
    <summary>Paper</summary>
    Luo, Huacheng, Qin Yu, Yang Liu, Ming Tang, Mingwei Liang, Dingpeng Zhang, Tsan Sam Xiao, et al. “LATS Kinase–Mediated CTCF Phosphorylation and Selective Loss of Genomic Binding.” *Science Advances* 6, no. 8 (February 21, 2020): eaaw4651. https://doi.org/10.1126/sciadv.aaw4651.
</details>

- CTCF-RNA interactions are needed for CTCF-mediated genome organization. Inhibition of transcription or mutations in the RNA-binding zinc fingers ZF1 or ZF10 reduce CTCF binding to chromatin, disrupting loops, insulation, and gene expression. ChIP-seq, RNA-seq, 5C, and Hi-C in mESCs, [GSE125595](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125595). <details>
    <summary>Paper</summary>
    Saldaña-Meyer, Ricardo, Javier Rodriguez-Hernaez, Thelma Escobar, Mayilaadumveettil Nishana, Karina Jácome-López, Elphege P. Nora, Benoit G. Bruneau, et al. “RNA Interactions Are Essential for CTCF-Mediated Genome Organization.” *Molecular Cell* 76, no. 3 (November 2019): 412–422.e5. https://doi.org/10.1016/j.molcel.2019.08.015.
</details>

- <a name="cncdriver">[CNCDriver](https://github.com/khuranalab/CNCDriver)</a> (Cornell Non-Coding Driver) - a computational method to detect cancer driver mutations at CTCF insulators, 1,962 whole genomes from 21 cancer types. Insulators from ChIA-PET data, conserved in at least four of five cell lines (GM12878, K562, Jurkat, MCF-7, HeLa-S3). Functional impact estimated using FunSeq2. 21 insulators show signals of positive selection (Table 1, hg19 coordinates). A375 CTCF ChIP-seq data at [GSE128346](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE128346). <details>
    <summary>Paper</summary>
    Liu, Eric Minwei, Alexander Martinez-Fundichely, Bianca Jay Diaz, Boaz Aronson, Tawny Cuykendall, Matthew MacKay, Priyanka Dhingra, et al. “Identification of Cancer Drivers at CTCF Insulators in 1,962 Whole Genomes.” *Cell Systems* 8, no. 5 (May 2019): 446–455.e8. https://doi.org/10.1016/j.cels.2019.04.001.
</details>

- CTCF binding is not the only mechanism of TAD boundary formation. Deletion of the Firre locus with ~15 CTCF sites, or its ectopic insertion, does not alter TADs, but the deletion disrupts the super-loop of the inactive X chromosome. Hi-C in mouse embryonic fibroblasts and mESCs, [GSE98632](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE98632). <details>
    <summary>Paper</summary>
    Barutcu, A. Rasim, Philipp G. Maass, Jordan P. Lewandowski, Catherine L. Weiner, and John L. Rinn. “A TAD Boundary Is Preserved upon Deletion of the CTCF-Rich Firre Locus.” *Nature Communications* 9, no. 1 (April 13, 2018): 1444. https://doi.org/10.1038/s41467-018-03614-0.
</details>

- Characterizing TAD boundaries by strength. Two-dimensional lasso to improve reproducibility of Hi-C matrices, performs similarly to [HiCRep](https://github.com/mdozmorov/HiC_tools#hicrep) smoothing. Five hierarchical categories of TAD boundaries, higher insulation score is associated with higher CTCF signal. Strong TAD boundaries insulate super-enhancers and are co-duplicated with them in cancer. ICE normalization, caICB correction for copy number variation, stratum-adjusted correlation coefficient, HiCRatio insulation score. An extension of [HiC-Bench](https://github.com/mdozmorov/HiC_tools#hic-bench). Supplementary Data 1 - Hi-C and ChIP-seq datasets used. <details>
    <summary>Paper</summary>
    Gong, Yixiao, Charalampos Lazaris, Theodore Sakellaropoulos, Aurelie Lozano, Prabhanjan Kambadur, Panagiotis Ntziachristos, Iannis Aifantis, and Aristotelis Tsirigos. “Stratification of TAD Boundaries Reveals Preferential Insulation of Super-Enhancers by Strong Boundaries.” *Nature Communications* 9, no. 1 (February 7, 2018): 542. https://doi.org/10.1038/s41467-018-03017-1.
</details>

- Auxin-inducible CTCF degradation time course (up to 4 days) in mESCs, ChIP-seq, RNA-seq, and Hi-C (untreated, 2 days, and 2 days after washout). TAD insulation and loops between CTCF sites are lost, less than 20% of TAD boundaries remain unaffected. A/B compartments and H3K27me3 spreading are largely unaffected. The number of dysregulated genes grows from 370 (day 1) to 4,996 (day 4), longer depletion slows proliferation. [GSE98671](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE98671) <details>
    <summary>Paper</summary>
    Nora, Elphège P., Anton Goloborodko, Anne-Laure Valton, Johan H. Gibcus, Alec Uebersohn, Nezar Abdennur, Job Dekker, Leonid A. Mirny, and Benoit G. Bruneau. “Targeted Degradation of CTCF Decouples Local Insulation of Chromosome Domains from Genomic Compartmentalization.” *Cell* 169, no. 5 (May 2017): 930–944.e22. https://doi.org/10.1016/j.cell.2017.05.004.
</details>

- Deletion of CTCF binding sites at topological boundaries of the HoxA and HoxC clusters causes chromatin reorganization, gene misregulation, and homeotic transformations in mice. Motor neuron differentiation system. 5C on Hox regions, insulation score to detect boundaries. [GSE83124](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE83124) <details>
    <summary>Paper</summary>
    Narendra, Varun, Milica Bulajić, Job Dekker, Esteban O. Mazzoni, and Danny Reinberg. “CTCF-Mediated Topological Boundaries during Development Foster Appropriate Gene Regulation.” *Genes & Development* 30, no. 24 (December 15, 2016): 2657–62. https://doi.org/10.1101/gad.288324.116.
</details>

- IDH mutant gliomas. Reduced CTCF binding due to hypermethylation of its sites causes loss of insulation between topological domains and upregulation of PDGFRA by permitting its interaction with an enhancer. PDGFRA-FIP1L1 expression correlates despite an intervening boundary in IDH mutant but not wild-type gliomas. A demethylating agent partially restores insulation, CRISPR disruption of the CTCF motif in wild-type cells upregulates PDGFRA. ChIP-seq data at [GSE70991](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70991). <details>
    <summary>Paper</summary>
    Flavahan, William A., Yotam Drier, Brian B. Liau, Shawn M. Gillespie, Andrew S. Venteicher, Anat O. Stemmer-Rachamimov, Mario L. Suvà, and Bradley E. Bernstein. “Insulator Dysfunction and Oncogene Activation in IDH Mutant Gliomas.” *Nature* 529, no. 7584 (January 2016): 110–14. https://doi.org/10.1038/nature16490.
</details>

- <a name="dewit2015">CTCF forward-reverse (convergent) orientation is needed to form loops.</a> Good introduction about TADs, boundaries, gene coexpression. <details>
    <summary>Paper</summary>
    de Wit, Elzo, Erica S. M. Vos, Sjoerd J. B. Holwerda, Christian Valdes-Quezada, Marjon J. A. M. Verstegen, Hans Teunissen, Erik Splinter, Patrick J. Wijchers, Peter H. L. Krijger, and Wouter de Laat. “CTCF Binding Polarity Determines Chromatin Looping.” *Molecular Cell* 60, no. 4 (November 2015): 676–84. https://doi.org/10.1016/j.molcel.2015.09.023.
</details>

- CRISPR inversion of CTCF sites changes the direction of chromatin looping and alters gene expression, protocadherin and beta-globin loci. The location and relative orientation of CTCF sites determine the specificity of enhancer-promoter loops. SK-N-SH Hi-C, two replicates, [GSE71072](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE71072). <details>
    <summary>Paper</summary>
    Guo, Ya, Quan Xu, Daniele Canzio, Jia Shou, Jinhuan Li, David U. Gorkin, Inkyung Jung, et al. “CRISPR Inversion of CTCF Sites Alters Genome Topology and Enhancer/Promoter Function.” *Cell* 162, no. 4 (August 2015): 900–910. https://doi.org/10.1016/j.cell.2015.07.038.
</details>

- <a name="vietrirudan2015">CTCF role in chromatin structure.</a> Convergent orientation is important. CTCF sites and TAD boundaries are conserved across organisms. Short mention of CTCF orientation detection with MEME. <details>
    <summary>Paper</summary>
    Vietri Rudan, Matteo, Christopher Barrington, Stephen Henderson, Christina Ernst, Duncan T. Odom, Amos Tanay, and Suzana Hadjur. “Comparative Hi-C Reveals That CTCF Underlies Evolution of Chromosomal Domain Architecture.” *Cell Reports* 10, no. 8 (March 2015): 1297–1309. https://doi.org/10.1016/j.celrep.2015.02.004.
</details>

- Hierarchical structure of TADs and its reorganization during differentiation of mouse ESCs into neural progenitor cells, 5C of seven genomic loci, TADs detected using HMM. CTCF/cohesin (Smc1) mark constitutive long-range interactions, Mediator (Med12)/cohesin mark short-range enhancer-promoter interactions within and between larger subdomains. Megabase-scale TADs are conserved, submegabase subdomains are dynamic and cell type-specific. [GSE36203](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE36203) <details>
    <summary>Paper</summary>
    Phillips-Cremins, Jennifer E., Michael E.G. Sauria, Amartya Sanyal, Tatiana I. Gerasimova, Bryan R. Lajoie, Joshua S. K. Bell, Chin-Tong Ong, et al. “Architectural Protein Subclasses Shape 3D Organization of Genomes during Lineage Commitment.” *Cell* 153, no. 6 (June 2013): 1281–95. https://doi.org/10.1016/j.cell.2013.04.053.
</details>

