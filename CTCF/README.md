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

- CTCF in human (ENCODE GM12878 and K562 cells) and mouse (MEL and CH12 cells), data in Table S2 ([supplementary files](https://pmc.ncbi.nlm.nih.gov/articles/PMC4343047/)). <details>
    <summary>Paper</summary>
    Cheng, Yong, Zhihai Ma, Bong-Hyun Kim, Weisheng Wu, Philip Cayting, Alan P. Boyle, Vasavi Sundaram, et al. “Principles of Regulatory Information Conservation between Mouse and Human.” *Nature* 515, no. 7527 (November 20, 2014): 371–75. https://doi.org/10.1038/nature13985.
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

- <a name="dewit2015">CTCF forward-reverse (convergent) orientation is needed to form loops.</a> Good introduction about TADs, boundaries, gene coexpression. <details>
    <summary>Paper</summary>
    de Wit, Elzo, Erica S. M. Vos, Sjoerd J. B. Holwerda, Christian Valdes-Quezada, Marjon J. A. M. Verstegen, Hans Teunissen, Erik Splinter, Patrick J. Wijchers, Peter H. L. Krijger, and Wouter de Laat. “CTCF Binding Polarity Determines Chromatin Looping.” *Molecular Cell* 60, no. 4 (November 2015): 676–84. https://doi.org/10.1016/j.molcel.2015.09.023.
</details>

- <a name="vietrirudan2015">CTCF role in chromatin structure.</a> Convergent orientation is important. CTCF sites and TAD boundaries are conserved across organisms. Short mention of CTCF orientation detection with MEME. <details>
    <summary>Paper</summary>
    Vietri Rudan, Matteo, Christopher Barrington, Stephen Henderson, Christina Ernst, Duncan T. Odom, Amos Tanay, and Suzana Hadjur. “Comparative Hi-C Reveals That CTCF Underlies Evolution of Chromosomal Domain Architecture.” *Cell Reports* 10, no. 8 (March 2015): 1297–1309. https://doi.org/10.1016/j.celrep.2015.02.004.
</details>
