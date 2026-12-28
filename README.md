# Hi-C data

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) [![PR's Welcome](https://img.shields.io/badge/PRs-welcome-brightgreen.svg?style=flat)](http://makeapullrequest.com) 

A (continuously updated) collection of references to Hi-C data and papers. Predominantly human/mouse Hi-C data, with replicates. Please, [contribute and get in touch](CONTRIBUTING.md)! See [MDmisc notes](https://github.com/mdozmorov/MDmisc_notes) for other programming and genomics-related notes.

<!-- START doctoc generated TOC please keep comment here to allow auto update -->
<!-- DON'T EDIT THIS SECTION, INSTEAD RE-RUN doctoc TO UPDATE -->

- [Large collections](#large-collections)
  - [4D Nucleome](#4d-nucleome)
  - [Lieberman-Aiden lab](#lieberman-aiden-lab)
  - [Leonid Mirny lab](#leonid-mirny-lab)
  - [Bing Ren lab](#bing-ren-lab)
  - [Feng Yue lab](#feng-yue-lab)
- [Cancer](#cancer)
  - [BRCA](#brca)
- [Tissue-specific](#tissue-specific)
  - [ENCODE](#encode)
  - [Brain](#brain)
  - [Cell lines](#cell-lines)
  - [Non-human data](#non-human-data)
- [Differential Hi-C](#differential-hi-c)
- [Timecourse Hi-C](#timecourse-hi-c)
- [Capture Hi-C](#capture-hi-c)
- [Single-cell Hi-C](#single-cell-hi-c)
- [Micro-C](#micro-c)
- [GAM](#gam)
- [Imaging](#imaging)
- [CTCF](#ctcf)
- [Integrative Hi-C](#integrative-hi-c)
- [Misc](#misc)

<!-- END doctoc generated TOC please keep comment here to allow auto update -->

# Large collections

- <a name="loopcatalog">[Loop Catalog](https://loopcatalog.lji.org/)</a> - HiChIP loop calls for over 1000 human and mouse samples across 152 studies and 44 high-resolution Hi-C samples. Uniform processing with HiC-Pro, loops called with the PeakInferHiChIP.sh utility function of FitHiChIP. Some samples have associated ChIP-seq data. Motif enrichment analysis, region interaction network analysis. Integrated GWAS variants from [CAUSALdb](http://www.mulinlab.org/causaldb/browse.html) (SNP-to-gene linking, SGL). WashU-like visualization. <details>
    <summary>Paper</summary>
    Reyna, Joaquin, Kyra Fetter, Romeo Ignacio, Cemil Can Ali Marandi, Astoria Ma, Nikhil Rao, Zichen Jiang, Daniela Salgado Figueroa, Sourya Bhattacharyya, and Ferhat Ay. “Loop Catalog: A Comprehensive HiChIP Database of Human and Mouse Samples.” *Genome Biology* 26, no. 1 (June 20, 2025): 175. https://doi.org/10.1186/s13059-025-03615-5.
</details>

- Catalog of TADs and TAD boundaries in human lymphoblastoid cell lines (LCLs). Investigating the impact of structural variants (SVs) on TAD boundaries. 14,764 TAD boundaries and 18,865 TADs, including 4596 sub-TADs, called with Arrowhead and Insulation Score (also DomainCaller, SpectralTAD). Hi-C data from 44 individuals from the 1000 Genomes project (different ancestries), merged, the Hi-C contact map at 300bp resolution. 185 SVs (TAD–SVs), enriched (permutation) within ENCODE cCREs (enhancers, promoters). Also includes loops (HICCUPS) and compartments (fanc compartments). hg38 coordinates. [GitHub](https://github.com/shilab/Hi-C-integrative-catalog), [Hi-C .hic individual and merged data](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC2/working/20230515_Shi_hic_files/). [BED files](https://github.com/shilab/Hi-C-integrative-catalog/tree/catalog).
```
    2485 All_Compartment_domain_v1.bed
   28341 All_Loop_domains_v1.bed
     186 All_TAD_SV_v1.bed
   14765 All_TAD_boundary_5kb_v1.bed
   18866 All_TAD_cutoff_v1.bed
```
<details>
<summary>Supplementary Data</summary>

- [Supplementary Data](https://pmc.ncbi.nlm.nih.gov/articles/PMC11694747/) and [BED files (ZIP)](https://github.com/shilab/Hi-C-integrative-catalog/archive/refs/heads/catalog.zip), downloaded locally in `data/Li_2024_TADs` (not stored in this repository)
  - [`Supplemental_Table_S2.xlsx`](https://pmc-oa-opendata.s3.amazonaws.com/PMC11694747.1/Supplemental_Table_S2.xlsx) - BED coordinates of 18,865 TADs, "chr", "TAD_Start", "TAD_End".
  - [`Supplemental_Table_S3.xlsx`](https://pmc-oa-opendata.s3.amazonaws.com/PMC11694747.1/Supplemental_Table_S3.xlsx) - 14,764 TAD boundary locations of the Integrative Catalog. 5kb resolution, "boundary_start", "boundary_end", "boundary_score"
  - [`Supplemental_Table_S4.xlsx`](https://pmc-oa-opendata.s3.amazonaws.com/PMC11694747.1/Supplemental_Table_S4.xlsx) - The comparison between our Integrative Catalog of TADs and the published TADs of human GM12878 released by ENCODE 

|                         | LCLs catalog | GM12878 (Rao, et al) |
|-------------------------|--------------|----------------------|
| Calling resolution (kb) | 5            | 5                    |
| TAD_min_size (kb)       | 20           | 60                   |
| TAD_max_size (kb)       | 7265         | 3310                 |
| TAD_mean_size (kb)      | 281.56       | 264.48               |
| TAD_median_size (kb)    | 150          | 185                  |
| TAD_number_count        | 18,865       | 10,044               |

  - [`Supplemental_Table_S5.xlsx`](https://pmc-oa-opendata.s3.amazonaws.com/PMC11694747.1/Supplemental_Table_S5.xlsx) - Summary statistics of the SV association tests with boundary scores, deletions and insertions

</details>

<details>
<summary>Paper</summary>

Li, Chong, Marc Jan Bonder, Sabriya Syed, Matthew Jensen, Human Genome Structural Variation Consortium (HGSVC), HGSVC Functional Analysis Working Group, Mark B. Gerstein, et al. “An Integrative TAD Catalog in Lymphoblastoid Cell Lines Discloses the Functional Impact of Deletions and Insertions in Human Genomes.” *Genome Research* 34, no. 12 (December 2024): 2304–18. https://doi.org/10.1101/gr.279419.124.

</details>

- <a name="hichipdb">[HiChIPdb](http://health.tsinghua.edu.cn/hichipdb/)</a> - database of H3K27ac HiChIP experiments, human. 200 high-throughput HiChIP samples across 108 cell types. Interactions annotated with regulatory genes and GWAS catalog SNPs. Uniform processing with HiC-Pro, hg19, loop calling with FitHiChIP and Hichipper. [Download](http://health.tsinghua.edu.cn/hichipdb/download.php) of factor-specific and total data. Anchor data: id,anchor,annotation,symbol,ensembl,entrezID,description,geneDistance,geneChr,geneStart,geneEnd,geneLength,geneStrand,snp,snpAllele,snpChrom,snpPosition. Loop data: id,anchor1ID,anchor1,anchor1Symbol,anchor1SnpAllele,anchor1Snp,anchor2ID,anchor2,anchor2Symbol,anchor2SnpAllele,anchor2Snp,count,qValue,normCount,geoID,sampleID,ChIP,tissue,organ,cellLine,pipeline. <details>
    <summary>Paper</summary>
    Zeng, Wanwen, Qiao Liu, Qijin Yin, Rui Jiang, and Wing Hung Wong. “HiChIPdb: A Comprehensive Database of HiChIP Regulatory Interactions.” *Nucleic Acids Research* 51, no. D1 (January 6, 2023): D159–D166. https://doi.org/10.1093/nar/gkac859.
</details>

- <a name="tadkb">[TADKB](http://dna.cs.miami.edu/TADKB/)</a> - TAD database for 11 cell types, human (GM12878, HMEC, NHEK, IMR90, KBM7, K562, and HUVEC) and mouse (CH12-LX, ES, NPC, and CN). Information about genes and lncRNAs in each TAD. 3D structures for each TAD, classification of TADs by structural similarity. Browsing by coordinate, family, across cell types, search for genes. [Download](http://dna.cs.miami.edu/TADKB/) of TAD coordinates (hg19, space-separated) ([archived copy](https://web.archive.org/web/20191022083615/http://dna.cs.miami.edu/TADKB/)). <details>
    <summary>Paper</summary>
    Liu, Tong, Jacob Porter, Chenguang Zhao, Hao Zhu, Nan Wang, Zheng Sun, Yin-Yuan Mo, and Zheng Wang. “TADKB: Family Classification and a Knowledge Base of Topologically Associating Domains.” *BMC Genomics* 20, no. 1 (March 14, 2019): 217. https://doi.org/10.1186/s12864-019-5551-2.
</details>

- <a name="gitar">[GITAR: An Open Source Tool for Analysis and Visualization of Hi-C Data](https://www.genomegitar.org/processed-data.html)</a> - Includes a large collection of standardized processed data from [4D Nucleome](#4dnportal). 20 hg38 and 2 mm10 datasets normalized by the Yaffe-Tanay method, downloadable, include directionality index, HMM states, TAD analysis results. Text and HDF5 formats. https://www.genomegitar.org/processed-data.html <details>
    <summary>Paper</summary>
    Calandrelli, Riccardo, Qiuyang Wu, Jihong Guan, and Sheng Zhong. “GITAR: An Open Source Tool for Analysis and Visualization of Hi-C Data.” *Genomics, Proteomics & Bioinformatics* 16, no. 5 (October 2018): 365–72. https://doi.org/10.1016/j.gpb.2018.06.006.
</details>

- <a name="chorogenome">[Chorogenome](http://chorogenome.ie-freiburg.mpg.de:5003/)</a> resource - processed data (Hi-C, ChIP-seq) for Drosophila, mouse, and human ([archived copy](https://web.archive.org/web/20260125061145/http://chorogenome.ie-freiburg.mpg.de:5003/)). <details>
    <summary>Paper</summary>
    Ramírez, Fidel, Vivek Bhardwaj, Laura Arrigoni, Kin Chung Lam, Björn A. Grüning, José Villaveces, Bianca Habermann, Asifa Akhtar, and Thomas Manke. “High-Resolution TADs Reveal DNA Sequences Underlying Genome Organization in Flies.” *Nature Communications* 9, no. 1 (January 15, 2018): 189. https://doi.org/10.1038/s41467-017-02525-w.
</details>

- <a name="3div">[3DIV](http://3div.kr/)</a> - database of uniformly processed Hi-C, Capture Hi-C, Cancer Hi-C datasets, over 80 human cell/tissue types. Bait-centric (SNP rsID, gene name, hg19 coordinates) visualization of long-range interactions in the context of epigenomic (histone, enhancers) signals, numerical results. Custom BWA-MEM pipeline, bias and distance effects removed. hg19 coordinates of significant interactions, with annotations, are available for FTP download, http://3div.kr/download. `ncftp -u "ftp_3div" -p "3div" ftp.kobic.re.kr`, [3div_Read_me.xlsx](data/3div_Read_me.xlsx) <details>
    <summary>Paper</summary>
    Yang, Dongchan, Insu Jang, Jinhyuk Choi, Min-Seo Kim, Andrew J. Lee, Hyunwoong Kim, Junghyun Eom, Dongsup Kim, Inkyung Jung, and Byungwook Lee. “3DIV: A 3D-Genome Interaction Viewer and Database.” *Nucleic Acids Research* 46, no. D1 (January 4, 2018): D52–D57. https://doi.org/10.1093/nar/gkx1017.
</details>

- <a name="4dgenome">[4DGenome](https://4dgenome.research.chop.edu/)</a> - 3D significant interactions, from different literature sources ([archived copy](https://web.archive.org/web/20231223024328/https://4dgenome.research.chop.edu/)). <details>
    <summary>Paper</summary>
    Teng, Li, Bing He, Jiahui Wang, and Kai Tan. “4DGenome: A Comprehensive Database of Chromatin Interactions.” *Bioinformatics* 31, no. 15 (August 1, 2015): 2560–64. https://doi.org/10.1093/bioinformatics/btv158.
</details>

## 4D Nucleome

- <a name="4dnportal">[4D Nucleome Data Portal](https://data.4dnucleome.org/)</a> - 3D genomics and microscopy data, uniformly processed, integrative visualization in [HiGlass](https://higlass.io/), comparative functionality. Browse by type (sequencing, microscopy) or publication. Data are in [three tiers](https://web.archive.org/web/20180628012105/https://www.4dnucleome.org/cell-lines.html): Tier 1 (H1-ESC, GM12878, IMR90, HFF-hTERT (clone 6), and WTC-11), Tier 2 and untiered. Overview of first and second phases of the 4DN project. Other repositories that host Hi-C and similar datasets include the ENCODE portal, NCBI's GEO and EMBL-EBI’s ArrayExpress. [4D Nucleome Browser](https://github.com/mdozmorov/HiC_tools#nucleomebrowser) for integrative and multimodal data navigation.
    - [Table 1](https://www.nature.com/articles/s41467-022-29697-4/tables/1) - Genomic assay types in the 4D Nucleome Data Portal. Chromatin conformation data (In situ, dilution Hi-C, Micro-C, DNase Hi-C, Hi-C 3.0, Capture Hi-C, TCC, single-cell variants, SPRITE, GAM), and related sequencing data (ChIA-PET, ChIA-Drop, PLAC-seq, ChIP-seq, CUT&RUN, Repli-seq, MARGI (RNA-chromatin interactions), others). 
    - [High-resolution Hi-C datasets](https://data.4dnucleome.org/resources/data-collections/high-resolution-hic-datasets), over 1 billion read pairs. [cooltools](https://github.com/open2c/cooltools) processing, .cool and .mcool formats, A/B compartments and TAD boundaries (insulation score) detected using [domain calling pipelines](https://data.4dnucleome.org/resources/data-analysis/insulation_compartment_scores). 
    - [Microscopy datasets](https://data.4dnucleome.org/microscopy-data-overview) - standard FISH (DNA or RNA), multi-loci FISH, high-throughput FISH, dynamic single particle tracking, ChromEMT, OptoDroplet. 
    - [Table 2](https://www.nature.com/articles/s41467-022-29697-4/tables/2) - All 4D Nucleome analysis pipelines, in CWL, WDL, available on Docker Hub. Alignment with BWA MEM with the -SP5M option. [PairsQC](https://github.com/4dn-dcic/pairsqc) - QC report for Hi-C pairs files. [Hi-C processing pipeline](https://data.4dnucleome.org/resources/data-analysis/hi_c-processing-pipeline).
    - [4DN Visualization Workspace](https://data.4dnucleome.org/tools/visualization)

    <details>
    <summary>Paper</summary>

    Reiff, Sarah B., Andrew J. Schroeder, Koray Kırlı, Andrea Cosolo, Clara Bakker, Luisa Mercado, Soohyun Lee, et al. “The 4D Nucleome Data Portal as a Resource for Searching and Visualizing Curated Nucleomics Data.” *Nature Communications* 13, no. 1 (May 2, 2022): 2365. https://doi.org/10.1038/s41467-022-29697-4.
    </details>

- H1 embryonic stem cells (H1 cells) and immortalized foreskin fibroblasts (HFFc6 cells). Analysis of 3D assays (Hi-C, Micro-C, SPRITE, GAM), targeted technologies (ChIA-PET PolII and CTCF, PLAC-seq H3K4me3), submuclear positioning (TSA-seq, DamID). Integrative analysis, together with DNA sequence, gene expression, histone marks, DNA replication timing, single-cell Hi-C, imaging. Datasets differ (Micro-C has the largest dynamic range, SPRITE/GAM - smallest; CTCF ChIA-PET captures insulator loops, PolII ChIA-PET and H3K4me3 PLAC-seq - poised promoters, enhancers, transcription-related loops), complement each other. TAD/Loop prediction (insulation score, 3dNetMod, HiCCUPS, Peakachu) and validation. Loops are not created equal, six loop clusters, CTCF bound and unbound. 10 SPIN states for spatial compartmentalization, their association with histone marks, chromatin-associated RNA (iMARGI technology). TADs vary in scHi-C but are concordant with bulk. Integration of A/B compartments, SPIN states, TADs, subTADs, loops, association with replication timing. 3D structure reconstruction. New data: [loop calls](https://doi.org/10.5281/zenodo.17451616), [SPIN state annotations](https://data.4dnucleome.org/joint-analysis#spin-states), 3D models and 3D structure feature profiles. <details>
    <summary>Paper</summary>
    Dekker, Job, Betul Akgol Oksuz, Yang Zhang, Ye Wang, Miriam K. Minsk, Shuzhen Kuang, Liyan Yang, et al. “An Integrated View of the Structure and Function of the Human 4D Nucleome.” *Nature* 649, no. 8097 (January 15, 2026): 759–76. https://doi.org/10.1038/s41586-025-09890-3.
</details>

## Lieberman-Aiden lab

All Hi-C data released by the Lieberman-Aiden group. Links to Amazon storage and GEO studies. http://aidenlab.org/data.html

- A/B compartment investigation at ultra-high resolution (500bp, GM12878 and other lymphoblastoid cells, MboI, MseI, and NlaIII restriction enzymes, 75bp cutting on average, 33bn contacts). POSSUMM algorithm for performing principal component analysis on sparse, super-massive matrices (Lanczos-like method, much faster than CscoreTool), can calculate genome-wide eigenvectors. Active promoters and enhancers tend to localize in the A compartment. TSS and TTS sequences of paused genes often segregate into separate compartments. B compartments are mostly quiescent chromatin, overlap with lamina-associated domains. MiChroM simulation. Loops can be separated into punctate (non-loop-extrusion mechanism) and diffuse, the latter correspond to strong proximal enhancer-promoter interactions. A model unifying different levels of genome organization (A/B compartments, TAD boundaries, loops), orientation of TSSs to the A compartment and TTSs to the B compartment. Interactive maps at https://tinyurl.com/2ew48yof, https://tinyurl.com/2mthqtjk, https://tinyurl.com/2f2sfp3a. <a name="hicsampler">[HiCSampler](https://github.com/JRowleyLab/HiCSampler)</a> - subsample .hic file using straw and juicer_tools, <a name="hicnoisemeasurer">[HiCNoiseMeasurer](https://github.com/JRowleyLab/HiCNoiseMeasurer)</a> - autocorrelation function noise measurements, <a name="nuchrom">[NuChroM](https://github.com/DiPierroLab/NuChroM)</a> - nucleosome resolution chromatin model, <a name="possumm">[Eigenvector](https://github.com/aidenlab/EigenVector)</a> - POSSUMM algorithm, R and C/C++ functions to compute a few leading eigenvectors of the correlation matrices of large sparse matrices. [Data links](https://www.nature.com/articles/s41467-023-38429-1#data-availability). <details>
    <summary>Paper</summary>
    Harris, Hannah L., Huiya Gu, Moshe Olshansky, Ailun Wang, Irene Farabella, Yossi Eliaz, Achyuth Kalluchi, et al. “Chromatin Alternates between A and B Compartments at Kilobase Scale for Subgenic Organization.” *Nature Communications* 14, no. 1 (June 6, 2023): 3303. https://doi.org/10.1038/s41467-023-38429-1.
</details>

- Architectural stripes, created by extensive loading of cohesin near CTCF anchors, with Nipbl and Rad21 help. Little overlap between B cells and ESCs. Architectural stripes are sites for tumor-inducing TOP2beta DNA breaks. ATP is required for loop extrusion, cohesin translocation, but not required for maintenance, Replication or transcription is not important for loop extrusion. Zebra algorithm for detecting architectural stripes, image analysis, math in Methods. Human lymphoblastoid cells, mouse ESCs, mouse B-cells activated with LPS, CH12 B lymphoma cells, wild-type, treated with hydroxyurea (blocks DNA replication), flavopiridol (blocks transcription, PolII elongation), oligomycin (blocks ATP). Many other data types (e.g., ChIP-seq, ATAC-seq) [GSE82144](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE82144), [GSE98119](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE98119) <details>
    <summary>Paper</summary>
    Vian, Laura, Aleksandra Pękowska, Suhas S. P. Rao, Kyong-Rim Kieffer-Kwon, Seolkyoung Jung, Laura Baranello, Su-Chen Huang, et al. “The Energetics and Physiological Impact of Cohesin Extrusion.” *Cell* 173, no. 5 (May 2018): 1165–1178.e20. https://doi.org/10.1016/j.cell.2018.03.072.
</details>

- HCT-116 human colorectal carcinoma cells. Timecourse, replicates under different conditions. [GSE104334](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104334)
    - [Rao_Aiden_2017_mmc1.xlsx](http://www.cell.com/cms/attachment/2112693605/2084046365/mmc1.xlsx) - Table S1. Summary Statistics for the Datasets.

    <details>
    <summary>Paper</summary>

    Rao, Suhas S. P., Su-Chen Huang, Brian Glenn St Hilaire, Jesse M. Engreitz, Elizabeth M. Perez, Kyong-Rim Kieffer-Kwon, Adrian L. Sanborn, et al. “Cohesin Loss Eliminates All Loop Domains.” *Cell* 171, no. 2 (October 2017): 305–320.e24. https://doi.org/10.1016/j.cell.2017.09.026.
    </details>

- HAP1, derived from chronic myelogenous leukemia cell line. Replicates. [GSE74072](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE74072)
    - [Sanborn_Aiden_2015_st01.xlsx](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4664323/bin/pnas.1518552112.st01.xlsx) - Sheet "S6 - Hi-C experiments" contains information about Hi-C experiments.

    <details>
    <summary>Paper</summary>

    Sanborn, Adrian L., Suhas S. P. Rao, Su-Chen Huang, Neva C. Durand, Miriam H. Huntley, Andrew I. Jewett, Ivan D. Bochkov, et al. “Chromatin Extrusion Explains Key Features of Loop and Domain Formation in Wild-Type and Engineered Genomes.” *Proceedings of the National Academy of Sciences of the United States of America* 112, no. 47 (November 24, 2015): E6456–65. https://doi.org/10.1073/pnas.1518552112.
    </details>

- Human GM12878, K562, IMR90, NHEK, HeLa cells, Mouse CH12 cells. Different digestion enzymes (HindIII, NcoI, Mbol, DpnII), different dilutions. Up to 35 biological replicates for GM12878. [GSE63525](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63525), [Supplementary Table S1. Hi-C meta-data](https://www.cell.com/cms/10.1016/j.cell.2014.11.021/attachment/1bcd7dea-7dbe-45af-8664-4ddd7fb54bc6/mmc2.xlsx) <details>
    <summary>Paper</summary>
    Rao, Suhas S. P., Miriam H. Huntley, Neva C. Durand, Elena K. Stamenova, Ivan D. Bochkov, James T. Robinson, Adrian L. Sanborn, et al. “A 3D Map of the Human Genome at Kilobase Resolution Reveals Principles of Chromatin Looping.” *Cell* 159, no. 7 (December 2014): 1665–80. https://doi.org/10.1016/j.cell.2014.11.021.
</details>

- GM12878, K562 cells. HindIII, NcoI enzymes. Two-three replicates. [GSE18199](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE18199) <details>
    <summary>Paper</summary>
    Lieberman-Aiden, Erez, Nynke L. van Berkum, Louise Williams, Maxim Imakaev, Tobias Ragoczy, Agnes Telling, Ido Amit, et al. “Comprehensive Mapping of Long-Range Interactions Reveals Folding Principles of the Human Genome.” *Science* 326, no. 5950 (October 9, 2009): 289–93. https://doi.org/10.1126/science.1181369.
</details>

## Leonid Mirny lab

http://mirnylab.mit.edu/

- Depletion of the cohesin-loading factor Nipbl. Three conditions: wild-type, tamoxifen control and deltaNipbl mouse liver. TADs disappear, A/B compartments reinforced, minimal nonspecific effect on gene expression. Disappearing TADs unmask a finer level of chromatin organization that is better associated with the epigenetic landscape. TADs and compartments are independent types of chromosomal organization, but overlapping. Ideas: Excluding low-coverage bins using MAD-max procedure (Methods). Global compartmentalization. <a name="lavaburst">[Lavaburst](https://github.com/nvictus/lavaburst)</a> - TAD detection using Filippova method. [Tethered Hi-C, H3K4me3, H3K27ac, CTCF, Rad21, Smc3 ChIP-seq and RNA-seq data and visualization](https://web.archive.org/web/20171105233904/http://mirnylab.mit.edu/projects/nipbl/) (archived copy), [GEO GSE93431](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE93431) <details>
    <summary>Paper</summary>
    Schwarzer, Wibke, Nezar Abdennur, Anton Goloborodko, Aleksandra Pekowska, Geoffrey Fudenberg, Yann Loe-Mie, Nuno A. Fonseca, et al. “Two Independent Modes of Chromatin Organization Revealed by Cohesin Removal.” *Nature* 551, no. 7678 (November 2, 2017): 51–56. https://doi.org/10.1038/nature24281.
</details>

- Data from multiple studies, in one place, in `.cool` format: ftp://cooler.csail.mit.edu/coolers

- Convert to any other format with `cooler` https://cooler.readthedocs.io/

## Bing Ren lab

[Hi-C project at the Ren lab, data download](https://web.archive.org/web/20211018212005/http://chromosome.sdsc.edu/mouse/hi-c/download.html) (archived copy)

- 3D variability between 20 humans, lymphoblastoid cell lines, associated with variation in gene expression, histone modifications, transcription factor binding. Genetic variation (SNPs) is associated with loop strength, contact insulation, directionality, density of local contacts, SNPs in CTCF binding sites - QTLs for these. WASP approach to address allelic mapping biases, HiCNorm normalization to remove GC, mappability, fragment length biases, BNBC quantile normalization across samples. 40kb data, detecting A/B compartments (PC1), directionality index (DI), insulation score (INS), frequently interacting regions (FIRE score). Variability detected using limma:eBayes function. IWH for multiple testing correction. Power calculation for QTL detection in Hi-C data. Data and code: Hi-C BAM files, matrices, full QTL results, 3D variable regions, SNPs at the [3D QTL download page](https://web.archive.org/web/20250813064558/http://renlab.sdsc.edu/renlab_website/download/iqtl/) (archived copy) <details>
    <summary>Paper</summary>
    Gorkin, David U., Yunjiang Qiu, Ming Hu, Kipper Fletez-Brant, Tristin Liu, Anthony D. Schmitt, Amina Noor, et al. “Common DNA Sequence Variation Influences 3-Dimensional Conformation of the Human Genome.” *Genome Biology* 20, no. 1 (November 28, 2019): 255. https://doi.org/10.1186/s13059-019-1855-4.
</details>

- Normal human cells, brain (dorsolateral prefrontal cortex, hippocampus), adrenal, bladder, lung, ovary, pancreas, etc. 21 human cell lines and primary tissues. Some replicates. [GSE87112](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE87112). Used in [HiCDB paper](https://doi.org/10.1093/nar/gky789) <details>
    <summary>Paper</summary>
    Schmitt, Anthony D., Ming Hu, Inkyung Jung, Zheng Xu, Yunjiang Qiu, Catherine L. Tan, Yun Li, et al. “A Compendium of Chromatin Contact Maps Reveals Spatially Active Regions in the Human Genome.” *Cell Reports* 17, no. 8 (November 2016): 2042–59. https://doi.org/10.1016/j.celrep.2016.10.061.
</details>

- Chromatin reorganization during differentiation of human embryonic stem cells. H1 ESCs and four H1-derived lineages, two biological replicates each. TADs are stable, but interactions within and between them change, and 36% of A/B compartments are altered. Allele-resolved chromatin states and gene expression. [GSE52457](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52457) <details>
    <summary>Paper</summary>
    Dixon, Jesse R., Inkyung Jung, Siddarth Selvaraj, Yin Shen, Jessica E. Antosiewicz-Bourget, Ah Young Lee, Zhen Ye, et al. “Chromatin Architecture Reorganization during Stem Cell Differentiation.” *Nature* 518, no. 7539 (February 19, 2015): 331–36. https://doi.org/10.1038/nature14222.
</details>

- Hi-C map of over one million long-range interactions at 5-10kb resolution in IMR90 fibroblasts, before and after TNF-alpha stimulation. TNF-alpha-responsive enhancers contact their target promoters before signalling. Also ChIP-seq and GRO-seq. [GSE43070](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE43070) <details>
    <summary>Paper</summary>
    Jin, Fulai, Yan Li, Jesse R. Dixon, Siddarth Selvaraj, Zhen Ye, Ah Young Lee, Chia-An Yen, Anthony D. Schmitt, Celso A. Espinoza, and Bing Ren. “A High-Resolution Map of the Three-Dimensional Chromatin Interactome in Human Cells.” *Nature* 503, no. 7475 (November 14, 2013): 290–94. https://doi.org/10.1038/nature12644.
</details>

- Topologically associating domains (TADs), megabase-sized, called with DomainCaller. Raw and normalized chromatin interaction matrices, mouse ES cells and cortex, human ES cells and IMR90 fibroblasts. Two replicates per condition. [GSE35156](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE35156) <details>
    <summary>Paper</summary>
    Dixon, Jesse R., Siddarth Selvaraj, Feng Yue, Audrey Kim, Yan Li, Yin Shen, Ming Hu, Jun S. Liu, and Bing Ren. “Topological Domains in Mammalian Genomes Identified by Analysis of Chromatin Interactions.” *Nature* 485, no. 7398 (May 2012): 376–80. https://doi.org/10.1038/nature11082.
</details>

## Feng Yue lab

- <a name="neoloopfinder">[NeoLoopFinder](https://github.com/XiaoTaoWang/NeoLoopFinder)</a> - detection of neoloops and enhancer-hijacking events from Hi-C data in rearranged cancer genomes.
    - [Supplementary Table 1](https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-021-01164-w/MediaObjects/41592_2021_1164_MOESM3_ESM.xlsx) - Details of the 50 cancer Hi-C datasets, references to GEO and 4DNucleome.
    - [Supplementary Table 3](https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-021-01164-w/MediaObjects/41592_2021_1164_MOESM4_ESM.xlsx) - Coordinates (hg38) of large SVs detected in each sample.
    - [Supplementary Table 4](https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-021-01164-w/MediaObjects/41592_2021_1164_MOESM5_ESM.xlsx) - Genomic coordinates of the detected neoloops in each sample.
    - [Supplementary Table 5](https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-021-01164-w/MediaObjects/41592_2021_1164_MOESM6_ESM.xlsx) - List of neoloop-involved genes identified in each sample.
    - [Supplementary Table 8](https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-021-01164-w/MediaObjects/41592_2021_1164_MOESM8_ESM.xlsx) - List of the annotated enhancer-hijacking events in 11 cancer cell lines: A549, K562, LNCaP, MCF7, T47D, HepG2, SK-MEL-5, NCI-H460, PANC-1, HT-1080 and C4-2B.

    <details>
    <summary>Paper</summary>

    Wang, Xiaotao, Jie Xu, Baozhen Zhang, Ye Hou, Fan Song, Huijue Lyu, and Feng Yue. “Genome-Wide Detection of Enhancer-Hijacking Events from Chromatin Interaction Data in Rearranged Genomes.” *Nature Methods* 18, no. 6 (June 2021): 661–68. https://doi.org/10.1038/s41592-021-01164-w.
    </details>

- 3D genomics of bladder cancer. 4 cancer cell lines (luminal: RT4 and SW780; basal: SCABER and HT1376), 5 patients. H3K27ac ChIP-seq, RNA-seq (DESeq2), ATAC-seq (TCGA), Hi-C data (Arima, hg19). Peakachu for loop prediction, CNVs with HiNT and Hi-Cbreakfinder.
    - [Additional file 14: Table S13.](https://static-content.springer.com/esm/art%3A10.1186%2Fs13059-021-02325-y/MediaObjects/13059_2021_2325_MOESM14_ESM.xlsx) - Luminal-specific and Basal-specific loops.
    - [GEO GSE148079](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE148079)
    - [GitHub](https://github.com/Qixuan771/Source-code-for-bladder-cancer-project)

    <details>
    <summary>Paper</summary>

    Iyyanki, Tejaswi, Baozhen Zhang, Qixuan Wang, Ye Hou, Qiushi Jin, Jie Xu, Hongbo Yang, et al. “Subtype-Associated Epigenomic Landscape and 3D Genome Structure in Bladder Cancer.” *Genome Biology* 22, no. 1 (April 15, 2021): 105. https://doi.org/10.1186/s13059-021-02325-y.
    </details>

- <a name="3dgenomebrowser">[3D Genome Browser](http://3dgenome.fsm.northwestern.edu)</a> - Classical datasets for TAD/loop identification, provided as raw and normalized matrices, genomic coordinates of TADs/loops, tools for various 3C data analysis. <details>
    <summary>Paper</summary>
    Wang, Yanli, Fan Song, Bo Zhang, Lijun Zhang, Jie Xu, Da Kuang, Daofeng Li, et al. “The 3D Genome Browser: A Web-Based Browser for Visualizing 3D Genome Organization and Long-Range Chromatin Interactions.” *Genome Biology* 19, no. 1 (October 4, 2018): 151. https://doi.org/10.1186/s13059-018-1519-9.
</details>

- [Data from Yue lab](https://3dgenome.fsm.northwestern.edu/datasets)

# Cancer

- Enhancer connectome (H3K27ac HiChIP) of 69 tumor samples spanning 15 primary human cancers from TCGA. Three types of enhancer usage - static, gain, dynamic rewiring (110 driver oncogenes, Bailey 2018). Noncancer cells show enhancer landscape of immune escape. Integration with other TCGA data (ATAC-seq, RNA-seq, WGS, SNP genotyping calls). Differential H3K27ac peaks and loops using feature binarization. Considering copy number when evaluating enhancer activity. Methods: ArchR, HiC-Pro, Juicer Tools, FitHiChIP (with CombineNearmyInteractions), normalization with DESeq2, chromVARmotifs, AmpliconSuite-pipeline. [GitHub](https://github.com/NCICCGPO/HiChIP-Manuscript). [Processed data](https://gdc.cancer.gov/about-data/publications/TCGA-HiChIP-2024). <details>
    <summary>Paper</summary>
    Yost, Kathryn E., Yanding Zhao, King L. Hung, Kaiyuan Zhu, Duo Xu, M. Ryan Corces, Shadi Shams, et al. “Three-Dimensional Genome Landscape of Primary Human Cancers.” *Nature Genetics* 57, no. 5 (May 2025): 1189–1200. https://doi.org/10.1038/s41588-025-02188-0.
</details>

- Hi-C of 21 glioblastoma samples from nine patients and three normal brain samples, integrated with RNA-seq and ATAC-seq. Subcompartment switches ([CALDER](https://github.com/mdozmorov/HiC_tools#calder), 100kb resolution), TAD boundaries (insulation score, [cooltools](https://github.com/mdozmorov/HiC_tools#cooltools)), CNVs ([NeoLoopFinder](#neoloopfinder)), SVs ([EagleC](https://github.com/mdozmorov/HiC_tools#eaglec)), bulk RNA-seq deconvolution ([BayesPrism](https://github.com/Danko-Lab/BayesPrism)). [runHiC](https://github.com/mdozmorov/HiC_tools#runhic) for Hi-C data processing. Controlled-access data at EGA: [EGAD00001010311](https://ega-archive.org/datasets/EGAD00001010311), [EGAD00001010312](https://ega-archive.org/datasets/EGAD00001010312), [EGAD00001005222](https://ega-archive.org/datasets/EGAD00001005222). <details>
    <summary>Paper</summary>
    Wang, Qixuan, Juan Wang, Radhika Mathur, Mark W. Youngblood, Qiushi Jin, Ye Hou, Lena Ann Stasiak, et al. “Spatial 3D Genome Organization Reveals Intratumor Heterogeneity in Primary Glioblastoma Samples.” *Science Advances* 11, no. 11 (March 14, 2025): eadn2830. https://doi.org/10.1126/sciadv.adn2830.
</details>

- Doxorubicin effect on 3D chromatin (also, additional Top2 inhibitors, ICRF193). The human retinal pigment epithelial RPE-1 cells (WT and 18h post-treatment), Hi-C (Juicer, cooltools, TopDom), ChIP-seq (CTCF, RAD21, H3K27ac), RNA-seq. Reduction of local interactions at active promoters, increase in CTCF binding and redistribution of RAD21 around H3K27ac. Differential region analysis (10kb sliding window, log2 fold change, hg19 only) [Python script](https://keeper.mpdl.mpg.de/d/d6a1c0581af240d8bb9f/), no enrichment of differential Hi-C regions in differential genes, many differential Hi-C regions do not overlap differential CTCF, RAD21 redistributes around H3K27ac. Hi-C, ChIP-seq and RNA-seq data are at [GSE215325](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE215325). <details>
    <summary>Paper</summary>
    Stefanova, Maria E., Elizabeth Ing-Simmons, Stefan Stefanov, Ilya Flyamer, Heathcliff Dorado Garcia, Robert Schöpflin, Anton G. Henssen, Juan M. Vaquerizas, and Stefan Mundlos. “Doxorubicin Changes the Spatial Organization of the Genome around Active Promoters.” *Cells* 12, no. 15 (August 4, 2023): 2001. https://doi.org/10.3390/cells12152001.
</details>

- 3D genomics of ependymoma, comparison of the ZFTA-RELA fusion-associated and posterior fossa group A (PFA) tumors. Hi-C (Arima, [HiC-Pro](https://github.com/mdozmorov/HiC_tools#hic-pro)), ChIP-seq (CTCF and H3K27ac), gene expression, and DNA methylation profiling. SV detection from Hi-C data ([hic_breakfinder](https://github.com/mdozmorov/HiC_tools#hic-breakfinder)), loop ([FitHiC](https://github.com/mdozmorov/HiC_tools#fithic2)) and TAD ([TopDom](https://github.com/mdozmorov/HiC_tools#topdom)) calling. Controlled-access data at EGA: [EGAS00001002696](https://ega-archive.org/studies/EGAS00001002696). <details>
    <summary>Paper</summary>
    Okonechnikov, Konstantin, Aylin Camgöz, Owen Chapman, Sameena Wani, Donglim Esther Park, Jens-Martin Hübner, Abhijit Chakraborty, et al. “3D Genome Mapping Identifies Subgroup-Specific Chromosome Conformations and Tumor-Dependency Genes in Ependymoma.” *Nature Communications* 14, no. 1 (April 21, 2023): 2300. https://doi.org/10.1038/s41467-023-38044-0.
</details>

- Changes in cancer cell morphology and 3D genome induced by constricted migration, comparison of migrated and non-migrated A375 human melanoma cells. Changes in A/B compartments (PCA, distal-to-local ratio), lamin localization, and expression of ~1000 genes (fold change correlates with the direction of the compartment switch). Weaker B compartment interactions, also in MDA-MB-231 breast cancer cells. Distance-dependent interaction decay is not affected. Processing with [cMapping](https://github.com/dekkerlab/cMapping), compartment analysis with [cworld-dekker](https://github.com/dekkerlab/cworld-dekker), CNV estimation with [cancer-hic-norm](https://github.com/nservant/cancer-hic-norm). [GSE143678](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE143678) <details>
    <summary>Paper</summary>
    Golloshi, Rosela, Christopher Playter, Trevor F. Freeman, Priyojit Das, Thomas Isaac Raines, Joshua H. Garretson, Delaney Thurston, and Rachel Patton McCord. “Constricted Migration Is Associated with Stable 3D Genome Structure Differences in Cancer Cells.” *EMBO Reports* 23, no. 10 (October 6, 2022): e52149. https://doi.org/10.15252/embr.202052149.
</details>

- 3D genomics of MYC overexpression. MYC overexpression leads to increased binding at active enhancers, amplified gene expression, increased chromatin interactions (promoter-enhancer), weakened TAD boundaries. U2OS osteosarcoma human cell line with tetracycline-inducible MYC, ChIP-seq (H3K27ac, superenhancer detection), RNA-seq (more downregulated genes, activation of ribosome, translation, mitochondrial biogenesis), 4C-seq, and SIQHiC (Spike-in Quantitative Hi-C, mixing in crosslinked mouse 3T3 cells at a ratio 1:4). Replicate data at [GSE164777](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164777). <details>
    <summary>Paper</summary>
    See, Yi Xiang, Kaijing Chen, and Melissa J. Fullwood. “MYC Overexpression Leads to Increased Chromatin Interactions at Superenhancers and MYC Binding Sites.” *Genome Research* 32, no. 4 (April 2022): 629–42. https://doi.org/10.1101/gr.276313.121.
</details>

- ARID2 subunit of the PBAF chromatin remodeling complex in melanoma. Upon ARID2 depletion, PBAF fails to assemble, resulting in BAF redistribution. The BAF complex is characterized by ARID1A or ARID1B; DPF1, DPF2, or DPF3; and SS18, while PBAF is distinguished by ARID2, PBRM1, PHF10, and BRD7. Two ARID2 wild-type and six ARID2-mutant melanoma cell lines. RNA-seq, ChIP-seq, ATAC-seq, and Hi-C (parental SKmel147 cells), [GSE172383](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE172383). <details>
    <summary>Paper</summary>
    Carcamo, Saul, Christie B. Nguyen, Elena Grossi, Dan Filipescu, Aktan Alpsoy, Alisha Dhiman, Dan Sun, et al. “Altered BAF Occupancy and Transcription Factor Dynamics in PBAF-Deficient Melanoma.” *Cell Reports* 39, no. 1 (April 2022): 110637. https://doi.org/10.1016/j.celrep.2022.110637.
</details>

- 3D genome during human B cell differentiation (naive, germinal center, memory B cells, and plasma cells, three replicates each) and in chronic lymphocytic leukemia (CLL) and mantle cell lymphoma (MCL) patients. In situ Hi-C, integration with nine epigenomic datasets from BLUEPRINT. Definition of the third, intermediate, compartment type (Bayesian Information Criterion clustering, mclust), associated with H3K27me3, polycomb-repressed chromatin. ~28% of compartments change during differentiation, many then revert. [TADbit](#tadbit) for data processing, reproducibility scores to cluster datasets. Controlled-access Hi-C data at EGA: [EGAS00001004763](https://ega-archive.org/studies/EGAS00001004763). <details>
    <summary>Paper</summary>
    Vilarrasa-Blasi, Roser, Paula Soler-Vila, Núria Verdaguer-Dot, Núria Russiñol, Marco Di Stefano, Vicente Chapaprieta, Guillem Clot, et al. “Dynamics of Genome Architecture and Chromatin Function during Human B Cell Differentiation and Neoplastic Transformation.” *Nature Communications* 12, no. 1 (January 28, 2021): 651. https://doi.org/10.1038/s41467-020-20849-y.
</details>

- MYCN amplicon structure in neuroblastoma. Most amplicons contain local enhancers driven by the core regulatory circuit, amplicons lacking them incorporate ectopic enhancers (enhancer hijacking). Nanopore WGS, ChIP-seq, ATAC-seq, 4C, and Hi-C in neuroblastoma cell lines (Kelly, NGP, IMR-5/75, CHP-212), [PRJNA622577](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA622577). Public data used: [GSE90683](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90683) - H3K27ac ChIP-seq and RNA-seq in many neuroblastoma cell lines, [GSE80152](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE80152) - ATAC-seq in BE2C, KELLY, NGP, SHEP21, MM1S, [GSE24447](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE24447) - histone ChIP-seq and RNA-seq in ESCs and neuroectodermal spheres, [GSE28874](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE28874) - ChIP-seq of neural crest cells, [E-MTAB-6570](https://www.ebi.ac.uk/arrayexpress/experiments/E-MTAB-6570/) - MYCN, TBX2, H3K4me1, and H3K4me3 ChIP-seq in neuroblastoma cell lines, [copynumber_HR_NB](https://github.com/padpuydt/copynumber_HR_NB/) - clinical and copy-number data for high-risk neuroblastoma. [BigWig and narrowPeak files](https://data.cyverse.org/dav-anon/iplant/home/konstantin/helmsaueretal/), [GitHub](https://github.com/henssenlab/MYCNAmplicon) with code to reproduce the analysis. <details>
    <summary>Paper</summary>
    Helmsauer, Konstantin, Maria E. Valieva, Salaheddine Ali, Rocío Chamorro González, Robert Schöpflin, Claudia Röefzaad, Yi Bei, et al. “Enhancer Hijacking Determines Extrachromosomal Circular MYCN Amplicon Architecture in Neuroblastoma.” *Nature Communications* 11, no. 1 (November 16, 2020): 5823. https://doi.org/10.1038/s41467-020-19452-y.
</details>

- Spatial distribution of mutations in cancer. 3000 tumor-normal pair whole-genome datasets from 42 human cancer types. Common TAD boundaries from 5 cell types. Sharp increase in somatic mutational load is co-localized with topologically associating domain boundaries, but not CNVs. Distinct mutational signatures affect active/inactive domains. Late-replicating genomic regions and inactive domains acquire a higher mutational load. Kataegis regions overlapped with TAD boundaries and domains with higher transcriptional activity. Various public and newly generated Hi-C data (DNA-repair proficient and deficient colon cancer cell lines) in [Supplementary Table 1](https://www.nature.com/articles/s41588-020-0708-0#Sec23). [GitHub](https://github.com/kcakdemir/MutationalDistribution). [Tweet](https://twitter.com/kcakdemir/status/1313133819038490632?s=20) <details>
    <summary>Paper</summary>
    Akdemir, Kadir C., Victoria T. Le, Justin M. Kim, Sarah Killcoyne, Devin A. King, Ya-Ping Lin, Yanyan Tian, et al. “Somatic Mutation Distributions in Cancer Genomes Vary with Three-Dimensional Chromatin Structure.” *Nature Genetics* 52, no. 11 (November 2020): 1178–88. https://doi.org/10.1038/s41588-020-0708-0.
</details>

- 3D genome of T cell acute lymphoblastic leukemia (T-ALL), primary samples, cell lines, and healthy T cells. Changes in intra-TAD interactions correlate with gene expression changes and CTCF binding, and are minimally affected by translocations and CNVs. TAD fusion due to the loss of CTCF insulation brings together the MYC promoter and a distal super-enhancer. Drug-sensitive and drug-insensitive chromatin interactions (gamma-secretase and CDK7 inhibitors). [HiC-Bench](https://github.com/mdozmorov/HiC_tools#hic-bench) analysis platform, a good example of results reporting. [GSE115896](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE115896) <details>
    <summary>Paper</summary>
    Kloetgen, Andreas, Palaniraja Thandapani, Panagiotis Ntziachristos, Yohana Ghebrechristos, Sofia Nomikou, Charalampos Lazaris, Xufeng Chen, et al. “Three-Dimensional Chromatin Landscapes in T Cell Acute Lymphoblastic Leukemia.” *Nature Genetics* 52, no. 4 (April 2020): 388–400. https://doi.org/10.1038/s41588-020-0602-9.
</details>

- Hi-C TAD comparison between normal prostate cells (RWPE1) and two prostate cancer cells (C42B, 22Rv1). TADs (TopDom-called) become smaller in cancer, switch epigenetic states. FOXA1 promoter has more loop anchors in cancer. The androgen receptor (AR) locus has altered chromatin structure around it (Figure 6). Loops called with Fit-HiC, motifs (NOMe-seq) enriched in loop-associated enhancers different between normal and cancer. HiTC visualization. Figure 1a, Supplementary Figure 3, 5 - examples/coordinates of TAD boundary/length changes.
    - Data for RWPE1, C42B, 22Rv1 cell lines: [GEO GSE118629](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE118629). In situ Hi-C, 4-cutter MboI,  replicated, text-based sparse matrices at 10kb and 40kb resolution, raw and ICE-normalized, hg19. H3K9me3, H3K27me3, H3K36me3, RNA-seq.
    - [Supplementary data](https://www.nature.com/articles/s41467-019-12079-8#Sec22): Data 2 - TAD coordinates and annotations; Data 3 - differentially expressed genes in smaller TADs; Data 4 - gene expression changes in TADs switching epigenomic state; Data 5 - enhancer-promoter loops; Data 6 - coordinates of nucleosome-depleted regions; Data 7 - all differentially expressed genes; Data 8 - target genes of FOXA1-bound enhancers; Data 9 - overexpressed genes with more enhancer-promoter loops

    <details>
    <summary>Paper</summary>

    Rhie, Suhn Kyong, Andrew A. Perez, Fides D. Lay, Shannon Schreiner, Jiani Shi, Jenevieve Polin, and Peggy J. Farnham. “A High-Resolution 3D Epigenomic Map Reveals Insights into the Creation of the Prostate Cancer Transcriptome.” *Nature Communications* 10, no. 1 (September 12, 2019): 4154. https://doi.org/10.1038/s41467-019-12079-8.
    </details>

- 3D genomics of glioblastoma. Replicate samples from three patients. Sub-5kb-resolution Hi-C data, integration with ChIP- and RNA-seq. Data: Six Hi-C replicates, [EGAS00001003493](https://ega-archive.org/studies/EGAS00001003493), ChIP-seq [GSE121601](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE121601), RNA-seq data [EGAS00001003700](https://www.ebi.ac.uk/ega/studies/EGAS00001003700). [Processed data](https://web.archive.org/web/20250106041011/https://wangftp.wustl.edu/hubs/johnston_gallo/) (archived copy) <details>
    <summary>Paper</summary>
    Johnston, Michael J., Ana Nikolic, Nicoletta Ninkovic, Paul Guilhamon, Florence M. G. Cavalli, Steven Seaman, Franz J. Zemp, et al. “High-Resolution Structural Genomics Reveals New Therapeutic Vulnerabilities in Glioblastoma.” *Genome Research* 29, no. 8 (August 2019): 1211–22. https://doi.org/10.1101/gr.246520.118.
</details>

- Curaxin drugs affect the 3D genome by DNA intercalation but without inducing DNA damage, compromise enhancer-promoter interactions, suppress oncogene expression, including MYC family genes, downregulate survival genes, partially disrupt TAD borders, decrease short-range interactions and the level of spatial segregation of the A/B compartments, deplete CTCF but not other factors. Hi-C in HT1080 fibrosarcoma cells. Data: Hi-C and CTCF ChIP-seq in duplicates [GSE122463](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122463), gene expression in MM1.S and HeLa S3 cells [GSE117611](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117611), H3K27ac [GSE117409](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117409), nascent RNA transcription [GSE107633](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107633) <details>
    <summary>Paper</summary>
    Kantidze, Omar L., Artem V. Luzhin, Ekaterina V. Nizovtseva, Alfiya Safina, Maria E. Valieva, Arkadiy K. Golov, Artem K. Velichko, et al. “The Anti-Cancer Drugs Curaxins Target Spatial Genome Organization.” *Nature Communications* 10, no. 1 (March 29, 2019): 1441. https://doi.org/10.1038/s41467-019-09500-7.
</details>

- Low-C - a modified Hi-C protocol requiring a low (~1000) number of cells. Analysis of primary B cells of a diffuse large B cell lymphoma (DLBCL) patient, deep sequencing. Rearrangement analysis (virtual 4C) with each bin as a viewpoint, gain of patient-specific TADs. Bioinformatics methods for read filtering, aggregate TAD/loop analysis, and other downstream analyses. [E-MTAB-5875](https://www.ebi.ac.uk/arrayexpress/experiments/E-MTAB-5875/) <details>
    <summary>Paper</summary>
    Díaz, Noelia, Kai Kruse, Tabea Erdmann, Annette M. Staiger, German Ott, Georg Lenz, and Juan M. Vaquerizas. “Chromatin Conformation Analysis of Primary Patient Tissue Using a Low Input Hi-C Method.” *Nature Communications* 9, no. 1 (November 29, 2018): 4938. https://doi.org/10.1038/s41467-018-06961-0.
</details>

- Changes in 3D genome are associated with CNVs in multiple myeloma cells (RPMI-8226 tri- and tetraploid, U266 nearly diploid). The number of TADs increases by \~25%, they become smaller, \~20% switch compartment. ICE normalization better accounts for CNVs than HiCNorm. CNV breakpoints overlap with TAD boundaries. 40kb resolution, replicates. [Code](https://github.com/ChengLiLab/myeloma), Hi-C, WGS, RNA-seq data [GSE87585](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE87585) <details>
    <summary>Paper</summary>
    Wu, Pengze, Tingting Li, Ruifeng Li, Lumeng Jia, Ping Zhu, Yifang Liu, Qing Chen, Daiwei Tang, Yuezhou Yu, and Cheng Li. “3D Genome of Multiple Myeloma Reveals Spatial Genome Disorganization Associated with Copy Number Variations.” *Nature Communications* 8, no. 1 (December 5, 2017): 1937. https://doi.org/10.1038/s41467-017-01793-w.
</details>

- Ten non-replicated Hi-C datasets. Two human lymphoblastoid cell lines with known chromosomal translocations (FY1199 and DD1618), transformed mouse cell line (EKLF), six human brain tumours: five glioblastomas (GB176, GB180, GB182, GB183 and GB238) and one anaplastic astrocytoma (AA86), a normal human cell line control (GM07017). [GSE81879](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81879) <details>
    <summary>Paper</summary>
    Harewood, Louise, Kamal Kishore, Matthew D. Eldridge, Steven Wingett, Danita Pearson, Stefan Schoenfelder, V. Peter Collins, and Peter Fraser. “Hi-C as a Tool for Precise Detection and Characterisation of Chromosomal Rearrangements and Copy Number Variation in Human Tumours.” *Genome Biology* 18, no. 1 (June 27, 2017): 125. https://doi.org/10.1186/s13059-017-1253-8.
</details>

- Cancer, normal Hi-C. Prostate epithelial cells, PC3, LNCaP. Two-three replicates. [GSE73785](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE73785) <details>
    <summary>Paper</summary>
    Taberlay, Phillippa C., Joanna Achinger-Kawecka, Aaron T. L. Lun, Fabian A. Buske, Kenneth Sabir, Cathryn M. Gould, Elena Zotenko, et al. “Three-Dimensional Disorganization of the Cancer Genome Occurs Coincident with Long-Range Genetic and Epigenetic Alterations.” *Genome Research* 26, no. 6 (June 2016): 719–31. https://doi.org/10.1101/gr.201517.115.
</details>

- Prostate cancer, normal. RWPE1 prostate epithelial cells transfected with GFP or ERG oncogene. Two biological and up to four technical replicates. [GSE37752](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37752) <details>
    <summary>Paper</summary>
    Rickman, David S., T. David Soong, Benjamin Moss, Juan Miguel Mosquera, Jan Dlabal, Stéphane Terry, Theresa Y. MacDonald, et al. “Oncogene-Mediated Alterations in Chromatin Conformation.” *Proceedings of the National Academy of Sciences of the United States of America* 109, no. 23 (June 5, 2012): 9083–88. https://doi.org/10.1073/pnas.1112570109.
</details>

## BRCA

- 3D genome reorganization during breast cancer progression from a nonmalignant state (MCF10A cells, "10A") to premalignant (MCF10AT1, "T1") and malignant (MCF10Ca1a, "C1") states. Hi-C (on average >560 million pairwise interactions after filtering, 1-10kb resolution) combined with lamina-associated domains, epigenomic marks, gene expression. TADs are stable, but compartments and subcompartments switch and these are associated with gene expression. MYC is amplified and inserted into a highly active subcompartment on chromosome 10. <a name="tadcliques">[TAD clique](https://github.com/robomics/call_tad_cliques)</a> analysis shows changes in clique size and frequency, association with B-type subcompartments. Chrom3D genome modeling, integrating with nuclear lamina interactions (LADs, Lamin B1 ChIP-seq), major differences between 10A vs. T1 and C1 cells. Improvement of many tools. [Code](https://github.com/paulsengroup/2022-mcf10a-cancer-progression). Data: [GSE246689](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246689) - processed gene expression; [GSE246599](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246599) - BED files of Lamin B1 ChIP-seq; [GSE247171](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE247171) - reanalysis of public datasets; [GSE246947](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246947) - domains, subcompartments, TADs, cliques, .hic and .mcool files. <details>
    <summary>Paper</summary>
    Rossini, Roberto, Saleh Oshaghi, Maxim Nekrasov, Aurélie Bellanger, Renae Domaschenz, Yasmin Dijkwel, Mohamed Abdelhalim, et al. “Loss of Multilevel 3D Genome Organization during Breast Cancer Progression.” *Genome Research* 36, no. 1 (January 2026): 20–37. https://doi.org/10.1101/gr.280791.125.
</details>

- Hi-C profiling of 12 breast tissue samples - 2 normal, 5 ER+ tumors and 5 ER+ tamoxifen-treated tumors. Compartments are largely preserved, TADs and loops are heterogeneous. Very few common pathways associated with differential TADs/loops. Functional enrichment, survival analysis of genes lost and gained between different conditions. CA2 gene within the bicarbonate transport metabolism pathway as the driver of tamoxifen resistance, its inhibition (brinzolamide) impedes tumor growth and reverses chromatin looping. HiC-Pro for processing, dcHiC for A/B compartment analysis, TopDom for TAD calling, Group-, Individual-sample Specific TADs (GISTA) algorithm for TAD comparison (conserved, moderately- and significantly variable TADs), FitHiC2 for loops, HiNT-CNV for CNV detection. Python/R scripts on [GitHub](https://github.com/KunFang93/TumorSpecific3DChromatinDomain). <details>
    <summary>Paper</summary>
    Choppavarapu, Lavanya, Kun Fang, Tianxiang Liu, Aigbe G. Ohihoin, and Victor X. Jin. “Hi-C Profiling in Tissues Reveals 3D Chromatin-Regulated Breast Tumor Heterogeneity Informing a Looping-Mediated Therapeutic Avenue.” *Cell Reports* 44, no. 4 (April 2025): 115450. https://doi.org/10.1016/j.celrep.2025.115450.
</details>

- Nucleosome reorganization in breast cancer vs. normal tissues (MNase-seq, MNase-H3-seq), along with cfDNA from blood. Four patients. Data processing with [cfDNAtools](https://github.com/TeifLab/cfDNAtools), [NucTools](https://homeveg.github.io/nuctools/). Nucleosomes gained in BRCA are strongly enriched (20X) in CpG islands, in promoters of DNA-binding proteins, cancer pathways. Average distance between nucleosomes (nucleosome repeat length, NRL) decreases (5-10bp). These effects are associated with differential DNA methylation and binding of linker histone variants H1.4 and H1X. <details>
    <summary>Paper</summary>
    Jacob, Divya R., Wilfried M. Guiblet, Hulkar Mamayusupova, Mariya Shtumpf, Isabella Ciuta, Luminita Ruje, Svetlana Gretton, et al. “Nucleosome Reorganisation in Breast Cancer Tissues.” *Clinical Epigenetics* 16, no. 1 (April 1, 2024): 50. https://doi.org/10.1186/s13148-024-01656-4.
</details>

- Epigenetic therapy (decitabine) in endocrine-resistant ER+ breast cancer, PDX models (Gar15-13, HCI-005). Integration of Hi-C, promoter capture Hi-C ([CHiCAGO](https://github.com/mdozmorov/HiC_tools#chicago)), RNA-seq, ER ChIP-seq (DiffBind), and methylation (EPIC arrays, REMP package for repetitive elements). Treatment results in hypomethylation, decompaction of chromatin, decreased TAD boundary insulation, and A/B compartment switching (interactions are reduced in B and increased in A compartments). Key ER binding sites are demethylated and reactivated, new ER-mediated enhancer-promoter interactions are formed. Gene signature generated from omics integration is predictive of good outcome (METABRIC, TCGA). [GSE171074](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE171074), [GSE216989](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE216989) <details>
    <summary>Paper</summary>
    Achinger-Kawecka, Joanna, Clare Stirzaker, Neil Portman, Elyssa Campbell, Kee-Ming Chia, Qian Du, Geraldine Laven-Law, et al. “The Potential of Epigenetic Therapy to Target the 3D Epigenome in Endocrine-Resistant Breast Cancer.” *Nature Structural & Molecular Biology* 31, no. 3 (March 2024): 498–512. https://doi.org/10.1038/s41594-023-01181-7.
</details>

- Parental and doxorubicin-resistant MCF7 breast cancer cell lines Hi-C data and integration with RNA-seq, ATAC-seq. hg19, 5-10kb resolution. TADs and loops became smaller, compartment switching (16% A-B and 16% B-A) correlates with gene expression changes, TAD boundaries but not loop boundaries are enriched in RNA signal, boundary changes associated with open chromatin changes. CTCF, BORIS, FOXA1, Fos-Jun, AP-1. Long-range interaction changes associated with gene expression, same associations with boundaries overlapping EnhancerAtlas. Most results and pathway enrichments are similar to [ours](https://doi.org/10.1038/s41598-023-32568-7). HiCExplorer tools: hicBuildMatrix, hicQC, hicCorrelate, hicNormalize, hicCorrectMatrix, hicPlotMatrix, hicConvertFormat, hicDetectLoops. deepTools: plotHeatmap, plotProfile. HOMER: PCA, A/B compartments, motif analysis. HiCPeaks for aggregated peak analysis. Data: [GSE205874](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205874), [GSE174152](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE174152). <details>
    <summary>Paper</summary>
    Wang, Xuelong, Jizhou Yan, Zhao Ye, Zhiqiang Zhang, Sheng Wang, Shuang Hao, Baiyong Shen, and Gang Wei. “Reorganization of 3D Chromatin Architecture in Doxorubicin-Resistant Breast Cancer Cells.” *Frontiers in Cell and Developmental Biology* 10 (August 5, 2022): 974750. https://doi.org/10.3389/fcell.2022.974750.
</details>

- Comparative characterization of 3D genomics in TNBC. Cell lines (HMEC as normal and 5 BRCA subtypes, by the order of aggressiveness: T47D, ZR7530, HCC1954, HCC70, BT549). TNBC shows the most dramatic changes, partially conserved across TNBC cell lines and TNBC tissues. TADs (CaTCH), loops (HiCCUPS), compartment (PC1) analyses. Local interactions are lost, "normal" TAD interactions weakened but TNBC TADs strengthened; those changes are associated with CTCF loss/gain. 3D changes are associated with gene expression changes. Hi-C (replicates), ChIP-seq (CTCF, H3K27ac), RNA-seq, and ATAC-seq data are at [GSE167154](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167154). <details>
    <summary>Paper</summary>
    Kim, Taemook, Sungwook Han, Yujin Chun, Hyeokjun Yang, Hyesung Min, Sook Young Jeon, Jang-il Kim, Hyeong-Gon Moon, and Daeyoup Lee. “Comparative Characterization of 3D Chromatin Organization in Triple-Negative Breast Cancers.” *Experimental & Molecular Medicine* 54, no. 5 (May 5, 2022): 585–600. https://doi.org/10.1038/s12276-022-00768-2.
</details>

- 3D spheroids (organoids) of three breast cell lines, normal (MCF10A) and cancer (MCF7 and tamoxifen-resistant MCF7TR). Hi-C, RNA-seq, validation using 3D-qPCR, 3D-FISH. Normalization using [HiCcompare's](https://bioconductor.org/packages/HiCcompare/) idea, TADs using [TopDom](https://github.com/HenrikBengtsson/TopDom), TAD comparison using eight types of changes, significant interactions using <a name="hisif">[HiSIF](https://github.com/yufanzhouonline/HiSIF)</a>. P1D1 loop definition as loops contacting promoter and distal regions of the same gene, comparison of strength change using Valid Pairs Per Million (VPPM), defining differentially expressed looping genes (DELGs). Hi-C (replicates) and RNA-seq (triplicates) at [GSE165572](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165572). <details>
    <summary>Paper</summary>
    Li, Jingwei, Kun Fang, Lavanya Choppavarapu, Ke Yang, Yini Yang, Junbai Wang, Ruifeng Cao, Ismail Jatoi, and Victor X. Jin. “Hi-C Profiling of Cancer Spheroids Identifies 3D-Growth-Specific Chromatin Interactions in Breast Cancer Endocrine Resistance.” *Clinical Epigenetics* 13, no. 1 (September 17, 2021): 175. https://doi.org/10.1186/s13148-021-01167-6.
</details>

- Hi-C and RNA-seq in two ERα+ parental and Tamoxifen-resistant (TR) MCF7 and T47D cells, before and after treatment with Sapitinib (AZD8931), a dual TKI of EGFR/HER2. Eight types of TAD changes (TopDom), significant loops using Homer, promoter-distal looping genes (P1D1, P1D2). Many TR-specific TADs and loops are reversible upon Sapitinib treatment. ERα-bound promoter-enhancer looping genes enclosed within altered domains are enriched with genes with functions and pathways associated with cancer aggressiveness, glycolysis and metabolism, and focal adhesion. Comparing cells and spheroids - the latter recapitulate most changes and are a better preclinical model. hg19, 40kb. Replicated Hi-C and triplicated RNA-seq of MCF7/T47D parental/TamR at [GSE144380](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE144380) and [GSE128676](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE128676). <details>
    <summary>Paper</summary>
    Yang, Yini, Lavanya Choppavarapu, Kun Fang, Alireza S. Naeini, Bakhtiyor Nosirov, Jingwei Li, Ke Yang, et al. “The 3D Genomic Landscape of Differential Response to EGFR/HER2 Inhibition in Endocrine-Resistant Breast Cancer Cells.” *Biochimica et Biophysica Acta (BBA) - Gene Regulatory Mechanisms* 1863, no. 11 (November 2020): 194631. https://doi.org/10.1016/j.bbagrm.2020.194631.
</details>

- 3D changes in endocrine therapy-resistant (Tamoxifen-resistant, TAMR, and Fulvestrant-resistant, FASR) ER+ MCF7 breast cancer cells, with controls grown without therapy at three time points to rule out the effect of long-term culture. Differential interactions ([diffHiC](https://github.com/mdozmorov/HiC_tools#diffhic)) are predominantly lost in TAMR and approximately equally gained and lost in FASR cells, are enriched in active enhancers and promoters, ER binding sites, differentially expressed genes, and resistance-associated variants at CTCF-bound anchors, and are inversely associated with methylation. Minimal changes in TAD architecture, increase in TAD size in FASR but not in TAMR cells. Supplementary Data 4 - putative target genes. [GSE118716](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE118716), [GSE130916](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130916). [GitHub](https://github.com/JoannaAch/MS_2019) <details>
    <summary>Paper</summary>
    Achinger-Kawecka, Joanna, Fatima Valdes-Mora, Phuc-Loi Luu, Katherine A. Giles, C. Elizabeth Caldon, Wenjia Qu, Shalima Nair, et al. “Epigenetic Reprogramming at Estrogen-Receptor Binding Sites Alters 3D Chromatin Landscape in Endocrine-Resistant Breast Cancer.” *Nature Communications* 11, no. 1 (January 16, 2020): 320. https://doi.org/10.1038/s41467-019-14098-x.
</details>

- BRCA gene targets regulated by SNPs - Capture-C of chromatin interactions centered on causal variants and promoters of causal genes (Variant- and Promoter Capture Hi-C) in six human mammary epithelial (B80T5, MCF10A) and breast cancer (MCF7, T47D, MDAMB231, Hs578T) cell lines. HindIII fragments, CHiCAGO and Peaky for significant interaction calling. PCA on interactions separates cell types, significant interactions enriched in epigenomic elements. 651 target genes at 139 independent breast cancer risk signals. Table 1 - top priority target genes. [HiCUP-processed capture Hi-C data (hg19)](https://osf.io/2cnw7/), [code](https://github.com/jmbeesley/Beesley_GenomeBiol2019), [Supplementary tables](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-019-1877-y#Sec35), Tables S11 - 651 target genes. <details>
    <summary>Paper</summary>
    Beesley, Jonathan, Haran Sivakumaran, Mahdi Moradi Marjaneh, Luize G. Lima, Kristine M. Hillman, Susanne Kaufmann, Natasha Tuano, et al. “Chromatin Interactome Mapping at 139 Independent Breast Cancer Risk Signals.” *Genome Biology* 21, no. 1 (January 7, 2020): 8. https://doi.org/10.1186/s13059-019-1877-y.
</details>

- 3D (tethered chromatin conformation, TCC) timecourse of estradiol (E2) stimulation in ER+ BRCA and endocrine resistance. Hormone-starved MCF7 (T0), E2-treated for 1h (T1), replicates combined. Approximately similar number of compartments (2050). Dynamic A/B compartments (HiCLib) are associated with active open chromatin. Dynamic changes are characterized by decreased CTCF binding. Associated genes enriched with cancer invasion, aggressiveness, metabolism. Three additional timepoints, 4h, 16h, 24h (T4, T16, T24). 24 patterns of changes, categorized into six (similar to [TADcompare](https://doi.org/10.3389/fgene.2020.00158), highly common HCC, early/late transit ETC/LTC, lowly/moderately/highly dynamic LDC/MDC/HDC). Epigenetic states from histone ChIP-seq ChromHMM. Public RNA-seq data. Tamoxifen-resistant MCF7-TamR and T47D-TamR cell lines, tamoxifen-resistant altered compartments (TRACs), six types classified into shrunk, expanded, and flipped compartments. HOMER-identified loops. Differential genes associated with ribosome, tight junction, endocytosis, lysosome, cell cycle, WNT signaling pathway, insulin signaling pathway, focal adhesion, and MAPK signaling pathways. Molecular mechanistic model in Discussion. [Supplementary data](https://www.nature.com/articles/s41467-019-09320-9#Sec26) with hg19 coordinates of compartments, genes, loops. [GSE108787](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108787) - MCF7 and TamR TCC, ChIP-seq and RNA-seq timecourse data (plus [public RNA-seq](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE62789)); [GSE119890](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE119890) - T47D and TamR TCC timecourse data. <details>
    <summary>Paper</summary>
    Zhou, Yufan, Diana L. Gerrard, Junbai Wang, Tian Li, Yini Yang, Andrew J. Fritz, Mahitha Rajendran, et al. “Temporal Dynamic Reorganization of 3D Chromatin Architecture in Hormone-Induced Breast Cancer and Endocrine Resistance.” *Nature Communications* 10, no. 1 (April 3, 2019): 1522. https://doi.org/10.1038/s41467-019-09320-9.
</details>

- Capture Hi-C (CHi-C) to annotate 63 breast cancer risk loci. 110 target genes at 33 loci, supported by other evidence (eQTLs, disease-specific survival). Two ER+ breast cancer cell lines (T-47D, ZR-75-1), two ER− breast cancer cell lines (BT-20, MDA-MB-231), one “normal” breast epithelial cell line (Bre80-Q-TERT (Bre80)) and a non-breast lymphoblastoid cell line (GM06990). Approx 40% of interaction peaks are present in multiple cell lines. More interactions within TADs. [WashU session with all CHi-C interaction peaks](https://bit.ly/CHiC-BC). **Table 2** Risk loci which formed interaction peaks directly (N = 33) or via an adjacent risk locus (N = 3) with 110 target genes (locus, SNP, gene targets, nearest gene). **Table 3** Nine CHi-C putative target genes that were statistically significant eQTLs (FDR adjusted P < 0.1) (locus, SNP, gene, p-values in all, ER+/- cancers). **Table 4** Six CHi-C putative target genes for which there was orthogonal support for at least two additional data sources. [PRJEB23968](https://www.ebi.ac.uk/ena/browser/view/PRJEB23968?show=reads) - FASTQ files. <details>
    <summary>Supplementary material</summary>
    https://www.nature.com/articles/s41467-018-03411-9#Sec23
    - Supplementary Data 1: Captured genomic regions (Locus, SNP, hg19 coordinates, size, reference)
    - Supplementary Data 2: Numbers of statistically significant interaction peaks in six cell lines at 51 informative loci and 12 uninformative loci
    - Supplementary Data 3: Coordinates of interacting pairs detected in at least two cell lines (bedpe, -log10 FDR of interaction significance, cell line, number of cells)
    - Supplementary Data 4: Risk loci which formed interaction peaks with target genes in T-47D (T), ZR-75-1 (Z), Bre80 (Br), BT-20 (BT), MDA-MB-231 (M) and GM06990 (G) cell lines. (cytoband, SNP, gene targets).
    - Supplementary Data 5: Distances between published risk SNPs and putative CHi-C target genes (kb) at 36 informative risk loci (cytoband, SNP, hg19 coordinates, gene targets)
    - Supplementary Data 6: eQTL analysis of 69 protein coding target genes at 26 risk loci in TCGA breast cancer data
    - Supplementary Data 7: Disease-specific survival analysis of 97 target genes in Metabric data
    </details>

    <details>
    <summary>Paper</summary>

    Baxter, Joseph S., Olivia C. Leavy, Nicola H. Dryden, Sarah Maguire, Nichola Johnson, Vita Fedele, Nikiana Simigdala, et al. “Capture Hi-C Identifies Putative Target Genes at 33 Breast Cancer Risk Loci.” *Nature Communications* 9, no. 1 (March 12, 2018): 1028. https://doi.org/10.1038/s41467-018-03411-9.
    </details>

- Breast cancer. Epithelial (MCF-10A) and breast cancer (MCF-7) cells. Tumor vs. normal comparison, replicate comparison. Two replicates for each. [GSE66733](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE66733). The data was reanalyzed in Fritz et al., 2018, together with the MCF10 breast cancer progression series, [GSE98552](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE98552). <details>
    <summary>Paper</summary>
    Barutcu, A. Rasim, Bryan R. Lajoie, Rachel P. McCord, Coralee E. Tye, Deli Hong, Terri L. Messier, Gillian Browne, et al. “Chromatin Interaction Analysis Reveals Changes in Small Chromosome and Telomere Clustering between Epithelial and Breast Cancer Cells.” *Genome Biology* 16, no. 1 (September 28, 2015): 214. https://doi.org/10.1186/s13059-015-0768-0.<br>
    Fritz, Andrew J., Prachi N. Ghule, Joseph R. Boyd, Coralee E. Tye, Natalie A. Page, Deli Hong, David J. Shirley, et al. “Intranuclear and Higher-Order Chromatin Organization of the Major Histone Gene Cluster in Breast Cancer.” *Journal of Cellular Physiology* 233, no. 2 (February 2018): 1278–90. https://doi.org/10.1002/jcp.25996.
</details>

- Hi-C timecourse (0, 0.5, 1, 4, 24 hours) of estrogen stimulation of BRCA cells, integration with RNA-seq and epigenetic marks. Analysis of 17q23 and 20q13 distant estrogen responsive elements (DEREs). Data at [GSE51687](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE51687). <details>
    <summary>Paper</summary>
    Mourad, Raphaël, Pei-Yin Hsu, Liran Juan, Changyu Shen, Prasad Koneru, Hai Lin, Yunlong Liu, Kenneth Nephew, Tim H. Huang, and Lang Li. “Estrogen Induces Global Reorganization of Chromatin Structure in Human Breast Cancer Cells.” *PLoS ONE* 9, no. 12 (December 3, 2014): e113354. https://doi.org/10.1371/journal.pone.0113354.
</details>

- Breast cancer. T47D-MTLV cell line. 3D response to progesterone, integrative analysis, effect of cutting enzymes. Hi-C at 0h and 1h time points, with different enzymes. RNA-seq and ChIP-Seq available. No replicates. [GSE53463](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53463) <details>
    <summary>Paper</summary>
    Le Dily, François, Davide Baù, Andy Pohl, Guillermo P. Vicent, François Serra, Daniel Soronellas, Giancarlo Castellano, et al. “Distinct Structural Transitions of Chromatin Topological Domains Correlate with Coordinated Hormone-Induced Gene Regulation.” *Genes & Development* 28, no. 19 (October 1, 2014): 2151–62. https://doi.org/10.1101/gad.241422.114.
</details>

- 3D mapping of the 17q23 and 20q13 distant estrogen response elements (DEREs) upon estrogen stimulation of MCF-7 cells. These regions are known prognostic factors in breast cancer, amplified, frequently interacting with other chromosomes, hotspots of genomic translocations and fusion events (including between themselves). Other sites: 1p13, 3p14. [Supplemental Material](https://www.cell.com/cancer-cell/fulltext/S1535-6108(13)00318-8#supplementaryMaterial): hg18 coordinates of translocation fusions in the MCF-7 genome (Table S4), chromatin interaction events in E2-treated and untreated MCF-7 cells (Tables S5, S6). <details>
    <summary>Paper</summary>
    Hsu, Pei-Yin, Hang-Kai Hsu, Xun Lan, Liran Juan, Pearlly S. Yan, Jadwiga Labanowska, Nyla Heerema, et al. “Amplification of Distant Estrogen Response Elements Deregulates Target Genes Associated with Tamoxifen Resistance in Breast Cancer.” *Cancer Cell* 24, no. 2 (August 2013): 197–212. https://doi.org/10.1016/j.ccr.2013.07.007.
</details>

- Chromatin changes upon estrogen (E2) stimulation of MCF7 cells, Hi-C (four technical replicates per condition, merged). Z-score conversion, detection of significant peaks, comparison of frequently interacting genomic regions, differential analysis by overlap. Corresponding gene ontology and tissue enrichment analysis. <details>
    <summary>Paper</summary>
    Wang, Junbai, Xun Lan, Pei-Yin Hsu, Hang-Kai Hsu, Kun Huang, Jeffrey Parvin, Tim H.-M. Huang, and Victor X. Jin. “Genome-Wide Analysis Uncovers High Frequency, Strong Differential Chromosomal Interactions and Their Associated Epigenetic Patterns in E2-Mediated Gene Regulation.” *BMC Genomics* 14, no. 1 (January 31, 2013): 70. https://doi.org/10.1186/1471-2164-14-70.
</details>

# Tissue-specific

- ChIA-PET loops and gene expression in 24 human cell types. RAD21, H3K27ac, RNA-seq. 28% of loops are variable, distinguish cells by tissue of origin, shorter, depleted of housekeeping genes, coincide with different chromatin states. Genes that have more interactions are depleted in housekeeping functions and enriched for pathogenic variants. [Supplementary material](https://www.nature.com/articles/s41586-020-2151-x#Sec59) has hg19 coordinates of [RAD21 peaks](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-020-2151-x/MediaObjects/41586_2020_2151_MOESM4_ESM.xlsx), [Pan-cell type cohesin-mediated chromatin loops](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-020-2151-x/MediaObjects/41586_2020_2151_MOESM5_ESM.xlsx), [H3K27ac peaks](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-020-2151-x/MediaObjects/41586_2020_2151_MOESM6_ESM.xlsx), and more <details>
    <summary>Paper</summary>
    Grubert, Fabian, Rohith Srivas, Damek V. Spacek, Maya Kasowski, Mariana Ruiz-Velasco, Nasa Sinnott-Armstrong, Peyton Greenside, et al. “Landscape of Cohesin-Mediated Chromatin Loops in the Human Genome.” *Nature* 583, no. 7818 (July 30, 2020): 737–43. https://doi.org/10.1038/s41586-020-2151-x.
</details>

## ENCODE

Search query for any type of Hi-C data, e.g., [human brain Hi-C](https://www.encodeproject.org/search/?type=Experiment&assay_slims=3D+chromatin+structure&biosample_ontology.organ_slims=brain)

- [Brain microvascular endothelial cell](https://www.encodeproject.org/experiments/ENCSR507AHE/), [GEO GSE105544](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105544)
- [Brain pericytes](https://www.encodeproject.org/experiments/ENCSR323QIP/), [GEO GSE105513](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105513)
- [Astrocyte of the cerebellum](https://www.encodeproject.org/experiments/ENCSR011GNI/), [GEO GSE105194](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105194)
- [Neuroblastoma, derived from a bone marrow metastasis, SK-N-DZ treated and not treated with dimethyl sulfoxide](https://www.encodeproject.org/experiments/ENCSR105KFX/), [GEO GSE105275](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105275)
- [Neuroepithelioma, derived from metastasis, SK-N-MC](https://www.encodeproject.org/experiments/ENCSR834DXR/), [GEO GSE105914](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE105914)

## Brain

- Aging mouse brain single-nucleus multi-omics (snmC-seq3 methylation, chromatin conformation, MERFISH spatial transcriptomics), data in part from the BRAIN Initiative Cell Census Network (BICCN). 36 cell types, sex- and region-specific differences. Transposon demethylation (LINE1, others), strengthening of TAD boundaries, formation of smaller TADs, increased CTCF accessibility. [EpiAgingTransformer](https://github.com/Michaelvll/aging-gene-prediction) to predict age-related gene expression changes from seven epigenetic features, ATAC-seq is most predictive. [GSE132489](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132489), [GSE213262](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213262), [GSE292803](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE292803), [GSE313770](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE313770), [MERFISH data](https://registry.opendata.aws/salk-aging-mouse-brain-epigeneti/), [cellular](https://neomorph.salk.edu/SCMDAP/AgingMouseBrain) and [genomic](http://neomorph.salk.edu/aj2/pages/hchen/Mouse_AMB.php) browsers. [GitHub](https://github.com/rachelzeng98/aging-mouse-brain) <details>
    <summary>Paper</summary>
    Zeng, Qiurui, Wenliang Wang, Wei Tian, Amit Klein, Anna Bartlett, Hanqing Liu, Joseph R. Nery, et al. “Cell-Type-Specific Transposon Demethylation and TAD Remodeling in Aging Mouse Brain.” *Cell* 189, no. 7 (April 2026): 2148–2166.e27. https://doi.org/10.1016/j.cell.2026.02.015.
</details>

- Linking SNPs associated with 11 neuropsychiatric traits to genes using promoter capture Hi-C, ATAC-seq, and RNA-seq. Four cell types: excitatory neurons, hippocampal dentate gyrus-like neurons, lower motor neurons, and primary astrocytes. [CHiCAGO](https://github.com/mdozmorov/HiC_tools#chicago) to identify significant interactions. Promoters are regulated by multiple distant regions (PIRs, promoter-interacting regions), active/repressive PIRs increase/decrease gene expression, respectively. Up to 70% of GWAS SNPs have a linked SNP overlapping PIRs in at least one cell type. [GSE113483](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113483), [ATAC-seq and gene expression results](https://zenodo.org/record/3243977). [Supplementary material](https://www.nature.com/articles/s41588-019-0472-1#Sec27): Table 2 - genomic coordinates of PIRs and the corresponding genes for each cell type, Table 7 - disease-specific SNPs, nearest and linked genes in each cell type, Table 8 - the same for SNPs in open chromatin regions. <details>
    <summary>Paper</summary>
    Song, Michael, Xiaoyu Yang, Xingjie Ren, Lenka Maliskova, Bingkun Li, Ian R. Jones, Chao Wang, et al. “Mapping Cis-Regulatory Chromatin Contacts in Neural Cells Links Neuropsychiatric Disorder Risk Variants to Target Genes.” *Nature Genetics* 51, no. 8 (August 2019): 1252–62. https://doi.org/10.1038/s41588-019-0472-1.
</details>

- Data: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96107. Four HiC replicates in each condition. Mouse embryonic stem cells (ESs), neural progenitors (NPCs), and cortical neurons (CNs), purified NPC and CN populations from neocortex (ncx_NPC, ncx_CN). Replicated RNA-seq and ChIP-seq (H3K4me3, H3K9me3, H3K27ac, H3K36me3).
    - [Bonev-Cavalli_2017_mmc1.xlsx](Bonev-Cavalli_2017_mmc1.xlsx) - Table S1. Summary Statistics for the Datasets, http://www.cell.com/cms/attachment/2111760282/2083800642/mmc1.xlsx

    <details>
    <summary>Paper</summary>

    Bonev, Boyan, Netta Mendelson Cohen, Quentin Szabo, Lauriane Fritsch, Giorgio L. Papadopoulos, Yaniv Lubling, Xiaole Xu, et al. “Multiscale 3D Genome Rewiring during Mouse Neural Development.” *Cell* 171, no. 3 (October 2017): 557–572.e24. https://doi.org/10.1016/j.cell.2017.09.043.
    </details>

- Two brain regions: the cortical and subcortical plate (CP), consisting primarily of post-mitotic neurons and the germinal zone (GZ), containing primarily mitotically active neural progenitors. Three replicates per condition. [GEO GSE77565](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE77565). Controlled access. <details>
    <summary>Paper</summary>
    Won, Hyejung, Luis de la Torre-Ubieta, Jason L. Stein, Neelroop N. Parikshak, Jerry Huang, Carli K. Opland, Michael J. Gandal, et al. “Chromosome Conformation Elucidates Regulatory Relationships in Developing Human Brain.” *Nature* 538, no. 7626 (October 2016): 523–27. https://doi.org/10.1038/nature19847.
</details>

- 5C libraries generated in Beagan et al. in pluripotent mouse ES cells and multipotent neural progenitor cells were downloaded from GEO accession numbers GSM1974095, GSM1974096, GSM1974099, and GSM1974100 (Beagan et al. 2016). [GEO GSE68582](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE68582) <details>
    <summary>Paper</summary>
    Beagan, Jonathan A., Thomas G. Gilgenast, Jesi Kim, Zachary Plona, Heidi K. Norton, Gui Hu, Sarah C. Hsu, et al. “Local Genome Topology Can Exhibit an Incompletely Rewired 3D-Folding State during Somatic Cell Reprogramming.” *Cell Stem Cell* 18, no. 5 (May 2016): 611–24. https://doi.org/10.1016/j.stem.2016.04.004.
</details>

- [GEO GSE59027](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE59027) - mouse embryonic stem cells (ESC), neuronal progenitor cells (NPC) and neurons. Two datasets per cell type, digested using HindIII and NcoI enzymes. [Genomic coordinates for TADs identified from NcoI datasets](https://pmc.ncbi.nlm.nih.gov/articles/PMC4704492/) (supplementary files) <details>
    <summary>Paper</summary>
    Fraser, James, Carmelo Ferrai, Andrea M. Chiariello, Markus Schueler, Tiago Rito, Giovanni Laudanno, Mariano Barbieri, et al. “Hierarchical Folding and Reorganization of Chromosomes Are Linked to Transcriptional Changes in Cellular Differentiation.” *Molecular Systems Biology* 11, no. 12 (December 2015): 852. https://doi.org/10.15252/msb.20156492.
</details>

## Cell lines

- Interaction between loop extrusion and transcription. RNA polymerases (RNAPs) as moving barriers to extrusion. In a head-on collision, RNAP can push cohesin toward the 3’ end of a gene as cohesin continues to extrude at the other end of its loop. Alternatively, RNAP can slow extrusion by cohesin trailing the RNAP. Extrusion should be at least 3-5 times faster than transcription. Mouse embryonic fibroblasts, wild type, CTCF, Wapl, and Smc3 knockouts, and CTCF-Wapl double knockout. mm9, [distiller](https://github.com/mdozmorov/HiC_tools#distiller-nf), [cooltools](https://github.com/mdozmorov/HiC_tools#cooltools). Hi-C, Pol II and NIPBL ChIP-seq at [GSE196621](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196621), previously published GRO-seq, Scc1 and CTCF ChIP-seq at [GSE76303](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE76303). [GitHub](https://github.com/mirnylab/moving-barriers-paper) <details>
    <summary>Paper</summary>
    Banigan, Edward J., Wen Tang, Aafke A. van den Berg, Roman R. Stocsits, Gordana Wutz, Hugo B. Brandão, Georg A. Busslinger, Jan-Michael Peters, and Leonid A. Mirny. “Transcription Shapes 3D Chromatin Organization by Interacting with Loop Extrusion.” *Proceedings of the National Academy of Sciences of the United States of America* 120, no. 11 (March 14, 2023): e2210480120. https://doi.org/10.1073/pnas.2210480120.
</details>

- Three silent chromatin states with coherent long-range 3D contact profiles (interaction profile groups, IPGs) in HCT116 colon cancer cells, two heterochromatin types and a state enriched for H3K9me2 and H2A.Z (Table 1 - properties of each). H3K9me3-HP1α/β heterochromatin correlates with strong compartmentalization, is permissive to loop extrusion by cohesin but refractory to CTCF binding. Disruption of DNA methyltransferase activity remodels compartmentalization, domains lose H3K9me3-HP1α/β and acquire the neutral state while retaining late replication timing. Comparison with the Rao 2014 subcompartments. Hi-C, Protect-seq (nuclease-resistant chromatin), ChIP-seq, Repli-seq, [GSE182108](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE182108). <a name="inspectro">[inspectro](https://github.com/open2c/inspectro)</a> - a Snakemake workflow for spectral decomposition, clustering, and embedding. [Scripts to reproduce the paper](https://github.com/mirnylab/heterochromatin-paper) <details>
    <summary>Paper</summary>
    Spracklin, George, Nezar Abdennur, Maxim Imakaev, Neil Chowdhury, Sriharsa Pradhan, Leonid A. Mirny, and Job Dekker. “Diverse Silent Chromatin States Modulate Genome Compartmentalization and Loop Extrusion Barriers.” *Nature Structural & Molecular Biology* 30, no. 1 (January 2023): 38–51. https://doi.org/10.1038/s41594-022-00892-7.
</details>

- Cohesin traffic pattern defined by cis-elements where cohesin is loaded, paused, blocked, or unloaded. Hi-C data in HAP1-derived human cells with depleted CTCF, RAD21, or RNA polymerase II. Three types of chromatin boundaries: CTCF sites stalling extruding cohesin; transcription termination sites, where cohesin is stalled and rapidly unloaded, with a contribution of RNA polymerase II; transcription start sites of active genes, where cohesin can pause but boundaries are mostly independent of it. [GSE180691](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE180691) (Hi-C at [GSE180922](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE180922)) <details>
    <summary>Paper</summary>
    Valton, Anne-Laure, Sergey V. Venev, Barbara Mair, Eraj Shafiq Khokhar, Amy H. Y. Tong, Matej Usaj, Katherine Chan, Athma A. Pai, Jason Moffat, and Job Dekker. “A Cohesin Traffic Pattern Genetically Linked to Gene Regulation.” *Nature Structural & Molecular Biology* 29, no. 12 (December 2022): 1239–51. https://doi.org/10.1038/s41594-022-00890-9.
</details>

- Haplotype-resolved Hi-C of GM12878, integrated with RNA-seq and Bru-seq (nascent mRNA). Investigation of monoallelic expression (MAE) and allele-biased expression (ABE). [GEO GSE159813](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159813) <details>
    <summary>Paper</summary>
    Lindsly, Stephen, Wenlong Jia, Haiming Chen, Sijia Liu, Scott Ronquist, Can Chen, Xingzhao Wen, et al. “Functional Organization of the Maternal and Paternal Human 4D Nucleome.” *iScience* 24, no. 12 (December 2021): 103452. https://doi.org/10.1016/j.isci.2021.103452.
</details>

- TADs are structural units of the DNA damage response. After double-strand break (DSB) induction (human DIvA cells), the ATM kinase phosphorylates H2AX within megabase-sized domains that coincide with pre-existing TADs. Cohesin is recruited at DSBs, resulting in bidirectional stripes on Hi-C maps, one-sided loop extrusion on both sides of the break allows locally recruited ATM to quickly spread γH2AX. Hi-C, 4C-seq, and ChIP-seq at [E-MTAB-8851](https://www.ebi.ac.uk/arrayexpress/experiments/E-MTAB-8851/). <details>
    <summary>Paper</summary>
    Arnould, Coline, Vincent Rocher, Anne-Laure Finoux, Thomas Clouaire, Kevin Li, Felix Zhou, Pierre Caron, et al. “Loop Extrusion as a Mechanism for Formation of DNA Damage Repair Foci.” *Nature* 590, no. 7847 (February 25, 2021): 660–65. https://doi.org/10.1038/s41586-021-03193-z.
</details>

- Argonaute protein AGO1 associates with active enhancers and TAD boundaries, its siRNA knockdown in HepG2 cells affects the 3D structure (A/B compartment mixing, TADs), changes are associated with gene expression. [HiC-Pro](https://github.com/mdozmorov/HiC_tools#hic-pro), [diffHiC](https://github.com/mdozmorov/HiC_tools#diffhic), [TADbit](#tadbit), [HiCExplorer](https://github.com/mdozmorov/HiC_tools#hicexplorer). [PRJNA398595](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA398595) <details>
    <summary>Paper</summary>
    Shuaib, Muhammad, Krishna Mohan Parsi, Manjula Thimma, Sabir Abdu Adroub, Hideya Kawaji, Loqmane Seridi, Yanal Ghosheh, et al. “Nuclear AGO1 Regulates Gene Expression by Affecting Chromatin Architecture in Human Cells.” *Cell Systems* 9, no. 5 (November 2019): 446–458.e6. https://doi.org/10.1016/j.cels.2019.09.005.
</details>

- Chromatin loops are consistent across cell types but differ in strength. Phased Hi-C of induced pluripotent stem cells (iPSCs) and iPSC-derived cardiomyocytes from seven individuals of a three-generation family. RNA-seq, 50X WGS, H3K27ac ChIP-seq, ATAC-seq, integrative analysis. Association of eQTLs with cell type-associated loops, imbalanced chromatin loops. KR normalization, [Fit-Hi-C](https://github.com/mdozmorov/HiC_tools#fit-hi-c) and [HiCCUPS](https://github.com/mdozmorov/HiC_tools#hiccups) for loop calling. [GSE125540](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125540) <details>
    <summary>Paper</summary>
    Greenwald, William W., He Li, Paola Benaglio, David Jakubosky, Hiroko Matsui, Anthony Schmitt, Siddarth Selvaraj, et al. “Subtle Changes in Chromatin Loop Contact Propensity Are Associated with Differential Gene Regulation and Expression.” *Nature Communications* 10, no. 1 (March 5, 2019): 1054. https://doi.org/10.1038/s41467-019-08940-5.
</details>

- WAPL, cohesin's antagonist, DNA release factor, restricts loop length and prevents looping between incorrectly oriented CTCF sites. Together with SCC2/SCC4 complex, WAPL promotes correct assembly of chromosomal structures. WAPL WT and KO Hi-C, RNA-seq, ChIP-seq for CTCF and SMC1. Also, SCC4 KO and combined SCC4-WAPL KO Hi-C. Potential role of WAPL in mitotic chromosome condensation. Tools: HiC-Pro processing, HICCUPS, HiCseq, DI, SomaticSniper for variant calling. Data (Hi-C in custom paired BED format): [GEO GSE95015](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE95015) <details>
    <summary>Paper</summary>
    Haarhuis, Judith H. I., Robin H. van der Weide, Vincent A. Blomen, J. Omar Yáñez-Cuna, Mario Amendola, Marjon S. van Ruiten, Peter H. L. Krijger, et al. “The Cohesin Release Factor WAPL Restricts Chromatin Loop Extension.” *Cell* 169, no. 4 (May 2017): 693–707.e14. https://doi.org/10.1016/j.cell.2017.04.013.
</details>

- Allele-specific Hi-C of the inactive X chromosome in mouse ESCs and neural progenitor cells (129 x Cast). The inactive X lacks A/B compartments and TADs, except around genes escaping inactivation, and forms two mega-domains separated by a boundary containing the DXZ4 macrosatellite. Role of Xist. Also, allele-specific ATAC-seq and RNA-seq. [GSE72697](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE72697) <details>
    <summary>Paper</summary>
    Giorgetti, Luca, Bryan R. Lajoie, Ava C. Carter, Mikael Attia, Ye Zhan, Jin Xu, Chong Jian Chen, et al. “Structural Organization of the Inactive X Chromosome in the Mouse.” *Nature* 535, no. 7613 (July 2016): 575–79. https://doi.org/10.1038/nature18589.
</details>

- Seven Hi-C replicates of the GM12878 cell line, [GEO GSE62742](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE62742) <details>
    <summary>Paper</summary>
    Grubert, Fabian, Judith B. Zaugg, Maya Kasowski, Oana Ursu, Damek V. Spacek, Alicia R. Martin, Peyton Greenside, et al. “Genetic Control of Chromatin States in Humans Involves Local and Distal Chromosomal Interactions.” *Cell* 162, no. 5 (August 2015): 1051–65. https://doi.org/10.1016/j.cell.2015.07.048.
</details>

- CTCF and cohesin (RAD21 protein) are enriched in TAD boundaries. Depletion experiments. Different effect on inter- and intradomain interactions. Loss of cohesin leads to loss of local interactions, but TADs remained. Loss of CTCF leads to both loss of local and increase in inter-domain interactions. Different gene expression changes. TAD structures remain largely intact. Data: Hi-C, RNA-seq, RAD21 ChIP-seq for control and depleted RAD21 and CTCF in HEK293 cells. Two replicates in each condition. [GEO GSE44267](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE44267) <details>
    <summary>Paper</summary>
    Zuin, Jessica, Jesse R. Dixon, Michael I. J. A. van der Reijden, Zhen Ye, Petros Kolovos, Rutger W. W. Brouwer, Mariëtte P. C. van de Corput, et al. “Cohesin and CTCF Differentially Affect Chromatin Architecture and Gene Expression in Human Cells.” *Proceedings of the National Academy of Sciences of the United States of America* 111, no. 3 (January 21, 2014): 996–1001. https://doi.org/10.1073/pnas.1317788111.
</details>

- CTCF/cohesin anchor long-range interactions to form a hierarchy of chromatin loops. Hi-C and 4C-seq in mouse neural stem cells and astrocytes, wild type and Rad21-deficient. Rad21 loss decreases intra-domain and increases inter-domain contacts, at the scale of <2Mb. [GSE49018](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE49018) <details>
    <summary>Paper</summary>
    Sofueva, Sevil, Eitan Yaffe, Wen-Ching Chan, Dimitra Georgopoulou, Matteo Vietri Rudan, Hegias Mira-Bontenbal, Steven M. Pollard, Gary P. Schroth, Amos Tanay, and Suzana Hadjur. “Cohesin-Mediated Interactions Organize Chromosomal Domain Architecture.” *The EMBO Journal* 32, no. 24 (December 11, 2013): 3119–29. https://doi.org/10.1038/emboj.2013.237.
</details>

- Cohesin is required for long-range interactions within compartments, but RAD21 depletion does not affect A/B compartments. Mouse thymocytes, two replicates of Hi-C, ChIP-seq. [HOMER](https://github.com/mdozmorov/HiC_tools#homer) for differential interaction analysis (Supplementary Table S1 with coordinates), enriched in RAD21, CTCF, NIPBL, MED1, CNC, H3K4me3. [GSE48763](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE48763) <details>
    <summary>Paper</summary>
    Seitan, Vlad C., Andre J. Faure, Ye Zhan, Rachel Patton McCord, Bryan R. Lajoie, Elizabeth Ing-Simmons, Boris Lenhard, et al. “Cohesin-Based Chromatin Interactions Enable Regulated Gene Expression within Preexisting Architectural Compartments.” *Genome Research* 23, no. 12 (December 2013): 2066–77. https://doi.org/10.1101/gr.161620.113.
</details>

- E-MTAB-1948 - 5C and Hi-C chromosome conformation capture study on metaphase chromosomes from human HeLa, HFF1 and K562 cell lines across the cell cycle. Two biological and two technical replicates. [ArrayExpress E-MTAB-1948](https://www.ebi.ac.uk/arrayexpress/experiments/E-MTAB-1948/samples/) <details>
    <summary>Paper</summary>
    Naumova, Natalia, Maxim Imakaev, Geoffrey Fudenberg, Ye Zhan, Bryan R. Lajoie, Leonid A. Mirny, and Job Dekker. “Organization of the Mitotic Chromosome.” *Science* 342, no. 6161 (November 22, 2013): 948–53. https://doi.org/10.1126/science.1236083.
</details>

- Hi-C of mouse B cell development, pre-pro-B and pro-B cells. Genes switch between active and repressive compartments (e.g., Ebf1). CTCF is associated mainly with intra-domain interactions, while p300, E2A, and PU.1 - with both intra- and inter-domain interactions. Genes in the same domain are coordinately expressed, those in repressive compartments are more tissue-specific. SINEs are enriched and LINEs are depleted in permissive domains. SIMA (Structured Interaction Matrix Analysis) - testing for the significance of the frequency of interactions between annotations. [GSE40173](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE40173) <details>
    <summary>Paper</summary>
    Lin, Yin C., Christopher Benner, Robert Mansson, Sven Heinz, Kazuko Miyazaki, Masaki Miyazaki, Vivek Chandra, Claudia Bossen, Christopher K. Glass, and Cornelis Murre. “Global Changes in the Nuclear Positioning of Genes and Intra- and Interdomain Genomic Interactions That Orchestrate B Cell Fate.” *Nature Immunology* 13, no. 12 (December 2012): 1196–1204. https://doi.org/10.1038/ni.2432.
</details>

- Tethered Conformation Capture (TCC) technology, GM12878 cells. Lower noise in inter-chromosomal contacts compared with Hi-C. Chromosome regions can be divided into two classes, active and inactive, with anticorrelated intra-chromosomal contact profiles. Inter-chromosomal contacts are driven by the active class, but are present in only a fraction of cells. Population-based 3D genome modeling as an optimization problem, spheres-on-string constraints. Chromosome territories and radial positioning (gene-dense chromosomes are at the center, gene-poor are at the periphery). [SRA025848](https://www.ncbi.nlm.nih.gov/sra/?term=SRA025848) <details>
    <summary>Paper</summary>
    Kalhor, Reza, Harianto Tjong, Nimanthi Jayathilaka, Frank Alber, and Lin Chen. “Genome Architectures Revealed by Tethered Chromosome Conformation Capture and Population-Based Modeling.” *Nature Biotechnology* 30, no. 1 (January 2012): 90–98. https://doi.org/10.1038/nbt.2057.
</details>

## Non-human data

- The effect of somatic chromosome pairing on 3D genome organization. Drosophila, in-situ Hi-C data, HiC-Pro, Juicer processing. Investigation of the effect of pairing on gene loops mediated by RNAPII and Polycomb-mediated loops. Maintenance of A/B compartments is independent of looping. Anti-pairing CAP-H2-condensin II complex interacts with the zinc-finger protein Z4, under hyperosmotic cellular stress. Informative introduction about the 3D Drosophila genome. ChIP-seq, Hi-C, and ATAC-seq data (dm6 assembly) on GEO [GSE213553](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213553). Other data in the "Data availability" section. <details>
    <summary>Paper</summary>
    Puerto, Marta, Mamta Shukla, Paula Bujosa, Juan Pérez-Roldán, Mònica Torràs-Llort, Srividya Tamirisa, Albert Carbonell, et al. “The Zinc-Finger Protein Z4 Cooperates with Condensin II to Regulate Somatic Chromosome Pairing and 3D Chromatin Organization.” *Nucleic Acids Research* 52, no. 10 (June 10, 2024): 5596–5609. https://doi.org/10.1093/nar/gkae198.
</details>

- Evolutionary 3D genomics, principles of chromosome folding in mammals (Eutherians (aardvark, elephant, mouse, human), marsupials (wallaby, Tasmanian devil)), with platypus (monotreme) and chicken for comparison. Reshuffling can influence high-order chromatin organization. Eutherian genome organization is associated with a higher number of short loops (Hi-C), high CTCF density (ChIP-seq), chromosomal territories. Vice versa for marsupials, including chromosomes in the Rabl configuration. A/B compartments, TADs have similar properties. Analysis of syntenic region rearrangements, reconstructing evolutionary history. Juicer, [TADbit](#tadbit), FAN-C. Newly generated data for African Elephant, Aardvark, Tasmanian Devil, Tammar Wallaby (Hi-C, CTCF, H3K4me3 ChIP-seq, RNA-seq) at [GSE206075](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE206075). <details>
    <summary>Paper</summary>
    Álvarez-González, Lucía, Cristina Arias-Sardá, Laia Montes-Espuña, Laia Marín-Gual, Covadonga Vara, Nicholas C. Lister, Yasmina Cuartero, et al. “Principles of 3D Chromosome Folding and Evolutionary Genome Reshuffling in Mammals.” *Cell Reports* 41, no. 12 (December 2022): 111839. https://doi.org/10.1016/j.celrep.2022.111839.
</details>

- Erythrocytes 3D genome organization in ten species at the last nucleated stages of maturation (newly generated mouse erythroblasts data and previously generated public blood Hi-C data from other organisms). They lack loops and TADs and have a strong second diagonal pattern. [Raw data at SRA](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA666472/). <details>
    <summary>Paper</summary>
    Ryzhkova, Anastasia, Alena Taskina, Anna Khabarova, Veniamin Fishman, and Nariman Battulin. “Erythrocytes 3D Genome Organization in Vertebrates.” *Scientific Reports* 11, no. 1 (February 24, 2021): 4414. https://doi.org/10.1038/s41598-021-83903-9.
</details>

- Single-nucleus Hi-C data (scHi-C) of 88 Drosophila BG3 cells. 2-5M paired-end reads per cell, 10kb resolution. ORBITA pipeline to eliminate the effect of Phi29 DNA polymerase template switching. Chromatin compartments approx. 1Mb in size, non-hierarchical conserved TADs can be detected. Lots of biology, integration with other omics data. Raw and processed data in .cool format at [GEO GSE131811](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131811) <details>
    <summary>Paper</summary>
    Ulianov, Sergey V., Vlada V. Zakharova, Aleksandra A. Galitsyna, Pavel I. Kos, Kirill E. Polovnikov, Ilya M. Flyamer, Elena A. Mikhaleva, et al. “Order and Stochasticity in the Folding of Individual Drosophila Genomes.” *Nature Communications* 12, no. 1 (January 4, 2021): 41. https://doi.org/10.1038/s41467-020-20292-z.
</details>

- RNA-seq, ATAC-seq, ChIP-seq, whole genome methylation (30X), Hi-C in 11 adult and two embryonic tissues of zebrafish. Comparison with human and mouse regulatory elements. Enrichment of evolutionary breakpoints at TAD boundaries, H3K4me3 and CTCF signal. De novo chr4 assembly (sex chromosome). scATAC-seq on zebrafish brain - 25 cell types. [GEO GSE134055](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE134055), [Tweet](https://twitter.com/yuefeng_1/status/1331664006881439744?s=20) <details>
    <summary>Paper</summary>
    Yang, Hongbo, Yu Luan, Tingting Liu, Hyung Joo Lee, Li Fang, Yanli Wang, Xiaotao Wang, et al. “A Map of Cis-Regulatory Elements and 3D Genome Structures in Zebrafish.” *Nature* 588, no. 7837 (December 10, 2020): 337–43. https://doi.org/10.1038/s41586-020-2962-9.
</details>

- tagHi-C protocol for low-input tagmentation-based Hi-C. Applied to mouse hematopoiesis 10 major blood cell types. Changes in compartments and the Rabl configuration defining chromatin condensation. Gene-body-associating domains are a general property of highly-expressed genes. Spatial chromatin loops link GWAS SNPs to candidate blood-phenotype genes. HiC-Pro to Juicer. [GEO GSE142216](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE142216) - RNA-seq, replicates, [GEO GSE152918](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE152918) - tagHi-C data, replicates, combined .hic files <details>
    <summary>Paper</summary>
    Zhang, Chao, Zihan Xu, Shangda Yang, Guohuan Sun, Lumeng Jia, Zhaofeng Zheng, Quan Gu, et al. “tagHi-C Reveals 3D Chromatin Architecture Dynamics during Mouse Hematopoiesis.” *Cell Reports* 32, no. 13 (September 2020): 108206. https://doi.org/10.1016/j.celrep.2020.108206.
</details>

- Investigation of the mechanisms of TAD boundaries in Drosophila. Notch gene locus having two TADs, the role of genetic sequences bound by architectural proteins (APs, CP190, BEAF-32, M1BP, SuHw, CTCF). Deletion (CRISPR-Cas9) of domains leads to fusion of TADs, loss of APs, disruption of transcription. In nucleus Hi-C (4-cutter MboI) in embryonic cell line S2R+ in triplicates [GSE136137](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136137). References to many Drosophila public datasets in [Methods](https://www.nature.com/articles/s41467-020-14651-z#Sec9) section. <details>
    <summary>Paper</summary>
    Arzate-Mejía, Rodrigo G., Angel Josué Cerecedo-Castillo, Georgina Guerrero, Mayra Furlan-Magaril, and Félix Recillas-Targa. “In Situ Dissection of Domain Boundaries Affect Genome Topology and Gene Transcription in Drosophila.” *Nature Communications* 11, no. 1 (February 14, 2020): 894. https://doi.org/10.1038/s41467-020-14651-z.
</details>

- 3D genome rearrangement is uncoupled from gene expression changes. Introduction, references for and against 3D genomics-gene expression links. Drosophila, a "balancer" line with highly rearranged chromosomes. Negligible association can be detected, but changes in genome topology are not predictive of changes in gene expression, loss of long-range interactions has little impact. [Processed data](http://furlonglab.embl.de/data), [GitHub](https://github.com/ajank/balancer-paper). Raw data: [Whole genome](https://www.ebi.ac.uk/arrayexpress/experiments/E-MTAB-7510/), [Hi-C](https://www.ebi.ac.uk/arrayexpress/experiments/E-MTAB-7512/), [Capture-C](https://www.ebi.ac.uk/arrayexpress/experiments/E-MTAB-7513/), [RNA-seq](https://www.ebi.ac.uk/arrayexpress/experiments/E-MTAB-7511/) <details>
    <summary>Paper</summary>
    Ghavi-Helm, Yad, Aleksander Jankowski, Sascha Meiers, Rebecca R. Viales, Jan O. Korbel, and Eileen E. M. Furlong. “Highly Rearranged Chromosomes Reveal Uncoupling between Genome Topology and Gene Expression.” *Nature Genetics* 51, no. 8 (August 2019): 1272–82. https://doi.org/10.1038/s41588-019-0462-3.
</details>

- 3D chromatin organization during spermatogenesis, mouse. Meiotic chromosomes in prophase have weak compartmentalization, TADs, loops. Enrichment in near inter-chromosomal interactions (close to diagonal). The X chromosome lacks domain organization during meiotic sex-chromosome inactivation. Concept and formula for evaluation of genomic compartment strength (Methods). [GEO GSE119805](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE119805) - Hi-C of meiotic pachytene spermatocytes (PS; 2 biological replicates). Other public Hi-C, RNA-seq, ChIP-seq data. <details>
    <summary>Paper</summary>
    Alavattam, Kris G., So Maezawa, Akihiko Sakashita, Haia Khoury, Artem Barski, Noam Kaplan, and Satoshi H. Namekawa. “Attenuated Chromatin Compartmentalization in Meiosis and Its Maturation in Sperm Development.” *Nature Structural & Molecular Biology* 26, no. 3 (March 2019): 175–84. https://doi.org/10.1038/s41594-019-0189-y.
</details>

- Global organization of the B cell genome throughout differentiation by the transcription factor Pax5. Mouse splenic CD4+ cells, B cells at various differentiation stages, granulocytes. diffHiC, [TADbit](#tadbit), directionality index. Hi-C in biological replicates (n=2, 200 million reads per replicate) and RNA-seq data on GEO [GSE99163](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE99163), Hi-C only [GSE99151](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE99151). <details>
    <summary>Paper</summary>
    Johanson, Timothy M., Aaron T. L. Lun, Hannah D. Coughlan, Tania Tan, Gordon K. Smyth, Stephen L. Nutt, and Rhys S. Allan. “Transcription-Factor-Mediated Supervision of Global Genome Architecture Maintains B Cell Identity.” *Nature Immunology* 19, no. 11 (November 2018): 1257–64. https://doi.org/10.1038/s41590-018-0234-8.
</details>

- TADs in Drosophila, Hi-C and RNA-seq in four cell lines of various origin. dCTCF, SMC3, and Su(Hw) are weakly enriched at TAD boundaries. Transcription and active chromatin (H3K27ac, H3K4me1, H3K4me3, H3K36me3, H4K16ac) are associated with TAD boundaries. Also, BEAF-32 and CP190. Hierarchical TADs. Housekeeping genes tend to be near TAD boundaries and in inter-TAD regions. TAD boundary prediction using regression, modeling to associate TADs with bands, investigation of the hierarchy. Heavy use of the Armatus TAD caller. RNA-seq and replicate Hi-C data, high correlation, merged into 20kb resolution.  [GEO GSE69013](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE69013) <details>
    <summary>Paper</summary>
    Ulianov, Sergey V., Ekaterina E. Khrameeva, Alexey A. Gavrilov, Ilya M. Flyamer, Pavel Kos, Elena A. Mikhaleva, Aleksey A. Penin, et al. “Active Chromatin and Transcription Play a Key Role in Chromosome Partitioning into Topologically Associating Domains.” *Genome Research* 26, no. 1 (January 2016): 70–84. https://doi.org/10.1101/gr.196006.115.
</details>

- Hi-C of polytene chromosomes in Drosophila. Polytene bands colocalize with TADs. TADs are conserved between polytene and diploid cells. Loops are transient. Two states of folding: Fully extended and up to 10-fold compacted fibers constitute euchromatin. Up to 30-fold compacted fibers represent heterochromatin of the nuclear periphery. Many experimental observations, validations. [GEO GSE72512](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE72512) - Tethered and in-solution Hi-C, triplicates, polytene, diploid. <details>
    <summary>Paper</summary>
    Eagen, Kyle P., Tom A. Hartl, and Roger D. Kornberg. “Stable Chromosome Condensation Revealed by Chromosome Conformation Capture.” *Cell* 163, no. 4 (November 2015): 934–46. https://doi.org/10.1016/j.cell.2015.10.026.
</details>

- TADs change in response to the environment, heat shock of Drosophila Kc167 cells. TAD border strength decreases, inter-TAD contacts increase, architectural proteins relocate from TAD borders to TAD interiors. Differential role of cohesin (Rad21) and condensin II (Cap-H2) in enhancer-promoter interactions. Subtraction-based comparison of interaction maps, 10kb resolution, 20kb-1Mb distances. [GSE63518](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63518) <details>
    <summary>Paper</summary>
    Li, Li, Xiaowen Lyu, Chunhui Hou, Naomi Takenaka, Huy Q. Nguyen, Chin-Tong Ong, Caelin Cubeñas-Potts, et al. “Widespread Rearrangement of 3D Chromatin Organization Underlies Polycomb-Mediated Stress-Induced Silencing.” *Molecular Cell* 58, no. 2 (April 2015): 216–31. https://doi.org/10.1016/j.molcel.2015.02.023.
</details>

- Hi-C of the malaria parasite Plasmodium falciparum at three time points of the erythrocytic cycle, 3D genome models for each. The genome is more open at the transcriptionally active trophozoite stage, distance-dependent decay of interaction frequencies differs between stages. Clustering of centromeres, telomeres, ribosomal DNA, and virulence genes. Overlap-based analysis of significant contacts ([Fit-Hi-C](https://github.com/mdozmorov/HiC_tools#fit-hi-c) splines). Kernel canonical correlation analysis (KCCA) to test the association between gene expression and 3D structure. [GSE50199](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE50199) <details>
    <summary>Paper</summary>
    Ay, Ferhat, Evelien M. Bunnik, Nelle Varoquaux, Sebastiaan M. Bol, Jacques Prudhomme, Jean-Philippe Vert, William Stafford Noble, and Karine G. Le Roch. “Three-Dimensional Modeling of the P. falciparum Genome during the Erythrocytic Cycle Reveals a Strong Connection between Genome Architecture and Gene Expression.” *Genome Research* 24, no. 6 (June 2014): 974–88. https://doi.org/10.1101/gr.169417.113.
</details>

# Differential Hi-C

- Liquid-liquid phase separation (LLPS) in haematological cancers is associated with intrinsically disordered regions (IDRs) of NUP98-HOXA TF chimera and induces CTCF-independent chromatin loops enriched in proto-oncogenes. Many biochemical assays, imaging, mass-spec, ChIP-seq, RNA-seq. All data at [GEO GSE144643](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE144643). In situ Hi-C (HEK293FT kidney cells, IDR wild type and mutated, biological and technical replicates) at [GEO GSE143465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE143465). <details>
    <summary>Paper</summary>
    Ahn, Jeong Hyun, Eric S. Davis, Timothy A. Daugird, Shuai Zhao, Ivana Yoseli Quiroga, Hidetaka Uryu, Jie Li, et al. “Phase Separation Drives Aberrant Chromatin Looping and Cancer Development.” *Nature* 595, no. 7868 (July 22, 2021): 591–95. https://doi.org/10.1038/s41586-021-03662-5.
</details>

- 3D chromatin reorganization during different types of cellular senescence, replicative (RS) and oncogene-induced (OIS over time course). Senescence-associated heterochromatin foci (SAHFs), formed with the help of DNMT1 via regulation of HMGA2 expression. WI38 primary fibroblasts. OIS - gain in long-range contacts. diffHiC analysis, differential regions enriched in H3K9me3. TADkit for 3D modeling, [visualization](https://vre.multiscalegenomics.eu/data_repositories/data_senescence.php) ([archived copy](https://web.archive.org/web/20230109165833/https://vre.multiscalegenomics.eu/data_repositories/data_senescence.php)). Data (Hi-C replicates, different conditions, timecourse, H3K4me3/H3K9me3/H3K27ac ChIP-seq, RNA-seq) [GEO GSE130306](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130306) <details>
    <summary>Paper</summary>
    Sati, Satish, Boyan Bonev, Quentin Szabo, Daniel Jost, Paul Bensadoun, Francois Serra, Vincent Loubiere, et al. “4D Genome Rewiring during Oncogene-Induced and Replicative Senescence.” *Molecular Cell* 78, no. 3 (May 2020): 522–538.e9. https://doi.org/10.1016/j.molcel.2020.03.007.
</details>

- WIZ (widely interspaced zinc finger-containing protein) - new loop-organizing protein, colocalizes with CTCF and cohesin across the genome. Loss of WIZ increases cohesin occupancy and DNA loops. WIZ maintains proper gene expression and stem cell identity. Arima, Juicer. [GEO GSE137285](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE137285) - RNA-seq, ChIP-seq, Hi-C replicates in WT and WIZdel mouse ESCs. <details>
    <summary>Paper</summary>
    Justice, Megan, Zachary M. Carico, Holden C. Stefan, and Jill M. Dowen. “A WIZ/Cohesin/CTCF Complex Anchors DNA Loops to Define Gene Expression and Cell Identity.” *Cell Reports* 31, no. 2 (April 2020): 107503. https://doi.org/10.1016/j.celrep.2020.03.067.
</details>

- X chromosome sex differences in Drosophila. Male X chromosome has two-fold upregulation of gene expression, more mid/long-range interactions, weaker boundaries marked by BEAF-32, CP190, Chromator, and CLAMP, a dosage compensation complex cofactor. Less negative slope in distance-dependent decay of interactions, less clustered top scoring interactions (more randomness), more open structure overall. Local score differentiator (LSD-score) to call differential TAD boundaries in CNV-independent manner - more non-matching boundaries than autosomes, ~20% appearing and ~35% disappearing boundaries. Enrichment in epigenomic marks identified stronger boundary association with MSL (male-specific lethal complex) and CLAMP binding. Many other experimental observations. hiclib, hicpipe processing. R implementation of LSD differential TAD analysis (the Bitbucket repository is no longer available), Hi-C data in bedGraph format [GEO GSE94115](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94115), [Tweet](https://twitter.com/3DGenome_KPal/status/1198911861493837830?s=20) <details>
    <summary>Paper</summary>
    Pal, Koustav, Mattia Forcato, Daniel Jost, Thomas Sexton, Cédric Vaillant, Elisa Salviato, Emilia Maria Cristina Mazza, Enrico Lugli, Giacomo Cavalli, and Francesco Ferrari. “Global Chromatin Conformation Differences in the Drosophila Dosage Compensated Chromosome X.” *Nature Communications* 10, no. 1 (November 25, 2019): 5355. https://doi.org/10.1038/s41467-019-13350-8.
</details>

- DNA methylation linked with 3D genomics. Methylation directs PRC-dependent 3D organization of mouse ESCs. Hypomethylation in mouse ESCs driven to naive pluripotency in two inhibitors (2i) is accompanied by redistribution of polycomb H3K27me3 mark and decompaction of chromatin. Focus on HoxC, HoxD loci. Hi-C data processed with distiller and other cool-related tools. RNA-seq, H3K27me3 ChIP-seq of Mouse ESCs grown in serum and 2i conditions. Hi-C data in replicates [GEO GSE124342](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE124342) <details>
    <summary>Paper</summary>
    McLaughlin, Katy, Ilya M. Flyamer, John P. Thomson, Heidi K. Mjoseng, Ruchi Shukla, Iain Williamson, Graeme R. Grimes, et al. “DNA Methylation Directs Polycomb-Dependent 3D Genome Re-Organization in Naive Pluripotency.” *Cell Reports* 29, no. 7 (November 2019): 1974–1985.e6. https://doi.org/10.1016/j.celrep.2019.10.031.
</details>

- RNase treatment minimally affects TADs, transcription inhibition weakens TAD boundaries. K562, RNase treatment before/after crosslinking (bXL/aXL), actinomycin D (complete transcriptional arrest) treatment. Processing using cworld, 40kb resolution. Data with replicates of each condition, [GEO GSE114337](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE114337) <details>
    <summary>Paper</summary>
    Barutcu, A. Rasim, Benjamin J. Blencowe, and John L. Rinn. “Differential Contribution of Steady-State RNA and Active Transcription in Chromatin Organization.” *EMBO Reports* 20, no. 10 (October 4, 2019): e48068. https://doi.org/10.15252/embr.201948068.
</details>

- Comparison of the 3D structure of human and chimpanzee induced pluripotent stem cells. Lower-order pairwise interactions are relatively conserved, but higher-order, such as TADs, differ. HiCUP and HOMER for Hi-C data processing to 10kb resolution. Cyclic loess normalization, limma for significant interaction definition, Arrowhead on combined replicates to detect TADs.  Association of differential chromatin interactions with gene expression. PyGenomeTracks for visualization. [Workflowr code](https://ittaieres.github.io/HiCiPSC/), Processed Hi-C data (4 human and 4 chimp iPSCs) [GEO GSE122520](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122520) <details>
    <summary>Paper</summary>
    Eres, Ittai E., Kaixuan Luo, Chiaowen Joyce Hsiao, Lauren E. Blake, and Yoav Gilad. “Reorganization of 3D Genome Structure May Contribute to Gene Regulatory Evolution in Primates.” *PLOS Genetics* 15, no. 7 (July 19, 2019): e1008278. https://doi.org/10.1371/journal.pgen.1008278.
</details>

- DNA loop changes during macrophage development (THP-1 monocyte to macrophage development under 72h PMA treatment). In situ Hi-C (>5bn reads per sample, 10kb resolution), RNA-seq, ATAC-seq, CTCF and H3K27ac ChIP-seq. Formation of multi-hubs at key macrophage genes. Differential (dynamic, DESeq2-detected) loops are enriched for AP-1, more enriched in H3K27ac, in contrast to static loops. Association between local H3K27ac and transcription level with distal DNA elements with elevated H3K27ac. Very few genes and lower H3K27ac signal in lost loops, more genes and H3K27ac signal in gained loops. Fold changes in H3K27ac signal positively correlate with DNA looping. Macrophage development-specific gene ontology enrichments. Network analysis for multi-loop multi-enhancer activation hubs identification. [GEO GSE96800 ChIP-seq, ATAC-seq, RNA-seq](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96800), [Two Hi-C samples, THP-1 PMA-treated and untreated, SRA PRJNA385337](https://www.ncbi.nlm.nih.gov/bioproject/385337). 
    - [Supplemental material](https://www.cell.com/molecular-cell/fulltext/S1097-2765(17)30603-2#supplementaryMaterial): 
        - `Table S1`. DNA Loops in Untreated THP-1 Cells, 16067. Text, hg19 genomic coordinates, columns: anchor1_chrom anchor1_start anchor1_end anchor2_chrom anchor2_start anchor2_end sample -log10(P) anchor1_strand anchor2_strand
        - `Table S2`. DNA Loops in PMA-Treated THP-1 Cells, 16335.
        - `Table S3`. Differential Loops

    <details>
    <summary>Paper</summary>

    Phanstiel, Douglas H., Kevin Van Bortle, Damek Spacek, Gaelen T. Hess, Muhammad Saad Shamim, Ido Machol, Michael I. Love, Erez Lieberman Aiden, Michael C. Bassik, and Michael P. Snyder. “Static and Dynamic DNA Loops Form AP-1-Bound Activation Hubs during Macrophage Development.” *Molecular Cell* 67, no. 6 (September 2017): 1037–1048.e6. https://doi.org/10.1016/j.molcel.2017.08.006.
    </details>

# Timecourse Hi-C

- The role of p53 in spatio-temporal chromatin regulation. HCT116 cells treated with Nutlin-3a, an inhibitor of the p53-HDM2 interaction, to activate p53, collected at 1, 4, 7, 10, and 24 hours. Hi-C, promoter capture Hi-C, ChIP-seq, RNA-seq. Compartment activation at 1 hour, inactivation from 10 hours onward. p53 controls distal genes through new and pre-existing enhancer-promoter loops in a cohesin-dependent manner. New p53-regulated genes. [GSE235947](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE235947). [GitHub](https://github.com/fransua/TADbit/tree/p53_javierre) <details>
    <summary>Paper</summary>
    Serra, François, Andrea Nieto-Aliseda, Lucía Fanlo-Escudero, Llorenç Rovirosa, Mónica Cabrera-Pasadas, Aleksey Lazarenkov, Blanca Urmeneta, et al. “p53 Rapidly Restructures 3D Chromatin Organization to Trigger a Transcriptional Response.” *Nature Communications* 15, no. 1 (April 1, 2024): 2821. https://doi.org/10.1038/s41467-024-46666-1.
</details>

- Chromatin changes during X chromosome reactivation. Mouse ESCs differentiated into neural precursor cells and reprogrammed into iPSCs (PaX system). In situ Hi-C (MboI), ATAC-seq, RNA-seq. The inactive X has A/B-like compartments, contrary to previous observations. TAD formation precedes transcription and starts from Xist-poor compartments, but does not direct chromatin opening and gene reactivation. [GSE157448](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157448) <details>
    <summary>Paper</summary>
    Bauer, Moritz, Enrique Vidal, Eduard Zorita, Nil Üresin, Stefan F. Pinter, Guillaume J. Filion, and Bernhard Payer. “Chromosome Compartments on the Inactive X Guide TAD Formation Independently of Transcription during X-Reactivation.” *Nature Communications* 12, no. 1 (June 9, 2021): 3499. https://doi.org/10.1038/s41467-021-23610-1.
</details>

- Hi-C time course of the circadian cycle in mouse liver, four time points (0, 6, 12, 18 hours), three replicates. Also, promoter capture Hi-C, gene expression, open chromatin. Oscillatory chromatin compartments, correspondence between gene expression and A/B compartment switching. TADs are relatively invariant. [HiCUP](https://github.com/mdozmorov/HiC_tools#hicup) and [Juicer](https://github.com/mdozmorov/HiC_tools#juicer) processing, KR normalization, 10, 25, 50kb resolution, [TADtool](https://github.com/mdozmorov/HiC_tools#tadtool) for TAD calling, [CHiCAGO](https://github.com/mdozmorov/HiC_tools#chicago) for promoter capture Hi-C. [GSE155161](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155161) <details>
    <summary>Paper</summary>
    Furlan-Magaril, Mayra, Masami Ando-Kuri, Rodrigo G. Arzate-Mejía, Jörg Morf, Jonathan Cairns, Abraham Román-Figueroa, Luis Tenorio-Hernández, et al. “The Global and Promoter-Centric 3D Genome Organization Temporally Resolved during a Circadian Cycle.” *Genome Biology* 22, no. 1 (June 8, 2021): 162. https://doi.org/10.1186/s13059-021-02374-3.
</details>

- Effect of X-ray radiation on the 3D genome, fibroblasts (normal and ATM-deficient) and GM12878. Hi-C before radiation and 30 minutes, 24 hours, and 5 days after. TAD boundary strengthening (InsulationScore, HiCRatio), increase in CTCF loops. A/B compartment identity is not affected. ATM is necessary for 3D structure changes after radiation. Changes are cell type-specific. [GSE136899](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136899) <details>
    <summary>Paper</summary>
    Sanders, Jacob T., Trevor F. Freeman, Yang Xu, Rosela Golloshi, Mary A. Stallard, Ashtyn M. Hill, Rebeca San Martin, Adayabalam S. Balajee, and Rachel Patton McCord. “Radiation-Induced DNA Damage and Repair Effects on 3D Genome Organization.” *Nature Communications* 11, no. 1 (December 2, 2020): 6178. https://doi.org/10.1038/s41467-020-20047-w.
</details>

- 3D genomics of human embryogenesis. Human and mouse sperm differ: human sperm don't have TADs, which are gradually established in embryogenesis and require zygotic genome activation and CTCF. A/B compartments are lost at the 2-cell stage and re-established later. Six stages of spatiotemporal Hi-C during human embryogenesis including sperm, 2-cell, 8-cell, morula, blastocysts, and six-week-old embryos. [GitHub](https://github.com/ChenXP0310/2019-humanembryo3D). Data: [CRA000852](https://ngdc.cncb.ac.cn/search/?dbId=gsa&q=CRA000852), [CRA000108](https://ngdc.cncb.ac.cn/search/?dbId=gsa&q=CRA000108). <details>
    <summary>Paper</summary>
    Chen, Xuepeng, Yuwen Ke, Keliang Wu, Han Zhao, Yaoyu Sun, Lei Gao, Zhenbo Liu, et al. “Key Role for CTCF in Establishing Chromatin Structure in Human Embryos.” *Nature* 576, no. 7786 (December 12, 2019): 306–10. https://doi.org/10.1038/s41586-019-1812-0.
</details>

- 3D structure changes during spermatogenesis in mouse. Hi-C, RNA-seq, CTCF/REC8/RAD21L ChIP-seq. Description of biology of each stage (Fibroblasts, spermatogonia, leptonema/zygonema, pachynema/diplonema, round spermatids, sperm), and A/B compartment and TAD analysis ([TADbit](#tadbit), insulation score), data normalized with ICE. Integration with differential expression. Changes in distribution of CTCF and cohesins (REC8 and RAD21L). Key tools: BBDuk (BBMap), TADbit, HiCExplorer, HiCRep, DeepTools. Data (no replicates) [GEO GSE132054](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132054) <details>
    <summary>Paper</summary>
    Vara, Covadonga, Andreu Paytuví-Gallart, Yasmina Cuartero, François Le Dily, Francisca Garcia, Judit Salvà-Castro, Laura Gómez-H, et al. “Three-Dimensional Genomic Structure and Cohesin Occupancy Correlate with Transcriptional Activity during Spermatogenesis.” *Cell Reports* 28, no. 2 (July 2019): 352–367.e9. https://doi.org/10.1016/j.celrep.2019.06.037.
</details>

- Long-range TAD-TAD interactions form [cliques](#tadcliques) (>3 interacting TADs), which are enriched in B compartments and LADs and have downregulated gene expression. Graph representation of TAD interactions. Quantifying statistical significance of between-TAD interactions. TAD boundaries are conserved. TAD cliques are dynamic. Permutation test preserving distances. Armatus for TAD detection. hiclib for data processing, Juicebox for visualization. Data: Time course differentiation of human adipose stem cells (day 0, 1, and 3). Hi-C (two replicates), Lamin B1 ChIP-seq, H3K9me3. [GEO GSE109924](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE109924). Also used mouse ES differentiation (Bonev 2017), mouse B cell reprogramming (Stadhouders 2018), scHi-C (Nagano 2017) <details>
    <summary>Paper</summary>
    Paulsen, Jonas, Tharvesh M. Liyakat Ali, Maxim Nekrasov, Erwan Delbarre, Marie-Odile Baudement, Sebastian Kurscheid, David Tremethick, and Philippe Collas. “Long-Range Interactions between Topologically Associating Domains Shape the Four-Dimensional Genome during Differentiation.” *Nature Genetics* 51, no. 5 (May 2019): 835–43. https://doi.org/10.1038/s41588-019-0392-0.
</details>

- Pathway of mitotic chromosome formation. Hi-C time course and imaging of synchronized chicken DT40 cells entering mitosis, in duplicate, polymer simulations. Interphase organization is lost in prophase, ~60kb loops form, then ~80kb inner loops nest within ~400kb outer loops in prometaphase, helical arrangement. Depletion of condensin I and II (auxin-inducible degron) shows their distinct roles. [GSE102740](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE102740) <details>
    <summary>Paper</summary>
    Gibcus, Johan H., Kumiko Samejima, Anton Goloborodko, Itaru Samejima, Natalia Naumova, Johannes Nuebler, Masato T. Kanemaki, et al. “A Pathway for Mitotic Chromosome Formation.” *Science* 359, no. 6376 (February 9, 2018): eaao6135. https://doi.org/10.1126/science.aao6135.
</details>

- Hi-C time course of reprogramming of mouse B cells into pluripotent stem cells, six stages. The proportions of A (~40%) and B (~60%) compartments are stable, but 20% of the genome switches compartments at some time point. A-to-B switching is accompanied by downregulation of genes, and vice versa, 3D changes often precede expression changes. TAD boundaries are reproducible (Jaccard > 0.8), newly acquired ones are relatively depleted in CTCF binding. TAD insulation (I) score, domain (D) score. Hi-C and 4C-seq data at [GSE96611](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96611). <details>
    <summary>Paper</summary>
    Stadhouders, Ralph, Enrique Vidal, François Serra, Bruno Di Stefano, François Le Dily, Javier Quilez, Antonio Gomez, et al. “Transcription Factors Orchestrate Dynamic Interplay between Genome Topology and Gene Regulation during Cell Reprogramming.” *Nature Genetics* 50, no. 2 (February 2018): 238–49. https://doi.org/10.1038/s41588-017-0030-7.
</details>

- Transcriptomes, DNA methylomes (STEM-seq), and Hi-C of early lineages in pre-, peri-, and postimplantation mouse embryos. Global demethylation and remethylation correlate with chromatin compartments. Allele- and lineage-specific de novo methylation. [GSE76505](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE76505) <details>
    <summary>Paper</summary>
    Zhang, Yu, Yunlong Xiang, Qiangzong Yin, Zhenhai Du, Xu Peng, Qiujun Wang, Miguel Fidalgo, et al. “Dynamic Epigenomic Landscapes during Early Lineage Specification in Mouse Embryos.” *Nature Genetics* 50, no. 1 (January 2018): 96–105. https://doi.org/10.1038/s41588-017-0003-x.
</details>

- Developmental time course Hi-C. Data in preimplantation embryos at the following stages: gametes (sperm and MII oocyte), pronuclear stage 5 (PN5) zygotes, early 2-cell, late 2-cell, 8-cell, inner cell masses (ICM), and mouse embryonic stem cells (mES). Low-input Hi-C technology (sisHi-C). TADs are initially absent, then gradually appear. HiCPro mapping, Pearson correlation on low-resolution matrices, allele resolving. Data:  [GEO GSE82185](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE82185) <details>
    <summary>Paper</summary>
    Du, Zhenhai, Hui Zheng, Bo Huang, Rui Ma, Jingyi Wu, Xianglin Zhang, Jing He, et al. “Allelic Reprogramming of 3D Chromatin Architecture during Early Mammalian Development.” *Nature* 547, no. 7662 (July 2017): 232–35. https://doi.org/10.1038/nature23263.
</details>

- 3D timecourse changes during mouse gametes (sperm and MII oocyte) and early embryos development, from zygotic (no TADs, many long-range interactions) to 2-, 4-, 8-cell, blastocyst and E7.5 mature embryos (TADs established after several rounds of DNA replication). A/B compartments associated with un/methylated CpGs, respectively. PC1, directionality index, insulation score to define compartments and TADs, these metrics increase in magnitude/strength during maturation. Enrichment in CTCF, SMC1, H3K4me3, H3K27ac, H3K9ac, H3K4me1, depletion in H3K9me3, H3K36me3, H3K27me3. The compartment strength is weaker in maternal vs. paternal genomes. Covariance for each gene vs. boundary score across the timecourse. Relative TAD intensity changes. [Hi-C and RNA-seq data at different stages, some replicates](http://bigd.big.ac.cn/bioproject/browse/PRJCA000241) <details>
    <summary>Paper</summary>
    Ke, Yuwen, Yanan Xu, Xuepeng Chen, Songjie Feng, Zhenbo Liu, Yaoyu Sun, Xuelong Yao, et al. “3D Chromatin Structures of Mature Gametes and Structural Reprogramming during Mammalian Embryogenesis.” *Cell* 170, no. 2 (July 2017): 367–381.e20. https://doi.org/10.1016/j.cell.2017.06.029.
</details>

- TADs appearing during zygotic genome activation, independent of transcription. TAD boundaries are enriched in housekeeping genes, colocalize in 3D. Drosophila. Insulation score for boundary detection. Overlap analysis of TAD boundaries. [Processed Hi-C matrices at 5kb resolution (replicates merged, .cool format) and TAD boundaries at nuclear cycle 12, 13, 14, and 3-4 hours post fertilization](https://github.com/vaquerizaslab/Hug-et-al-Cell-2017-Supp-Site) <details>
    <summary>Paper</summary>
    Hug, Clemens B., Alexis G. Grimaldi, Kai Kruse, and Juan M. Vaquerizas. “Chromatin Architecture Emerges during Zygotic Genome Activation Independent of Transcription.” *Cell* 169, no. 2 (April 2017): 216–228.e19. https://doi.org/10.1016/j.cell.2017.03.024.
</details>

# Capture Hi-C

- SIPs, super-interactive promoters in five hematopoietic cell types (Erythrocyte, macrophage/monocyte, megakaryocyte, naive CD4 T-cells, Neutrophils). Reanalysis of promoter-capture Hi-C data from [Javierre et al., 2016](#pchic). CHiCAGO pipeline. Promoter-interacting regions (PIRs) interacting with SIPs are more enriched in cell type-specific ATAC-seq peaks, GWAS variants for relevant cell types. SIP-associated genes are more highly expressed in relevant cells. Some SIPs are shared across cell lines. Super-SIPs.
    - [Additional File 1](https://www.biorxiv.org/content/biorxiv/early/2021/03/16/2021.03.15.435494/DC2/embed/media-2.xlsx?download=true) - Cell type-specific SIPs and genes.
    - [Additional File 2](https://www.biorxiv.org/content/biorxiv/early/2021/03/16/2021.03.15.435494/DC3/embed/media-3.xlsx?download=true) - Cell type-specific SIPs and GWAS variants

    <details>
    <summary>Paper</summary>

    Wen, Jia, Taylor M. Lagler, Quan Sun, Yuchen Yang, Jiawen Chen, Yuriko Harigaya, Vijay G. Sankaran, et al. “Super Interactive Promoters Provide Insight into Cell Type-Specific Regulatory Networks in Blood Lineage Cell Types.” *PLOS Genetics* 18, no. 1 (January 31, 2022): e1009984. https://doi.org/10.1371/journal.pgen.1009984.
    </details>

- Prioritization of COVID-19 candidate genes using 3D chromosomal topology. Applying COGS (Capture Hi-C Omnibus Gene Score), a statistical pipeline for linking GWAS variants with their target genes based on 3D chromatin interaction data. [COVID-19 GWAS data](https://www.covid19hg.org/results/r5/). Promoter-capture Hi-C data from [Javierre et al., 2016](#pchic) and Ho et al. "TOP1 inhibition therapy protects against SARS-CoV-2-induced lethal inflammation" studies ([17 human primary cell types data](https://osf.io/u8tzp/) and [SARS-CoV-2-infected lung carcinoma cells data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164533)). Four prioritization approaches, summary in [Supplementary Table S4](https://www.frontiersin.org/articles/10.3389/fgene.2021.745672/full#supplementary-material). Biological analysis. <details>
    <summary>Paper</summary>
    Thiecke, Michiel J., Emma J. Yang, Oliver S. Burren, Helen Ray-Jones, and Mikhail Spivakov. “Prioritisation of Candidate Genes Underpinning COVID-19 Host Genetic Traits Based on High-Resolution 3D Chromosomal Topology.” *Frontiers in Genetics* 12 (October 25, 2021): 745672. https://doi.org/10.3389/fgene.2021.745672.
</details>

- [Database of Immune Cell Expression (DICE)](https://dice-database.org/) cis-interactome project, promoter-interacting eQTLs (pieQTLs) in five immune cell types and their target genes. H3K27ac HiChIP data ([FitHiChIP](https://github.com/mdozmorov/HiC_tools#fithichip), two background models), more sensitive for H3K27ac-marked regions than promoter capture Hi-C. Median interaction distance 120-235kb. pieQTLs are enriched for disease-associated variants. Over 40% of promoter interactions are with other promoters. [Supplementary tables](https://www.nature.com/articles/s41588-020-00745-3#Sec30) - hg19 genomic coordinates of H3K27ac peaks, summary of promoter interactions, pieQTLs in each cell type. Controlled-access data at dbGaP, [phs001703](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs001703). [GitHub](https://github.com/ay-lab/pieQTL_NG) <details>
    <summary>Paper</summary>
    Chandra, Vivek, Sourya Bhattacharyya, Benjamin J. Schmiedel, Ariel Madrigal, Cristian Gonzalez-Colin, Stephanie Fotsing, Austin Crinklaw, et al. “Promoter-Interacting Expression Quantitative Trait Loci Are Enriched for Functional Genetic Variants.” *Nature Genetics* 53, no. 1 (January 2021): 110–19. https://doi.org/10.1038/s41588-020-00745-3.
</details>

- Promoter-enhancer contacts occur in a cohesin-dependent and a cohesin-independent manner. Promoter Capture Hi-C on degradation of cohesin (SCC1 subunit) and CTCF (both targeted by auxin-inducible degron and mEGFP reporter) in G1-synchronized HeLa cells. The majority of promoter contacts are lost (associated with transcriptional changes, SLAM-seq) but some are retained and gained. Cohesin-independent promoter contacts interact with active enhancers. Cohesin-dependent interactions are typically longer and associated with CTCF, while cohesin-independent interactions are shorter and associated with active promoters and enhancers. HiCUP, CHiCAGO, Chicdiff. [Processed data](https://osf.io/brzuc/), replicates of promoter-capture Hi-C data [GEO GSE145735](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE145735), replicates of SLAM-seq data [GEO GSE145734](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE145734) <details>
    <summary>Paper</summary>
    Thiecke, Michiel J., Gordana Wutz, Matthias Muhar, Wen Tang, Stephen Bevan, Valeriya Malysheva, Roman Stocsits, et al. “Cohesin-Dependent and -Independent Mechanisms Mediate Chromosomal Contacts between Promoters and Enhancers.” *Cell Reports* 32, no. 3 (July 2020): 107929. https://doi.org/10.1016/j.celrep.2020.107929.
</details>

- Promoter-enhancer interactions. Promoter-capture Hi-C, 27 human cell lines. Well-formatted data and hg19 genomic coordinates in [Supplementary material](https://www.nature.com/articles/s41588-019-0494-8#Sec23) and http://www.3div.kr/capture_hic (see [3DIV](#3div)) <details>
    <summary>Paper</summary>
    Jung, Inkyung, Anthony Schmitt, Yarui Diao, Andrew J. Lee, Tristin Liu, Dongchan Yang, Catherine Tan, et al. “A Compendium of Promoter-Centered Long-Range Chromatin Interactions in the Human Genome.” *Nature Genetics* 51, no. 10 (October 2019): 1442–49. https://doi.org/10.1038/s41588-019-0494-8.
</details>

- Promoter capture Hi-C of mouse ESCs, epiblast stem cells (EpiSCs), and Nanog-/- ESCs, two biological replicates each. Super-enhancers form networks contacting multiple promoters, which are rewired between pluripotent states. Long-range promoter-super-enhancer interactions are more prevalent in ESCs and partly depend on Nanog. CHiCAGO for calling interactions. [GSE103053](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103053) <details>
    <summary>Paper</summary>
    Novo, Clara Lopes, Biola-Maria Javierre, Jonathan Cairns, Anne Segonds-Pichon, Steven W. Wingett, Paula Freire-Pritchett, Mayra Furlan-Magaril, Stefan Schoenfelder, Peter Fraser, and Peter J. Rugg-Gunn. “Long-Range Enhancer Interactions Are Prevalent in Mouse Embryonic Stem Cells and Are Reorganized upon Pluripotent State Transition.” *Cell Reports* 22, no. 10 (March 2018): 2615–27. https://doi.org/10.1016/j.celrep.2018.02.040.
</details>

- <a name="pchic">Promoter capture Hi-C in 17 blood cell types.</a> Chromatin interactions are cell type-specific. >50% interactions are one-to-one. Enriched in H3K27ac and H3K4me1 (active enhancers). GWAS loci enriched in PIRs. Table S3 lists prioritized genes/SNPs, for autoimmune diseases. HiCUP, CHiCAGO processing. More than 2,500 potential disease-associated genes are linked to GWAS SNPs. [Raw](https://ega-archive.org/studies/EGAS00001001911) and [processed](https://osf.io/u8tzp/) data. <details>
    <summary>Paper</summary>
    Javierre, Biola M., Oliver S. Burren, Steven P. Wilder, Roman Kreuzhuber, Steven M. Hill, Sven Sewitz, Jonathan Cairns, et al. “Lineage-Specific Genome Architecture Links Enhancers and Non-Coding Disease Variants to Target Gene Promoters.” *Cell* 167, no. 5 (November 2016): 1369–1384.e19. https://doi.org/10.1016/j.cell.2016.09.037.
</details>

- Genomic duplications can form new TADs (neo-TADs). Capture Hi-C and 4C-seq of duplications at the Sox9/Kcnj locus, mouse embryonic limbs (E12.5, mutants and wild type) and patient fibroblasts. Duplications within a TAD increase contacts without changing TAD structure, while duplications extending over the boundary form an insulated neo-TAD. Capture Hi-C data at [GSE78072](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE78072) <details>
    <summary>Paper</summary>
    Franke, Martin, Daniel M. Ibrahim, Guillaume Andrey, Wibke Schwarzer, Verena Heinrich, Robert Schöpflin, Katerina Kraft, et al. “Formation of New Chromatin Domains Determines Pathogenicity of Genomic Duplications.” *Nature* 538, no. 7624 (October 2016): 265–69. https://doi.org/10.1038/nature19800.
</details>

- Capture Hi-C technology, promoter capture of almost 22,000 promoters in GM12878 and CD34+ cells. Capture Hi-C identifies many more promoter interactions than Hi-C. Transcriptionally active genes interact with enhancers with active histone signatures, inactive genes interact with elements marked by repressive features. CTCF does not prevent long-range interactions. [GOTHiC](https://github.com/mdozmorov/HiC_tools#gothic) to identify significant interactions. [E-MTAB-2323](https://www.ebi.ac.uk/arrayexpress/experiments/E-MTAB-2323/) <details>
    <summary>Paper</summary>
    Mifsud, Borbala, Filipe Tavares-Cadete, Alice N. Young, Robert Sugar, Stefan Schoenfelder, Lauren Ferreira, Steven W. Wingett, et al. “Mapping Long-Range Promoter Contacts in Human Cells with High-Resolution Capture Hi-C.” *Nature Genetics* 47, no. 6 (June 2015): 598–606. https://doi.org/10.1038/ng.3286.
</details>

# Single-cell Hi-C

See [Notes on single-cell Hi-C technologies, tools, and data](https://github.com/mdozmorov/scHiC_notes) repository

# Micro-C

See the [Micro-C](https://github.com/mdozmorov/HiC_tools#micro-c) section in the [HiC_tools](https://github.com/mdozmorov/HiC_tools) repository

# GAM

Genome Architecture Mapping data

- [GEO GSE64881](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE64881) - mouse ES cell GAM matrices at 1Mb and 30kb resolution <details>
    <summary>Paper</summary>
    Beagrie, Robert A., Antonio Scialdone, Markus Schueler, Dorothee C. A. Kraemer, Mita Chotalia, Sheila Q. Xie, Mariano Barbieri, et al. “Complex Multi-Enhancer Contacts Captured by Genome Architecture Mapping.” *Nature* 543, no. 7646 (March 2017): 519–24. https://doi.org/10.1038/nature21411.
</details>

# Imaging

- Single-cell level massively multiplexed FISH ([MERFISH](#merfish), sequential genome imaging) to measure 3D genome structure in the context of gene expression and nuclear structures. Approx. 650 loci, 50kb resolution, on chr21 10.4-46.7Mb from the hg38 genome assembly, IMR90 cells, population average from approx. 12K chr21 copies, multiple rounds of hybridization. Investigation of TADs, A/B compartments, 87% agreement with bulk Hi-C. Association with cell type markers, transcription. Genome-scale imaging using barcodes, 1041 30kb loci covering autosomes and chrX of IMR90, over 5K cells, 5 replicates. [Processed multiplexed FISH data and more, TXT format](https://zenodo.org/record/3928890), [GitHub](https://github.com/ZhuangLab/Chromatin_Analysis_2020_cell) <details>
    <summary>Paper</summary>
    Su, Jun-Han, Pu Zheng, Seon S. Kinrot, Bogdan Bintu, and Xiaowei Zhuang. “Genome-Scale Imaging of the 3D Organization and Transcriptional Activity of Chromatin.” *Cell* 182, no. 6 (September 2020): 1641–1659.e26. https://doi.org/10.1016/j.cell.2020.07.032.
</details>

- <a name="merfish">[MERFISH](https://github.com/BogdanBintu/ChromatinImaging)</a> - Super-resolution imaging technology, reconstruction of 3D structure in single cells at 30kb resolution, 1.2Mb region of Chr21 in IMR90 cells. Distance maps obtained by microscopy show smaller distances for loci within TADs and larger distances between TADs. TAD-like structures exist in single cells. 2.5Mb region of Chr21 in HCT116 cells, cohesin depletion does not abolish TADs, only alters their preferential positioning. Multi-point (triplet) interactions are prevalent. TAD boundaries are highly heterogeneous in single cells. Diffraction-limited and STORM (stochastic optical reconstruction microscopy) imaging. [GitHub](https://github.com/BogdanBintu/ChromatinImaging) <details>
    <summary>Paper</summary>
    Bintu, Bogdan, Leslie J. Mateo, Jun-Han Su, Nicholas A. Sinnott-Armstrong, Mirae Parker, Seon Kinrot, Kei Yamaya, Alistair N. Boettiger, and Xiaowei Zhuang. “Super-Resolution Chromatin Tracing Reveals Domains and Cooperative Interactions in Single Cells.” *Science* 362, no. 6413 (October 26, 2018): eaau1783. https://doi.org/10.1126/science.aau1783.
</details>

- <a name="dpdchrom">[Parser of multiplexed single-cell imaging data from Bintu et al. 2018 and Su et al. 2020](https://github.com/agalitsyna/DPDchrom_input_parser)</a> - Take 3D coordinates of the regions as input and write the distance and contact matrices for these datasets.

# CTCF

[Notes on CTCF motifs and data](CTCF/README.md)

# Integrative Hi-C

- Link between DNA methylation, 3D genome regulation, replication timing. Hypomethylation, shift in partially methylated domain boundaries, are associated with the disruption of 3D genome compartmentalization, replication timing heterogeneity, loss of allele-specific replication, change in gene expression. Wide (non-canonical) H3K4me3-H3K9me3 domains protect late replication. [GEO GSE158011](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE158011) -  Repli-seq, in situ Hi-C in HCT116 and DKO1 cells, 10X Genomics single cell RNA-seq, Nanopore sequencing; [GEO GSE58638](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE58638) - Histone ChIP-seq, and more references in Methods. [Scripts](https://github.com/qianxidu/Replication_Timing_Du_et_al_2021) and many tools in Methods. <details>
    <summary>Paper</summary>
    Du, Qian, Grady C. Smith, Phuc Loi Luu, James M. Ferguson, Nicola J. Armstrong, C. Elizabeth Caldon, Elyssa M. Campbell, et al. “DNA Methylation Is Required to Maintain Both DNA Replication Timing Precision and 3D Genome Organization Integrity.” *Cell Reports* 36, no. 12 (September 2021): 109722. https://doi.org/10.1016/j.celrep.2021.109722.
</details>

- Genome-wide maps linking disease variants to genes. [Activity-By-Contact (ABC) Model](#abc). 72 diseases and complex traits (non-specific, no psychiatric), linking 5036 fine-mapped GWAS signals to 2249 genes. 577 genes influence multiple phenotypes. Nearly half enhancers regulate multiple genes. [Table S7](https://www.biorxiv.org/content/biorxiv/early/2020/09/03/2020.09.01.278093/DC6/embed/media-6.tsv?download=true) - Summary of diseases and traits. [Table S9](https://www.biorxiv.org/content/biorxiv/early/2020/09/03/2020.09.01.278093/DC8/embed/media-8.tsv?download=true) - ABC-Max predictions for 72 diseases and complex traits. <details>
    <summary>Paper</summary>
    Nasser, Joseph, Drew T. Bergman, Charles P. Fulco, Philine Guckelberger, Benjamin R. Doughty, Tejal A. Patwardhan, Thouis R. Jones, et al. “Genome-Wide Enhancer Maps Link Risk Variants to Disease Genes.” *Nature* 593, no. 7858 (May 13, 2021): 238–43. https://doi.org/10.1038/s41586-021-03446-x.
</details>

- <a name="matcha">[MATCHA](https://github.com/ma-compbio/MATCHA)</a> - hypergraph representation learning to denoise and predict multi-way chromatin interactions (SPRITE, ChIA-Drop).
    - GM12878-specific [SPRITE](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE114242), [Hi-C](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63525), [single-cell Hi-C](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84920) data (also, [Repli-seq](https://data.4dnucleome.org/experiments-repliseq/4DNEXI55T28T/)).
    - Drosophila S2 cell line [ChIA-Drop](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE109355), [Hi-C](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE99104)

    <details>
    <summary>Paper</summary>

    Zhang, Ruochi, and Jian Ma. “MATCHA: Probing Multi-Way Chromatin Interaction with Hypergraph Representation Learning.” *Cell Systems* 10, no. 5 (May 2020): 397–407.e5. https://doi.org/10.1016/j.cels.2020.04.004.
    </details>

- Promoter-enhancer predictions in 131 cell types and tissues using the Activity-By-Contact (ABC) Model, based on chromatin state (ATAC-seq) and 3D folding (consensus Hi-C). ABC model assumes an element’s quantitative effect on a gene should depend on its strength as an enhancer (Activity) weighted by how often it comes into 3D contact with the promoter of the gene (Contact), and that the relative contribution of an element on a gene’s expression (as assayed by the proportional decrease in expression following CRISPR-inhibition) should depend on that element’s effect divided by the total effect of all elements. Outperforms distance-based methods, 3D-based only, machine learning approaches. [Enhancer-promoter predictions for GM12878, K562, liver, LNCAP, mESCs, NCCIT cells](https://osf.io/uhnb4/), more at [Engreitz Lab page](https://www.engreitzlab.org/resources/). GitHub repository <a name="abc">[broadinstitute/ABC-Enhancer-Gene-Prediction](https://github.com/broadinstitute/ABC-Enhancer-Gene-Prediction)</a>. <details>
    <summary>Paper</summary>
    Fulco, Charles P., Joseph Nasser, Thouis R. Jones, Glen Munson, Drew T. Bergman, Vidya Subramanian, Sharon R. Grossman, et al. “Activity-by-Contact Model of Enhancer–Promoter Regulation from Thousands of CRISPR Perturbations.” *Nature Genetics* 51, no. 12 (December 2019): 1664–69. https://doi.org/10.1038/s41588-019-0538-0.
</details>

- 3D structure mediates the effect of genetic variants on gene expression. 317 lymphoblastoid (LCL) and 78 fibroblast (FIB) cell lines, Hi-C data from Rao et al. 2014 paper. Regulatory elements identified from H3K4me1, H3K4me3, H3K27ac ChIP-seq. The regulatory activity is structured in 12,583 well-delimited cis-regulatory domains (CRDs) that respect the local chromatin organization into topologically associating domains (TADs) but constitute finer organization. 30 trans-regulatory hubs (TRHs) formed by CRDs on distinct chromosomes, associated with AB compartments and allelic regulation. [Processed data](https://zenodo.org/record/2572871) - cQTLs - variants associated with chromatin peak activity; (cis/trans) eQTLs - variants associated with gene expression; aCRD-QTLs - variants associated with CRD activity; sCRD-QTLs - variants associated with CRD structure; chromatin peaks, and CRDs. For LCL and FIB cell lines, coordinates in hg19. <details>
    <summary>Paper</summary>
    Delaneau, O., M. Zazhytska, C. Borel, G. Giannuzzi, G. Rey, C. Howald, S. Kumar, et al. “Chromatin Three-Dimensional Interactions Mediate Genetic Effects on Gene Expression.” *Science* 364, no. 6439 (May 3, 2019): eaat8266. https://doi.org/10.1126/science.aat8266.
</details>

- [Consensus Hi-C matrix, FTP](ftp://ftp.broadinstitute.org/outgoing/lincRNA/average_hic/average_hic.v2.191020.tar.gz), mean of 10 cell line-specific matrices, from the [ABC model](#abc) study (Nasser et al., 2021).

# Misc

- <a name="rnachrom">[RNA-Chrom](https://rnachrom2.bioinf.fbb.msu.ru/)</a> - database of RNA-chromatin interactions. Human & mouse. Manually curated. Data from "all-to-all" methods (MARGI, GRID-seq, ChAR-seq, iMARGI, RADICL-seq, Red-C) and "one-to-all" methods (RAP, CHART-seq, CgURO-seq, dChIRP-seq, ChOP-seq, CHIRT-seq), databases. Uniform processing. RNA- and DNA-centric searches. Video [tutorial 1](https://youtu.be/O7g7myhPsy0), [tutorial 2](https://youtu.be/RFWlzayrsNo). [Download](http://bioinf.fbb.msu.ru/rna_chrom/download/). <details>
    <summary>Paper</summary>
    Ryabykh, G. K., S. V. Kuznetsov, Y. D. Korostelev, A. I. Sigorskikh, A. A. Zharikova, and A. A. Mironov. “RNA-Chrom: A Manually Curated Analytical Database of RNA–Chromatin Interactome.” *Database* 2023 (April 24, 2023): baad025. https://doi.org/10.1093/database/baad025.
</details>

- <a name="nucposdb">[NucPosDB](https://generegulation.org/nucposdb/)</a> - nucleosome positioning database, nucleomics of cell-free DNA (cfDNA, acts as the cell memory reflecting apoptosis, necrosis, or NETosis processes). Over 16 organisms, cell types, diseases, technologies (18 experimental technologies, e.g., MNase-seq, H3 ChIP-seq, MH-seq, MPE-seq, MiSeq, NOME-seq, RED-seq). **Data** - [Stable nucleosomes of the human genome](https://generegulation.org/stable-nucleosomes/) - BED hg38/hg19 files, [experimental nucleosome maps](https://generegulation.org/nucleosome-maps-invivo/) from over 75 studies linked to GEO, [sequenced cfDNA datasets](https://generegulation.org/cfdna/) processed (BED) and raw data. **Tools** for [analysis of nucleosome mapping experiments](https://generegulation.org/software-to-analyse-nucleosome-positioning/), [prediction of nucleosome maps from DNA sequence](https://generegulation.org/nucleosome_positioning_prediction/), [analysis of sequenced cfDNA](https://generegulation.org/cfdna-analysis-tools/). Average nucleosome profiles differ between healthy and disease (inflammation, cancer) states, technology/study batches need to be considered. Maintained by [Teif lab](https://generegulation.org/). <details>
    <summary>Paper</summary>
    Shtumpf, Mariya, Kristan V. Piroeva, Shivam P. Agrawal, Divya R. Jacob, and Vladimir B. Teif. “NucPosDB: A Database of Nucleosome Positioning in Vivo and Nucleosomics of Cell-Free DNA.” *Chromosoma* 131, no. 1–2 (June 2022): 19–28. https://doi.org/10.1007/s00412-021-00766-9.
</details>

- TAD variability among 137 Hi-C samples (including replicates, 69 if not) from 9 studies. HiCrep, Jaccard, TADsim to measure similarity. Variability does not come from genetics. Introduction to TADs. 10-70% of TAD boundaries differ between replicates. 20-80% differ between biological conditions. Much less variation across individuals than across tissue types. Lab-specific source of variation - in situ vs. dilution ligation protocols, restriction enzymes not much. HiCpro to 100kb data, ICE-normalization, Armatus for TAD calling. Table 1 - all studies and accession numbers. <details>
    <summary>Paper</summary>
    Sauerwald, Natalie, Akshat Singhal, and Carl Kingsford. “Analysis of the Structural Variability of Topologically Associated Domains as Revealed by Hi-C.” *NAR Genomics and Bioinformatics* 2, no. 1 (March 1, 2020): lqz008. https://doi.org/10.1093/nargab/lqz008.
</details>

- Ultraconserved elements analysis in the context of 3D genomic structures (TADs, boundaries, loop anchors). Enriched (observed/expected overlaps) in domains, depleted in boundaries, no enrichment in loops. Separate analysis for exonic, intronic, intergenic UCEs. Human and mouse Hi-C data. Supplementary tables - coordinates of UCEs, more. [rmccole/UCEs_genome_organization](https://github.com/rmccole/UCEs_genome_organization)
    - `McCole_2018` - [Supplementary material](https://www.cell.com/action/showImagesData?pii=S2211-1247%2818%2930941-0), downloaded locally (not stored in this repository)
    - [`mmc2.xlsx`](https://ars.els-cdn.com/content/image/1-s2.0-S2211124718309410-mmc2.xlsx) - Table S1. Hi-C Datasets, genomic coordinates of human/mouse pooled domains/boundaries, cell-specific domains/boundaries
    - [`mmc3.xlsx`](https://ars.els-cdn.com/content/image/1-s2.0-S2211124718309410-mmc3.xlsx) - Table S2. Depletion/Enrichment Analysis. "C" and "D" sheets have genomic coordinates of hg19/mm9 UCEs and their Intergenic/intronic/exonic subsets.

    <details>
    <summary>Paper</summary>

    McCole, Ruth B., Jelena Erceg, Wren Saylor, and Chao-ting Wu. “Ultraconserved Elements Occupy Specific Arenas of Three-Dimensional Mammalian Genome Organization.” *Cell Reports* 24, no. 2 (July 2018): 479–88. https://doi.org/10.1016/j.celrep.2018.06.031.
    </details>

- Analysis of TAD similarity using variation of information (VI) metric as a local distance measure. Defining structurally similar and variable regions. Comparison with previous studies of genomic similarity. Cancer-normal comparison - regions containing pan-cancer genes are structurally conserved in normal-normal pairs, not in cancer-cancer. <a name="localtadsim">[Kingsford-Group/localtadsim](https://github.com/Kingsford-Group/localtadsim)</a>. 23 human Hi-C datasets, Hi-C Pro processed into 100kb matrices, Armatus to call TADs. <details>
    <summary>Paper</summary>
    Sauerwald, Natalie, and Carl Kingsford. “Quantifying the Similarity of Topological Domains across Normal and Cancer Human Cell Types.” *Bioinformatics* 34, no. 13 (July 1, 2018): i475–i483. https://doi.org/10.1093/bioinformatics/bty265.
</details>

- Comparing _in situ_ and _in solution_ Hi-C ligation protocols. Mouse liver cells and human ES cells. Two biological and two technical replicates. [GEO GSE70181](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70181) <details>
    <summary>Paper</summary>
    Nagano, Takashi, Csilla Várnai, Stefan Schoenfelder, Biola-Maria Javierre, Steven W. Wingett, and Peter Fraser. “Comparison of Hi-C Results Using in-Solution versus in-Nucleus Ligation.” *Genome Biology* 16, no. 1 (August 26, 2015): 175. https://doi.org/10.1186/s13059-015-0753-7.
</details>

- <a name="tadbit">TADbit</a> - modeling 3D structures from Hi-C data. Hi-C matrix simulation methods. [The contact maps and the underlying structures](http://sgt.cnag.cat/3dg/datasets/) ([archived ZIP](https://web.archive.org/web/20170422031122/http://sgt.cnag.cat/3dg/datasets/files/20150115_Trussart_Dataset.zip)) - simulated and real datasets, text files, square interaction matrices <details>
    <summary>Paper</summary>
    Trussart, Marie, François Serra, Davide Baù, Ivan Junier, Luís Serrano, and Marc A. Marti-Renom. “Assessing the Limits of Restraint-Based 3D Modeling of Genomes and Genomic Domains.” *Nucleic Acids Research* 43, no. 7 (April 20, 2015): 3465–77. https://doi.org/10.1093/nar/gkv221.
</details>

- [Genomic coordinates of replication domains boundaries (mm9, hg19, multiple cell lines), TAD boundaries (hg19, IMR90, 40kb and 20kb resolution)](http://mouseencode.org/publications/mcp05/) <details>
    <summary>Paper</summary>
    Pope, Benjamin D., Tyrone Ryba, Vishnu Dileep, Feng Yue, Weisheng Wu, Olgert Denas, Daniel L. Vera, et al. “Topologically Associating Domains Are Stable Units of Replication-Timing Regulation.” *Nature* 515, no. 7527 (November 20, 2014): 402–5. https://doi.org/10.1038/nature13986.
</details>
