======================================================================
MOLECULAR IDENTITY OF ADCYAP1 NEURONS IN THE NUCLEUS AMBIGUUS
Reanalysis of mouse single-nuclei RNA-seq data (GSE202760)
======================================================================

Student      : Sana Khalid
Reg. No.     : 579083
Programme    : PhD Bioinformatics
Institution  : SINES, National University of Sciences and Technology
               (NUST), Islamabad
Course       : Computing for Bioinformatics
Instructor   : Dr. Maira Jalil


1. PURPOSE
----------------------------------------------------------------------
Coverdell et al. (2022) found three neuron subtypes in the mouse
nucleus ambiguus (nAmb), marked by the genes Crhr2, Vipr2 and Adcyap1.
Crhr2 and Vipr2 neurons are branchiomotor, meaning that they control
striated muscle of the oesophagus, pharynx and larynx. The identity of
the Adcyap1 neurons was inferred but not tested in that study.

This project asks whether Adcyap1 neurons are also branchiomotor. The
script:
  - reproduces the published clusters from the deposited counts matrix;
  - tests whether Adcyap1 neurons express neuromuscular-junction (NMJ)
    genes, as branchiomotor neurons do;
  - checks whether the result is statistically robust.


2. FILES
----------------------------------------------------------------------
README.txt             This file
nAmb_reanalysis.py     Complete analysis in one script
GSE202760_dge.tsv.gz   Input counts matrix, about 4 MB (see section 4)

Created by the script:
  Four figures (.png) and three tables (.csv), listed in section 7


3. REQUIREMENTS
----------------------------------------------------------------------
Python 3.12, with the packages installed by this command:

  pip install scanpy leidenalg igraph scikit-learn matplotlib pillow scipy

Versions used for the submitted results:
  numpy 2.5.5, scipy 1.18.1, scikit-learn 1.9.1, matplotlib 3.11.2


4. INPUT DATA
----------------------------------------------------------------------
Source : NCBI Gene Expression Omnibus, accession GSE202760
Format : tab-separated counts, genes in rows and nuclei in columns
Size   : 28,062 genes x 283 nuclei

If the file is not included, download it (no login needed) from:

  https://ftp.ncbi.nlm.nih.gov/geo/series/GSE202nnn/GSE202760/suppl/GSE202760_dge.tsv.gz

Do not unzip it. Place it in the same folder as the script.


5. HOW TO RUN
----------------------------------------------------------------------
Open a terminal in the project folder and run:

  python nAmb_reanalysis.py

If the data file is in another folder, give its path:

  python nAmb_reanalysis.py path/to/GSE202760_dge.tsv.gz

The run takes about 2 minutes. Progress is printed on the screen, and
"all done." appears at the end. Results are saved in the same folder as
the script and replace any earlier versions.

If the message "Counts matrix not found" appears, the data file is
missing from the folder or the path is wrong.


6. WHAT THE SCRIPT DOES
----------------------------------------------------------------------
Step 1  Load and quality control
        Transposes the matrix and removes nuclei with fewer than 2,000
        detected genes, the threshold used in the original paper.

Step 2  Normalise and cluster
        Scales each nucleus to 10,000 counts, applies log1p, selects
        2,000 highly variable genes and runs PCA. Builds a neighbour
        graph (k = 15) on the first 6 components, then applies Leiden
        clustering at resolution 0.4.

Step 3  Annotate clusters
        Labels Isl1/Phox2b clusters as nAmb and Slc17a6/Slc6a5
        clusters as non-nAmb. Names each nAmb cluster by its highest
        marker: Crhr2, Vipr2 or Adcyap1.

Step 4  Differential expression
        Compares Adcyap1 neurons with the pooled Crhr2 and Vipr2
        neurons. Uses the Wilcoxon rank-sum test with Benjamini-
        Hochberg correction (q < 0.05).

Step 5  NMJ module score
        Scores each nucleus for eight genes: Calca, Calcb, Nrg1, Gfra1,
        Ret, Chrna1, Chodl and Slc5a7. Compares groups with a one-sided
        Mann-Whitney U test and 4,000 bootstrap resamples.

Step 6  Robustness checks
        Scans clustering resolutions from 0.2 to 1.5, repeats the
        pipeline on 50 random 80% subsamples, calculates silhouette
        widths, and repeats the module test with 5 to 30 Adcyap1
        nuclei (300 draws at each size).


7. OUTPUT FILES
----------------------------------------------------------------------
Figure numbers in the script, report and poster are different:

  File                       Report     Poster
  -------------------------  ---------  ---------
  figure1_replication.png    Figure 1   Figure 1
  figure2_adcyap1.png        Figure 3   Figure 2
  figure3_robustness.png     Figure 4   Figure 3
  figure4_programme.png      Figure 2   Figure 4

Tables:
  markers_per_subtype.csv
      Ranked marker genes for each group
  de_adcyap1_vs_branchiomotor.csv
      Differential expression results with detection rates
  nmj_module_scores.csv
      NMJ module score for each nAmb nucleus


8. EXPECTED RESULTS
----------------------------------------------------------------------
Use these values to check that the run worked:

  Nuclei after quality control      238  (paper: 238)
  Clusters                          5    (paper: 5)
  Cluster sizes                     65, 52, 51, 40, 30
  nAmb nuclei                       146  (paper: 145)
  Crhr2 / Vipr2 / Adcyap1 nuclei    51 / 65 / 30
  Genes at q < 0.05                 1,710  (569 up, 1,141 down)
  NMJ score, branchiomotor          0.566
  NMJ score, Adcyap1                -0.077
  Mann-Whitney test                 U = 123, p = 2.45e-15
  95% CI of the difference          0.555 to 0.732
  Median Jaccard index              Crhr2 0.93, Vipr2 0.94,
                                    Adcyap1 0.86

The random seed is fixed at 0. Different package versions may still
change some values slightly.


9. CONCLUSION AND LIMITATIONS
----------------------------------------------------------------------
Adcyap1 neurons have low expression of key NMJ genes, mainly Calca,
Calcb and Chodl. They are therefore molecularly non-branchiomotor,
which is consistent with a parasympathetic preganglionic identity.

  - The analysis shows molecular identity, not function. It makes no
    claim about heart rate.
  - Only 30 Adcyap1 nuclei were available, and their cluster is less
    well separated (silhouette 0.30, against 0.62 and 0.63).
  - Not all eight module genes differ: Slc5a7 and Chrna1 are not
    significant.
  - Nuclei from five mice are treated as independent samples, and the
    same data are used for clustering and testing. The p-values are
    therefore likely to be optimistic.


10. REFERENCES
----------------------------------------------------------------------
Coverdell TC, Abraham-Fan RJ, Wu C, Abbott SBG, Campbell JN. Genetic
encoding of an esophageal motor circuit. Cell Reports. 2022;
39(11):110962. https://doi.org/10.1016/j.celrep.2022.110962

Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene
expression data analysis. Genome Biology. 2018;19:15.

Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing
well-connected communities. Scientific Reports. 2019;9:5233.

The original data were generated by Coverdell et al. and obtained from
NCBI GEO.
