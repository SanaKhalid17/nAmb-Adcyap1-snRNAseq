<div align="center">

# Molecular identity of *Adcyap1* neurons in the nucleus ambiguus

**An independent Python reanalysis of mouse single-nuclei RNA-seq data (GSE202760)**

<!-- Tools -->
![Python](https://img.shields.io/badge/Python-3.12-3776AB?style=for-the-badge&logo=python&logoColor=white)
![Scanpy](https://img.shields.io/badge/Scanpy-single--cell-1B7F5C?style=for-the-badge)
![AnnData](https://img.shields.io/badge/AnnData-data%20model-4B6E8A?style=for-the-badge)
![Leiden](https://img.shields.io/badge/Leiden-clustering-7B4B94?style=for-the-badge)
![igraph](https://img.shields.io/badge/igraph-graphs-A23B72?style=for-the-badge)

![NumPy](https://img.shields.io/badge/NumPy-2.5.5-013243?style=for-the-badge&logo=numpy&logoColor=white)
![pandas](https://img.shields.io/badge/pandas-tables-150458?style=for-the-badge&logo=pandas&logoColor=white)
![SciPy](https://img.shields.io/badge/SciPy-1.18.1-8CAAE6?style=for-the-badge&logo=scipy&logoColor=white)
![scikit-learn](https://img.shields.io/badge/scikit--learn-1.9.1-F7931E?style=for-the-badge&logo=scikitlearn&logoColor=white)
![Matplotlib](https://img.shields.io/badge/Matplotlib-3.11.2-11557C?style=for-the-badge)

<!-- Project facts -->
[![GEO](https://img.shields.io/badge/GEO-GSE202760-C2410C)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202760)
[![Original paper](https://img.shields.io/badge/Paper-Cell%20Reports%202022-5B86A8)](https://doi.org/10.1016/j.celrep.2022.110962)
![Organism](https://img.shields.io/badge/Organism-Mus%20musculus-9B7B86)
![Assay](https://img.shields.io/badge/Assay-Smart--seq2%20snRNA--seq-C7A77A)
![Seed](https://img.shields.io/badge/Random%20seed-0-555555)

[Key findings](#key-findings) •
[Quick start](#quick-start) •
[Pipeline](#pipeline) •
[Results](#results) •
[Limitations](#limitations) •
[Citation](#citation)

</div>

---

## Overview

The **nucleus ambiguus (nAmb)** is a small brainstem region containing two intermingled classes of neuron:

- **Branchiomotor neurons**, which drive the striated muscle of the oesophagus, larynx and pharynx.
- **Parasympathetic preganglionic neurons**, which act on the heart and lungs.

Coverdell *et al.* (2022) identified three nAmb subtypes, marked by *Crhr2*, *Vipr2* and *Adcyap1*. They linked *Crhr2* neurons to the oesophagus and *Vipr2* neurons to the pharynx and larynx. Neither subtype changed heart rate, so *Adcyap1* neurons were proposed, by elimination, as the likely source of the cardiac effect.

> **Research question:** are *Adcyap1* neurons a third population of striated-muscle motor neurons, or do they belong to a different efferent class?

## Key findings

> [!IMPORTANT]
> *Adcyap1* nAmb neurons are **molecularly non-branchiomotor**. They have low expression of key neuromuscular-junction (NMJ) genes, consistent with a visceral preganglionic identity.

<div align="center">

| 238 | 146 | 30 | 1,710 | 0.86–0.94 |
|:---:|:---:|:---:|:---:|:---:|
| nuclei pass QC | nAmb nuclei | *Adcyap1* nuclei | genes at *q* < 0.05 | median Jaccard, nAmb subtypes |

</div>

**How closely does this match the published analysis?**

| Metric | This reanalysis | Coverdell *et al.* (2022) |
|:---|:---:|:---:|
| Software | Scanpy + Leiden | Seurat v4 |
| Nuclei passing QC | 238 | 238 |
| Clusters | 5 | 5 |
| nAmb nuclei | 146 | 145 |
| *Calca* detected in *Crhr2* nuclei | 98% | 100% |
| *Calca* detected in *Vipr2* nuclei | 72% | 70% |

## Quick start

**1. Clone the repository and install the dependencies**

```bash
git clone https://github.com/SanaKhalid17/nAmb-Adcyap1-snRNAseq.git
cd nAmb-Adcyap1-snRNAseq
pip install scanpy leidenalg igraph scikit-learn matplotlib pillow scipy
```

**2. Download the counts matrix** (about 4 MB, no login needed)

```bash
curl -O https://ftp.ncbi.nlm.nih.gov/geo/series/GSE202nnn/GSE202760/suppl/GSE202760_dge.tsv.gz
```

**3. Run the analysis** (about 2 minutes)

```bash
python nAmb_reanalysis.py
```

> [!TIP]
> If the matrix is stored elsewhere, pass its path: `python nAmb_reanalysis.py /path/to/GSE202760_dge.tsv.gz`

> [!NOTE]
> Outputs are written next to the script and overwrite earlier versions. The seed is fixed at 0, but different package versions can still shift cluster assignments slightly.

## Pipeline

```mermaid
flowchart TD
    A["GSE202760 counts<br/>283 nuclei x 28,062 genes"] --> B["Quality control<br/>at least 2,000 genes per nucleus"]
    B --> C["238 nuclei"]
    C --> D["Normalise to 10,000 counts, log1p<br/>2,000 variable genes, scale"]
    D --> E["PCA, first 6 PCs<br/>k-nearest-neighbour graph, k = 15"]
    E --> F["Leiden clustering<br/>resolution 0.4, 5 clusters"]
    F --> G{"Isl1+ and Phox2b+?"}
    G -- "Yes" --> H["146 nAmb nuclei<br/>Crhr2 51, Vipr2 65, Adcyap1 30"]
    G -- "No: Slc17a6+ / Slc6a5+" --> I["92 non-nAmb nuclei<br/>excluded from comparisons"]
    H --> J["Differential expression<br/>Wilcoxon, BH correction"]
    H --> K["NMJ module score<br/>Mann-Whitney, bootstrap"]
    F --> L["Robustness checks"]
    K --> L

    classDef focal fill:#C2410C,stroke:#7C2D12,color:#ffffff
    classDef muted fill:#9B7B86,stroke:#6B5560,color:#ffffff
    class H focal
    class I muted
```

<details>
<summary><b>Full parameters</b></summary>

<br/>

| Step | Setting |
|:---|:---|
| QC | Remove nuclei with fewer than 2,000 detected genes (the paper's threshold) |
| Normalisation | 10,000 counts per nucleus, then `log1p` |
| Feature selection | 2,000 highly variable genes |
| Scaling | Clipped at a maximum value of 10 |
| PCA | 30 components (ARPACK); the first 6 used, as in the paper |
| Neighbour graph | *k* = 15 |
| Clustering | Leiden, resolution 0.4, igraph implementation, 2 iterations |
| Gene filter for testing | Detected in at least 5 nuclei (23,168 genes) |
| Differential expression | Wilcoxon rank-sum, Benjamini–Hochberg, *q* < 0.05 |
| NMJ module | *Calca, Calcb, Nrg1, Gfra1, Ret, Chrna1, Chodl, Slc5a7* |
| Module test | One-sided Mann–Whitney *U*; 4,000 bootstrap resamples |
| Cluster stability | Full pipeline repeated on 50 random 80% subsamples |
| Downsampling | 5–30 *Adcyap1* nuclei, 300 draws at each size |

</details>

## Results

### 1. The published subtypes reproduce in different software

<p align="center">
  <img src="Figures/figure1_replication.png" width="720" alt="Figure 1: quality control, UMAP, marker dot plot, marker heatmap and marker overlap for the four assigned groups">
</p>

Five clusters emerge, and three of them are *Isl1*⁺/*Phox2b*⁺ nAmb neurons. The nAmb total differs from the published count by one nucleus.

### 2. *Adcyap1* neurons have low NMJ gene expression

<p align="center">
  <img src="Figures/figure2_adcyap1.png" width="720" alt="Figure 2: Adcyap1 nuclei on the UMAP, volcano plot, module genes, module scores and bootstrap distribution">
</p>

Compared with the pooled *Crhr2* and *Vipr2* neurons, 569 genes are enriched and 1,141 are depleted.

| NMJ module score | Value |
|:---|:---:|
| Branchiomotor mean | 0.566 |
| *Adcyap1* mean | −0.077 |
| 95% bootstrap CI of the difference | 0.555 to 0.732 |
| Mann–Whitney *U* test | *U* = 123, *p* = 2.45 × 10⁻¹⁵ |

*Calca*, *Calcb* and *Chodl* are the clearest discriminators. *Gfra1* mainly marks *Vipr2* neurons, and *Slc5a7* and *Chrna1* do not differ significantly.

### 3. The result is stable

<p align="center">
  <img src="Figures/figure3_robustness.png" width="720" alt="Figure 3: PCA scree plot, resolution scan, Jaccard stability, silhouette widths and downsampling test">
</p>

| Group | Median Jaccard (80% subsamples) | Silhouette width |
|:---|:---:|:---:|
| *Crhr2* | 0.93 | 0.62 |
| *Vipr2* | 0.94 | 0.63 |
| *Adcyap1* | 0.86 | 0.30 |

Five clusters are recovered at resolutions 0.3–0.5. The NMJ difference stays significant in every draw, even with only five *Adcyap1* nuclei.

### 4. Two transcriptional programmes, and two published observations confirmed

<p align="center">
  <img src="Figures/figure4_programme.png" width="720" alt="Figure 4: single-nucleus heatmap, receptor and channel genes, Oprm1 and Calca expression, and detection gaps">
</p>

- ***Oprm1*** is enriched in *Crhr2* neurons, with a mean expression of 1.65 against 0.40 in *Adcyap1* and 0.16 in *Vipr2* neurons.
- ***Calca*** is graded across subtypes, detected in 98% of *Crhr2*, 72% of *Vipr2* and 20% of *Adcyap1* nuclei.

## Limitations

> [!WARNING]
> This analysis establishes **molecular identity, not function**. No neurons were stimulated or silenced, so it makes no claim about heart rate.

- **Small group.** Only 30 *Adcyap1* nuclei were available, and their cluster is less tightly separated than the others.
- **Possible mixture.** The low silhouette width may mean that the group contains more than one population.
- **Uneven module.** The score is not driven equally by all eight genes.
- **Nuclei are not independent animals.** Tests treat each nucleus as a replicate, although the nuclei came from five mice, so *p*-values are likely to be optimistic.
- **Clusters and tests share the same data.** This also makes differential-expression *p*-values optimistic.
- **Sampling differs from tissue.** *Adcyap1* neurons are 21% of nAmb nuclei here, against 7% in the authors' FISH counts.

## Related work

A later preprint from the same laboratory, [Jalil *et al.* (2023)](https://doi.org/10.1101/2023.12.16.571991), profiled 1,245 nAmb neurons. It splits the original *Adcyap1* group into several subtypes and reports that *Npy2r*⁺ neurons, which partly overlap with *Adcyap1*, innervate cardiac ganglia and slow the heart. This agrees with the preganglionic interpretation and with the low silhouette width seen here.

**Next step:** integrate a dorsal motor nucleus of the vagus (DMV) preganglionic reference as a positive control.

## Repository contents

```text
nAmb-Adcyap1-snRNAseq/
├── README.md
├── nAmb_reanalysis.py            # complete analysis, one script
├── Figures/
│   ├── figure1_replication.png
│   ├── figure2_adcyap1.png
│   ├── figure3_robustness.png
│   └── figure4_programme.png
└── Results/                      # output tables
```

<details>
<summary><b>Tables created when you run the script</b></summary>

<br/>

| File | Contents |
|:---|:---|
| `markers_per_subtype.csv` | Ranked marker genes for each group |
| `de_adcyap1_vs_branchiomotor.csv` | Differential expression with detection rates |
| `nmj_module_scores.csv` | NMJ module score for every nAmb nucleus |

</details>

## Citation

If you use this work, please cite the original study, which generated the data:

```bibtex
@article{coverdell2022genetic,
  title   = {Genetic encoding of an esophageal motor circuit},
  author  = {Coverdell, Tatiana C. and Abraham-Fan, Ruei-Jen and Wu, Chen and
             Abbott, Stephen B. G. and Campbell, John N.},
  journal = {Cell Reports},
  volume  = {39},
  number  = {11},
  pages   = {110962},
  year    = {2022},
  doi     = {10.1016/j.celrep.2022.110962}
}
```

<details>
<summary><b>Software references</b></summary>

<br/>

- Wolf FA, Angerer P, Theis FJ. SCANPY. *Genome Biology* 19:15 (2018).
- Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden. *Scientific Reports* 9:5233 (2019).
- Virtanen P *et al.* SciPy 1.0. *Nature Methods* 17:261–272 (2020).
- Pedregosa F *et al.* Scikit-learn. *JMLR* 12:2825–2830 (2011).
- Harris CR *et al.* Array programming with NumPy. *Nature* 585:357–362 (2020).
- Hunter JD. Matplotlib. *Computing in Science and Engineering* 9(3):90–95 (2007).

</details>

---

<div align="center">

**Sana Khalid** · PhD Bioinformatics

School of Interdisciplinary Engineering and Sciences (SINES)<br/>
National University of Sciences and Technology (NUST), Islamabad

<sub>Original data generated by Coverdell <i>et al.</i> and obtained from NCBI GEO.</sub>

</div>
