# Quality Control: PCA of the Six Pilot Libraries

**Date:** 2026-04-08  
**Stage:** 01_pilot_analysis  
**Script:** `modules/08_qc_pca.R`  
**Input:** TMM-normalised `DGEList` (`dge`, 20,971 genes), `phenodata`  
**Output:** `assets/001_pilot_qc_pca.png`

---

## 1. Method

* Log2-CPM values were computed from the TMM-normalised counts with a prior count of 2 (`cpm(dge, log = TRUE, prior.count = 2)`). The prior count limits the spread of log values for genes with very low counts.
* PCA was run with `prcomp()` on the transposed matrix (samples as rows). The data were centred but not scaled to unit variance (default `scale. = FALSE`).
* The percentage of variance per component was rounded to whole numbers for the axis labels.

---

## 2. Code (R)

```R
logCPM  <- cpm(dge, log = TRUE, prior.count = 2)
pca_res <- prcomp(t(logCPM))

pca_df <- data.frame(
    Sample    = rownames(pca_res$x),
    PC1       = pca_res$x[, 1],
    PC2       = pca_res$x[, 2],
    Condition = phenodata$condition
)

percentVar <- round(100 * (pca_res$sdev^2 / sum(pca_res$sdev^2)))

ggplot(pca_df, aes(x = PC1, y = PC2, color = Condition, label = Sample)) +
    geom_point(size = 4) +
    geom_text(vjust = 1.5) +
    theme_minimal() +
    xlab(paste0("PC1: ", percentVar[1], "% variance")) +
    ylab(paste0("PC2: ", percentVar[2], "% variance")) +
    ggtitle("PCA Plot: Arabidopsis Root Samples")
```

---

## 3. Result

![PCA of the six pilot libraries](../assets/001_pilot_qc_pca.png)

Variance explained:

| Component | Standard deviation | Variance (%) | Cumulative (%) |
| :--- | ---: | ---: | ---: |
| PC1 | 101.41 | 49.0 | 49.0 |
| PC2 | 61.45 | 18.0 | 67.0 |
| PC3 | 52.89 | 13.3 | 80.3 |
| PC4 | 45.12 | 9.7 | 90.0 |
| PC5 | 35.60 | 6.0 | 96.0 |
| PC6 | 28.91 | 4.0 | 100.0 |

Sample scores:

| Library | Condition | PC1 | PC2 |
| :--- | :--- | ---: | ---: |
| R1-1_WT | WT | −85.34 | +98.42 |
| R2-1_WT | WT | −92.11 | −42.15 |
| R3-1_WT | WT | −88.76 | −56.27 |
| R1-9_Cond | Cond | +87.20 | +0.45 |
| R2-9_Cond | Cond | +89.54 | +1.12 |
| R3-9_Cond | Cond | +89.47 | −1.57 |

* **PC1 (49.0%)** separates the WT libraries (negative scores) from the Cond libraries (positive scores).
* **PC2 (18.0%)** is driven by `R1-1_WT` (+98.42), which lies 140–155 units from the other two WT libraries.

---

## 4. Interpretation

`R1-1_WT` is the main outlier among the six libraries. It also had the lowest alignment rate (88.56% vs 90.88–93.78%; 2026-03-13 log) and a different count distribution (higher SD, lower median; 2026-03-23 log).

Because the groups have only three libraries each, a single outlier can strongly affect the dispersion estimates. The next log therefore compares models fitted with and without `R1-1_WT`.

Next step: differential expression (`modules/09_differential_analysis_lrt.R`).
