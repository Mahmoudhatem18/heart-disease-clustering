# A Comparative Study of Clustering Methods on Heart Disease Data

![Language](https://img.shields.io/badge/Language-R-276DC3?style=flat&logo=r&logoColor=white)
![Topic](https://img.shields.io/badge/Domain-Unsupervised%20Learning-success)
![Paper](https://img.shields.io/badge/Report-IEEE%20Format-blue)

An unsupervised learning study comparing four distinct clustering paradigms—**Partitioning (K-Means)**, **Fuzzy (Fuzzy C-Means)**, **Probabilistic (Gaussian Mixture Model)**, and **Density-Based (DBSCAN)**—for cardiovascular patient profiling on clinical heart disease data using **R**.

Instead of declaring a single algorithm universally superior, this project demonstrates how combining clustering families provides complementary clinical insights: broad phenotype discovery, borderline patient detection, distributional behavior on mixed data, and anomaly/outlier isolation.

---

## Table of Contents
- [Dataset & Preprocessing](#dataset--preprocessing)
- [Model Comparison](#model-comparison)
- [Key Findings](#key-findings)
- [Visualizations](#visualizations)
- [Repository Structure](#repository-structure)
- [How to Run](#how-to-run)
- [Full Report](#full-report)
- [Authors](#authors)

---

## Dataset & Preprocessing
- **Raw Data:** `Heartdiseas.csv` containing **306 records** and 12 clinical variables (`id`, `age`, `sex`, `cp`, `trestbps`, `chol`, `fbs`, `restecg`, `thalach`, `exang`, `oldpeak`, `slope`).
- **Cleaning:** Removed 3 duplicate rows, dropped 1 record with a missing `slope` value, and excluded the `id` column, resulting in **302 observations** (205 male, 97 female) and 11 clinical features.
- **Feature Engineering:** Created two domain-specific cardiovascular indicators:
  - `hr.pct = thalach / (220 - age)` — percentage of age-predicted maximum heart rate achieved.
  - `rpp = (trestbps * thalach) / 1000` — proxy Rate Pressure Product reflecting myocardial workload.
- **Standardization:** All **13 features** were Z-score standardized (`scale()`) so variables with wide scales (e.g., cholesterol) do not dominate Euclidean distance calculations.
- **Reproducibility:** Random seed fixed via `set.seed(123)`.

---

## Model Comparison

Optimal cluster count was selected as `k = 2` using the **Elbow Method** and **Average Silhouette Width**.

| Model | Configuration | Clusters | Noise / Outliers | Silhouette Score | Agreement with K-Means | Primary Role |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **K-Means** | `k = 2`, `nstart = 25` | 2 (178 / 124) | 0 | **0.1881** | Baseline (100%) | Interpretable broad risk phenotypes |
| **Fuzzy C-Means** | `k = 2`, `m = 1.2` | 2 (180 / 122) | 0 | **0.1880** | **99.34%** (300/302) | Phenotype discovery + borderline flagging |
| **GMM** | `G = 2`, `VEV` (`BIC = -6836.794`) | 2 (174 / 128) | 0 | **0.1258** | **75.50%** (228/302) | Highlights sensitivity to binary features |
| **DBSCAN** | `eps = 3.2`, `minPts = 5` | 1 (283) | **19 (6.3%)** | **0.2186\*** | Merged (171 + 112) | Clinical anomaly / outlier detection |

> \* **Note on DBSCAN Silhouette:** Because DBSCAN formed a single dense cluster plus noise, `0.2186` reflects separation between the dense cluster and the 19 outliers—not separation between two patient phenotypes—and is therefore not directly comparable to the other models.

---

## Key Findings
- **K-Means (Baseline Phenotypes):** Explained `19.42%` of total variance (`WCSS = 3153.232`). Separated **178 lower-risk patients** with higher exercise capacity (`thalach = 163.88`, `hr.pct = 0.98`) from **124 higher-risk patients** characterized by reduced exercise capacity (`thalach = 129.02`), higher ST depression (`oldpeak = 1.76` vs `0.54`), and more frequent exercise-induced angina (`exang = 65%` vs `11%`).
- **Fuzzy C-Means (Uncertainty Quantification):** Matched K-Means on `300/302` patients (`99.34%`) while identifying **20 borderline patients (`6.6%`)** whose maximum cluster membership fell below `0.60`, signaling transitional cases warranting closer clinical review.
- **Gaussian Mixture Model (Binary Feature Sensitivity):** Selected the `VEV` covariance structure. After label alignment, the lower-risk cluster had `0.00` mean for both `fbs` and `exang`, illustrating how Gaussian assumptions can over-align with zero-variance binary indicators rather than continuous physiological gradients.
- **DBSCAN (Outlier Profiling):** Parameter tuning (`eps` from `1.8` to `3.5`) showed that `eps = 2.6` produced a heavily imbalanced split (`229` vs `7` with `21.9%` noise). At `eps = 3.2`, DBSCAN isolated **19 atypical patients** (7 from K-Means Cluster 1, 12 from Cluster 2) with markedly elevated resting blood pressure (`154.95` vs `129.99`), cholesterol (`272.21` vs `245.15`), fasting blood sugar (`58%` vs `12%`), ST depression (`2.08` vs `0.97`), and rate pressure product (`22.56` vs `19.46`).

---

## Visualizations

### Clustering & Model Selection

| Elbow & Silhouette Selection | K-Means Clusters |
| :---: | :---: |
| ![Elbow and Silhouette](plots/05_elbow_silhouette.png) | ![K-Means Clusters](plots/06_kmeans_clusters.png) |

| Fuzzy C-Means Clusters | GMM (VEV) Clusters |
| :---: | :---: |
| ![Fuzzy C-Means Clusters](plots/07_cmeans_clusters.png) | ![GMM Clusters](plots/08_gmm_clusters.png) |

| DBSCAN k-NN Distance Plot | DBSCAN Dense Cluster & Outliers |
| :---: | :---: |
| ![DBSCAN k-NN Plot](plots/09_dbscan_knn_dist.png) | ![DBSCAN Clusters](plots/10_dbscan_clusters.png) |

<details>
<summary><b>Click to expand Exploratory Data Analysis (EDA) Plots</b></summary>

| Cholesterol & Blood Pressure Boxplots | Age & Max Heart Rate Distributions |
| :---: | :---: |
| ![Boxplots](plots/01_boxplots_chol_trestbps.png) | ![Age and HR Histograms](plots/02_hist_age_thalach.png) |

| Age vs Max Heart Rate | Engineered Features (`hr.pct` & `rpp`) |
| :---: | :---: |
| ![Age vs Max HR](plots/03_scatter_age_thalach.png) | ![Engineered Features](plots/04_hist_engineered_features.png) |

</details>

---

## Repository Structure

```text
heart-disease-clustering/
├── Data/
│   └── Heartdiseas.csv                   # Raw clinical heart disease dataset
├── Script/
│   └── Script Project File.R             # Full R pipeline (cleaning, EDA, 4 models, comparison)
├── plots/                                # Generated EDA and clustering visualizations (01–10)
├── Results/                              # Exported model summaries, medical profiles, and outputs
├── Report/
│   └── IEEE_Conference_Template.pdf      # Final IEEE-formatted research paper (PDF)
└── README.md
```

---

## How to Run

1. **Clone the repository:**
   ```bash
   git clone [https://github.com/Mahmoudhatem18/heart-disease-clustering.git](https://github.com/Mahmoudhatem18/heart-disease-clustering.git)
   cd heart-disease-clustering
   ```

2. **Install the required R packages:**
   ```r
   install.packages(c("dplyr", "cluster", "e1071", "mclust", "dbscan"))
   ```

3. **Run the analysis script** from the repository root:
   ```r
   source("Script/Script Project File.R")
   ```

---

## Full Report
The complete methodology, statistical tables, clinical discussion, limitations, and references are available in the IEEE conference paper:
- [A Comparative Study of Clustering Methods on Heart Disease Data (PDF)](Report/IEEE_Conference_Template.pdf)

---

## Authors
**Department of Information Systems (IS)**  
Faculty of Computer and Information Sciences, Ain Shams University

- Muhamad Wael Muhamad Ismail
- Muhamad Mounir Muhamad
- Mahmoud Hatem Mahmoud Magdy
- Muhamad Yasser AbdElhay
- Mostafa Tarek Ahmed Mahmoud
