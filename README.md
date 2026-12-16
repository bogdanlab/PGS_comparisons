# PGS Uncertainty & Agreement Analysis Pipeline

This repository provides a Python toolkit for evaluating Polygenic Score (PGS) performance equivalence, inter-score agreement, posterior credible-range calibration, and individual-level risk classification confidence.

## Requirements

Install the required Python packages (note: `kaleido` is required by Plotly to export `.svg`/`.png` figures via `fig.write_image`):

```bash
pip install pandas numpy statsmodels scipy plotly kaleido
```

## Input Data Formats

Before running the workflow, ensure the following inputs are available:

1. **Performance / ROPE table (`df`)**: Tab-delimited file with AUROC estimates and Region of Practical Equivalence (ROPE) indicators. This file can be obtained by following parts 2 and 3 for estimating ROPE from this script (https://github.com/Sabramow/PRS_Var/blob/master/PGS_Variability_Pipeline.qmd).

   | model | mean | lower | upper | CI_95 | pract_equiv_005 | ROPE_005 | pract_equiv_01 | ROPE_01 | pract_equiv_02 | ROPE_02 | pract_equiv_04 | probability | ROPE_04 | prob_dif | metric | ROPE_color |
   | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
   | T2DGGI_EUR | 0.749061 | 0.747393 | 0.750703 | 1 | 1.000000 | 1 | 1.000000 | 1 | 1.000000 | 1 | 1.0 | 0 | 1 | 1 | AU ROC | 4 |

2. **Score order list (`pgs`)**: Single-column, headerless text file listing file paths to each PGS in the desired display order (used by `order_scores`).
3. **Published PGS files**: Tab-delimited files in `published_path` named `{model}_{tail}` containing person IDs (`IID`) and PC-adjusted standardized scores (`zscore_PCadj`).
4. **Posterior PGS samples (`t2d_prscs`)**: Tab-delimited file indexed by `IID` with $m$ columns representing individual posterior draws (already PC-regressed and standardized).
5. **Ancestry table (`anc`)**: DataFrame indexed by person ID (`IID` / `research_id`) with an ancestry label column (default: `ancestry_pred_other`, e.g., `'eur'`, `'amr'`, `'afr'`). Required whenever filtering by ancestry (`anc_filtering` or `pop`).

As examples, we list variables used for T2D PGS analyses, however the functions are flexible to other specified traits as well.
---

## Workflow

Import the functions from your module (replace `pgs_utils` with your script filename) and load your ancestry table:

```python
import pandas as pd
from pgs_utils import (
    order_scores,
    auc_forestplot,
    compile_published_score_df,
    convert_published_to_percentiles,
    spearman_heatmap,
    prep_for_range_overlap,
    create_range_plot,
    calculate_risk_confidence,
    create_confidence_plots,
)

# Ancestry DataFrame indexed by person ID
anc = pd.read_table('path/to/ancestry.txt').set_index('research_id')
bucket = 'path/to/data_root'
```

### 1. Plot AUROC in Order of Value

Orders the performance table to match your score list and generates an AUROC forest plot highlighting scores within the specified ROPE threshold (`rope='02'` uses `ROPE_02`).

```python
df = pd.read_table('~/T2D_ROPE_EURonly_performance.txt')
pgs = pd.read_table('~/t2d_pgs_scores.txt', header=None)

df = order_scores(pgs, df, 'T2DGGI_EUR')
fig = auc_forestplot(df, 'type 2 diabetes; EUR-like only', rope='02')
fig.show()
fig.write_image('t2d_PGS_euronly_auc-forestplot_01152026_ROPE02.svg')
```

---

### 2. Calculate Score Agreement

#### 2.1 Gather and standardize published PGS

Loads all published PGS passing the ROPE threshold, optionally filters to a target ancestry, sign-inverts any negatively oriented scores (`scores_to_flip`), and re-standardizes each score.

```python
pgsstand_rope02 = compile_published_score_df(
    rope_df=df,
    published_path=f'{bucket}/data/pgscatalog_t2d/scores',
    tail='chrALL_standardized_nopheno.txt.gz',
    new_score='T2DGGI_EUR',
    anc_filtering='eur',
    scores_to_flip=['PGS004887'],
    rope='02',
    anc=anc,
)
```

#### 2.2 Convert published scores to percentile scale

```python
pgspercentiles_rope02 = convert_published_to_percentiles(pgsstand_rope02)
```

#### 2.3 Load posterior samples and compute the posterior mean

```python
t2d_prscs = pd.read_table(
    f'{bucket}/data/prscs_analysis/scores/T2DGGI_PRSCS_1000G_eur_allscores_PCzadj.txt.gz'
).set_index('IID')

t2d_prscs_mean = pd.DataFrame(t2d_prscs.mean(axis=1))
```

#### 2.4 Plot Spearman rank correlation heatmap

Prints the mean, minimum, and maximum pairwise Spearman $\rho$ across all scores and returns the heatmap figure alongside the combined percentile table.

```python
fig, table = spearman_heatmap(pgspercentiles_rope02, t2d_prscs_mean, 'T2DGGI-EUR')
fig.show()
fig.write_image('spearman_heatmap_t2d_euronly_EURscore_rope02.svg')
```

---

### 3. Compare Predicted vs. Empirical Credible Ranges

Bins individuals into 100 quantiles by posterior mean PGS, calculates the 25%, 50%, 75%, 90%, and 95% credible ranges for both the posterior draws (`ALLrange`) and the published PGS (`PGSrange`), fits an OLS calibration slope, and plots the comparison against the $y = x$ identity line.

```python
forplot_rope02 = prep_for_range_overlap(
    pgsstand_rope02,
    t2d_prscs,
    pop='eur',
    anc=anc,
)

fig = create_range_plot(forplot_rope02, trait='T2D')
fig.show()
fig.write_image('t2d_euronly_EURscore_range-comparison_rope02.svg')
```

---

### 4. Calculate Risk Confidence and Plot Results

Computes each individual's posterior probability (`conf`) of exceeding the high-risk percentile threshold (`cutoff=0.98`, i.e., top 2%), stratifies individuals into High ($>95\%$), Medium-High ($75\text{--}95\%$), Medium ($50\text{--}75\%$), and Low ($\le 50\%$) confidence tiers, and compares their classification stability across published PGS using Mann–Whitney U tests and boxplots.

```python
prscs_conf_02 = calculate_risk_confidence(
    t2d_prscs,
    pgspercentiles_rope02,
    cutoff=0.98,
    pop='eur',
    anc=anc,
)

fig = create_confidence_plots(prscs_conf_02)
fig.show()
fig.write_image('confidence_boxplot_t2d_rope02_cutoff02_EURonly.svg')
```

---

## Customizing for Other Datasets

All functions support custom column names and labels via optional keyword arguments:

* **ID & score columns**: `id_col='IID'`, `anc_id_col='research_id'`, `score_col='zscore_PCadj'`
* **Ancestry columns & labels**: `ancestry_col='ancestry_pred_other'`, `ancestry_map={'eur': 'EUR-like only', ...}`
* **Plot labels**: `trait='T2D'`, `baseline_label='eMERGE<br>high PGS risk'`
