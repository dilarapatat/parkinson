# Supplementary Code 1 | Brain volumes and hemispheric asymmetry

## Scope
This is a portable review edition of the Python routines used during revision. It covers the three-group rank models, pairwise comparisons, the within-group correlation checks and the source plots for Figures 2–4. It does not implement the separate patient-only motor-score model, the sex-stratified or onset-side analyses, the MRI segmentation software, or the power calculations. No patient-level data, local paths, fonts or rendered results are included.

## Run in a new, empty working directory
For a single environment use Python 3.10 or 3.11 without -O. The synthetic run was tested in two environments, Python 3.8.2 with NumPy 1.24.4 and SciPy 1.10.1 for analysis, then Python 3.12 with NumPy 2.3.5 and ReportLab 4.4.9 for plotting. Install the dependencies with python -m pip install -r requirements.txt. Run these commands in order.

    python demo.py
    python analysis.py synthetic.csv
    python figures.py synthetic.csv
    python figures.py synthetic.csv --legend

The demo generates arbitrary independent random numbers to exercise the code. They have no anatomical interpretation and must never be used as study results. Keep demo and study runs in separate directories. For authorised data, omit demo.py and replace synthetic.csv in the remaining commands with a validated numeric CSV using the header in columns.csv. models.json and PDFs are overwritten in the working directory. Protected outputs, including plots of individuals, require appropriate review before sharing.

## Input conventions
One independently verified record per participant. GROUP 1 = Parkinson's disease with freezing, 2 = Parkinson's disease without freezing, 3 = control. SEX is the original two-level factor (1 or 2). AGE is in years. ICV and regional volumes are in cubic centimetres. FOG DEGREE is the total Ziegler score (0–36), used only for group 1. The legacy field names, including spelling, map to the labels in input_data.py. Asymmetry is a percentage, calculated as 200 times (right minus left) divided by (right plus left). The lateralisation index uses (left minus right) divided by the sum, with each hemisphere comprising cerebral grey and white matter. Total white matter is derived by subtracting total grey matter from whole brain volume.

The study-specific driver expects complete imaging data and 39 records per group. It rejects exact repeated imaging profiles for source review. This check does not establish independent participant identities. Do not duplicate observations, delete matches automatically or fill gaps to meet a target count. If verified counts differ, revise the model assumptions, degrees of freedom and plot labels before use.

## Analysis and checks
analysis.py writes models.json for 19 volumes, 13 asymmetry or lateralisation outcomes and 20 correlations. Volumes use age, sex and ICV, asymmetries use age and sex. Three Bonferroni-adjusted contrasts use rank units. Partial Spearman correlations use ranked age and ICV, with a two-sided t approximation and 10,000 paired BCa resamples per outcome. Seeds start at 20261213. Unadjusted Kendall tau-b is a sensitivity analysis. Benjamini–Hochberg adjustment is separate for each family and each correlation method. The code cross-checks the group F statistic and partial correlations using alternate calculations. The plotting script checks the input digest and recalculates rank residuals. The lines in Figure 4 are visual guides.

## Provenance and limits
The computational routines derive from run_reviewer2_ci.py, final_fogplus39_analysis.py, recheck_table3_fdr.py and draw_reviewer_figures_20261216.py. File loading, output packaging, safeguards and demo code were adapted for distribution. The earlier scripts read a May workbook, recoded a recorded Ziegler score of 39 to 36 and replaced missing cerebellar white matter asymmetry with -0.38. The portable edition makes neither substitution. Verify each affected source record separately before preparing the input. The cohort and age version must be reconciled before drawing inferences.

Default plots preserve the earlier median lines and all points. The new --legend option follows the revised descriptions. It shows means for Figure 2, medians for Figure 3 and omits points outside 1.5 interquartile ranges from the display only. All observations contribute to each summary. Neither mode manually moves lines. The panel selections are fixed, with no significance-based filtering of the supplied data. Font and export settings differ from the earlier files. A pixel-identical reproduction of edited manuscript figures is not claimed. Verify all plotted summaries and annotations against the final source before submission.

ChatGPT (OpenAI) assisted with code preparation and packaging. The synthetic test checks software execution only.
