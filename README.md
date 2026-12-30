# Brain volumes and hemispheric asymmetry in Parkinson’s disease with freezing of gait

This repository provides Python code for selected statistical checks and the source plots for Figures 2–4. It includes a blank input template and a generator for synthetic data. The unit of analysis is the participant.

## Reproduce a software check

Use a fresh directory and a Python 3.12 virtual environment. Run Python with assertions enabled. The versions in `requirements.txt` were tested together.

```sh
python -m pip install -r requirements.txt
python -m unittest -v test_release
python demo.py
python analysis.py synthetic.csv
python figures.py synthetic.csv
```

The first test command runs the quick checks. To include the full analysis and both plotting modes, set the environment variable `FULL_DEMO` to `1` before running the tests. For example, use `FULL_DEMO=1 python -m unittest -v test_release` in a POSIX shell or `$env:FULL_DEMO='1'` followed by the test command in PowerShell.

The demo generates arbitrary values with no anatomical interpretation. It refuses to overwrite an existing `synthetic.csv`. The `SYNTHETIC_DEMO` field identifies simulated records, and demo plots are labelled. These tests establish that the software runs. They cannot validate study data or reproduce numerical findings without the authorised input.

## Data provenance and access

The [earlier version of this repository](https://github.com/dilarapatat/parkinson/tree/3820114ab837264fbba213fa1b6f8a903a2808cd) documents two operations in earlier data preparation scripts. A Ziegler entry of 39 was recoded to 36 and a missing cerebellar white matter asymmetry value was assigned −0.38. The current reader applies neither substitution. It stops on out-of-range scores or missing required measurements and leaves the source file unchanged.

The manuscript reports complete-case analyses without imputation. Establishing the provenance of the affected entries in the final analysis requires the original records and the corresponding data preparation log. An in-range value alone cannot show how it was obtained. Review any discrepancy against the source before running the scripts. Do not add, copy or remove observations to reach the expected counts.

The repository contains no participant data. Requests for de-identified data should be directed to the corresponding author and are subject to institutional and ethics approval. Keep authorised data and outputs in a separate protected working directory outside the public repository. This includes plots of individual observations. Use a fresh directory for each dataset because subsequent runs replace the output files.

## Input for authorised analyses

Skip `demo.py` and supply the same local CSV path to both analysis and plotting commands. Use comma-separated UTF-8 text, a decimal point and the exact header in [columns.csv](columns.csv). The historical column spellings are retained for compatibility. [input_data.py](input_data.py) maps the fields to the anatomical measures.

| Field | Convention |
| --- | --- |
| `GROUP` | 1 = Parkinson’s disease with observed freezing (FOG+), 2 = Parkinson’s disease without observed freezing (FOG−), 3 = healthy control. |
| `SEX`, `AGE` | Original two-level sex factor coded 1 or 2. Age in years, 40–65 inclusive. |
| `ICV`, volume fields | Intracranial and brain volumes in cm³. ICV must be positive. |
| `FOG DEGREE` | Total Ziegler score, an integer from 0 to 36. Required for FOG+ correlations. Other groups may leave it blank. Supplied scores are checked. A non-zero score alone does not determine group membership. |
| Regional asymmetry | Input percentages calculated as `200 × (right − left) / (right + left)`. Positive values indicate rightward asymmetry. |
| `STUDY_ID` | Optional local pseudonymous identifier. If included, each value must be present and unique. |

The reader derives total white matter volume as `BRAIN − TOTALGM`. It calculates the cerebral lateralisation index as `(left − right) / (left + right)`, using the sum of cerebral grey and white matter in each hemisphere. Positive index values indicate leftward lateralisation.

The study-specific checks expect one independent row per participant and 39 participants in each of the three groups. The reader stops if required fields are missing, profiles repeat exactly or group counts differ. A profile check cannot establish the identity or independence of participants. The scripts do not silently exclude or impute records.

## Statistical checks

[analysis.py](analysis.py) writes `models.json`. It records the input digest and a synthetic data flag alongside the following results.

- **Table 1.** A one-way analysis of variance checks the unadjusted ICV comparison using individual values in the supplied file. The corresponding check from published group sizes, means and standard deviations may differ slightly because of rounding.
- **Tables 2 and 3.** Rank-transformed analyses of covariance use mean ranks for ties. The 19 volume models include group, sex, age and ICV. The 13 regional asymmetry and lateralisation models include group, sex and age. The output gives omnibus group tests, partial eta squared and three pairwise adjusted mean rank differences per outcome with Bonferroni-adjusted P values and 95% confidence intervals. Benjamini–Hochberg adjustment is applied separately to the 19 and 13 omnibus tests.
- **Table 4 and Supplementary Table 7.** Within FOG+, 20 partial Spearman correlations adjust for ranked age and ICV. Two-sided P values use a t approximation with 35 degrees of freedom. Nominal 95% bias-corrected and accelerated bootstrap intervals use 10,000 paired resamples, reranking within each resample. Seeds begin at 20261213. Unadjusted Kendall’s tau-b correlations provide the sensitivity analysis. Benjamini–Hochberg adjustment is applied separately to the 20 tests for each method.

## Source plots

[figures.py](figures.py) checks that the input digest matches `models.json`. It writes three PDFs and `plot_checks.json` to `plots/`. The latter records group summaries, the values used for the lines and the numbers of observations displayed. Plot selections are fixed in advance in the script.

- **Figure 2.** Horizontal lines show arithmetic means. Labels under each group give medians for the eight volume panels.
- **Figure 3.** Horizontal lines show medians. Group labels include sample sizes.
- **Figure 4.** The two panels show the residuals of ranked Ziegler scores and ranked cerebellar white matter or fourth ventricular volumes after adjustment for ranked age and ICV. Fitted lines are visual guides.

In Figures 2 and 3, boxes span the first and third quartiles. Whiskers reach the most extreme observations within 1.5 interquartile ranges of the box. Values beyond the whiskers are hidden only in the default display. All values contribute to summaries and statistical analyses. The legacy `--legend` switch selects the same default. To inspect every point, run `python figures.py synthetic.csv --all-points` or substitute the authorised path. This writes to `plots_all_points/` and preserves the same summary lines.

## Scope

The routines derive from `run_reviewer2_ci.py`, `final_fogplus39_analysis.py`, `recheck_table3_fdr.py` and `draw_reviewer_figures_20261216.py`. This edition implements the manuscript’s plotting conventions directly from the input. The original plots underwent further graphical editing. Layout and typography may therefore differ from the submitted files.

The original SPSS project, complete clinical comparisons, patient-only motor-score models, sex-stratified and onset-side analyses, MRI segmentation, power calculations and manual artwork edits are outside the scope of this distribution.

ChatGPT (OpenAI) assisted with code preparation and packaging.
