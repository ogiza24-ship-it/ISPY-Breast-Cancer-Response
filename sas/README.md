# SAS implementation

The same analyses as the Python scripts in [`../analysis/`](../analysis), written in SAS 9.4 for SAS OnDemand for Academics (SAS Studio).

| Program | Content | Main procedures |
|---|---|---|
| `00_setup_import.sas` | Import both Excel workbooks, harmonise categories, derive analysis variables, data checks | `PROC IMPORT`, DATA step, `PROC FORMAT`, `PROC FREQ`, `PROC MEANS` |
| `01_ispy2_treatment_response.sas` | Part A: Table 1, pCR by subtype × MammaPrint, every arm vs its subtype control (Newcombe CI, Fisher, Holm/BH, Bayesian probability of superiority), adjusted odds ratios, arm × HR interaction | `PROC FREQ`, `PROC SQL`, `PROC MULTTEST`, `PROC LOGISTIC`, `PROC SGPLOT`, `RAND("BETA")` |
| `02_ispy1_mri_response_survival.sas` | Part B: missingness, Table 1, MRI trajectories and linear mixed model, pCR prediction with ROC comparison, pre-surgery MRI accuracy, landmark Kaplan–Meier and Cox models | `PROC MIXED`, `PROC LOGISTIC` (`ROC`/`ROCCONTRAST`), `PROC LIFETEST`, `PROC PHREG` (`STRATA`, `ASSESS PH`, `FIRTH`) |

Bootstrap optimism correction, calibration curves and decision-curve analysis are implemented in the Python version only.

## How to run in SAS OnDemand for Academics

1. Sign in at <https://welcome.oda.sas.com> and launch **SAS Studio**.
2. In **Server Files and Folders → Files (Home)**, create a folder named `ispy`.
3. Upload the two data workbooks (see [`../data/README.md`](../data/README.md)) and the three `.sas` programs into `ispy`.
4. Open and run the programs in order: `00` → `01` → `02` (Run, or F3).
5. Check the **LOG** tab for errors and warnings after each run.
6. The results also go to `ISPY2_SAS_results.pdf` and `ISPY1_SAS_results.pdf` in the same folder.

If SAS cannot find the files, right-click the `ispy` folder, choose **Properties**, copy the **Location** and replace `~/ispy` in the `%let path = ...;` line at the top of each program.
