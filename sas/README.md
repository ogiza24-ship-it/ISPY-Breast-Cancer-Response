# SAS implementation

The same analyses as the Python scripts in [`../analysis/`](../analysis), written in SAS 9.4 for SAS OnDemand for Academics (SAS Studio).

| Program | Content | Main procedures |
|---|---|---|
| `00_setup_import.sas` | Import both Excel workbooks, harmonise categories, derive analysis variables, data checks | `PROC IMPORT`, DATA step, `PROC FORMAT`, `PROC FREQ`, `PROC MEANS` |
| `01_ispy2_treatment_response.sas` | Part A: Table 1, pCR by subtype × MammaPrint, every arm vs its subtype control (Newcombe CI, Fisher, Holm/BH, Bayesian probability of superiority), adjusted odds ratios, arm × HR interaction | `PROC FREQ`, `PROC SQL`, `PROC MULTTEST`, `PROC LOGISTIC`, `PROC SGPLOT`, `RAND("BETA")` |
| `02_ispy1_mri_response_survival.sas` | Part B: missingness, Table 1, MRI trajectories and linear mixed model, pCR prediction with ROC comparison, pre-surgery MRI accuracy, landmark Kaplan–Meier and Cox models | `PROC MIXED`, `PROC LOGISTIC` (`ROC`/`ROCCONTRAST`), `PROC LIFETEST`, `PROC PHREG` (`STRATA`, `ASSESS PH`, `FIRTH`) |

Bootstrap optimism correction, calibration curves and decision-curve analysis are implemented in the Python version only.

## Clinical-trial style TLF package (I-SPY1)

A second set of programs shows the workflow used for clinical study reports: analysis datasets in ADaM structure, macro-driven tables, a figure and a listing in RTF/PDF, and independent QC by double programming.

| Program | Content |
|---|---|
| `11_adam_ispy1.sas` | ADaM-style datasets: **ADSL** (subject level, population flags) and **ADTTE** (`PARAMCD`/`AVAL`/`CNSR` for RFS, landmark RFS and OS) |
| `12_tlf_ispy1.sas` | Macro library (standard titles and footnotes with `Page x of y`, continuous and categorical summary blocks, standard `PROC REPORT` layout), then Table 14.1.1 demographics and baseline, Table 14.2.1 pCR with Clopper–Pearson CIs, Table 14.2.2 landmark RFS (Kaplan–Meier estimates, stratified Cox HR, log-rank), Figure 14.2.1 Kaplan–Meier plot with numbers at risk, Listing 16.2.1 |
| `13_qc_double_programming.sas` | Independent re-derivation from source data and `PROC COMPARE` against the production datasets |

Run order: `00` → `11` → `12` → `13`. Output: `output/ISPY1_TLF_package.rtf` and `.pdf`.

The ADaM datasets follow CDISC naming conventions, but the source data are not SDTM, so they are illustrative rather than submission-ready.

## How to run in SAS OnDemand for Academics

1. Sign in at <https://welcome.oda.sas.com> and launch **SAS Studio**.
2. In **Server Files and Folders → Files (Home)**, create a folder named `ispy`.
3. Upload the two data workbooks (see [`../data/README.md`](../data/README.md)) and all `.sas` programs into `ispy`.
4. Open and run the programs in order: `00` → `01` → `02`, and for the TLF package `11` → `12` → `13` (Run, or F3).
5. Check the **LOG** tab for errors and warnings after each run.
6. The results also go to `ISPY2_SAS_results.pdf` and `ISPY1_SAS_results.pdf` in the same folder.

If SAS cannot find the files, right-click the `ispy` folder, choose **Properties**, copy the **Location** and replace `~/ispy` in the `%let path = ...;` line at the top of each program.
