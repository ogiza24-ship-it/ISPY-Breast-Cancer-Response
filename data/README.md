# Data

The raw data files are **not** included in this repository. Download them from The Cancer Imaging Archive (TCIA) and place them in this folder.

| File expected in `data/` | Source | Notes |
|---|---|---|
| `ISPY2-Imaging-Cohort-1-Clinical-Data.xlsx` | [TCIA: I-SPY2 collection](https://wiki.cancerimagingarchive.net/x/OKAvB), "Clinical data" download | 985 patients, one sheet `ISPY2_n985_TCIA_clinical` |
| `I-SPY-1-All-Patient-Clinical-and-Outcome-Data.xlsx` | [TCIA: I-SPY1 collection](https://wiki.cancerimagingarchive.net/display/Public/I-SPY1), "Clinical and outcome data" download | Sheets `TCIA Patient Clinical Subset` and `TCIA Outcomes Subset` |

The scripts look for any `.xlsx` file containing `ISPY2` / `SPY-1` in its name, so small differences in file names are fine. If you have the files in Apple Numbers format, export them with **File → Export To → Excel**.

## Citation and license

Both collections are distributed by TCIA under their own data-usage policies. Check the collection pages for the current license and the required citations (the dataset DOI, the original publication, and the TCIA reference) before reusing the data.
