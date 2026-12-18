/*==============================================================================
  00_setup_import.sas
  I-SPY2 / I-SPY1 neoadjuvant breast cancer project - SAS implementation
  Purpose : import the two Excel workbooks, clean and derive analysis variables,
            and save permanent analysis datasets in library ISPY.
  Run this program ONCE before 01_ and 02_.
  Environment: SAS OnDemand for Academics (SAS Studio), SAS 9.4
==============================================================================*/

/* ---- 1. Location of the data files -----------------------------------------
   Upload both .xlsx files to a folder called "ispy" in your SAS Studio Files
   (Home). If SAS cannot find the files, right-click the folder in SAS Studio,
   choose Properties, copy "Location" and paste it below instead of ~/ispy.   */
%let path = ~/ispy;

options validvarname=any;          /* keep original Excel column names, e.g. 'MRI LD Baseline'n */
libname ispy "&path";              /* permanent analysis datasets are stored here */

/* ---- 2. Formats --------------------------------------------------------------*/
proc format library=ispy;
  value pcrf    0 = "No pCR"        1 = "pCR";
  value rcbf    0 = "RCB 0 (pCR)"   1 = "RCB I"   2 = "RCB II"   3 = "RCB III";
  value tpf     1 = "Baseline"      2 = "Early"   3 = "Inter-regimen"   4 = "Pre-surgery";
  value mrif    0 = "MRI: residual tumor"  1 = "MRI: no visible tumor";
run;
options fmtsearch=(ispy work);

/* PROC IMPORT reads an Excel column as text when it contains blank or text-typed
   cells. %num converts a column to numeric whether it was imported as text or not. */
%macro num(var);
  input(cats(&var), ?? best32.)
%mend;

/*==============================================================================
  3. I-SPY2 (n = 985)
==============================================================================*/
proc import datafile="&path/ISPY2-Imaging-Cohort-1-Clinical-Data.xlsx"
            out=work.ispy2_raw dbms=xlsx replace;
  sheet="ISPY2_n985_TCIA_clinical";
  getnames=yes;
run;

data ispy.ispy2;
  length subtype $10 mp_class $5 control $40 meno $30 race_grp $20 ms $200;
  set work.ispy2_raw;

  /* Receptor subtype (4 groups) */
  if      HR=1 and HER2=0 then subtype = "HR+/HER2-";
  else if HR=0 and HER2=0 then subtype = "HR-/HER2-";
  else if HR=1 and HER2=1 then subtype = "HR+/HER2+";
  else if HR=0 and HER2=1 then subtype = "HR-/HER2+";

  /* MammaPrint: 0 = High1, 1 = High2 (ultra-high risk) */
  if MP = 1 then mp_class = "High2"; else if MP = 0 then mp_class = "High1";

  /* Subtype-appropriate control arm */
  if HER2 = 1 then control = "Paclitaxel + Trastuzumab";
  else             control = "Paclitaxel";
  is_control = (Arm = control);

  /* Text codes for "missing" in the Excel file ("NA", "NULL") are set to missing,
     as pandas does by default in the Python version */
  if upcase(strip(Race)) in ("NA", "NULL", "N/A") then Race = "";
  if upcase(strip(menopausal_status)) in ("NA", "NULL", "N/A") then menopausal_status = "";

  /* Harmonise free-text menopausal status (7 spellings -> 5 categories) */
  ms = lowcase(strip(menopausal_status));
  if missing(ms)                 then meno = "";
  else if ms =: "pre"            then meno = "Premenopausal";
  else if ms =: "peri"           then meno = "Perimenopausal";
  else if ms =: "post"           then meno = "Postmenopausal";
  else if index(ms, "age > 50")  then meno = "Not applicable, age > 50";
  else if index(ms, "age < 50")  then meno = "Not applicable, age < 50";
  else                                meno = "Other";

  /* Harmonise race (10 spellings -> 4 groups) */
  if missing(Race)                     then race_grp = "";
  else if indexc(Race, ";,") > 0       then race_grp = "Multiple / other";
  else if Race = "White"               then race_grp = "White";
  else if Race =: "Black"              then race_grp = "Black";
  else if Race = "Asian"               then race_grp = "Asian";
  else                                      race_grp = "Multiple / other";

  age = %num(Age_at_Screening);          /* numeric age, whatever the imported type */

  drop ms;
  label age = "Age at screening (years)" pCR = "Pathologic complete response" subtype = "Receptor subtype"
        mp_class = "MammaPrint class" meno = "Menopausal status" race_grp = "Race";
run;

title "I-SPY2: data checks";
proc freq data=ispy.ispy2;
  tables subtype mp_class meno race_grp pCR / missing;
  tables Arm*subtype / norow nocol nopercent;
run;

/*==============================================================================
  4. I-SPY1 (n = 221)
==============================================================================*/
proc import datafile="&path/I-SPY-1-All-Patient-Clinical-and-Outcome-Data.xlsx"
            out=work.ispy1_clin dbms=xlsx replace;
  sheet="TCIA Patient Clinical Subset";
  getnames=yes;
run;

proc import datafile="&path/I-SPY-1-All-Patient-Clinical-and-Outcome-Data.xlsx"
            out=work.ispy1_out dbms=xlsx replace;
  sheet="TCIA Outcomes Subset";
  getnames=yes;
run;

/* Convert every analysis column to numeric (robust to text-typed Excel cells) */
data clin(rename=(id=SUBJECTID));
  set work.ispy1_clin;
  id      = %num(SUBJECTID);
  age_n   = %num(age);
  race_n  = %num(race_id);
  LD1     = %num('MRI LD Baseline'n);      /* T1 baseline                         */
  LD2     = %num('MRI LD 1-3dAC'n);        /* T2 early, 1-3 days after AC cycle 2 */
  LD3     = %num('MRI LD InterReg'n);      /* T3 inter-regimen                    */
  LD4     = %num('MRI LD PreSurg'n);       /* T4 pre-surgery                      */
  if not missing(id);
  keep id age_n race_n HR_HER2_STATUS LD1-LD4;
run;

data outc(rename=(id=SUBJECTID));
  set work.ispy1_out;
  id       = %num(SUBJECTID);
  sstat_n  = %num(sstat);
  OS_days  = %num('survDtD2 (tx)'n);
  RFS_n    = %num(RFS);
  rfs_ev   = %num(rfs_ind);
  pCR_n    = %num(PCR);
  RCB_n    = %num(RCBClass);
  if not missing(id);
  keep id sstat_n OS_days RFS_n rfs_ev pCR_n RCB_n;
run;

proc sort data=clin; by SUBJECTID; run;
proc sort data=outc; by SUBJECTID; run;

data ispy.ispy1;
  length subtype $15 RCB $12;
  merge clin(in=a rename=(age_n=age race_n=race_id))
        outc(in=b rename=(sstat_n=sstat RFS_n=RFS rfs_ev=rfs_ind pCR_n=pCR RCB_n=RCBClass));
  by SUBJECTID;
  if a and b;

  if      HR_HER2_STATUS = "HRposHER2neg" then subtype = "HR+/HER2-";
  else if HR_HER2_STATUS = "HER2pos"      then subtype = "HER2+";
  else if HR_HER2_STATUS = "TripleNeg"    then subtype = "Triple negative";

  if race_id = 0 then race_id = .;           /* code 0 is not in the data dictionary */
  dead = (sstat = 8);
  if not missing(RCBClass) then RCB = put(RCBClass, rcbf.);

  /* % change in longest diameter from baseline (negative = shrinkage) */
  if LD1 > 0 then do;
    chg2 = (LD2 - LD1) / LD1 * 100;
    chg3 = (LD3 - LD1) / LD1 * 100;
    chg4 = (LD4 - LD1) / LD1 * 100;
  end;

  rfs_gt_os = (RFS > OS_days);               /* different time origins - reported, not "fixed" */

  format pCR pcrf.;
  label LD1 = "Baseline MRI LD (mm)" chg2 = "Early LD change (%)" chg3 = "Inter-regimen LD change (%)"
        pCR = "Pathologic complete response" RFS = "Recurrence-free survival (days)";
run;

title "I-SPY1: data checks";
proc means data=ispy.ispy1 n nmiss min median max maxdec=1;
  var age LD1-LD4 chg2 chg3 RFS OS_days;
run;
proc freq data=ispy.ispy1;
  tables subtype*pCR / missing norow nocol nopercent;
  tables RCBClass*pCR / missing norow nocol nopercent;   /* consistency check: RCB 0 should equal pCR */
  tables rfs_gt_os sstat rfs_ind / missing;
run;
title;
