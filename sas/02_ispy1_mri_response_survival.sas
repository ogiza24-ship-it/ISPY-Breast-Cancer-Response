/*==============================================================================
  02_ispy1_mri_response_survival.sas
  Part B. I-SPY1: early MRI response, pCR and recurrence-free survival
  Requires: 00_setup_import.sas has been run (dataset ISPY.ISPY1)
  Output  : results also written to &path/ISPY1_SAS_results.pdf
==============================================================================*/
%let path = ~/ispy;
libname ispy "&path";
options fmtsearch=(ispy work) nodate nonumber;
ods graphics on / width=7in;
ods pdf file="&path/ISPY1_SAS_results.pdf" style=journal;

/*------------------------------------------------------------------------------
  B1. Missing data: is missing MRI related to pCR?
------------------------------------------------------------------------------*/
data b;
  set ispy.ispy1;
  any_mri_missing = (nmiss(LD1, LD2, LD3) > 0);
run;

title "B1. Missing MRI measurements (T1-T3) vs pCR";
proc freq data=b;
  where not missing(pCR);
  tables any_mri_missing*pCR / fisher nopercent nocol;
run;

/*------------------------------------------------------------------------------
  B2. Table 1 by pCR
------------------------------------------------------------------------------*/
title "B2. I-SPY1 cohort by pCR status (Table 1)";
proc means data=b(where=(not missing(pCR) and not missing(subtype))) n median q1 q3 maxdec=0;
  class pCR;
  var age LD1 chg2 chg3;
run;
proc npar1way data=b(where=(not missing(pCR) and not missing(subtype))) wilcoxon;
  class pCR;
  var age LD1 chg2 chg3;
  ods select WilcoxonTest;
run;
proc freq data=b;
  where not missing(pCR) and not missing(subtype);
  tables subtype*pCR / chisq nopercent norow;
run;

/*------------------------------------------------------------------------------
  B3. Longitudinal tumour size: trajectories and linear mixed model
------------------------------------------------------------------------------*/
data long;
  set ispy.ispy1(where=(not missing(pCR) and not missing(subtype) and not missing(LD1)));
  array L{4} LD1-LD4;
  do tp = 1 to 4;
    LD = L{tp};
    if not missing(LD) then do;
      pct   = (LD - LD1) / LD1 * 100;     /* % change from baseline */
      logLD = log(LD + 1);
      output;
    end;
  end;
  format tp tpf.;
  keep SUBJECTID pCR subtype tp LD pct logLD;
run;

proc means data=long noprint nway;
  class pCR tp;
  var pct;
  output out=traj median=med q1=q1 q3=q3 n=n;
run;

title "B3. Change in MRI longest diameter from baseline: median and IQR";
proc sgplot data=traj;
  band x=tp lower=q1 upper=q3 / group=pCR transparency=0.8;
  series x=tp y=med / group=pCR markers lineattrs=(thickness=2) markerattrs=(symbol=circlefilled size=9);
  refline 0 / axis=y;
  xaxis type=discrete display=(nolabel);
  yaxis label="Change in longest diameter from baseline (%)";
run;

title "B3. Linear mixed model: log(LD + 1) ~ timepoint x pCR + subtype, random intercept per patient";
proc mixed data=long method=reml;
  class SUBJECTID tp subtype pCR;
  model logLD = tp pCR tp*pCR subtype / solution ddfm=kr;
  random intercept / subject=SUBJECTID;
  lsmeans tp*pCR / slice=tp;          /* pCR vs no pCR at each timepoint */
run;

/*------------------------------------------------------------------------------
  B4. Predicting pCR: does MRI response add to subtype + baseline size?
------------------------------------------------------------------------------*/
data cc;
  set ispy.ispy1;
  if nmiss(pCR, LD1, LD2, LD3) = 0 and not missing(subtype);
  LD1_cm  = LD1 / 10;
  chg2_10 = chg2 / 10;     /* per 10 percentage points */
  chg3_10 = chg3 / 10;
  format pCR best.;        /* unformatted, so that event="1" refers to pCR = 1 */
run;

title "B4. Odds ratios: M0 clinical, M1 + early change, M2 + inter-regimen change";
%macro fitmodel(label, vars);
  title2 "&label";
  proc logistic data=cc;
    class subtype(ref="HR+/HER2-") / param=ref;
    model pCR(event="1") = &vars / clodds=wald lackfit;
    ods select FitStatistics CLOddsWald LackFitChiSq Association;
  run;
%mend;
%fitmodel(M0 Clinical, subtype LD1_cm)
%fitmodel(M1 + Early change, subtype LD1_cm chg2_10)
%fitmodel(M2 + Inter-regimen change, subtype LD1_cm chg3_10)
title2;

title "B4. Comparing discrimination: ROC curves and AUC differences (DeLong)";
proc logistic data=cc plots=roc;
  class subtype(ref="HR+/HER2-") / param=ref;
  model pCR(event="1") = subtype LD1_cm chg2_10 chg3_10 / nofit;
  roc "M0 Clinical"               subtype LD1_cm;
  roc "M1 + Early change"         subtype LD1_cm chg2_10;
  roc "M2 + Inter-regimen change" subtype LD1_cm chg3_10;
  roccontrast reference("M0 Clinical") / estimate e;
run;

/* Note: bootstrap optimism correction, calibration curves and decision-curve
   analysis are in the Python version (analysis/02_ispy1_mri_response_survival.py). */

/*------------------------------------------------------------------------------
  B5. Can pre-surgery MRI replace pathology for confirming pCR?
------------------------------------------------------------------------------*/
data dx;
  set ispy.ispy1;
  if not missing(LD4) and not missing(pCR);
  mri_cr = (LD4 = 0);
  format mri_cr mrif.;
run;

title "B5. Pre-surgery MRI (no visible tumour) vs pathologic pCR";
proc freq data=dx;
  tables mri_cr*pCR / nopercent norow nocol;
run;

%macro accuracy(label, where, var, level);
  title2 "&label (Wilson 95% CI)";
  proc freq data=dx;
    where &where;
    tables &var / binomial(level="&level" cl=wilson);
    ods select Binomial BinomialCLs;
  run;
%mend;
/* %str() protects the "=" inside the WHERE condition from being read as a macro keyword */
%accuracy(Sensitivity: MRI no tumour among pCR,   %str(pCR = 1),    mri_cr, MRI: no visible tumor)
%accuracy(Specificity: MRI residual among no pCR, %str(pCR = 0),    mri_cr, MRI: residual tumor)
%accuracy(PPV: pCR among MRI no tumour,           %str(mri_cr = 1), pCR,    pCR)
%accuracy(NPV: no pCR among MRI residual,         %str(mri_cr = 0), pCR,    No pCR)
title2;

/*------------------------------------------------------------------------------
  B6. Survival: 6-month landmark (pCR is only known after surgery)
------------------------------------------------------------------------------*/
data lm;
  set ispy.ispy1;
  if RFS > 183 and not missing(pCR) and not missing(subtype) and not missing(rfs_ind);
  t_years = (RFS - 183) / 365.25;    /* time since landmark */
  age10   = age / 10;
  her2pos = (subtype = "HER2+");
  tneg    = (subtype = "Triple negative");
  chg3_10 = chg3 / 10;
run;

title "B6. Recurrence-free survival by pCR (6-month landmark)";
proc lifetest data=lm plots=survival(atrisk=0 to 5 by 1 cl) timelist=5;
  time t_years*rfs_ind(0);
  strata pCR / test=logrank;
run;

title "B6. Recurrence-free survival by residual cancer burden";
proc lifetest data=lm(where=(not missing(RCBClass))) plots=survival(atrisk=0 to 5 by 1) timelist=5;
  time t_years*rfs_ind(0);
  strata RCBClass / test=logrank;
  format RCBClass rcbf.;
run;

title "B6. Cox model with subtype as covariates + proportional-hazards check";
proc phreg data=lm;
  model t_years*rfs_ind(0) = pCR age10 her2pos tneg / rl;
  assess ph / resample seed=2026;
run;

title "B6. Cox model stratified by subtype (handles non-proportional subtype hazards)";
proc phreg data=lm;
  model t_years*rfs_ind(0) = pCR age10 / rl;
  strata subtype;
run;

title "B6. Does inter-regimen MRI response add prognostic information beyond pCR?";
proc phreg data=lm(where=(not missing(chg3_10)));
  model t_years*rfs_ind(0) = pCR age10 chg3_10 / rl;
  strata subtype;
run;

title "B6. pCR and RFS within each subtype (Firth penalised likelihood: handles 0 events)";
proc sort data=lm out=lm_s; by subtype; run;
proc phreg data=lm_s;
  by subtype;
  model t_years*rfs_ind(0) = pCR / firth rl=pl;
run;

title;
ods pdf close;
