/*==============================================================================
  13_qc_double_programming.sas
  Independent QC (double programming) of selected production outputs.
  The QC code derives the results again directly from the source data
  (ISPY.ISPY1), not from the ADaM datasets, using different code paths,
  and compares them with the production datasets using PROC COMPARE.
    QC 1: Table 14.2.1 pCR counts and percentages by receptor subtype
    QC 2: Table 14.2.2 Cox hazard ratio for pCR (landmark, stratified by subtype)
  A clean QC result is "No unequal values were found. All values compared are exactly equal."
  Requires: 12_tlf_ispy1.sas (production datasets in &path/output)
==============================================================================*/
%let path = ~/ispy;
options fmtsearch=(ispy work) nodate nonumber;
libname ispy   "&path";
libname tlfout "&path/output";

/*------------------------------------------------------------------------------
  QC 1: Table 14.2.1
------------------------------------------------------------------------------*/
data qc_src;
  set ispy.ispy1;
  where not missing(subtype) and not missing(pCR);
  length stat $60;
  if pCR = 1 then stat = "pCR achieved";
  else            stat = "pCR not achieved";
  if      subtype = "HR+/HER2-"       then grp = 1;
  else if subtype = "HER2+"           then grp = 2;
  else if subtype = "Triple negative" then grp = 3;
  output;
  grp = 99;                                  /* total column */
  output;
  keep grp stat;
run;

proc sql;
  create table qc_cell as
    select a.stat, a.grp,
           strip(put(a.n, 5.)) || " (" || strip(put(100 * a.n / b.denom, 5.1)) || ")" as value length=40
    from (select grp, stat, count(*) as n from qc_src group by grp, stat) as a
         inner join
         (select grp, count(*) as denom from qc_src group by grp) as b
      on a.grp = b.grp
    order by a.stat, a.grp;
quit;

proc transpose data=qc_cell out=qc_t1421(drop=_name_) prefix=col;
  by stat;
  id grp;
  var value;
run;

data prod_t1421;
  set tlfout.t14_2_1;
  where ord < 99;                            /* count rows only (CI row checked separately) */
  keep stat col1 col2 col3 col99;
run;
proc sort data=prod_t1421; by stat; run;

title "QC 1: Table 14.2.1 - production vs independent derivation";
proc compare base=prod_t1421 compare=qc_t1421 listall;
  id stat;
  var col1 col2 col3 col99;
run;

/*------------------------------------------------------------------------------
  QC 2: Table 14.2.2 Cox model (landmark derived again from the source data)
------------------------------------------------------------------------------*/
data qc_lm;
  set ispy.ispy1;
  where RFS > 183 and not missing(pCR) and not missing(subtype) and not missing(rfs_ind);
  t_lm  = (RFS - 183) / 365.25;
  event = rfs_ind;
run;

ods exclude all;
proc phreg data=qc_lm;
  model t_lm * event(0) = pCR age / rl;
  strata subtype;
  ods output ParameterEstimates=qc_cox;
run;
ods exclude none;

data qc_cox2;
  set qc_cox;
  term = _n_;                                /* 1 = pCR, 2 = age (same order as production) */
  keep term HazardRatio HRLowerCL HRUpperCL ProbChiSq;
run;
data prod_cox;
  set tlfout.cox_rfs;
  term = _n_;
  keep term HazardRatio HRLowerCL HRUpperCL ProbChiSq;
run;

title "QC 2: Cox hazard ratios - production vs independent derivation";
proc compare base=prod_cox compare=qc_cox2 method=absolute criterion=1e-8 listall;
  id term;
run;
title;
