/*==============================================================================
  01_ispy2_treatment_response.sas
  Part A. I-SPY2: treatment effects on pCR within receptor subtype
  Requires: 00_setup_import.sas has been run (dataset ISPY.ISPY2)
  Output  : results also written to &path/ISPY2_SAS_results.pdf
==============================================================================*/
%let path = ~/ispy;
libname ispy "&path";
options fmtsearch=(ispy work) nodate nonumber;
ods graphics on / width=7in;
ods pdf file="&path/ISPY2_SAS_results.pdf" style=journal;

/*------------------------------------------------------------------------------
  A1. Table 1: characteristics by pCR
------------------------------------------------------------------------------*/
title "A1. I-SPY2 cohort by pCR status (Table 1)";
proc means data=ispy.ispy2 n median q1 q3 maxdec=0;
  class pCR;
  var age;
run;
proc npar1way data=ispy.ispy2 wilcoxon;          /* Mann-Whitney U for age */
  class pCR;
  var age;
  ods select WilcoxonTest;
run;
proc freq data=ispy.ispy2;
  tables (subtype mp_class meno race_grp)*pCR / chisq nopercent norow;
  ods select CrossTabFreqs ChiSq;
run;

/*------------------------------------------------------------------------------
  A2. Tumour biology: pCR by subtype x MammaPrint, with Wilson 95% CIs
------------------------------------------------------------------------------*/
title "A2. pCR rate by subtype and MammaPrint class (Wilson 95% CI)";
proc sort data=ispy.ispy2 out=a2; by subtype mp_class; run;
ods select none;
proc freq data=a2;
  by subtype mp_class;
  tables pCR / binomial(level="1" cl=wilson);
  ods output BinomialCLs=a2_ci OneWayFreqs=a2_n;
run;
ods select all;
proc print data=a2_ci noobs label; var subtype mp_class Proportion LowerCL UpperCL; format Proportion LowerCL UpperCL percent8.1; run;

proc sgplot data=a2_ci;
  vbarparm category=subtype response=Proportion / group=mp_class groupdisplay=cluster
           limitlower=LowerCL limitupper=UpperCL;
  yaxis label="pCR rate" values=(0 to 1 by 0.2) valuesformat=percent8.;
  xaxis label=" ";
  keylegend / title="MammaPrint";
run;

title "A2. Does MammaPrint add information beyond HR and HER2?";
proc logistic data=ispy.ispy2;
  class HR(ref="0") HER2(ref="0") MP(ref="0") / param=ref;
  model pCR(event="1") = HR HER2 MP / clodds=wald;
  ods select Type3 OddsRatios CLOddsWald;
run;

/*------------------------------------------------------------------------------
  A3. Every experimental arm vs the control of its own subtype
      HER2-negative control: Paclitaxel; HER2-positive: Paclitaxel + Trastuzumab
------------------------------------------------------------------------------*/
proc sql;
  /* experimental arms that enrolled patients in each subtype */
  create table arms as
    select distinct subtype, Arm from ispy.ispy2
    where is_control = 0
    order by subtype, Arm;

  /* one stacked 2-group dataset per (subtype, arm) comparison */
  create table pairs as
    select a.subtype, a.Arm as comparison length=40, d.pCR,
           case when d.is_control = 1 then "2 Control" else "1 Arm" end as grp length=9
    from arms as a inner join ispy.ispy2 as d
      on a.subtype = d.subtype and (d.Arm = a.Arm or d.is_control = 1)
    order by subtype, comparison;

  create table counts as
    select subtype, comparison,
           sum(grp = "1 Arm")                              as n_arm,
           sum(case when grp = "1 Arm" then pCR else 0 end) as k_arm,
           sum(grp = "2 Control")                          as n_ctrl,
           sum(case when grp = "2 Control" then pCR else 0 end) as k_ctrl
    from pairs
    group by subtype, comparison
    order by subtype, comparison;
quit;

/* Fisher exact test for each comparison */
ods select none;
proc freq data=pairs;
  by subtype comparison;
  tables grp*pCR / fisher;
  ods output FishersExact=fe;
run;
ods select all;

data fe2;
  set fe;
  where Name1 = "XP2_FISH";          /* two-sided Fisher p-value */
  raw_p = nValue1;
  keep subtype comparison raw_p;
run;

/* Multiplicity: Holm (family-wise error) and Benjamini-Hochberg (FDR) */
ods select none;
proc multtest inpvalues=fe2 holm fdr;
  ods output pValues=adj;
run;
ods select all;

/* Wilson CIs, Newcombe CI for the difference, Bayesian P(arm > control) */
data a3;
  merge counts fe2;
  by subtype comparison;
  set adj(keep=StepdownBonferroni FalseDiscoveryRate        /* same order as fe2 */
          rename=(StepdownBonferroni=p_holm FalseDiscoveryRate=q_bh));

  z = probit(0.975);
  p_arm  = k_arm / n_arm;
  p_ctrl = k_ctrl / n_ctrl;
  rd     = p_arm - p_ctrl;

  /* Wilson score interval for each proportion */
  array n{2} n_arm n_ctrl;  array p{2} p_arm p_ctrl;  array lo{2} lo_arm lo_ctrl;  array hi{2} hi_arm hi_ctrl;
  do i = 1 to 2;
    centre = (p{i} + z**2 / (2*n{i})) / (1 + z**2 / n{i});
    half   = z * sqrt(p{i}*(1 - p{i}) / n{i} + z**2 / (4*n{i}**2)) / (1 + z**2 / n{i});
    lo{i}  = centre - half;
    hi{i}  = centre + half;
  end;

  /* Newcombe hybrid score interval for the risk difference */
  rd_lo = rd - sqrt((p_arm - lo_arm)**2 + (hi_ctrl - p_ctrl)**2);
  rd_hi = rd + sqrt((hi_arm - p_arm)**2 + (p_ctrl - lo_ctrl)**2);

  /* Bayesian: Beta(1,1) priors, 100,000 posterior draws */
  call streaminit(2026);
  sup = 0;
  do draw = 1 to 100000;
    pa = rand("BETA", 1 + k_arm,  1 + n_arm  - k_arm);
    pc = rand("BETA", 1 + k_ctrl, 1 + n_ctrl - k_ctrl);
    sup = sup + (pa > pc);
  end;
  p_superior = sup / 100000;

  small = (n_arm < 10);
  arm_label = catx(" | ", subtype, tranwrd(comparison, "Paclitaxel + ", "P + "));
  format p_arm p_ctrl rd rd_lo rd_hi percent8.1 p_superior 6.3 raw_p p_holm q_bh pvalue6.3;
  drop i z centre half draw pa pc sup lo_: hi_:;
run;

proc sort data=a3; by subtype descending p_superior; run;

title "A3. Experimental arm vs subtype control";
footnote "Risk difference with Newcombe 95% CI; Fisher exact p; Holm and Benjamini-Hochberg adjustment over all comparisons; P(arm > control) from Beta(1,1) posteriors";
proc print data=a3 noobs label;
  by subtype;
  var comparison n_arm p_arm n_ctrl p_ctrl rd rd_lo rd_hi p_superior raw_p p_holm q_bh small;
run;
footnote;

proc export data=a3 outfile="&path/A_arm_vs_control_SAS.csv" dbms=csv replace; run;

title "A3. Forest plot: difference in pCR vs control (arms with n >= 10)";
proc sgplot data=a3(where=(small = 0)) noautolegend;
  refline 0 / axis=x lineattrs=(pattern=dash);
  highlow y=arm_label low=rd_lo high=rd_hi / group=subtype lineattrs=(thickness=2);
  scatter y=arm_label x=rd / group=subtype markerattrs=(symbol=circlefilled size=9);
  yaxis discreteorder=data display=(nolabel) reverse;
  xaxis label="Difference in pCR rate vs control (95% Newcombe CI)" valuesformat=percent8.;
run;

/*------------------------------------------------------------------------------
  A4. Adjusted odds ratios within HER2 stratum and arm x HR interaction
------------------------------------------------------------------------------*/
title "A4. HER2-negative: pCR ~ arm + HR + MammaPrint (reference: Paclitaxel)";
proc logistic data=ispy.ispy2(where=(HER2 = 0));
  class Arm(ref="Paclitaxel") HR(ref="0") MP(ref="0") / param=ref;
  model pCR(event="1") = Arm HR MP / clodds=wald;
  ods select Type3 CLOddsWald;
run;

title "A4. HER2-positive: pCR ~ arm + HR + MammaPrint (reference: Paclitaxel + Trastuzumab)";
proc logistic data=ispy.ispy2(where=(HER2 = 1));
  class Arm(ref="Paclitaxel + Trastuzumab") HR(ref="0") MP(ref="0") / param=ref;
  model pCR(event="1") = Arm HR MP / clodds=wald;
  ods select Type3 CLOddsWald;
run;

title "A4. Does the arm effect differ by HR status? (Arm x HR interaction, Wald Type 3)";
proc logistic data=ispy.ispy2(where=(HER2 = 0));
  class Arm(ref="Paclitaxel") HR(ref="0") MP(ref="0") / param=ref;
  model pCR(event="1") = Arm HR MP Arm*HR;
  ods select Type3;
run;
proc logistic data=ispy.ispy2(where=(HER2 = 1));
  class Arm(ref="Paclitaxel + Trastuzumab") HR(ref="0") MP(ref="0") / param=ref;
  model pCR(event="1") = Arm HR MP Arm*HR;
  ods select Type3;
run;

title;
ods pdf close;
