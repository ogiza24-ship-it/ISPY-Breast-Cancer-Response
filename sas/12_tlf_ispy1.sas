/*==============================================================================
  12_tlf_ispy1.sas
  TLF package for I-SPY1 (production programs)
    Table 14.1.1  Demographic and baseline characteristics by receptor subtype
    Table 14.2.1  Pathologic complete response by receptor subtype
    Table 14.2.2  Recurrence-free survival from the 6-month landmark by pCR status
    Figure 14.2.1 Kaplan-Meier plot of RFS from the 6-month landmark by pCR status
    Listing 16.2.1 Subject-level MRI response and pathology
  Output : &path/output/ISPY1_TLF_package.rtf and .pdf
  Requires: 00_setup_import.sas, 11_adam_ispy1.sas
==============================================================================*/
%let path      = ~/ispy;
%let _progname = 12_tlf_ispy1.sas;

options dlcreatedir fmtsearch=(ispy work) validvarname=v7
        nodate nonumber orientation=landscape missing=" ";
libname ispy   "&path";
libname adam   "&path/adam";
libname tlfout "&path/output";         /* production datasets are kept for QC */

/*==============================================================================
  TLF macro library
  Conventions: input datasets contain a numeric column variable GRP (one record
  per patient per column, GRP = 99 for the Total column). Every table block has
  BLOCKORD (block order), PARAM (block label), ORD (row order), STAT (row label)
  and COL<grp> (formatted cell text).
==============================================================================*/
proc format;
  value  $pcrfl "Y" = "pCR achieved"  "N" = "pCR not achieved";
  value  pcrnf  0   = "No pCR"        1   = "pCR";
run;

/*------------------------------------------------------------------------------
  %tlf_titles: standard header and footer for every output
------------------------------------------------------------------------------*/
%macro tlf_titles(number=, title=, population=, foot1=, foot2=);
  title1 j=l "I-SPY 1 TRIAL (ACRIN 6657) - portfolio TLF package" j=r "Page ^{thispage} of ^{lastpage}";
  title2 j=c "&number";
  title3 j=c "&title";
  title4 j=c "&population";
  footnote1 j=l "&foot1";
  %if %length(&foot2) %then %do;
    footnote2 j=l "&foot2";
    footnote3 j=l "Program: &_progname    Generated: %sysfunc(datetime(), datetime20.)";
  %end;
  %else %do;
    footnote2 j=l "Program: &_progname    Generated: %sysfunc(datetime(), datetime20.)";
  %end;
%mend tlf_titles;

/*------------------------------------------------------------------------------
  %desc_cont: n, mean (SD), median, Q1-Q3, min-max, missing for a numeric variable
    data=  input dataset (with GRP)      var=   analysis variable
    label= block label                   out=   output dataset
    order= block order                   dec=   decimals for mean/median/quartiles
------------------------------------------------------------------------------*/
%macro desc_cont(data=, var=, label=, out=, order=, dec=1, by=grp);
  proc means data=&data noprint nway missing;
    class &by;
    var &var;
    output out=_s(drop=_type_ _freq_) n=n nmiss=nmiss mean=mean std=sd median=median
           q1=q1 q3=q3 min=min max=max;
  run;

  data _r;
    set _s;
    length stat $60 value $40;
    ord = 1; stat = "n";         value = strip(put(n, 5.));                                       output;
    ord = 2; stat = "Mean (SD)"; value = strip(put(mean, 8.&dec)) || " (" ||
                                         strip(put(sd, 8.%eval(&dec + 1))) || ")";               output;
    ord = 3; stat = "Median";    value = strip(put(median, 8.&dec));                              output;
    ord = 4; stat = "Q1, Q3";    value = strip(put(q1, 8.&dec)) || ", " || strip(put(q3, 8.&dec)); output;
    ord = 5; stat = "Min, Max";  value = strip(put(min, 8.&dec)) || ", " || strip(put(max, 8.&dec)); output;
    ord = 6; stat = "Missing";   value = strip(put(nmiss, 5.));                                   output;
    keep &by ord stat value;
  run;

  proc sort data=_r; by ord stat &by; run;
  proc transpose data=_r out=_w(drop=_name_) prefix=col;
    by ord stat;
    id &by;
    var value;
  run;

  data &out;
    length param $80;
    set _w;
    param    = "&label";
    blockord = &order;
  run;
%mend desc_cont;

/*------------------------------------------------------------------------------
  %desc_cat: n (%) for each category of a variable (missing shown as a row)
    fmt= format used to display the categories, e.g. $5. or $pcrfl.
------------------------------------------------------------------------------*/
%macro desc_cat(data=, var=, label=, out=, order=, fmt=, by=grp);
  proc freq data=&data noprint;
    tables &by * &var / out=_f(drop=percent) missing;
  run;
  proc freq data=&data noprint;
    tables &by / out=_n(drop=percent rename=(count=denom));
  run;

  data _f;
    merge _f(in=a) _n;
    by &by;
    if a;
    length stat $60 value $40;
    if missing(&var) then stat = "Missing";
    else stat = strip(put(&var, &fmt));
    value = strip(put(count, 5.)) || " (" || strip(put(100 * count / denom, 5.1)) || ")";
  run;

  data _f;
    set _f;
    _miss = missing(&var);               /* "Missing" row is shown last */
  run;
  proc sort data=_f; by _miss &var stat &by; run;
  proc transpose data=_f out=_w(drop=_name_) prefix=col;
    by _miss &var stat;
    id &by;
    var value;
  run;

  data &out;
    length param $80;
    set _w;
    array c{*} $ col:;
    do _i = 1 to dim(c);                 /* empty cell = category not observed */
      if missing(c{_i}) then c{_i} = "0";
    end;
    param    = "&label, n (%)";
    blockord = &order;
    ord      = _n_;
    drop _i _miss &var;
  run;
%mend desc_cat;

/*------------------------------------------------------------------------------
  %std_report: standard by-subtype summary table with PROC REPORT
------------------------------------------------------------------------------*/
%macro std_report(data=, n1=, n2=, n3=, n99=, statlabel=Statistic);
  proc report data=&data nowd split="|" missing
       style(report)=[width=100% cellspacing=0] style(header)=[just=center];
    column blockord param ord stat col1 col2 col3 col99;
    define blockord / order order=internal noprint;
    define param    / order order=data "Parameter" style(column)=[cellwidth=30% just=left];
    define ord      / order order=internal noprint;
    define stat     / display "&statlabel" style(column)=[cellwidth=18% just=left];
    define col1     / display "HR+/HER2-|(N=&n1)"       style(column)=[just=center];
    define col2     / display "HER2+|(N=&n2)"           style(column)=[just=center];
    define col3     / display "Triple negative|(N=&n3)" style(column)=[just=center];
    define col99    / display "Total|(N=&n99)"          style(column)=[just=center];
    compute before param;
      line " ";
    endcomp;
  run;
%mend std_report;


/*------------------------------------------------------------------------------
  Analysis data: one record per patient per column (GRP = subtype, 99 = Total)
------------------------------------------------------------------------------*/
data adsl2;
  set adam.adsl(where=(ITTFL = "Y" and not missing(SUBTYPN)));
  grp = SUBTYPN; output;
  grp = 99;      output;
run;

data eff2;
  set adsl2;
  where EFFFL = "Y";
run;

proc sql noprint;
  select count(*) into :n1  trimmed from adsl2 where grp = 1;
  select count(*) into :n2  trimmed from adsl2 where grp = 2;
  select count(*) into :n3  trimmed from adsl2 where grp = 3;
  select count(*) into :n99 trimmed from adsl2 where grp = 99;
  select count(*) into :e1  trimmed from eff2  where grp = 1;
  select count(*) into :e2  trimmed from eff2  where grp = 2;
  select count(*) into :e3  trimmed from eff2  where grp = 3;
  select count(*) into :e99 trimmed from eff2  where grp = 99;
quit;

ods escapechar = "^";
ods rtf file="&path/output/ISPY1_TLF_package.rtf" style=journal;
ods pdf file="&path/output/ISPY1_TLF_package.pdf" style=journal;

/*==============================================================================
  Table 14.1.1
==============================================================================*/
%desc_cont(data=adsl2, var=AGE,    label=Age (years),                         out=b1, order=1, dec=1)
%desc_cat(data=adsl2, var=AGEGR1, label=Age group,                           out=b2, order=2, fmt=$5.)
%desc_cat(data=adsl2, var=RACE,   label=Race,                                out=b3, order=3, fmt=$45.)
%desc_cont(data=adsl2, var=BLLD,   label=Baseline MRI longest diameter (mm),  out=b4, order=4, dec=1)

data tlfout.t14_1_1;
  set b1-b4;
run;

%tlf_titles(number=Table 14.1.1,
            title=Demographic and Baseline Characteristics by Receptor Subtype,
            population=Population: intent-to-treat patients with known receptor subtype,
            foot1=Percentages are based on the number of patients in each column.,
            foot2=MRI: magnetic resonance imaging. SD: standard deviation. Q1 and Q3: first and third quartiles.)
%std_report(data=tlfout.t14_1_1, n1=&n1, n2=&n2, n3=&n3, n99=&n99)

/*==============================================================================
  Table 14.2.1
==============================================================================*/
%desc_cat(data=eff2, var=PCRFL, label=Pathologic complete response, out=p1, order=1, fmt=$pcrfl.)

/* Exact (Clopper-Pearson) 95% CI for the pCR rate */
proc sort data=eff2 out=eff2s; by grp; run;
ods exclude all;
proc freq data=eff2s;
  by grp;
  tables PCRFL / binomial(level="Y" cl=exact);
  ods output BinomialCLs=cp;
run;
ods exclude none;

data p2;
  set cp;
  length value $40;
  value = "(" || strip(put(100 * LowerCL, 5.1)) || ", " || strip(put(100 * UpperCL, 5.1)) || ")";
  keep grp value;
run;
proc transpose data=p2 out=p2w(drop=_name_) prefix=col;
  id grp;
  var value;
run;
data p2w;
  length param $80 stat $60;
  set p2w;
  param    = "Pathologic complete response, n (%)";
  stat     = "95% CI for pCR rate [1]";
  blockord = 1;
  ord      = 99;
run;

data tlfout.t14_2_1;
  set p1 p2w;
run;

%tlf_titles(number=Table 14.2.1,
            title=Pathologic Complete Response by Receptor Subtype,
            population=Population: pCR-evaluable patients (surgery performed) with known receptor subtype,
            foot1=[1] Exact Clopper-Pearson confidence interval.,
            foot2=pCR: no residual invasive cancer in breast or lymph nodes at surgery.)
%std_report(data=tlfout.t14_2_1, n1=&e1, n2=&e2, n3=&e3, n99=&e99)

/*==============================================================================
  Table 14.2.2  RFS from the 6-month landmark by pCR status
==============================================================================*/
data tte;
  set adam.adtte;
  where PARAMCD = "RFSLM" and EFFFL = "Y" and not missing(SUBTYPN);
  pcrn = (PCRFL = "Y");
run;

proc sql noprint;
  create table r1 as
    select pcrn, count(*) as n, sum(CNSR = 0) as ev, sum(CNSR = 1) as cen
    from tte
    group by pcrn;
  select count(*) into :k0 trimmed from tte where pcrn = 0;
  select count(*) into :k1 trimmed from tte where pcrn = 1;
quit;

ods exclude all;
proc lifetest data=tte timelist=1 2 3 5 reduceout outsurv=km_t conftype=loglog;
  time AVAL * CNSR(1);
  strata pcrn / test=logrank;
  ods output Quartiles=km_q HomTests=km_lr;
run;

proc phreg data=tte;
  model AVAL * CNSR(1) = pcrn AGE / rl;
  strata SUBTYPE;
  ods output ParameterEstimates=cox;
run;
ods exclude none;

data r1c;
  set r1;
  length stat $60 value $40;
  ord = 1; stat = "Number of patients";          value = strip(put(n, 5.));                                         output;
  ord = 2; stat = "Patients with event, n (%)";  value = strip(put(ev, 5.))  || " (" || strip(put(100 * ev / n, 5.1)) || ")";  output;
  ord = 3; stat = "Censored, n (%)";             value = strip(put(cen, 5.)) || " (" || strip(put(100 * cen / n, 5.1)) || ")"; output;
  keep pcrn ord stat value;
run;

data r2c;
  set km_q;
  where Percent = 50;
  length stat $60 value $40 e lo hi $8;
  if missing(Estimate)   then e  = "NE"; else e  = strip(put(Estimate, 8.2));
  if missing(LowerLimit) then lo = "NE"; else lo = strip(put(LowerLimit, 8.2));
  if missing(UpperLimit) then hi = "NE"; else hi = strip(put(UpperLimit, 8.2));
  ord   = 4;
  stat  = "Median RFS, years (95% CI)";
  value = strip(e) || " (" || strip(lo) || ", " || strip(hi) || ")";
  keep pcrn ord stat value;
run;

data r3c;
  set km_t;
  length stat $60 value $40;
  ord   = 4 + TIMELIST;
  stat  = "RFS rate at " || strip(put(TIMELIST, 2.)) || " year(s), % (95% CI)";
  value = strip(put(100 * SURVIVAL, 5.1)) || " (" || strip(put(100 * SDF_LCL, 5.1)) || ", " ||
          strip(put(100 * SDF_UCL, 5.1)) || ")";
  keep pcrn ord stat value;
run;

data r_all;
  set r1c r2c r3c;
run;
proc sort data=r_all; by ord stat pcrn; run;
proc transpose data=r_all out=r_w(drop=_name_) prefix=c;
  by ord stat;
  id pcrn;
  var value;
run;

data r4;
  length stat $60 c0 c1 $40;
  set cox;
  where upcase(Parameter) = "PCRN";
  ord  = 20;
  stat = "Hazard ratio pCR vs no pCR (95% CI) [1]";
  c0   = "Reference";
  c1   = strip(put(HazardRatio, 5.2)) || " (" || strip(put(HRLowerCL, 5.2)) || ", " || strip(put(HRUpperCL, 5.2)) || ")";
  output;
  ord  = 21;
  stat = "p-value (Wald) [1]";
  c0   = "";
  c1   = strip(put(ProbChiSq, pvalue6.4));
  output;
  keep ord stat c0 c1;
run;

data r5;
  length stat $60 c0 c1 $40;
  set km_lr;
  where Test = "Log-Rank";
  ord  = 22;
  stat = "Log-rank p-value (unadjusted)";
  c0   = "";
  c1   = strip(put(ProbChiSq, pvalue6.4));
  keep ord stat c0 c1;
run;

data tlfout.t14_2_2;
  set r_w r4 r5;
run;
data tlfout.cox_rfs;                   /* kept for independent QC */
  set cox;
run;

%tlf_titles(number=Table 14.2.2,
            title=Recurrence-Free Survival from the 6-Month Landmark by pCR Status,
            population=Population: pCR-evaluable patients free of events at 6 months with known receptor subtype,
            foot1=[1] Cox proportional hazards model stratified by receptor subtype and adjusted for age.,
            foot2=Kaplan-Meier estimates with log-log confidence intervals. NE: not estimable.)
proc report data=tlfout.t14_2_2 nowd split="|" missing
     style(report)=[width=85% cellspacing=0] style(header)=[just=center];
  column ord stat c0 c1;
  define ord  / order order=internal noprint;
  define stat / display " " style(column)=[cellwidth=45% just=left];
  define c0   / display "No pCR|(N=&k0)" style(column)=[just=center];
  define c1   / display "pCR|(N=&k1)"    style(column)=[just=center];
run;

/*==============================================================================
  Figure 14.2.1
==============================================================================*/
%tlf_titles(number=Figure 14.2.1,
            title=Kaplan-Meier Plot of Recurrence-Free Survival from the 6-Month Landmark by pCR Status,
            population=Population: pCR-evaluable patients free of events at 6 months with known receptor subtype,
            foot1=Shaded bands are pointwise 95% confidence limits. Numbers at risk are shown below the plot.,
            foot2=Follow-up is displayed to 5 years. Patients still event-free at 5 years are censored at 5 years for display only.)

/* Display data: follow-up truncated at 5 years (few patients remain at risk afterwards).
   Kaplan-Meier estimates up to 5 years are unchanged by this truncation. */
data tte_fig;
  set tte;
  if AVAL > 5 then do;
    AVAL = 5;
    CNSR = 1;
  end;
  label AVAL = "Years since 6-month landmark" pcrn = "pCR status";
run;

ods noproctitle;
ods graphics on / width=9in height=5in;
ods select SurvivalPlot;
proc lifetest data=tte_fig plots=survival(atrisk(outside)=0 to 5 by 1 cl test);
  time AVAL * CNSR(1);
  strata pcrn;
  format pcrn pcrnf.;
run;
ods proctitle;

/*==============================================================================
  Listing 16.2.1
==============================================================================*/
proc sort data=adam.adsl out=lst;
  where not missing(SUBTYPN);
  by SUBTYPN USUBJID;
run;

%tlf_titles(number=Listing 16.2.1,
            title=Subject-Level MRI Response and Pathologic Outcome,
            population=Population: intent-to-treat patients with known receptor subtype,
            foot1=LD: longest diameter on MRI. Changes are percentages relative to baseline (negative values indicate shrinkage).,
            foot2=pCR flag: Y for pathologic complete response. N for residual disease. Blank if no surgery.)
proc report data=lst nowd split="|" missing style(report)=[width=100% cellspacing=0];
  column SUBTYPN SUBTYPE USUBJID AGE RACE BLLD PCHGEAR PCHGINT PCHGPRE PCRFL RCBCL;
  define SUBTYPN / order order=internal noprint;
  define SUBTYPE / order "Receptor|subtype";
  define USUBJID / display "Subject ID";
  define AGE     / display "Age|(years)"           format=5.1;
  define RACE    / display "Race"                   style(column)=[cellwidth=20%];
  define BLLD    / display "Baseline|LD (mm)"      format=5.0;
  define PCHGEAR / display "Early|change (%)"      format=7.1;
  define PCHGINT / display "Inter-regimen|change (%)" format=7.1;
  define PCHGPRE / display "Pre-surgery|change (%)" format=7.1;
  define PCRFL   / display "pCR";
  define RCBCL   / display "RCB class";
  break after SUBTYPN / page;
run;

title; footnote;
ods pdf close;
ods rtf close;
