/*==============================================================================
  11_adam_ispy1.sas
  ADaM-style analysis datasets for I-SPY1
    ADAM.ADSL  - subject-level analysis dataset (one record per patient)
    ADAM.ADTTE - time-to-event analysis dataset (one record per patient per parameter)
  Requires: 00_setup_import.sas (dataset ISPY.ISPY1)
  Note: structure follows CDISC ADaM conventions (USUBJID, flags, PARAMCD/AVAL/CNSR);
        the source data are not SDTM, so this is ADaM-like rather than submission-ready.
==============================================================================*/
%let path = ~/ispy;
options dlcreatedir fmtsearch=(ispy work) validvarname=v7;
libname ispy "&path";
libname adam "&path/adam";             /* the folder is created automatically */

/*------------------------------------------------------------------------------
  ADSL
------------------------------------------------------------------------------*/
data adam.adsl;
  length STUDYID $8 USUBJID $16 SUBTYPE $15 RACE $45 AGEGR1 $5
         ITTFL EFFFL PCRFL $1 RCBCL $12;
  set ispy.ispy1(rename=(subtype=_subtype RCB=_rcb));

  STUDYID = "ISPY1";
  SUBJID  = SUBJECTID;
  USUBJID = catx("-", STUDYID, put(SUBJECTID, z4.));

  SUBTYPE = _subtype;
  select (SUBTYPE);
    when ("HR+/HER2-")       SUBTYPN = 1;
    when ("HER2+")           SUBTYPN = 2;
    when ("Triple negative") SUBTYPN = 3;
    otherwise                SUBTYPN = .;
  end;

  if not missing(AGE) then AGEGR1 = ifc(AGE < 50, "<50", ">=50");

  select (race_id);
    when (1)  RACE = "WHITE";
    when (3)  RACE = "BLACK OR AFRICAN AMERICAN";
    when (4)  RACE = "ASIAN";
    when (5)  RACE = "NATIVE HAWAIIAN OR OTHER PACIFIC ISLANDER";
    when (6)  RACE = "AMERICAN INDIAN OR ALASKA NATIVE";
    when (50) RACE = "MULTIPLE";
    otherwise RACE = "";
  end;

  /* Population flags */
  ITTFL = "Y";                                    /* all enrolled patients            */
  EFFFL = ifc(not missing(pCR), "Y", "N");        /* had surgery: pCR evaluable       */
  if pCR = 1 then PCRFL = "Y";
  else if pCR = 0 then PCRFL = "N";

  RCBCL   = _rcb;
  BLLD    = LD1;                                  /* baseline MRI longest diameter, mm */
  PCHGEAR = chg2;                                 /* % change at early MRI             */
  PCHGINT = chg3;                                 /* % change at inter-regimen MRI     */
  PCHGPRE = chg4;                                 /* % change at pre-surgery MRI       */

  label STUDYID = "Study Identifier"          USUBJID = "Unique Subject Identifier"
        SUBJID  = "Subject Identifier"        SUBTYPE = "Receptor Subtype"
        SUBTYPN = "Receptor Subtype (N)"      AGE     = "Age (years)"
        AGEGR1  = "Age Group"                 RACE    = "Race"
        ITTFL   = "Intent-to-Treat Population Flag"
        EFFFL   = "pCR-Evaluable Population Flag"
        PCRFL   = "Pathologic Complete Response Flag"
        RCBCL   = "Residual Cancer Burden Class"
        BLLD    = "Baseline MRI Longest Diameter (mm)"
        PCHGEAR = "Early MRI % Change from Baseline"
        PCHGINT = "Inter-regimen MRI % Change from Baseline"
        PCHGPRE = "Pre-surgery MRI % Change from Baseline";

  keep STUDYID USUBJID SUBJID SUBTYPE SUBTYPN AGE AGEGR1 RACE ITTFL EFFFL PCRFL pCR
       RCBCL RCBClass BLLD LD1-LD4 PCHGEAR PCHGINT PCHGPRE RFS rfs_ind OS_days sstat;
run;

/*------------------------------------------------------------------------------
  ADTTE  (CNSR: 0 = event, 1 = censored, as in CDISC ADaM)
------------------------------------------------------------------------------*/
data adam.adtte;
  length PARAMCD $8 PARAM $50;
  set adam.adsl;

  if not missing(RFS) and not missing(rfs_ind) then do;
    PARAMCD = "RFS";
    PARAM   = "Recurrence-free survival (years)";
    AVAL    = RFS / 365.25;
    CNSR    = 1 - rfs_ind;
    output;

    if RFS > 183 then do;                         /* 6-month landmark for pCR analyses */
      PARAMCD = "RFSLM";
      PARAM   = "RFS from 6-month landmark (years)";
      AVAL    = (RFS - 183) / 365.25;
      CNSR    = 1 - rfs_ind;
      output;
    end;
  end;

  if not missing(OS_days) and not missing(sstat) then do;
    PARAMCD = "OS";
    PARAM   = "Overall survival (years)";
    AVAL    = OS_days / 365.25;
    CNSR    = (sstat ne 8);                       /* 8 = dead */
    output;
  end;

  label PARAMCD = "Parameter Code" PARAM = "Parameter"
        AVAL    = "Analysis Value (years)" CNSR = "Censor (0 = event, 1 = censored)";
  keep USUBJID SUBTYPE SUBTYPN AGE EFFFL PCRFL PCHGINT PARAMCD PARAM AVAL CNSR;
run;

/*------------------------------------------------------------------------------
  Checks
------------------------------------------------------------------------------*/
title "ADSL: structure and population flags";
proc contents data=adam.adsl varnum; ods select Position; run;
proc freq data=adam.adsl;
  tables ITTFL EFFFL PCRFL SUBTYPE / missing;
  tables PCRFL * RCBCL / missing norow nocol nopercent;
run;

title "ADTTE: events and censoring by parameter";
proc freq data=adam.adtte;
  tables PARAMCD * CNSR / norow nocol nopercent;
run;
title;
