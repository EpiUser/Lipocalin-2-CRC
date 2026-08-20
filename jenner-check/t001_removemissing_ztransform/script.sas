/* Adapted from "Data preparation macros.sas" (EpiUser/Lipocalin-2-CRC).
   RemoveMissing / RemoveMissingList / ZTransform are copied verbatim from
   that file. The source study calls these against a proprietary EPIC
   cohort extract read via `libname library 'xxxx'` (see
   1a_Data preparation.sas), so this bundle substitutes a small inline mock
   cohort with the same shape (numeric biomarker columns, a few missing
   values) and calls the macros the way 1a_Data preparation.sas does:
   drop rows missing a key biomarker, then Z-transform continuous
   covariates. */

*-------------------------------------------------
MACRO: Remove entries with missing "VarName" value
-------------------------------------------------;
%macro RemoveMissing(Data=, VarName=);
  DATA &Data; set &Data;
    where &VarName ne .;
  RUN;
%mend;


*------------------------------------------------------
MACRO: Apply RemoveMissing macro to a list of variables
------------------------------------------------------;
%macro RemoveMissingList(Data=, VarList=);
  * Count the number of variables in "VarList";
  %let NumWords = %sysfunc(countw(&VarList));
  * Use RemoveExtreme macro for every variable;
  %do i = 1 %to &NumWords;
    %let VarName = %scan(&VarList, &i);
    %RemoveMissing(Data = &Data, VarName = &VarName);
  %end;
%mend;


*------------------------------------
MACRO: Z tranform specified variables
------------------------------------;
%macro ZTransform(Data=, VarList=);
  %let NumVars = %sysfunc(countw(&VarList));
  %do i = 1 %to &NumVars;
    %let VarName = %scan(&VarList, &i);

    DATA &Data; set &Data;
      &VarName._Z = &VarName;
    RUN;

    PROC Standard data = &Data mean = 0 std = 1 out = &Data;
      var &VarName._Z;
    RUN;
  %end;
%mend;

/* Mock cohort: 15 rows standing in for the EPIC case-control extract, with
   a lipocalin2_ngml-style biomarker and a BMI-style covariate, both
   carrying a few missing values -- matching how 1a_Data preparation.sas
   chains %RemoveMissingList-style cleanup with downstream covariate prep. */
DATA cohort_mock;
  input subject_id lipocalin2_ngml bmi_adj;
  datalines;
1 45.2 24.1
2 . 26.3
3 62.8 22.9
4 33.1 .
5 58.7 29.0
6 71.4 25.6
7 29.9 23.3
8 58.0 27.8
9 40.2 21.5
10 40.6 28.9
11 52.3 24.0
12 61.1 26.7
13 48.0 22.2
14 48.7 30.1
15 39.2 25.0
;
RUN;

%RemoveMissingList(Data=cohort_mock, VarList=lipocalin2_ngml bmi_adj);

PROC Print data = cohort_mock;
RUN;

%ZTransform(Data=cohort_mock, VarList=lipocalin2_ngml bmi_adj);

PROC Print data = cohort_mock;
  var subject_id lipocalin2_ngml lipocalin2_ngml_Z bmi_adj bmi_adj_Z;
RUN;
