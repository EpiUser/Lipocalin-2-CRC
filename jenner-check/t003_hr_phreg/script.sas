/* Adapted from "Analysis macros.sas" (EpiUser/Lipocalin-2-CRC).
   HR_Phreg and its isBlank helper are copied verbatim from that file --
   this is the weighted Cox proportional-hazards macro that
   "Table 3_Linear association by sex.sas" calls to estimate the hazard
   ratio for lipocalin 2 and colorectal cancer, adjusted for covariates.
   The source study calls it against a proprietary EPIC cohort extract
   imported from a local CSV, so this bundle substitutes a small inline
   mock case-control cohort (event time, case/control status, a
   biomarker, an age covariate) and calls the macro the same way --
   unweighted, no strata, no CLASS covariates -- to get one hazard-ratio
   row for the biomarker of interest. */

%macro isBlank(param);
  %sysevalf(%superq(param)=,boolean)
%mend;

*----------------------------------------------------------------------
MACRO: Weighted/unweighted Cox proportional hazards regression, reporting
       the hazard ratio (95% CI) and p-value for one variable of interest
----------------------------------------------------------------------;
%macro HR_Phreg(data=, caseVar=, timeVar=, var=, covs=, strata=, classVars=,
                weights=, compact=TRUE, ref=);
  %if &compact = TRUE %then %do;
    ODS Exclude all;
  %end;
  ODS Output ParameterEstimates = Out_est;
  PROC Phreg data = &data nosummary;
    %if %isBlank(&classVars) = 0 %then %do;
      %if %isBlank(&ref) = 0 %then %do;
        class &var (ref = "&ref") &classVars;
      %end;
      class &classVars;
    %end;
    model &timeVar * &caseVar (0) = &var &covs / risklimits;
    %if %isBlank(&strata) = 0 %then %do;
      strata &strata;
    %end;
    %if %isBlank(&weights) = 0 %then %do;
      weight &weights;
    %end;
  RUN;
  %if &compact = TRUE %then %do;
    ODS Exclude none;
  %end;
  DATA Out_est;
    %if %isBlank(&classVars) = 0 %then %do;
      retain Parameter ClassVal0 EST_CI ProbChiSq;
    %end;
    %else %do;
      retain Parameter EST_CI Prob;
    %end;
    set Out_est;
    where Parameter = "&var";
    EST_CI = cat(strip(put(HazardRatio, comma5.2)), " (",
                 strip(put(HRLowerCL, comma5.2)), " - ",
                 strip(put(HRUpperCL, comma5.2)), ")");
    Prob = put(ProbChiSq, comma6.3);
    %if %isBlank(&classVars) = 0 %then %do;
      keep Parameter ClassVal0 EST_CI Prob;
    %end;
    %else %do;
      keep Parameter EST_CI Prob;
    %end;
  RUN;
  PROC Print data = Out_est;
  RUN;
%mend;

/* Mock case-control cohort: 15 rows standing in for the EPIC extract's
   CRC case-control set (event time, CACO status, log2-transformed
   lipocalin 2, age). Variable name kept uppercase to match &var exactly
   as passed below -- the macro's own WHERE filter compares Parameter to
   &var verbatim, so &var's case must match how it's declared. */
DATA cohort_mock;
  input time caco LIPOCALIN2_LOG age_blood;
  datalines;
5.1 1 3.2 55
7.3 0 2.8 48
3.2 1 4.1 62
9.8 0 2.5 51
2.1 1 4.5 58
6.4 0 3.0 45
4.5 1 3.8 60
8.1 0 2.7 52
1.9 1 4.7 65
7.0 0 2.9 49
5.5 1 3.5 57
6.2 0 3.1 53
3.9 1 4.0 61
8.5 0 2.6 50
2.8 1 4.3 59
;
RUN;

%HR_Phreg(data=cohort_mock, caseVar=caco, timeVar=time, var=LIPOCALIN2_LOG,
          covs=age_blood, classVars=, weights=);
