/* Adapted from "Study population summary macros.sas" (EpiUser/Lipocalin-2-CRC).
   The NumSummary macro is copied verbatim from that file -- it's the
   numeric-variable half of the PopulationSummary table the study's
   "Table 1_Study population summary.sas" builds for cases vs. controls.
   The source study calls it against a proprietary EPIC cohort extract
   imported from a local CSV (see Table 1_Study population summary.sas),
   so this bundle substitutes a small inline mock cohort with the same
   shape (continuous covariates: age, BMI) and calls the macro the same
   way -- to get a mean(std) / median(IQR) summary row per variable. */

*---------------------------------------------------------------------
MACRO: Generate a summary table with mean and std of specified numeric
       characteristics
       -> "Data"_NumSum table with results
       -> save as a local file if desired
---------------------------------------------------------------------;
%macro NumSummary(Data=, VarNames=);
  PROC Univariate data = &data normal outtable = NumSum noprint;
    variables &VarNames;
  RUN;

  * Combine Mean and Std into one string;
  DATA NumSum; set NumSum;
    length Mean_Std $50 Median_IQR $50 Best $50;
    Variable = _Var_;
    Mean_Std = cat(strip(put(_Mean_, comma20.1)), " (", strip(put(_Std_, comma20.1)), ")");
    Median_IQR = cat(strip(put(_Median_, comma20.1)), " (", strip(put(_Q1_, comma20.1)), " - ", strip(put(_Q3_, comma20.1)), ")");
    Normal = strip(put(_NORMAL_, comma20.3));

    if Normal < 0.05 then Best = Mean_Std;
    else Best = Median_IQR;

    keep Variable Mean_Std Median_IQR Normal Best;
  RUN;
%mend;

/* Mock cohort: 10 rows standing in for the EPIC extract's continuous
   covariates (age, BMI), matching how Table 1_Study population summary.sas
   calls %PopulationSummary(..., VarsNum = &vars_num). The dataset carries
   ONLY the two variables passed to NumSummary, matching the macro's own
   contract for the VarNames it is given. */
DATA cohort_mock(keep = age_blood bmi_adj);
  input age_blood bmi_adj;
  datalines;
45 24.1
52 26.3
61 22.9
39 25.0
58 29.0
71 25.6
29 23.3
58 27.8
40 21.5
40 28.9
;
RUN;

%NumSummary(Data = cohort_mock, VarNames = age_blood bmi_adj);

PROC Print data = NumSum;
RUN;
