/* Adapted from "Lipocalin 2 correlations.sas" (EpiUser/Lipocalin-2-CRC).
   The SpearmanList macro (a helper defined inline in that script) and its
   %SpearmanList call are copied verbatim -- this is the script that checks
   partial Spearman correlations between lipocalin 2 and other biomarkers,
   adjusted for age and sex, exactly as the study's methods describe. The
   original script imports "C:\Lipo_data.csv" via PROC IMPORT and restricts
   to controls (CACO = 0); this bundle substitutes a small inline mock
   control cohort with the same variable names (lipocalin2_ngml, a second
   biomarker, age_blood, sex) in place of the PROC IMPORT step, keeping the
   macro and its call arguments unmodified. */

DATA Lipo_data;
  input CACO lipocalin2_ngml Crp_CLRT_05 Age_blood Sex;
  datalines;
0 40.2 2.1 55 1
0 45.1 3.2 48 2
0 38.7 1.8 62 1
0 52.3 4.5 51 2
0 60.1 5.1 58 1
0 33.4 1.2 45 2
0 48.9 2.9 60 1
0 55.2 3.8 52 2
0 41.0 2.0 65 1
0 62.8 5.5 49 2
1 44.4 2.7 57 1
1 51.2 3.4 53 2
1 39.5 1.9 61 1
1 60.0 5.0 50 2
;
RUN;

DATA Lipo_controls; set Lipo_data;
  where CACO = 0;
RUN;

* Macro to calculate pairwise correlations using pairwise complete data;
%macro SpearmanList(data=,var=,withVarList=,partial=);
  %let NumList = %sysfunc(countw(&withVarList));
  %do i = 1 %to &NumList;
    %let withVar_i = %scan(&withVarList, &i);
    PROC Corr data = &data spearman nosimple;
      var &var;
      with &withVar_i;
      partial &partial;
    RUN;
  %end;
%mend;
%SpearmanList(data=Lipo_controls,
              var=lipocalin2_ngml,
              withVarList=Crp_CLRT_05,
              partial=Age_blood Sex);
