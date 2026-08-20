/* Adapted from "Analysis macros.sas" (EpiUser/Lipocalin-2-CRC).
   The controlQuartiles macro is copied verbatim from that file -- it's
   what "Table 2_Quartile characteristics.sas" calls to split the cohort
   into exposure quartiles based on the CONTROLS' distribution of
   lipocalin 2, then label every subject (cases included) with their
   quartile and its control-group median. The source study calls it
   against a proprietary EPIC cohort extract imported from a local CSV,
   so this bundle substitutes a small inline mock case-control cohort with
   the same shape (a CACO status flag, a lipocalin2_ngml-style biomarker)
   and calls the macro exactly the way Table 2 does. */

%macro controlQuartiles(data=, var=, caseVar=, outVar=);
  %global p_25 p_50 p_75 median_1 median_2 median_3 median_4;
  PROC Univariate data = &data(where = (&caseVar=0)) noprint;
    var &var;
    output out = percentiles pctlpre=P_ pctlpts=25 to 75 by 25;
  RUN;
  DATA _null_;
    set percentiles;
    call symputx("p_25", p_25);
    call symputx("p_50", p_50);
    call symputx("p_75", p_75);
  RUN;
  %put Quartiles: &p_25 &p_50 &p_75;

  DATA &data; set &data;
    if &var < &p_25 then &outVar = 1;
    else if &var < &p_50 then &outVar = 2;
    else if &var < &p_75 then &outVar = 3;
    else &outVar = 4;
  RUN;

  PROC Means data = &data median noprint;
    class &outVar;
    var &var;
    output out = Out_medians median = median;
  RUN;
  DATA _NULL_; set Out_medians;
    if &outVar = 1 then call symputx("median_1", median);
    else if &outVar = 2 then call symputx("median_2", median);
    else if &outVar = 3 then call symputx("median_3", median);
    else if &outVar = 4 then call symputx("median_4", median);
  RUN;
  DATA &data; set &data;
    if &outVar = 1 then &outVar.m = &median_1;
    else if &outVar = 2 then &outVar.m = &median_2;
    else if &outVar = 3 then &outVar.m = &median_3;
    else if &outVar = 4 then &outVar.m = &median_4;
  RUN;

  PROC Delete data = percentiles; RUN;
  PROC Delete data = Out_medians; RUN;
%mend;

/* Mock case-control cohort: 16 rows standing in for the EPIC extract's
   CRC case-control set, matching how Table 2_Quartile characteristics.sas
   calls %controlQuartiles(data=Lipo_data, var=lipocalin2_ngml,
   caseVar=CACO, outVar=lipocalin2_q). */
DATA cohort_mock;
  input caco lipocalin2_ngml;
  datalines;
0 40.2
0 45.1
0 38.7
0 52.3
0 60.1
0 33.4
0 48.9
0 55.2
0 41.0
0 62.8
0 29.9
0 58.0
1 44.4
1 51.2
1 39.5
1 60.0
;
RUN;

%controlQuartiles(data=cohort_mock, var=lipocalin2_ngml, caseVar=caco, outVar=lipocalin2_q);

PROC Print data = cohort_mock;
RUN;
