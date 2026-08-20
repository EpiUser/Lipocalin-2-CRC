/* Adapted from "Data preparation macros.sas" (EpiUser/Lipocalin-2-CRC).
   The RemoveAdditionalControls macro is copied verbatim from that file --
   it's part of the case-control matching cleanup pipeline
   "1a_Data preparation.sas" runs (matched 1:1 or 1:2 case-control sets
   occasionally have an extra control; this macro drops the third member
   of any 3-person caseset). The source study calls it against a
   proprietary EPIC cohort extract, so this bundle substitutes a small
   inline mock matched cohort (a match_caseset id, a control-index
   variable) with the same shape and calls the macro the same way. */

*------------------------------------------------
MACRO: Remove additional controls
(Run more than once, if more than 3 controls)
------------------------------------------------;
%macro RemoveAdditionalControls(Data=, MatchVar=, CntlNumVar=);
  PROC Freq data = &Data noprint;
    table &MatchVar / out = Casesets_3 (where = (count = 3));
  RUN;
  PROC Sql noprint;
    select &MatchVar
      into :Casesets_3_list separated by ' '
      from Casesets_3
  quit;
  RUN;
  %put Casesets with additional controls: &Casesets_3_list;

  %do i = 1 %to %sysfunc(countw(&Casesets_3_list));
    DATA &Data;
      set &Data;
      if &MatchVar eq %scan(&Casesets_3_list, &i) then do;
        if &CntlNumVar = 2 then delete;
      end;
    RUN;
  %end;
%mend;

/* Mock matched cohort: 10 rows in 4 casesets, standing in for the EPIC
   extract's case-control matching structure. Casesets 2 and 3 have 3
   members (1 case + 2 controls) -- an extra control the macro should
   trim down to the standard 1:1 match; casesets 1 and 4 already have
   only 2 members and should pass through untouched. */
DATA cohort_mock;
  input match_caseset ctrl_num subject_id;
  datalines;
1 0 101
1 1 102
2 0 103
2 1 104
2 2 105
3 0 106
3 1 107
3 2 108
4 0 109
4 1 110
;
RUN;

%RemoveAdditionalControls(Data=cohort_mock, MatchVar=match_caseset, CntlNumVar=ctrl_num);

PROC Print data = cohort_mock;
RUN;
