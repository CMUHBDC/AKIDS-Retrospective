/*****************************************************************/
/* jenner-check bundle: adapted from                             */
/* "AKIDS Retrospective study_Association analysis (MI).sas"     */
/* Original %Cox macro (Model 3: PROC PHREG + PROC MIANALYZE     */
/* across multiply-imputed datasets) reproduced unmodified below.*/
/* The only change: lib.Population_79838_MI_model3 (the source   */
/* repo's real, external, un-shipped patient cohort) is replaced */
/* by a small block of fully synthetic, fabricated patient rows  */
/* with the same column shape, so the macro logic runs standalone*/
/* on invented values only -- no real patient data is present in */
/* this bundle or anywhere in the source repo.                   */
/*****************************************************************/

/* Synthetic multiply-imputed cohort (3 imputations x 40 fabricated
   patients) with the same columns the original macro reads:
   _imp pid AKI_type_merge gender MI_Smoking dm_define htn_define
   Chf Cvd Dementia Renal NSAID_b90d Contrast_b90d ACEI_ARBs_drug_b90d
   Antimicrobial_b90d Diuretics_b90d age MI_BMI MI_Hb_b1y min_SCr
   Lossfollow_CKO_FT CKO_a1y */
data work.Population_79838_MI_model3;
  length _imp pid AKI_type_merge gender MI_Smoking dm_define htn_define
         Chf Cvd Dementia Renal NSAID_b90d Contrast_b90d ACEI_ARBs_drug_b90d
         Antimicrobial_b90d Diuretics_b90d CKO_a1y 8;
  input _imp pid AKI_type_merge gender MI_Smoking dm_define htn_define
        Chf Cvd Dementia Renal NSAID_b90d Contrast_b90d ACEI_ARBs_drug_b90d
        Antimicrobial_b90d Diuretics_b90d age MI_BMI MI_Hb_b1y min_SCr
        Lossfollow_CKO_FT CKO_a1y;
  datalines;
1 1 1 0 1 0 0 0 0 0 1 0 0 0 0 0 62.7 18.5 10.2 2.45 13.53 0
1 2 2 1 0 0 1 1 1 0 0 1 0 0 1 0 56.2 23.8 10.6 0.63 8.26 0
1 3 2 0 1 1 0 0 0 0 1 0 0 0 1 1 60.4 32.2 10.0 1.57 11.72 1
1 4 1 0 0 0 1 1 1 0 1 0 0 0 1 1 52.0 21.6 14.7 3.13 8.24 1
1 5 2 1 1 0 1 0 0 1 1 1 1 0 0 1 44.1 18.8 9.7 2.38 13.73 1
1 6 1 1 1 1 1 0 0 1 1 0 1 1 0 1 40.1 30.3 13.3 3.42 18.53 1
1 7 1 1 0 0 1 0 0 1 1 0 0 1 1 0 42.6 32.9 14.7 0.76 12.18 0
1 8 1 0 1 0 1 1 0 0 1 1 1 1 1 0 51.2 19.1 9.1 2.16 14.53 0
1 9 1 0 0 0 0 1 0 0 1 1 0 0 1 0 75.3 31.7 10.1 0.79 10.91 0
1 10 2 1 0 0 0 1 1 0 0 0 0 1 0 1 48.3 25.9 14.2 0.73 13.99 1
1 11 1 0 0 0 0 0 1 1 1 0 1 0 0 1 40.1 24.6 14.6 2.86 7.56 1
1 12 2 0 0 1 0 0 0 1 0 0 1 0 0 0 78.3 19.2 9.4 3.09 7.35 1
1 13 1 0 0 1 1 1 0 1 0 1 1 0 1 1 54.2 30.8 9.4 1.87 23.96 0
1 14 1 0 1 0 1 0 0 1 1 0 1 1 0 1 81.9 19.8 14.3 1.29 21.46 1
1 15 1 1 1 0 1 0 1 1 1 0 0 1 1 0 40.2 31.1 12.8 1.29 18.05 1
1 16 2 0 0 0 0 0 1 0 1 0 0 1 1 0 80.5 21.6 10.5 0.81 13.53 1
1 17 1 0 0 0 1 0 0 1 1 0 1 0 0 1 79.2 32.6 10.3 2.95 11.59 0
1 18 1 0 0 0 1 1 1 0 1 1 1 1 0 0 79.5 22.4 12.5 3.45 1.88 1
1 19 2 1 1 1 0 1 0 1 0 1 0 0 1 1 43.1 29.3 11.0 1.44 14.65 1
1 20 2 1 1 1 1 1 0 0 1 1 0 1 1 0 53.7 21.6 13.7 2.32 6.01 1
1 21 2 0 1 0 0 1 1 0 0 1 0 0 0 0 42.1 34.7 12.7 2.81 8.2 1
1 22 1 1 1 1 0 0 0 0 1 0 0 1 0 0 81.3 20.1 9.8 1.89 13.22 1
1 23 2 1 1 1 0 1 1 1 0 1 1 0 1 1 43.5 22.9 10.6 1.46 9.59 0
1 24 1 0 1 0 0 0 1 1 1 1 1 0 0 1 57.5 31.1 14.7 0.56 21.26 1
1 25 2 1 0 1 1 1 1 0 1 0 1 1 1 0 57.5 29.4 13.8 2.67 14.52 0
1 26 1 1 0 0 1 0 1 0 0 1 1 1 0 1 54.7 30.9 11.3 2.76 20.13 0
1 27 1 1 0 0 1 0 0 0 0 0 0 0 0 0 45.7 29.4 12.4 1.15 17.09 0
1 28 1 0 0 1 0 0 1 1 1 0 0 0 0 1 78.3 28.2 9.7 3.45 19.0 0
1 29 2 1 0 1 0 1 1 0 1 1 1 0 1 0 73.0 34.4 10.6 2.92 9.56 1
1 30 2 1 1 1 0 0 1 1 0 1 1 1 0 1 78.3 21.1 10.3 2.89 6.31 1
1 31 2 0 0 0 0 1 1 0 1 1 1 0 0 1 50.0 29.8 10.8 2.24 8.49 1
1 32 2 1 1 1 1 1 1 1 0 0 0 1 0 0 48.6 30.6 10.7 2.27 13.2 1
1 33 2 0 0 1 0 1 0 1 0 0 1 0 0 1 71.4 20.1 14.2 1.97 15.05 1
1 34 2 1 1 1 1 0 0 1 1 0 0 1 1 0 66.0 29.7 9.9 2.93 16.31 0
1 35 1 0 1 0 1 1 1 1 1 1 0 0 0 0 51.9 19.4 10.4 2.16 4.6 0
1 36 2 1 1 0 0 1 1 1 0 0 1 0 1 0 64.5 29.0 14.5 2.98 1.89 0
1 37 2 1 1 0 1 1 1 1 1 1 0 0 1 1 67.2 18.4 10.4 2.52 14.85 1
1 38 1 1 0 0 1 1 1 0 1 1 0 1 1 1 55.0 29.4 14.1 1.49 16.95 0
1 39 2 0 1 0 1 1 1 0 1 0 1 1 0 0 63.3 28.6 12.0 1.83 1.56 1
1 40 1 1 1 1 0 0 0 0 1 0 1 0 0 0 60.8 20.0 14.0 2.0 17.48 1
2 1 2 1 1 1 0 1 0 1 0 0 0 1 1 1 82.0 26.6 13.9 1.35 5.62 1
2 2 2 0 1 1 1 1 1 1 1 0 0 1 0 1 42.0 30.7 13.2 2.93 7.06 1
2 3 1 1 0 0 1 0 1 0 1 0 0 1 0 0 61.1 34.5 11.0 2.58 15.95 0
2 4 2 1 1 0 0 0 1 0 0 1 0 0 1 0 71.2 33.4 9.3 2.89 5.53 1
2 5 2 0 0 1 0 0 0 0 1 0 1 0 0 1 68.7 25.8 13.0 3.2 8.36 1
2 6 1 0 1 1 1 1 1 1 1 0 1 1 0 0 57.2 24.1 10.8 2.6 1.5 1
2 7 2 1 0 0 1 1 0 1 0 0 1 0 0 0 53.9 25.5 12.5 2.7 2.2 1
2 8 2 1 0 0 0 1 1 0 1 1 1 1 0 1 83.3 20.4 14.8 3.08 12.61 1
2 9 2 0 1 0 1 0 1 1 1 1 1 0 0 1 41.1 33.0 12.4 3.25 4.35 0
2 10 2 1 1 0 0 0 0 1 1 0 0 0 0 1 60.4 29.4 13.5 3.34 7.6 1
2 11 1 1 0 1 1 1 0 1 0 1 1 0 1 0 84.1 24.2 14.4 2.43 2.39 0
2 12 1 0 1 0 0 0 0 1 0 0 0 0 0 0 76.6 22.0 13.6 2.87 14.71 0
2 13 1 0 1 0 0 0 0 0 1 0 1 0 0 1 42.4 30.6 12.2 2.74 11.95 0
2 14 1 1 0 0 1 1 0 0 1 1 1 0 1 1 43.3 19.4 12.6 0.7 7.33 1
2 15 2 1 1 1 1 0 0 0 1 1 0 1 1 1 57.9 30.4 10.9 1.44 4.9 0
2 16 2 0 0 0 0 1 0 1 0 0 1 0 1 1 79.3 34.0 11.5 3.25 1.56 1
2 17 2 1 0 0 0 1 0 0 1 1 0 1 0 1 78.0 34.6 13.9 2.34 11.27 0
2 18 2 0 0 1 1 1 1 0 0 0 1 0 0 0 44.1 27.0 11.3 1.86 3.3 1
2 19 2 0 0 0 0 0 0 1 1 1 1 1 1 1 49.7 26.7 11.1 0.83 11.86 1
2 20 2 1 0 0 1 0 0 0 1 0 0 1 1 1 45.4 26.5 11.6 0.89 9.46 0
2 21 2 0 1 0 1 0 1 0 1 1 1 1 1 0 58.2 34.4 10.0 3.34 8.27 1
2 22 2 0 1 0 0 1 1 0 1 1 1 0 1 0 43.4 28.8 12.2 1.08 13.47 1
2 23 1 0 0 0 1 0 0 0 0 0 1 1 1 1 78.9 28.7 9.9 0.7 11.17 0
2 24 2 0 1 0 1 1 1 0 0 1 1 0 0 1 60.8 27.4 13.8 3.19 8.1 1
2 25 1 1 1 0 0 1 0 1 0 0 0 0 1 1 63.6 28.4 11.2 3.25 9.91 0
2 26 1 1 0 1 0 1 1 1 0 1 0 0 1 1 83.5 29.9 11.4 2.29 22.57 0
2 27 2 1 0 0 1 1 0 1 1 0 0 1 1 0 50.2 20.3 9.5 3.03 2.38 1
2 28 1 1 0 1 0 0 0 0 1 0 1 1 0 1 67.5 30.8 13.7 1.2 6.5 0
2 29 1 1 1 1 1 1 1 0 0 0 1 0 1 1 65.0 19.7 14.1 3.05 7.56 0
2 30 2 1 0 1 0 0 1 1 0 1 0 1 1 0 57.4 19.4 10.3 1.46 2.34 1
2 31 2 0 0 0 1 1 0 1 1 0 0 0 1 0 77.6 27.3 13.4 2.08 2.54 1
2 32 1 1 0 0 0 1 1 0 0 1 0 0 0 1 59.3 28.5 10.4 1.75 16.28 0
2 33 2 0 0 1 1 0 1 1 1 0 1 0 1 0 73.0 28.7 13.6 2.71 6.18 0
2 34 2 1 0 1 1 0 0 0 1 0 1 0 0 0 79.9 23.4 10.9 1.69 14.11 1
2 35 2 0 0 1 1 0 1 1 0 1 1 1 1 1 55.3 21.2 13.2 1.6 13.81 1
2 36 1 1 0 1 0 1 1 0 0 1 1 1 1 1 47.5 25.5 11.7 2.68 21.97 1
2 37 2 1 0 0 1 1 0 0 0 1 0 0 0 0 75.0 24.2 11.3 2.2 10.66 1
2 38 2 1 1 1 0 0 1 1 1 1 0 0 0 0 62.5 24.6 12.4 1.29 4.99 1
2 39 1 1 1 0 0 0 0 1 0 1 0 1 1 0 64.7 22.9 10.8 0.97 17.32 1
2 40 1 1 0 0 0 0 0 1 0 1 1 1 0 0 43.0 24.8 13.3 1.94 10.45 0
3 1 1 0 1 0 1 1 1 0 0 0 1 0 0 0 53.7 20.8 14.6 1.18 22.79 1
3 2 2 0 1 0 1 0 1 0 0 0 0 1 0 0 43.7 34.1 13.6 1.29 4.18 1
3 3 2 0 1 1 1 1 0 1 1 1 0 0 0 1 58.7 25.9 11.0 0.93 14.87 1
3 4 2 1 0 1 0 1 0 1 0 1 1 0 0 0 42.3 34.1 14.2 1.75 16.53 0
3 5 2 1 0 0 1 1 1 1 1 0 0 1 1 0 49.7 24.0 9.3 1.98 15.21 1
3 6 2 1 0 0 1 0 1 1 1 1 0 1 0 0 56.3 22.9 11.3 1.85 9.75 1
3 7 1 0 0 1 1 1 1 0 0 1 0 0 0 0 72.1 31.7 12.1 0.95 21.54 0
3 8 2 1 0 1 1 1 1 1 1 0 1 1 0 1 66.3 31.5 13.4 2.56 1.15 1
3 9 2 0 0 1 0 1 0 0 0 0 0 0 1 1 58.8 25.0 10.2 2.01 10.76 1
3 10 1 0 0 1 1 1 1 0 1 1 1 1 1 0 83.1 22.7 10.8 3.32 23.59 0
3 11 1 1 1 1 1 1 1 0 1 1 1 0 1 0 52.9 30.1 11.1 1.83 6.9 0
3 12 1 0 1 1 0 0 0 0 0 0 0 0 0 1 54.9 26.0 13.1 0.91 23.18 0
3 13 2 1 1 0 1 1 1 0 0 0 0 0 1 0 82.0 18.6 14.0 2.86 3.78 1
3 14 2 0 0 1 0 1 1 1 1 0 1 1 0 0 54.9 30.4 12.9 2.66 0.95 1
3 15 2 0 0 1 1 1 0 1 0 0 0 1 1 0 40.3 24.5 11.7 1.3 6.13 1
3 16 1 1 1 0 0 0 1 1 0 1 1 0 1 1 67.7 21.7 9.8 0.96 18.2 1
3 17 2 1 1 0 0 0 1 1 0 0 0 0 0 0 54.8 26.8 9.7 1.12 10.29 0
3 18 2 0 1 0 1 1 0 1 1 0 1 1 0 0 66.0 18.8 11.1 0.69 17.05 0
3 19 2 0 1 1 0 0 1 1 1 1 1 1 0 0 69.4 23.9 10.1 2.11 9.4 1
3 20 1 0 0 1 1 1 1 0 0 1 1 0 1 0 82.2 30.3 9.7 2.93 10.64 0
3 21 1 0 0 0 0 1 0 0 0 1 1 0 0 0 46.3 34.9 10.4 3.25 14.25 1
3 22 2 0 1 0 0 1 1 1 0 0 1 1 0 1 82.4 29.4 13.7 1.46 7.55 0
3 23 2 1 0 1 0 0 1 0 1 0 1 1 0 1 50.9 21.5 12.9 3.27 14.63 0
3 24 1 0 1 1 0 0 0 0 1 0 1 1 0 0 82.2 34.4 9.7 3.5 12.02 0
3 25 1 1 0 1 1 1 1 1 1 1 1 1 1 0 76.1 30.3 13.6 1.46 5.67 0
3 26 2 0 0 0 0 1 1 1 0 0 1 0 1 0 62.5 29.1 13.1 1.27 14.21 1
3 27 2 1 0 1 0 0 1 0 0 0 0 0 0 1 46.2 28.7 9.4 0.95 4.31 1
3 28 2 0 1 1 0 0 1 0 0 1 1 0 1 0 44.8 19.6 9.9 1.08 9.36 1
3 29 2 1 0 1 1 1 0 0 1 0 0 0 1 1 57.0 26.1 12.8 2.61 2.07 1
3 30 2 0 0 0 0 1 1 0 0 1 0 0 1 0 83.3 28.0 13.5 2.64 7.26 0
3 31 2 0 0 1 1 1 0 0 1 0 0 1 0 0 55.3 31.1 14.7 1.69 13.42 0
3 32 2 1 1 0 1 1 1 0 1 0 1 0 0 0 52.1 24.5 13.7 0.96 7.12 1
3 33 1 0 0 1 1 1 1 0 0 0 0 1 1 1 44.6 19.5 12.3 2.29 19.04 0
3 34 1 1 1 1 0 0 0 1 0 0 1 1 1 1 46.6 20.8 10.7 1.4 19.0 0
3 35 2 0 1 0 1 0 0 1 0 1 1 1 1 1 55.1 31.9 14.2 3.42 2.95 1
3 36 1 1 1 0 1 1 1 1 0 1 1 1 1 1 45.1 27.6 12.6 2.14 16.68 1
3 37 1 1 0 1 1 0 1 1 0 1 0 1 0 1 75.5 19.3 14.9 1.94 10.22 1
3 38 2 0 1 0 0 0 1 0 0 1 1 1 0 0 44.4 21.8 13.5 2.17 12.01 0
3 39 2 1 1 1 0 1 0 1 0 1 1 0 0 0 55.7 23.8 13.7 2.06 6.44 0
3 40 2 1 1 0 1 0 0 0 1 0 0 0 0 0 54.9 25.2 11.8 2.89 11.06 0
;
run;

/* Alias to match the macro's LIBNAME.dataset reference exactly:
   the original script reads lib.Population_79838_MI_model3.        */
data lib.Population_79838_MI_model3;
  set work.Population_79838_MI_model3;
run;

/**** 1. Cause-specific hazards model (Model 3) ****/
/* Reproduced unmodified from the source repo's %Cox macro, Model 3
   branch only (PROC PHREG by imputation, PROC SORT, PROC MIANALYZE
   pooling the 3 imputations' parameter estimates, then the two
   derived-HR data steps). */
%macro Cox(AKIgroup, Day, Event, Output);
proc phreg data=lib.Population_79838_MI_model3;
by _imp;
class &AKIgroup. (ref='1') gender(ref='0') MI_Smoking(ref='0') dm_define(ref='0') htn_define(ref='0') Chf(ref='0') Cvd(ref='0')
        Dementia(ref='0')  Renal(ref='0') NSAID_b90d(ref='0') Contrast_b90d(ref='0') ACEI_ARBs_drug_b90d(ref='0')
		Antimicrobial_b90d(ref='0') Diuretics_b90d(ref='0') ;
model &day.*&event.(0)=&AKIgroup. age gender MI_BMI MI_Smoking dm_define htn_define Chf Cvd Dementia Renal
										NSAID_b90d Contrast_b90d ACEI_ARBs_drug_b90d Antimicrobial_b90d Diuretics_b90d
										 MI_Hb_b1y min_SCr /  risklimits;
ods output ParameterEstimates=Model3;
run;

proc sort data=Model3;by parameter ClassVal0 _imp;run;
proc mianalyze data=Model3;
	by parameter ClassVal0;
	modeleffects estimate;
	stderr stderr;
	ods output ParameterEstimates = Model3a;
run;

data Cox_Model3_&output.;  set Model3a;
	Log_HR_comb=Estimate;
	HazardRatio=exp(Estimate);
	HRLowerCL=exp(LCLMean);
	HRUpperCL=exp(UCLMean);
	keep Parameter ClassVal0 Log_HR_comb HazardRatio HRLowerCL HRUpperCL Probt;
	rename Probt=HR_pval_comb;
run;

data Cox_Model3_&output._HR; set Cox_Model3_&output.;
HR=left(trim(round(HazardRatio,0.1))||" ("||trim(left(round(HRLowerCL,0.1)))||"-"||trim(left(round(HRUpperCL,0.1)))||")");
run;

proc print data=Cox_Model3_&output._HR noobs; run;

%mend;
/*AKI_type_merge(two groups): Non-AKDOPT and AKDOPT*/
%Cox(AKI_type_merge, Lossfollow_CKO_FT, CKO_a1y, CKO_a1y_merge);
