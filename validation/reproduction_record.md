# Reproduction record

## Statistical verification underlying this edition

The study used NHANES 2011–2012 and 2013–2014 public-use data. The common complete-case sample contained 1,483 participants for total-body fat percentage, 1,517 for trunk fat percentage, 1,481 for FMI and 1,488 for ALMI. The separate Daily MIMS and Peak-60 quantile model for FMI retained its original sample and standardization.

| Component | Verification |
|---|---|
| Raw input and sample construction | The 26 public XPT file hashes matched the registered release, including both regional DXA files. Reconstruction identified 19,151 examined participants and 2,636 adolescents. A batch comparison matched 12,434,001 minute records in 2011–2012 and 14,135,258 in 2013–2014. Participant IDs and the daily quality-control table agreed. |
| Exposure reconstruction | Rebuilding SHARE30 from 11,781 valid days gave 1,810 participants with all three summaries. The maximum absolute difference in individual SHARE30 values was below 1 × 10⁻¹⁶. |
| Common-sample model fits | The 160 survey-weighted models included 32 primary models. An independent implementation checked design matrices, weighted normal equations and stratified PSU covariance estimates. Refits based on the three regenerated model inputs agreed with the checkpoint refits to 1.03 × 10⁻¹³ across 3,536 coefficient rows and to 1.02 × 10⁻¹⁴ across 60 incremental test rows. The sample-flow tables were byte-identical. |
| Multiple imputation and cross-validation | The analysis refitted and pooled 640 models using 40 prior draws per outcome domain. It repeated fivefold cross-validation 50 times, checked 1,600 out-of-fold metrics and independently refitted the 160 training models from the first repetition. Table 1 included 168 descriptive values checked by an independent survey-linearization calculation. |
| Conventional metrics and body composition | The benchmark recalculated Daily MIMS and Peak-60 and refitted the conventional and fPC comparison models. FMI, ALMI, regional fat, sensitivity and compatible imputation analyses were rerun, including nonlinear adjustment for total fat. |
| Historical candidates | Candidate features were rebuilt from minute data and the 42 candidate measures were refitted before the P0/P1/P2 follow-up. The 168 rows of Table S13a agreed exactly. The maximum absolute numerical difference across the 68 Table S13b rows was 1.03 × 10⁻¹³. |
| Checkpoint use | The historical fPCA, GMM stability resampling, activity-shape and FMI quantile branches used existing results during the statistical reproduction. The latter included the 999-replicate primary analysis and the correctly scaled 399-replicate imputation sensitivity analysis. The raw-input workflow includes the code to compute these branches. |
| Aggregate reconstruction | A segmented model-output replay covered 79 approved files, including 21 newly exported model summaries, four newly generated Table 1 inputs and two historical candidate exports. All 71 CSVs agreed in labels and missingness. The maximum absolute difference across 88,487 numerical cells was 1.03 × 10⁻¹³. Across 966 registered results and 13,524 fields, the largest numerical difference was 4.16 × 10⁻¹⁷. |

The JSON records in this directory document the checks performed in the study environment. References to original model or program files in historical execution records identify the version that was tested. The historical code identity files describe earlier builds. Use the top-level `MANIFEST.json` to verify the GitHub release.

## GitHub release v1.0.0

The aggregate workflow recalculates multiplicity adjustments and generates all twelve main and supplementary vector plots, the supplementary methods and figures PDF, and the workbook. The main tables are exported separately as CSV files, with notes and main figure legends in Markdown. Table 1 is reconstructed from the survey summaries and checked against the R export. Table 2 uses the 12 adjusted primary model coefficients and pointwise intervals. This route uses no participant records. It does not refit the models from XPT files.


## Earlier verification (2026-12-02)

The earlier build preserved all 71 aggregate CSV files byte for byte from the preceding English release. It recalculated 966 result records in 135 registered families and verified 13,524 identity and numerical fields. Twenty-seven original Python tests and two portable interface tests passed. The raw-input and checkpoint routes included 76 core commands and 19 analysis stages. This verification checked their interfaces without refitting participant-level models. See `bmc_edition_verification.json` for the scope of the earlier checks.
