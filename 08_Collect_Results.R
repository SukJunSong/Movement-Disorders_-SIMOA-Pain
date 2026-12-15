# Aggregate-only results collector. Run after figure scripts.
# Output is local and is ignored by Git. Missing CSVs are reported, never imputed.
required <- c("dplyr","tidyr","readr","openxlsx","tibble")
missing <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) install.packages(missing)
suppressPackageStartupMessages(invisible(lapply(required,library,character.only=TRUE)))
H <- "E:/Song/SIMOA"
P <- "E:/Song/PPMI_RNAseq_IR3_Analysis/PPMI_5Marker_3COHORTS_3ADJUSTMENTS"
paths <- c(Fig1=file.path(H,"Fig1_Conventional_Pain_Revision","Fig1_Pairwise_All.csv"),
 Fig3A=file.path(P,"Fig3A_Longitudinal_TimeVarying_UPDRS3","Longitudinal_BL_V02_within_group_contrasts.csv"),
 Fig3A_Interaction=file.path(P,"Fig3A_Longitudinal_TimeVarying_UPDRS3","Longitudinal_Visit_by_Group_interaction.csv"),
 Fig3A_SameSample=file.path(P,"Fig3A_Longitudinal_TimeVarying_UPDRS3","SameSample_Comparison.csv"),
 Fig3B_BASE=file.path(P,"Fig3B_V02_Boxplots_Revision","01_AGESEX","V02_AGESEX_TOTAL_PD_pairwise_stats.csv"),
 Fig3B_MOTOR=file.path(P,"Fig3B_V02_Boxplots_Revision","02_AGESEX_UPDRS3","V02_AGESEX_UPDRS3_TOTAL_PD_pairwise_stats.csv"),
 Fig2=file.path(H,"Fig2_Refined_Pain_Revision","Fig2_Pairwise_All.csv"),
 S1=file.path(H,"Supplementary_FigS1_HC_PD_UPDRS3","S1_All_Models.csv"))
for(tag in c("S2_Hallym_Conventional","S3_Hallym_Refined","S4_PPMI_V02")) {
 for(suffix in c("pair","omni","counts","same_sample_pair","same_sample_omni","same_sample_counts"))
  paths[paste(tag,suffix,sep="_")] <- file.path(P,"Supplementary_S2_S4_Revision",paste0(tag,"_",suffix,".csv"))
}
T <- file.path(P,"TableS3_Trend_Revision")
paths <- c(paths,TableS3_Trend=file.path(T,"TableS3_Trend_statistics.csv"),TableS3_q=file.path(T,"TableS3_q_values.csv"),BL_Overall=file.path(T,"PPMI_Baseline_V02Groups_Overall.csv"),BL_Pairwise=file.path(T,"PPMI_Baseline_V02Groups_Pairwise.csv"),TableS2_Biomarker=file.path(H,"Supplementary_FigS1_HC_PD_UPDRS3","TableS2_Biomarker_Combined.csv"))
status <- tibble(Source=names(paths),Path=unname(paths),Available=file.exists(paths))
print(status,n=Inf)
raw <- lapply(paths[file.exists(paths)],readr::read_csv,show_col_types=FALSE)
# Do not silently use S1 QC_CohortMismatch results in publication tables.
if(!is.null(raw$S1)) {
 qcpath <- file.path(H,"Supplementary_FigS1_HC_PD_UPDRS3","S1_Cohort_QC.csv")
 if(file.exists(qcpath)) {
  qc <- read_csv(qcpath,show_col_types=FALSE)
  if("Difference" %in% names(qc) && any(qc$Difference!=0)) {raw$S1 <- NULL; raw$TableS2_Biomarker <- NULL; warning("S1 cohort mismatch: excluded from final summary.")}
 }
}
rows <- list()
for(nm in names(raw)) {
 d <- raw[[nm]]
 if(nm %in% c("Fig1","Fig2","S1")) {
  if(nm=="S1") d$N <- d$N_HC+d$N_PD
  rows[[nm]] <- transmute(d,Figure=nm,Marker,Contrast=contrast,Model, N, Beta=estimate,Lower=lower.CL,Upper=upper.CL,P=p.value,Q)
 } else if(nm=="Fig3A") {
  rows[[nm]] <- transmute(d,Figure=nm,Marker,Contrast=V02_Group,Model=Adjustment,N=N_subjects,Beta=Estimate,Lower=CI_low,Upper=CI_high,P,Q=Q_BH_within_marker)
 } else if(nm %in% c("Fig3B_BASE","Fig3B_MOTOR")) {
  rows[[nm]] <- transmute(d,Figure="Fig3B",Marker,Contrast,Model=Adjustment,N,Beta,Lower=CI_low,Upper=CI_high,P,Q=Q_BH_5markers)
 } else if(grepl("^S[234]_.*_pair$",nm)) {
  rows[[nm]] <- transmute(d,Figure=nm,Marker,Contrast,Model,N,Beta,Lower,Upper,P,Q)
 }
}
long <- bind_rows(rows)
if(nrow(long)) {
 long <- long %>% mutate(Model=case_when(Model %in% c("AgeSex","BASE","Age + Sex")~"AgeSex",Model %in% c("AgeSexMotor","UPDRS3","Age + Sex + UPDRS III")~"AgeSexMotor",TRUE~Model))
 wide <- long %>% filter(Model %in% c("AgeSex","AgeSexMotor")) %>% pivot_wider(names_from=Model,values_from=c(N,Beta,Lower,Upper,P,Q))
} else wide <- tibble(Note="No figure CSVs available")
# Sheet names are deterministic and limited to Excel's 31-character maximum.
raw_names <- make.unique(substr(names(raw),1,27),sep="_")
names(raw) <- raw_names
out <- "results_local"; dir.create(out,showWarnings=FALSE)
write.xlsx(c(list(Status=status,All_q_values=wide,All_models=long),raw),file.path(out,"All_Figure_Statistics.xlsx"),overwrite=TRUE)
cat("\nOutput: ",file.path(out,"All_Figure_Statistics.xlsx"),"\n")
