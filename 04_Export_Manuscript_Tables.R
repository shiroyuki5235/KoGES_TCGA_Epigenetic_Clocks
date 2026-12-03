#Module 00. 경로와 환경 ----
KAGE_Code <- normalizePath(Sys.getenv("KAGE_CODE_DIR", unset=getwd()), winslash="/", mustWork=TRUE)
stopifnot(file.exists(file.path(KAGE_Code,"00_Preflight.R")))

#Module 00L. 이번 v1.0.0 실행 기록 ----
KAGE_LogDir <- file.path(KAGE_Code,"Execution_Records","New_Runs",paste0("04_Export_Manuscript_Tables_",format(Sys.time(),"%Y%m%d_%H%M%S")))
stopifnot(!dir.exists(KAGE_LogDir));dir.create(KAGE_LogDir,recursive=TRUE)
KAGE_LogConnection <- file(file.path(KAGE_LogDir,"Console.txt"),open="wt",encoding="UTF-8")
sink(KAGE_LogConnection,split=TRUE);sink(KAGE_LogConnection,type="message")
options(error=expression({
 cat("FAILED:",geterrmessage(),"\n");traceback(30)
 writeLines(geterrmessage(),file.path(KAGE_LogDir,"FAILED.txt"))
 sink(type="message");sink();close(KAGE_LogConnection)
}))
writeLines(capture.output(sessionInfo()),file.path(KAGE_LogDir,"Session_Start.txt"))
KAGE_Installed <- as.data.frame(installed.packages()[,c("Package","Version","Built")],stringsAsFactors=FALSE)
write.csv(KAGE_Installed,file.path(KAGE_LogDir,"Installed_Packages.csv"),row.names=FALSE)
cat("Script: 04_Export_Manuscript_Tables.R\nStarted:",as.character(Sys.time()),"\n")

stopifnot(dir.exists(KAGE_Code))
KAGE_DataRoot <- readLines(file.path(KAGE_Code,"LAST_ANALYSIS_PATH.txt"),warn=FALSE)
stopifnot(length(KAGE_DataRoot)==1L,dir.exists(KAGE_DataRoot))
KAGE_Output <- file.path(KAGE_Code,paste0("Tables_",format(Sys.time(),"%Y%m%d_%H%M%S")))
stopifnot(!dir.exists(KAGE_Output));dir.create(KAGE_Output)
KAGE_B <- file.path(KAGE_DataRoot,"B_Restored15")
TCGA_Counts <- read.delim(file.path(KAGE_B,"Sample_Counts.txt"))
TCGA_Adjusted <- read.delim(file.path(KAGE_B,"Adjusted_Results_All.txt"))
TCGA_Primary <- TCGA_Adjusted[TCGA_Adjusted$Analysis=="Primary_LinearAge",]
KAGE_Clocks <- c("Horvath","Hannum","Levine","skinHorvath")
stopifnot(nrow(TCGA_Primary)==60L,!anyDuplicated(TCGA_Primary[c("Cancer","Clock")]))
#Module 01. Table 1 대상자 수; Table 2 방향 ----
KAGE_Tables <- list(Table1_Sample_Counts=TCGA_Counts)
TCGA_Direction <- data.frame()
for(KAGE_Clock in KAGE_Clocks) {
 TCGA_D <- TCGA_Primary[TCGA_Primary$Clock==KAGE_Clock,]
 TCGA_Direction <- rbind(TCGA_Direction,data.frame(Clock=KAGE_Clock,Positive=sum(TCGA_D$Difference>0),Positive_FDR=sum(TCGA_D$Difference>0 & TCGA_D$FDR<.05),Negative=sum(TCGA_D$Difference<0),Negative_FDR=sum(TCGA_D$Difference<0 & TCGA_D$FDR<.05)))
}
KAGE_Tables$Table2_Direction_Summary <- TCGA_Direction
#Module 02. Table S1-S5: 원래 수치 정밀도를 유지 ----
KAGE_Tables$TableS1_Age_Sex_Distribution <- read.delim(file.path(KAGE_B,"Age_Sex_Distribution.txt"))
KAGE_Tables$TableS2_Adjusted_Results <- TCGA_Primary
KAGE_Tables$TableS3_Paired_Results <- read.delim(file.path(KAGE_B,"Paired_Results.txt"))
KAGE_Tables$TableS4a_SplineAge <- TCGA_Adjusted[TCGA_Adjusted$Analysis=="Sensitivity_SplineAge",]
KAGE_Tables$TableS4b_BRCA_Female <- TCGA_Adjusted[TCGA_Adjusted$Analysis=="Sensitivity_BRCA_Female",]
KAGE_ScoreDir <- readLines(file.path(KAGE_DataRoot,"SOURCE_SCORE_PATH.txt"),warn=FALSE)
stopifnot(length(KAGE_ScoreDir)==1L)
KAGE_RawDir <- readLines(file.path(KAGE_ScoreDir,"SOURCE_BASELINE_PATH.txt"),warn=FALSE)
stopifnot(length(KAGE_RawDir)==1L)
KAGE_Tables$TableS5_KoGES_Reference <- read.delim(file.path(KAGE_RawDir,"Reference_Memo","KoGES_Reference_8Models.txt"))
KAGE_Scaling <- read.csv(file.path(KAGE_ScoreDir,"Scaling_Validation.csv"))
stopifnot(nrow(KAGE_Scaling)==1L,is.finite(KAGE_Scaling$Center),is.finite(KAGE_Scaling$Common_SD),KAGE_Scaling$Common_SD>0)
KAGE_Tables$TableS5_Scaling_Constants <- data.frame(Center=KAGE_Scaling$Center,Common_SD=KAGE_Scaling$Common_SD,Definition="Female skinHorvath reference residual SD")
#Module 03. Table S6 시나리오; Table S7 확장 분석 ----
TCGA_Scenarios <- data.frame()
for(KAGE_Scenario in c("A_Legacy15_Corrected","B_Restored15","C_Expanded_Exploratory")) {
 TCGA_N <- read.delim(file.path(KAGE_DataRoot,KAGE_Scenario,"Sample_Counts.txt"))
 TCGA_R <- read.delim(file.path(KAGE_DataRoot,KAGE_Scenario,"Adjusted_Results_All.txt"))
 TCGA_R <- TCGA_R[TCGA_R$Analysis=="Primary_LinearAge",]
 KAGE_Mixed <- 0L;KAGE_Bidirectional <- 0L
 for(KAGE_Cancer in TCGA_N$Cancer) {
  TCGA_D <- TCGA_R[TCGA_R$Cancer==KAGE_Cancer,]
  KAGE_Mixed <- KAGE_Mixed+as.integer(any(TCGA_D$Difference>0)&any(TCGA_D$Difference<0))
  KAGE_Bidirectional <- KAGE_Bidirectional+as.integer(any(TCGA_D$Difference>0 & TCGA_D$FDR<.05)&any(TCGA_D$Difference<0 & TCGA_D$FDR<.05))
 }
 TCGA_Scenarios <- rbind(TCGA_Scenarios,data.frame(Scenario=KAGE_Scenario,Cancers=nrow(TCGA_N),Specimens=sum(TCGA_N$N_Tumor+TCGA_N$N_Normal),Patients=sum(TCGA_N$N_Patients),Pairs=sum(TCGA_N$N_Pairs),FDR_Significant=sum(TCGA_R$FDR<.05),Comparisons=nrow(TCGA_R),Mixed_Signs=KAGE_Mixed,Bidirectional_FDR=KAGE_Bidirectional))
 if(KAGE_Scenario=="C_Expanded_Exploratory") KAGE_Tables$TableS7_Expanded_Results <- TCGA_R
}
KAGE_Tables$TableS6_Scenario_Summary <- TCGA_Scenarios
#Module 04. 저장; 실제 값과 원고 기준값을 별도로 기록 ----
for(KAGE_Name in names(KAGE_Tables)) write.csv(KAGE_Tables[[KAGE_Name]],file.path(KAGE_Output,paste0(KAGE_Name,".csv")),row.names=FALSE,na="NA",fileEncoding="UTF-8")
KAGE_Observed <- c(sum(TCGA_Counts$N_Tumor+TCGA_Counts$N_Normal),sum(TCGA_Counts$N_Patients),sum(TCGA_Counts$N_Pairs),sum(TCGA_Primary$FDR<.05))
write.csv(data.frame(Metric=c("Specimens","Patients","Pairs","Primary_FDR"),Observed=KAGE_Observed,Manuscript=c(6188,5517,671,48),Match=KAGE_Observed==c(6188,5517,671,48)),file.path(KAGE_Output,"Manuscript_Count_Check.csv"),row.names=FALSE)
writeLines(KAGE_DataRoot,file.path(KAGE_Output,"SOURCE_ANALYSIS_PATH.txt"))
writeLines(KAGE_Output,file.path(KAGE_Code,"LAST_TABLES_PATH.txt"))
cat("표 저장:",KAGE_Output,"\n")

#Module 99. 정상 종료 기록 ----
writeLines(capture.output(sessionInfo()),file.path(KAGE_LogDir,"Session_End.txt"))
cat("Finished:",as.character(Sys.time()),"\n")
sink(type="message");sink();close(KAGE_LogConnection);options(error=NULL)
writeLines(as.character(Sys.time()),file.path(KAGE_LogDir,"SCRIPT_FINISHED.txt"))
