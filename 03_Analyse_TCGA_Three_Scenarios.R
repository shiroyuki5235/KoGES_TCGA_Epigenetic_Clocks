#Module 00. 수정 점수와 환경 로딩 ----
KAGE_Code <- normalizePath(Sys.getenv("KAGE_CODE_DIR", unset=getwd()), winslash="/", mustWork=TRUE)
stopifnot(file.exists(file.path(KAGE_Code,"00_Preflight.R")))

#Module 00L. 이번 v1.0.0 실행 기록 ----
KAGE_LogDir <- file.path(KAGE_Code,"Execution_Records","New_Runs",paste0("03_Analyse_TCGA_Three_Scenarios_",format(Sys.time(),"%Y%m%d_%H%M%S")))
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
cat("Script: 03_Analyse_TCGA_Three_Scenarios.R\nStarted:",as.character(Sys.time()),"\n")

# 01번 VALIDATED 연결 또는 02번 완료 후 사용합니다.
KAGE_Run <- readLines(file.path(KAGE_Code,"LAST_CORRECTED_PATH.txt"),warn=FALSE)
stopifnot(length(KAGE_Run)==1L,file.exists(file.path(KAGE_Run,"CLOCKS_COMPLETED.txt")))
KAGE_All <- read.delim(file.path(KAGE_Run,"Corrected_Clock_Individual.txt"))
KAGE_Raw <- readLines(file.path(KAGE_Code,"LAST_RAW_BASELINE.txt"),warn=FALSE)
stopifnot(length(KAGE_Raw)==1L,file.exists(file.path(KAGE_Raw,"RUN_REACHED_END.txt")))
KAGE_Old <- read.delim(file.path(KAGE_Raw,"Output_A01_AGE/Output_20260917/Review_Clock_Individual.txt"))
KAGE_SourceBaseline <- readLines(file.path(KAGE_Run,"SOURCE_BASELINE_PATH.txt"),warn=FALSE)
stopifnot(length(KAGE_SourceBaseline)==1L,identical(normalizePath(KAGE_SourceBaseline,winslash="/"),normalizePath(KAGE_Raw,winslash="/")))
KAGE_Packages <- c("lme4","lmerTest","clubSandwich")
stopifnot(all(vapply(KAGE_Packages,requireNamespace,logical(1),quietly=TRUE)))
TCGA_Clocks <- c("Horvath","Hannum","Levine","skinHorvath")
KAGE_Original15 <- c("BLCA","BRCA","CHOL","COAD","ESCA","HNSC","KIRC","KIRP","LIHC","LUAD","LUSC","PAAD","PRAD","THCA","UCEC")
KAGE_All$Record <- paste(KAGE_All$CancerType,KAGE_All$ID,KAGE_All$Tissue,sep=":")
KAGE_Old$Record <- paste(KAGE_Old$CancerType,KAGE_Old$ID,KAGE_Old$Tissue,sep=":")
stopifnot(!anyDuplicated(KAGE_All[c("Record","Clock_Type")]),all(table(KAGE_All$Record)==4L))
KAGE_Valid <- tapply(is.finite(KAGE_All$DNAmAge)&is.finite(KAGE_All$Actual_AGE),KAGE_All$Record,all)
KAGE_Common <- KAGE_All[KAGE_All$Record %in% names(KAGE_Valid)[KAGE_Valid] & KAGE_All$Clock_Type=="Horvath",]
KAGE_Eligibility <- table(KAGE_Common$CancerType,factor(KAGE_Common$Tissue,levels=c("Normal","Tumor")))
KAGE_Expanded <- rownames(KAGE_Eligibility)[KAGE_Eligibility[,"Normal"]>=3 & KAGE_Eligibility[,"Tumor"]>=3]

KAGE_AnalysisRoot <- file.path(KAGE_Code,paste0("Analysis_",format(Sys.time(),"%Y%m%d_%H%M%S")))
stopifnot(!dir.exists(KAGE_AnalysisRoot));dir.create(KAGE_AnalysisRoot)
writeLines(KAGE_Run,file.path(KAGE_AnalysisRoot,"SOURCE_SCORE_PATH.txt"))
writeLines(KAGE_AnalysisRoot,file.path(KAGE_Code,"LAST_ATTEMPT_ANALYSIS_PATH.txt"))

#Module 01. 대상 변경을 구분한 3개 분석 ----
# A: 기존 score의 표본 구성 / B: 15개 암종의 누락 정상 층 복구 / C: 적격 암종 확장(탐색적)
for(KAGE_Scenario in c("A_Legacy15_Corrected","B_Restored15","C_Expanded_Exploratory")) {
 KAGE_Output <- file.path(KAGE_AnalysisRoot,KAGE_Scenario);dir.create(KAGE_Output)
 TCGA_Clock <- KAGE_All
 TCGA_Cancers <- if(KAGE_Scenario=="C_Expanded_Exploratory") KAGE_Expanded else KAGE_Original15
 if(KAGE_Scenario=="A_Legacy15_Corrected") TCGA_Clock <- TCGA_Clock[TCGA_Clock$Record %in% KAGE_Old$Record,]
 if(!all(TCGA_Cancers %in% KAGE_Expanded)) stop("기존 15개 암종 중 표본 부족 암종이 있습니다. Eligibility_Common4.csv 확인")
stopifnot(all(c("ID","CancerType","Tissue","Gender","Actual_AGE","Clock_Type","DNAmAge","EAD") %in% names(TCGA_Clock)))
TCGA_Clock <- TCGA_Clock[TCGA_Clock$CancerType %in% TCGA_Cancers & TCGA_Clock$Clock_Type %in% TCGA_Clocks,]
stopifnot(!anyNA(TCGA_Clock[c("ID","CancerType","Tissue","Gender","Clock_Type")]))
stopifnot(all(TCGA_Clock$Tissue %in% c("Normal","Tumor")),all(TCGA_Clock$Gender %in% c("Female","Male")))
stopifnot(!anyDuplicated(TCGA_Clock[c("ID","CancerType","Tissue","Clock_Type")]))
TCGA_Clock$Patient <- paste(TCGA_Clock$CancerType,TCGA_Clock$ID,sep=":")
TCGA_Clock$Record <- paste(TCGA_Clock$Patient,TCGA_Clock$Tissue,sep=":")
TCGA_ID_Check <- data.frame()
for(TCGA_ID in unique(TCGA_Clock$Patient)) {
 TCGA_Sub <- TCGA_Clock[TCGA_Clock$Patient==TCGA_ID,]
 TCGA_ID_Check <- rbind(TCGA_ID_Check,data.frame(Patient=TCGA_ID,N_Age=length(unique(na.omit(TCGA_Sub$Actual_AGE))),N_Sex=length(unique(TCGA_Sub$Gender))))
}
stopifnot(all(TCGA_ID_Check$N_Age<=1L),all(TCGA_ID_Check$N_Sex==1L))
# 4개 clock에 공통으로 유효한 표본만 사용하여 clock별 대상 차이를 방지합니다.
TCGA_Valid <- tapply(is.finite(TCGA_Clock$DNAmAge) & is.finite(TCGA_Clock$Actual_AGE),TCGA_Clock$Record,all)
TCGA_Four <- tapply(TCGA_Clock$Clock_Type,TCGA_Clock$Record,function(x) identical(sort(x),sort(TCGA_Clocks)))
stopifnot(all(TCGA_Four))
TCGA_Kept <- names(TCGA_Valid)[TCGA_Valid]
TCGA_GroupCounts <- table(TCGA_Clock$CancerType[TCGA_Clock$Record %in% TCGA_Kept & TCGA_Clock$Clock_Type=="Horvath"],factor(TCGA_Clock$Tissue[TCGA_Clock$Record %in% TCGA_Kept & TCGA_Clock$Clock_Type=="Horvath"],levels=c("Normal","Tumor")))
stopifnot(all(TCGA_GroupCounts>=3L))
TCGA_Record_N <- length(TCGA_Valid); TCGA_Kept <- names(TCGA_Valid)[TCGA_Valid]
TCGA_Analysis <- TCGA_Clock[TCGA_Clock$Record %in% TCGA_Kept,]
write.table(data.frame(Input_Records=TCGA_Record_N,Common_Complete_Records=length(TCGA_Kept),Excluded=TCGA_Record_N-length(TCGA_Kept)),file.path(KAGE_Output,"Analysis_Population.txt"),sep="\t",row.names=FALSE,quote=FALSE)

#Module 02. 성별·나이 분포와 paired 수 ----
TCGA_Counts <- data.frame(); TCGA_AgeSex <- data.frame()
for(TCGA_Cancer in TCGA_Cancers) {
 TCGA_D <- TCGA_Analysis[TCGA_Analysis$CancerType==TCGA_Cancer & TCGA_Analysis$Clock_Type=="Horvath",]
 TCGA_Pairs <- intersect(TCGA_D$Patient[TCGA_D$Tissue=="Tumor"],TCGA_D$Patient[TCGA_D$Tissue=="Normal"])
 TCGA_Counts <- rbind(TCGA_Counts,data.frame(Cancer=TCGA_Cancer,N_Tumor=sum(TCGA_D$Tissue=="Tumor"),N_Normal=sum(TCGA_D$Tissue=="Normal"),N_Patients=length(unique(TCGA_D$Patient)),N_Pairs=length(TCGA_Pairs)))
 for(TCGA_Tissue in c("Normal","Tumor")) {
  TCGA_Sub <- TCGA_D[TCGA_D$Tissue==TCGA_Tissue,]
  TCGA_AgeSex <- rbind(TCGA_AgeSex,data.frame(Cancer=TCGA_Cancer,Tissue=TCGA_Tissue,N=nrow(TCGA_Sub),Female=sum(TCGA_Sub$Gender=="Female"),Male=sum(TCGA_Sub$Gender=="Male"),Age_Mean=mean(TCGA_Sub$Actual_AGE),Age_SD=sd(TCGA_Sub$Actual_AGE),Age_Min=min(TCGA_Sub$Actual_AGE),Age_Max=max(TCGA_Sub$Actual_AGE)))
 }
}
write.table(TCGA_Counts,file.path(KAGE_Output,"Sample_Counts.txt"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(TCGA_AgeSex,file.path(KAGE_Output,"Age_Sex_Distribution.txt"),sep="\t",quote=FALSE,row.names=FALSE)

#Module 03. 주 분석: 환자 random intercept / Satterthwaite CI ----
# Outcome=원래 clock DNAmAge; contrast=Tumor - Normal; 개별 비교의 95% CI.
# 원래 EAD와 다른 질문입니다. KoGES 참조나 EAD는 모형에 넣지 않습니다.
TCGA_Model_Results <- data.frame(); TCGA_Model_Status <- data.frame(); TCGA_Models <- list()
for(TCGA_Cancer in TCGA_Cancers) {
 for(TCGA_Clock_Name in TCGA_Clocks) {
  for(TCGA_Variant in c("Primary_LinearAge","Sensitivity_SplineAge","Sensitivity_BRCA_Female")) {
   if(TCGA_Variant=="Sensitivity_BRCA_Female" && TCGA_Cancer!="BRCA") next
   TCGA_D <- TCGA_Analysis[TCGA_Analysis$CancerType==TCGA_Cancer & TCGA_Analysis$Clock_Type==TCGA_Clock_Name,]
   if(TCGA_Variant=="Sensitivity_BRCA_Female") TCGA_D <- TCGA_D[TCGA_D$Gender=="Female",]
   TCGA_D$Tissue <- factor(TCGA_D$Tissue,levels=c("Normal","Tumor"))
   TCGA_D$Gender <- droplevels(factor(TCGA_D$Gender)); TCGA_D$Patient <- factor(TCGA_D$Patient)
   TCGA_D$Age_Centered <- TCGA_D$Actual_AGE-mean(TCGA_D$Actual_AGE)
   TCGA_AgeTerm <- if(TCGA_Variant=="Sensitivity_SplineAge") "splines::ns(Age_Centered, df=3)" else "Age_Centered"
   TCGA_SexTerm <- if(nlevels(TCGA_D$Gender)>1L) " + Gender" else ""
   TCGA_Fixed <- as.formula(paste0("DNAmAge ~ Tissue + ",TCGA_AgeTerm,TCGA_SexTerm))
   TCGA_Formula <- as.formula(paste0(paste(deparse(TCGA_Fixed),collapse=" ")," + (1 | Patient)"))
   TCGA_Key <- paste(TCGA_Cancer,TCGA_Clock_Name,TCGA_Variant,sep="_")
   TCGA_Fit <- tryCatch(lmerTest::lmer(TCGA_Formula,data=TCGA_D,REML=TRUE,control=lme4::lmerControl(optimizer="bobyqa",optCtrl=list(maxfun=200000))),error=function(e)e)
   TCGA_Singular <- NA; TCGA_Message <- ""; TCGA_Method <- "LMM_REML_Satterthwaite"
   TCGA_B <- TCGA_SE <- TCGA_DF <- TCGA_P <- NA_real_
   if(inherits(TCGA_Fit,"error")) {
    TCGA_Message <- conditionMessage(TCGA_Fit)
   } else {
    TCGA_Singular <- lme4::isSingular(TCGA_Fit,tol=1e-4)
    TCGA_Message <- paste(TCGA_Fit@optinfo$conv$lme4$messages,collapse="; ")
    if(!TCGA_Singular && !nzchar(TCGA_Message) && all(TCGA_Fit@optinfo$conv$opt==0)) {
     TCGA_Coef <- coef(summary(TCGA_Fit,ddf="Satterthwaite"))["TissueTumor",]
     TCGA_B <- TCGA_Coef["Estimate"]; TCGA_SE <- TCGA_Coef["Std. Error"]; TCGA_DF <- TCGA_Coef["df"]; TCGA_P <- TCGA_Coef["Pr(>|t|)"]
     TCGA_Models[[TCGA_Key]] <- TCGA_Fit
    }
   }
   # 실패/경계 적합에서 환자-cluster CR2 회귀로 전환. 결과에 방법을 명시합니다.
   if(!is.finite(TCGA_B) || !is.finite(TCGA_SE) || !is.finite(TCGA_DF) || TCGA_DF<=0) {
    TCGA_Method <- "OLS_PatientCluster_CR2_Fallback"
    TCGA_OLS <- tryCatch(lm(TCGA_Fixed,data=TCGA_D),error=function(e)e)
    TCGA_CR2 <- tryCatch(clubSandwich::coef_test(TCGA_OLS,vcov="CR2",cluster=TCGA_D$Patient,test="Satterthwaite"),error=function(e)e)
    if(!inherits(TCGA_CR2,"error")) {
     TCGA_B <- TCGA_CR2["TissueTumor","beta"]; TCGA_SE <- TCGA_CR2["TissueTumor","SE"]; TCGA_DF <- TCGA_CR2["TissueTumor","df_Satt"]; TCGA_P <- TCGA_CR2["TissueTumor","p_Satt"]
     TCGA_Models[[TCGA_Key]] <- TCGA_OLS
    } else { TCGA_Message <- paste(TCGA_Message,conditionMessage(TCGA_CR2),sep="; "); TCGA_Method <- "FAILED" }
   }
   TCGA_L <- TCGA_B-qt(.975,TCGA_DF)*TCGA_SE; TCGA_U <- TCGA_B+qt(.975,TCGA_DF)*TCGA_SE
   TCGA_Pairs <- intersect(as.character(TCGA_D$Patient[TCGA_D$Tissue=="Normal"]),as.character(TCGA_D$Patient[TCGA_D$Tissue=="Tumor"]))
   TCGA_Model_Results <- rbind(TCGA_Model_Results,data.frame(Cancer=TCGA_Cancer,Clock=TCGA_Clock_Name,Analysis=TCGA_Variant,Method=TCGA_Method,Sex_Adjusted=nlevels(TCGA_D$Gender)>1L,N_Tumor=sum(TCGA_D$Tissue=="Tumor"),N_Normal=sum(TCGA_D$Tissue=="Normal"),N_Pairs=length(TCGA_Pairs),Difference=unname(TCGA_B),SE=unname(TCGA_SE),DF=unname(TCGA_DF),Lower95=unname(TCGA_L),Upper95=unname(TCGA_U),P=unname(TCGA_P)))
   TCGA_Model_Status <- rbind(TCGA_Model_Status,data.frame(Key=TCGA_Key,Singular=TCGA_Singular,Message=TCGA_Message))
   cat(TCGA_Key,TCGA_Method,"\n")
  }
 }
}
TCGA_Model_Results$FDR <- NA_real_
for(TCGA_Variant in unique(TCGA_Model_Results$Analysis)) {
 TCGA_idx <- which(TCGA_Model_Results$Analysis==TCGA_Variant)
 TCGA_Model_Results$FDR[TCGA_idx] <- p.adjust(TCGA_Model_Results$P[TCGA_idx],method="BH",n=length(TCGA_idx))
}
write.table(TCGA_Model_Results,file.path(KAGE_Output,"Adjusted_Results_All.txt"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(TCGA_Model_Status,file.path(KAGE_Output,"Model_Status.txt"),sep="\t",quote=FALSE,row.names=FALSE)
cat("보정분석 결과 저장 완료:",KAGE_Scenario,"\n");flush.console()
saveRDS(list(Results=TCGA_Model_Results,Status=TCGA_Model_Status),file.path(KAGE_Output,"Model_Result_Summary.rds"))
cat("Paired 분석 시작:",KAGE_Scenario,"\n");flush.console()

#Module 04. Paired-only: 동일 환자의 점수 차이 ----
# 환자 내 나이/성별이 같은 것을 위에서 확인했습니다. 차이에서 두 요인이 상쇄됩니다.
TCGA_Paired_Results <- data.frame(); TCGA_Crude_Results <- data.frame()
for(TCGA_Cancer in TCGA_Cancers) {
 for(TCGA_Clock_Name in TCGA_Clocks) {
  TCGA_D <- TCGA_Analysis[TCGA_Analysis$CancerType==TCGA_Cancer & TCGA_Analysis$Clock_Type==TCGA_Clock_Name,]
  TCGA_T <- TCGA_D[TCGA_D$Tissue=="Tumor",c("Patient","DNAmAge")]
  TCGA_N <- TCGA_D[TCGA_D$Tissue=="Normal",c("Patient","DNAmAge")]
  TCGA_Pair <- merge(TCGA_T,TCGA_N,by="Patient",suffixes=c("_Tumor","_Normal"))
  TCGA_Difference <- TCGA_Pair$DNAmAge_Tumor-TCGA_Pair$DNAmAge_Normal
  TCGA_Test <- if(length(TCGA_Difference)>=3L) tryCatch(t.test(TCGA_Difference,mu=0),error=function(e) NULL) else NULL
  if(is.null(TCGA_Test)) TCGA_Test <- list(conf.int=c(NA_real_,NA_real_),p.value=NA_real_)
  TCGA_Paired_Results <- rbind(TCGA_Paired_Results,data.frame(Cancer=TCGA_Cancer,Clock=TCGA_Clock_Name,N_Pairs=nrow(TCGA_Pair),Difference=mean(TCGA_Difference),Lower95=TCGA_Test$conf.int[1],Upper95=TCGA_Test$conf.int[2],P=TCGA_Test$p.value))
  TCGA_Crude_Results <- rbind(TCGA_Crude_Results,data.frame(Cancer=TCGA_Cancer,Clock=TCGA_Clock_Name,Raw_Difference=mean(TCGA_T$DNAmAge)-mean(TCGA_N$DNAmAge),Original_EAD_Difference=mean(TCGA_D$EAD[TCGA_D$Tissue=="Tumor"])-mean(TCGA_D$EAD[TCGA_D$Tissue=="Normal"])))
 }
}
TCGA_Paired_Results$Status <- ifelse(is.finite(TCGA_Paired_Results$P),"Estimated","Not_estimable_or_fewer_than_3_pairs")
TCGA_Paired_Results$FDR <- p.adjust(TCGA_Paired_Results$P,method="BH")
write.table(TCGA_Paired_Results,file.path(KAGE_Output,"Paired_Results.txt"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(TCGA_Crude_Results,file.path(KAGE_Output,"Raw_and_Original_EAD.txt"),sep="\t",quote=FALSE,row.names=FALSE)

#Module 05. 방향 비교 및 불확실성 구분 ----
TCGA_Primary <- TCGA_Model_Results[TCGA_Model_Results$Analysis=="Primary_LinearAge",]
TCGA_Primary$Direction <- ifelse(TCGA_Primary$Difference>0,"Higher",ifelse(TCGA_Primary$Difference<0,"Lower","Equal"))
TCGA_Primary$CI_Direction <- ifelse(TCGA_Primary$Lower95>0,"Higher",ifelse(TCGA_Primary$Upper95<0,"Lower","Includes_zero"))
TCGA_Compare <- merge(TCGA_Primary,TCGA_Crude_Results,by=c("Cancer","Clock"))
TCGA_Compare <- merge(TCGA_Compare,TCGA_Paired_Results[c("Cancer","Clock","Difference","Lower95","Upper95")],by=c("Cancer","Clock"),suffixes=c("_Adjusted","_Paired"))
write.table(TCGA_Compare,file.path(KAGE_Output,"Direction_Comparison.txt"),sep="\t",quote=FALSE,row.names=FALSE)
TCGA_Discordance <- data.frame()
for(TCGA_Cancer in TCGA_Cancers) {
 TCGA_Sub <- TCGA_Primary[TCGA_Primary$Cancer==TCGA_Cancer,]
 TCGA_Discordance <- rbind(TCGA_Discordance,data.frame(Cancer=TCGA_Cancer,Models_Available=sum(is.finite(TCGA_Sub$Difference)),Mixed_Point_Directions=if(all(is.finite(TCGA_Sub$Difference))) any(TCGA_Sub$Difference>0)&&any(TCGA_Sub$Difference<0) else NA,Opposite_Pointwise_CIs=if(all(is.finite(TCGA_Sub$Lower95))) any(TCGA_Sub$Lower95>0)&&any(TCGA_Sub$Upper95<0) else NA))
}
write.table(TCGA_Discordance,file.path(KAGE_Output,"Adjusted_Discordance_ByCancer.txt"),sep="\t",quote=FALSE,row.names=FALSE)

#Module 06. 실행 환경 저장; 그림은 03번에서 독립 생성 ----
writeLines(capture.output(sessionInfo()),file.path(KAGE_Output,"Session_End.txt"))

cat("결과 폴더:",KAGE_Output,"\n")

#Module 07. 수정된 EAD / z-score / Figure 1과 원고용 수치 ----
TCGA_Descriptive <- data.frame()
for(TCGA_Cancer in TCGA_Cancers) for(TCGA_Name in TCGA_Clocks) {
 TCGA_D <- TCGA_Analysis[TCGA_Analysis$CancerType==TCGA_Cancer & TCGA_Analysis$Clock_Type==TCGA_Name,]
 for(TCGA_Scale in c("EAD","Z_ClockSex")) {
  TCGA_T <- TCGA_D[[TCGA_Scale]][TCGA_D$Tissue=="Tumor"];TCGA_N <- TCGA_D[[TCGA_Scale]][TCGA_D$Tissue=="Normal"]
  stopifnot(all(is.finite(c(TCGA_T,TCGA_N))))
  TCGA_Descriptive <- rbind(TCGA_Descriptive,data.frame(Cancer=TCGA_Cancer,Clock=TCGA_Name,Scale=TCGA_Scale,N_Tumor=length(TCGA_T),N_Normal=length(TCGA_N),Mean_Tumor=mean(TCGA_T),Mean_Normal=mean(TCGA_N),Delta=mean(TCGA_T)-mean(TCGA_N)))
 }
}
write.csv(TCGA_Descriptive,file.path(KAGE_Output,"Descriptive_Contrasts.csv"),row.names=FALSE)
TCGA_Summary <- data.frame()
for(TCGA_Cancer in TCGA_Cancers) {
 TCGA_D <- TCGA_Primary[as.character(TCGA_Primary$Cancer)==TCGA_Cancer,]
 TCGA_OK <- nrow(TCGA_D)==4L && all(is.finite(TCGA_D$Difference)) && all(is.finite(TCGA_D$FDR))
 TCGA_Summary <- rbind(TCGA_Summary,data.frame(Cancer=TCGA_Cancer,All4_Estimable=TCGA_OK,Mixed_Directions=if(TCGA_OK) any(TCGA_D$Difference>0)&any(TCGA_D$Difference<0) else NA,Bidirectional_FDR=if(TCGA_OK) any(TCGA_D$Difference>0 & TCGA_D$FDR<.05)&any(TCGA_D$Difference<0 & TCGA_D$FDR<.05) else NA))
}
write.csv(TCGA_Summary,file.path(KAGE_Output,"Manuscript_Direction_Summary.csv"),row.names=FALSE)
#Module 08. 개별 결과와 원고용 요약 저장 ----
# Figure 1/2/S1/S2 및 민감도 그림은 03번에서 저장합니다.
write.table(TCGA_Analysis,file.path(KAGE_Output,"Analysis_Individual.txt"),sep="\t",quote=FALSE,row.names=FALSE)
TCGA_Changes <- merge(TCGA_Analysis,KAGE_Old,by=c("CancerType","ID","Tissue","Clock_Type"),suffixes=c("_Corrected","_Old"))
TCGA_Changes$Score_Change <- TCGA_Changes$DNAmAge_Corrected-TCGA_Changes$DNAmAge_Old
write.csv(TCGA_Changes[c("CancerType","ID","Tissue","Clock_Type","DNAmAge_Corrected","DNAmAge_Old","Score_Change")],file.path(KAGE_Output,"Old_New_Score_Comparison.csv"),row.names=FALSE)
writeLines(c(paste("Scenario:",KAGE_Scenario),paste("Projects:",length(TCGA_Cancers)),paste("Specimens:",length(TCGA_Kept)),paste("Patients:",length(unique(TCGA_Analysis$Patient))),paste("Pairs:",sum(TCGA_Counts$N_Pairs)),paste("Primary FDR<0.05:",sum(TCGA_Primary$FDR<.05,na.rm=TRUE)),paste("Mixed directions:",sum(TCGA_Summary$Mixed_Directions,na.rm=TRUE)),paste("Bidirectional FDR:",sum(TCGA_Summary$Bidirectional_FDR,na.rm=TRUE)),"Any incomplete model or paired NA must be reviewed before manuscript use."),file.path(KAGE_Output,"Manuscript_Numbers.txt"))
if(any(!is.finite(as.matrix(TCGA_Model_Results[c("Difference","Lower95","Upper95","P","FDR")])) ) || any(!is.finite(as.matrix(TCGA_Paired_Results[c("Difference","Lower95","Upper95","P","FDR")])))) {
 writeLines("Model failure: inspect output",file.path(KAGE_Output,"INCOMPLETE.txt"))
} else writeLines("Completed",file.path(KAGE_Output,"COMPLETED.txt"))
}
cat("02 결과:",KAGE_AnalysisRoot,"\n")

#Module 09. 세 시나리오 모두 완료된 경우에만 최종 경로 갱신 ----
KAGE_Scenarios <- c("A_Legacy15_Corrected","B_Restored15","C_Expanded_Exploratory")
stopifnot(all(file.exists(file.path(KAGE_AnalysisRoot,KAGE_Scenarios,"COMPLETED.txt"))))
writeLines("All scenarios completed",file.path(KAGE_AnalysisRoot,"ANALYSIS_COMPLETED.txt"))
writeLines(KAGE_AnalysisRoot,file.path(KAGE_Code,"LAST_ANALYSIS_PATH.txt"))

#Module 99. 정상 종료 기록 ----
writeLines(capture.output(sessionInfo()),file.path(KAGE_LogDir,"Session_End.txt"))
cat("Finished:",as.character(Sys.time()),"\n")
sink(type="message");sink();close(KAGE_LogConnection);options(error=NULL)
writeLines(as.character(Sys.time()),file.path(KAGE_LogDir,"SCRIPT_FINISHED.txt"))
