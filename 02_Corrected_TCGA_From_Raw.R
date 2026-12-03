# 새 R 세션. Module 순서대로 실행. 원자료/기존 결과를 변경하지 않습니다.
#Module 00. 경로와 실행 환경 ----
KAGE_Code <- normalizePath(Sys.getenv("KAGE_CODE_DIR", unset=getwd()), winslash="/", mustWork=TRUE)
stopifnot(file.exists(file.path(KAGE_Code,"00_Preflight.R")))
KAGE_Bundle <- Sys.getenv("KAGE_BUNDLE", unset=dirname(KAGE_Code))
KAGE_Old <- readLines(file.path(KAGE_Code,"LAST_RAW_BASELINE.txt"),warn=FALSE)
stopifnot(length(KAGE_Old)==1L,file.exists(file.path(KAGE_Old,"RUN_REACHED_END.txt")))
KAGE_Input <- file.path(KAGE_Bundle,"Input_20261116")

#Module 00L. 이번 v1.0.0 실행 기록 ----
KAGE_LogDir <- file.path(KAGE_Code,"Execution_Records","New_Runs",paste0("02_Corrected_TCGA_From_Raw_",format(Sys.time(),"%Y%m%d_%H%M%S")))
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
cat("Script: 02_Corrected_TCGA_From_Raw.R\nStarted:",as.character(Sys.time()),"\n")

stopifnot(dir.exists(KAGE_Code),dir.exists(KAGE_Input))
KAGE_Run <- file.path(KAGE_Code,paste0("Corrected_",format(Sys.time(),"%Y%m%d_%H%M%S")))
stopifnot(!dir.exists(KAGE_Run)); dir.create(KAGE_Run)
writeLines(KAGE_Run,file.path(KAGE_Code,"LAST_ATTEMPT_CORRECTED_PATH.txt"))
writeLines(KAGE_Old,file.path(KAGE_Run,"SOURCE_BASELINE_PATH.txt"))
KAGE_Packages <- c("data.table","methylclock")
KAGE_Missing <- KAGE_Packages[!vapply(KAGE_Packages,requireNamespace,logical(1),quietly=TRUE)]
if(length(KAGE_Missing)) stop("설치된 분석 환경에서 실행하십시오: ",paste(KAGE_Missing,collapse=", "))
if(as.character(packageVersion("methylclock"))!="1.18.0") stop("기존 점수와 버전 비교를 위해 methylclock 1.18.0 환경이 필요합니다. 자동 업데이트하지 않습니다.")
writeLines(capture.output(sessionInfo()),file.path(KAGE_Run,"Session_Start.txt"))
KAGE_CpG <- scan(file.path(KAGE_Old,"INT_ktx_CpG_QC.txt"),what=character(),quiet=TRUE)
stopifnot(length(KAGE_CpG)==413411L,!anyDuplicated(KAGE_CpG))
KAGE_OldScores <- read.delim(file.path(KAGE_Old,"Output_A01_AGE/Output_20260917/Review_Clock_Individual.txt"))
KAGE_Ref <- read.delim(file.path(KAGE_Old,"Reference_Memo/KoGES_Reference_8Models.txt"))
KAGE_Clocks <- c("Horvath","Hannum","Levine","skinHorvath")
KAGE_Ref$Key <- paste(KAGE_Ref$Clock,KAGE_Ref$Gender,sep=":")
stopifnot(nrow(KAGE_Ref)==8L,!anyDuplicated(KAGE_Ref$Key))
# 기존 KoGES reference는 변경하지 않습니다. 신규 TCGA score만 다시 계산합니다.
# 기준 분석의 척도와 결측 패턴을 확인한 후 TCGA 점수를 다시 계산합니다.
#Module 00A. v4 정의에서 중심화 상수와 공통 SD 복원 ----
stopifnot(exists("KAGE_OldScores"),exists("KAGE_Ref"),exists("KAGE_Run"),dir.exists(KAGE_Run))
stopifnot(all(c("Tissue","EAA_Ori","EAA","EAD") %in% names(KAGE_OldScores)))
KAGE_Numeric <- KAGE_OldScores[c("EAA_Ori","EAA","EAD")]
stopifnot(all(vapply(KAGE_Numeric,is.numeric,logical(1))))
# NA는 기록하되 Inf/-Inf는 정상 결측으로 취급하지 않습니다.
KAGE_Infinite <- vapply(KAGE_Numeric,function(z) sum(is.infinite(z)),integer(1))
write.csv(data.frame(Variable=names(KAGE_Numeric),Missing=vapply(KAGE_Numeric,function(z)sum(is.na(z)),integer(1)),Infinite=KAGE_Infinite),file.path(KAGE_Run,"Scaling_Missing_Counts.csv"),row.names=FALSE)
if(any(KAGE_Infinite>0)) stop("EAA/EAD에 Inf가 있습니다. Scaling_Missing_Counts.csv 확인")
KAGE_Normal <- !is.na(KAGE_OldScores$Tissue) & KAGE_OldScores$Tissue=="Normal" & is.finite(KAGE_OldScores$EAA_Ori)
stopifnot(any(KAGE_Normal))
# v4 원식: 인접 정상조직 EAA_Ori의 중앙값으로 중심화
KAGE_Center <- median(KAGE_OldScores$EAA_Ori[KAGE_Normal])
# v4 원식: Female skinHorvath의 잔차 SD를 공통 분모로 사용
KAGE_SD_Row <- which(KAGE_Ref$Clock=="skinHorvath" & KAGE_Ref$Gender=="Female")
stopifnot(length(KAGE_SD_Row)==1L)
KAGE_CommonSD <- KAGE_Ref$Residual_SD[KAGE_SD_Row]
stopifnot(is.finite(KAGE_Center),is.finite(KAGE_CommonSD),KAGE_CommonSD>0)

#Module 00B. 저장값과 원식 대조; 결측 패턴도 확인 ----
KAGE_ExpectedEAA <- KAGE_OldScores$EAA_Ori-KAGE_Center
KAGE_ExpectedEAD <- KAGE_ExpectedEAA/KAGE_CommonSD
KAGE_EAA_Keep <- is.finite(KAGE_ExpectedEAA)&is.finite(KAGE_OldScores$EAA)
KAGE_EAD_Keep <- is.finite(KAGE_ExpectedEAD)&is.finite(KAGE_OldScores$EAD)
stopifnot(any(KAGE_EAA_Keep),any(KAGE_EAD_Keep))
KAGE_EAA_MissingMismatch <- xor(is.na(KAGE_ExpectedEAA),is.na(KAGE_OldScores$EAA))
KAGE_EAD_MissingMismatch <- xor(is.na(KAGE_ExpectedEAD),is.na(KAGE_OldScores$EAD))
KAGE_EAA_Error <- rep(NA_real_,nrow(KAGE_OldScores));KAGE_EAD_Error <- KAGE_EAA_Error
KAGE_EAA_Error[KAGE_EAA_Keep] <- abs(KAGE_ExpectedEAA[KAGE_EAA_Keep]-KAGE_OldScores$EAA[KAGE_EAA_Keep])
KAGE_EAD_Error[KAGE_EAD_Keep] <- abs(KAGE_ExpectedEAD[KAGE_EAD_Keep]-KAGE_OldScores$EAD[KAGE_EAD_Keep])
KAGE_ScalingCheck <- data.frame(Center=KAGE_Center,Common_SD=KAGE_CommonSD,N_Total=nrow(KAGE_OldScores),N_EAA_Checked=sum(KAGE_EAA_Keep),N_EAD_Checked=sum(KAGE_EAD_Keep),EAA_MissingMismatch=sum(KAGE_EAA_MissingMismatch),EAD_MissingMismatch=sum(KAGE_EAD_MissingMismatch),Max_EAA_Error=max(KAGE_EAA_Error[KAGE_EAA_Keep]),Max_EAD_Error=max(KAGE_EAD_Error[KAGE_EAD_Keep]))
write.csv(KAGE_ScalingCheck,file.path(KAGE_Run,"Scaling_Validation.csv"),row.names=FALSE);print(KAGE_ScalingCheck)
KAGE_Bad <- KAGE_EAA_MissingMismatch|KAGE_EAD_MissingMismatch|(!is.na(KAGE_EAA_Error)&KAGE_EAA_Error>=1e-7)|(!is.na(KAGE_EAD_Error)&KAGE_EAD_Error>=1e-7)
if(any(KAGE_Bad)) {
 write.csv(KAGE_OldScores[KAGE_Bad,],file.path(KAGE_Run,"Scaling_Mismatch_Rows.csv"),row.names=FALSE)
 stop("원식과 저장값이 다릅니다. Scaling_Validation.csv와 Scaling_Mismatch_Rows.csv를 확인하십시오.")
}
cat("척도 확인 통과. Module 01을 계속 실행합니다.\n")

KAGE_Files <- sort(list.files(KAGE_Input,pattern="^TCGA-.*-Methyl_450k[.]txt[.]gz$",full.names=TRUE))
stopifnot(length(KAGE_Files)==32L)

#Module 01. Header별 정확한 조직 코드 및 임상 연결 ----
KAGE_Map <- data.frame(); KAGE_Clinical <- data.frame()
for(KAGE_File in KAGE_Files) {
 KAGE_Cancer <- sub("^TCGA-(.*)-Methyl_450k[.]txt[.]gz$","\\1",basename(KAGE_File))
 KAGE_Con <- gzfile(KAGE_File,"rt"); KAGE_Header <- readLines(KAGE_Con,n=1L); close(KAGE_Con)
 KAGE_Header <- gsub('"',"",strsplit(KAGE_Header,"\t",fixed=TRUE)[[1]],fixed=TRUE)
 KAGE_Bar <- gsub("-","_",KAGE_Header[-1],fixed=TRUE)
 stopifnot(all(grepl("^TCGA_[A-Za-z0-9]{2}_[A-Za-z0-9]{4}_[0-9]{2}[A-Za-z]",KAGE_Bar)))
 KAGE_Type <- substr(KAGE_Bar,14,16)
 KAGE_D <- data.frame(Cancer=KAGE_Cancer,File=KAGE_File,Column_Index=seq_along(KAGE_Bar)+1L,Barcode=KAGE_Bar,ID=substr(KAGE_Bar,1,12),Tissue=ifelse(KAGE_Type=="01A","Tumor",ifelse(KAGE_Type=="11A","Normal","Excluded_other_type_or_vial")))
 KAGE_Cln <- data.table::fread(file.path(KAGE_Input,paste0("data_",KAGE_Cancer,"_Cln.txt.gz")),select=c("bcr_patient_barcode","days_to_birth","gender"),data.table=FALSE)
 KAGE_Cln <- unique(data.frame(Cancer=KAGE_Cancer,ID=gsub("-","_",KAGE_Cln$bcr_patient_barcode,fixed=TRUE),Actual_AGE=-round(KAGE_Cln$days_to_birth/365,0),Gender=ifelse(substr(KAGE_Cln$gender,1,1)=="M","Male",ifelse(substr(KAGE_Cln$gender,1,1)=="F","Female",NA_character_))))
 if(anyDuplicated(KAGE_Cln$ID)) {write.csv(KAGE_Cln,file.path(KAGE_Run,paste0(KAGE_Cancer,"_Clinical_Conflict.csv")),row.names=FALSE);stop("임상 ID에 서로 다른 기록이 있습니다: ",KAGE_Cancer)}
 KAGE_j <- match(KAGE_D$ID,KAGE_Cln$ID)
 KAGE_D$Gender <- KAGE_Cln$Gender[KAGE_j]; KAGE_D$Actual_AGE <- KAGE_Cln$Actual_AGE[KAGE_j]
 KAGE_D$Clinical_Matched <- !is.na(KAGE_j)
 KAGE_D$Keep <- KAGE_D$Tissue %in% c("Normal","Tumor") & KAGE_D$Gender %in% c("Male","Female")
 KAGE_Map <- rbind(KAGE_Map,KAGE_D); KAGE_Clinical <- rbind(KAGE_Clinical,KAGE_Cln)
}
write.csv(KAGE_Map,file.path(KAGE_Run,"All_Column_Map.csv"),row.names=FALSE)

#Module 02. 중복 열 비교; Selected_Column_Index=0이면 해당 조직의 중복 열 모두 제외 ----
# 원본 열 순번을 사용하므로 이름 .1 보정/동일 이름 문제를 피합니다.
KAGE_DupLog <- data.frame(); KAGE_Unresolved <- FALSE
KAGE_Resolution_File <- file.path(KAGE_Code,"Duplicate_Resolution.csv")
KAGE_Resolution <- read.csv(KAGE_Resolution_File,stringsAsFactors=FALSE)
for(KAGE_Cancer in unique(KAGE_Map$Cancer)) {
 KAGE_idx <- which(KAGE_Map$Cancer==KAGE_Cancer & KAGE_Map$Keep)
 KAGE_Keys <- paste(KAGE_Map$ID[KAGE_idx],KAGE_Map$Tissue[KAGE_idx],sep=":")
 for(KAGE_Key in unique(KAGE_Keys[duplicated(KAGE_Keys)])) {
  KAGE_ii <- KAGE_idx[KAGE_Keys==KAGE_Key]; KAGE_Pos <- KAGE_Map$Column_Index[KAGE_ii]
  KAGE_Dup <- data.table::fread(KAGE_Map$File[KAGE_ii[1]],select=KAGE_Pos,check.names=FALSE,data.table=FALSE)
  KAGE_Equal <- all(vapply(seq_along(KAGE_Pos),function(j) identical(KAGE_Dup[[1]],KAGE_Dup[[j]]),logical(1)))
  KAGE_Choice <- NA_integer_; KAGE_Reason <- "UNRESOLVED_NONIDENTICAL"
  if(KAGE_Equal) {KAGE_Choice <- KAGE_Pos[1]; KAGE_Reason <- "Identical_full_vectors_including_NA"} else {
   KAGE_R <- KAGE_Resolution[KAGE_Resolution$Cancer==KAGE_Cancer & KAGE_Resolution$ID==KAGE_Map$ID[KAGE_ii[1]] & KAGE_Resolution$Tissue==KAGE_Map$Tissue[KAGE_ii[1]],]
   if(nrow(KAGE_R)==1L && !is.na(KAGE_R$Selected_Column_Index) && KAGE_R$Selected_Column_Index %in% c(0L,KAGE_Pos) && !is.na(KAGE_R$Reason) && nzchar(trimws(KAGE_R$Reason))) {KAGE_Choice <- KAGE_R$Selected_Column_Index; KAGE_Reason <- KAGE_R$Reason}
  }
  KAGE_DupLog <- rbind(KAGE_DupLog,data.frame(Cancer=KAGE_Cancer,ID=KAGE_Map$ID[KAGE_ii],Tissue=KAGE_Map$Tissue[KAGE_ii],Column_Index=KAGE_Pos,Barcode=KAGE_Map$Barcode[KAGE_ii],Missing_N=vapply(KAGE_Dup,function(z)sum(is.na(z)),integer(1)),All_Identical=KAGE_Equal,Selected_Column_Index=KAGE_Choice,Reason=KAGE_Reason))
  if(is.na(KAGE_Choice)) KAGE_Unresolved <- TRUE else KAGE_Map$Keep[KAGE_ii] <- KAGE_Pos==KAGE_Choice
  rm(KAGE_Dup); gc()
 }
}
write.csv(KAGE_DupLog,file.path(KAGE_Run,"Duplicate_Comparison.csv"),row.names=FALSE)
if(KAGE_Unresolved) stop("중복 열의 값이 다릅니다. Duplicate_Comparison.csv를 검토하고 코드 폴더의 Duplicate_Resolution.csv에 선택 열과 근거를 기록한 뒤 새 세션에서 재실행하십시오. 임의 평균/선택하지 않았습니다.")
KAGE_Selected <- KAGE_Map[KAGE_Map$Keep,]
stopifnot(!anyDuplicated(KAGE_Selected[c("Cancer","ID","Tissue")]))
write.csv(KAGE_Selected,file.path(KAGE_Run,"Selected_Sample_Map.csv"),row.names=FALSE)

#Module 03. Clock 계수와 현재 함수 구현 보존 ----
get("load_DNAm_Clocks_data",envir=asNamespace("methylclock"))()
KAGE_CoefNames <- c(Horvath="coefHorvath",Hannum="coefHannum",Levine="coefLevine",skinHorvath="coefSkin")
KAGE_Panels <- list()
for(KAGE_Name in KAGE_Clocks) {
 if(exists(KAGE_CoefNames[[KAGE_Name]],envir=.GlobalEnv,inherits=FALSE)) KAGE_Coef <- get(KAGE_CoefNames[[KAGE_Name]],envir=.GlobalEnv) else KAGE_Coef <- get(KAGE_CoefNames[[KAGE_Name]],envir=asNamespace("methylclock"))
 KAGE_Panels[[KAGE_Name]] <- unique(as.character(KAGE_Coef$CpGmarker[grepl("^cg[0-9]+$",KAGE_Coef$CpGmarker)]))
 stopifnot(length(KAGE_Panels[[KAGE_Name]])>0L)
}
saveRDS(KAGE_Panels,file.path(KAGE_Run,"Clock_Required_CpGs.rds"))
for(KAGE_Function in c("DNAmAge","predAge","cpgs_imputation","getInputCpgValues")) {
 if(exists(KAGE_Function,envir=asNamespace("methylclock"),inherits=TRUE)) writeLines(capture.output(get(KAGE_Function,envir=asNamespace("methylclock"))),file.path(KAGE_Run,paste0(KAGE_Function,"_Implementation.txt")))
 else writeLines("Not exposed in this namespace; no implementation inferred",file.path(KAGE_Run,paste0(KAGE_Function,"_Implementation.txt")))
}

#Module 04. 암종/조직/성별 단위로 읽고 재계산 ----
# 모든 비어있지 않은 strata를 계산하므로 CESC/READ 및 여성 정상 누락을 복구합니다.
# 조직 01A/11A, common CpG, 층별 NA <50% 규칙은 유지합니다.
KAGE_AllScores <- data.frame(); KAGE_Coverage <- data.frame(); KAGE_Status <- data.frame()
KAGE_Counter <- 0L
for(KAGE_Cancer in unique(KAGE_Selected$Cancer)) for(KAGE_Tissue in c("Normal","Tumor")) for(KAGE_Sex in c("Male","Female")) {
 KAGE_Counter <- KAGE_Counter+1L
 KAGE_D <- KAGE_Selected[KAGE_Selected$Cancer==KAGE_Cancer & KAGE_Selected$Tissue==KAGE_Tissue & KAGE_Selected$Gender==KAGE_Sex,]
 if(!nrow(KAGE_D)) next
 KAGE_Tag <- paste(KAGE_Cancer,KAGE_Tissue,KAGE_Sex,sep="_"); cat(KAGE_Tag,"N=",nrow(KAGE_D),"\n"); flush.console()
 KAGE_Met <- data.table::fread(KAGE_D$File[1],select=c(1L,KAGE_D$Column_Index),check.names=FALSE,data.table=FALSE)
 stopifnot(ncol(KAGE_Met)==nrow(KAGE_D)+1L,!anyDuplicated(KAGE_Met[[1]]))
 stopifnot(identical(gsub("-","_",names(KAGE_Met)[-1],fixed=TRUE),as.character(KAGE_D$Barcode)))
 names(KAGE_Met) <- c("ProbeID",KAGE_D$ID)
 stopifnot(all(KAGE_CpG %in% KAGE_Met$ProbeID))
 KAGE_Met <- KAGE_Met[KAGE_Met$ProbeID %in% KAGE_CpG,,drop=FALSE]
 stopifnot(all(vapply(KAGE_Met[-1],is.numeric,logical(1))))
 KAGE_NA <- integer(nrow(KAGE_Met))
 for(KAGE_j in 2:ncol(KAGE_Met)) {
  if(any(!is.finite(KAGE_Met[[KAGE_j]]) & !is.na(KAGE_Met[[KAGE_j]]))) stop("무한 beta 값: ",KAGE_Tag)
  if(any(KAGE_Met[[KAGE_j]] < -0.1 | KAGE_Met[[KAGE_j]] > 1.1,na.rm=TRUE)) stop("beta 범위 확인: ",KAGE_Tag)
  KAGE_NA <- KAGE_NA+is.na(KAGE_Met[[KAGE_j]])
 }
 KAGE_Met <- KAGE_Met[KAGE_NA < nrow(KAGE_D)*0.5,,drop=FALSE]; stopifnot(nrow(KAGE_Met)>0L)
 for(KAGE_Name in KAGE_Clocks) {
  KAGE_Panel <- KAGE_Panels[[KAGE_Name]]; KAGE_Hit <- match(KAGE_Panel,KAGE_Met$ProbeID)
  for(KAGE_j in seq_len(nrow(KAGE_D))) {
   KAGE_Values <- KAGE_Met[[KAGE_j+1L]][KAGE_Hit]
   KAGE_Coverage <- rbind(KAGE_Coverage,data.frame(Stratum=KAGE_Tag,ID=KAGE_D$ID[KAGE_j],Clock=KAGE_Name,Required=length(KAGE_Panel),Present=sum(!is.na(KAGE_Hit)),Absent=sum(is.na(KAGE_Hit)),Present_But_NA=sum(is.na(KAGE_Values)&!is.na(KAGE_Hit)),Observed=sum(is.finite(KAGE_Values)),Retained_CpG=nrow(KAGE_Met)))
  }
 }
 set.seed(312L+KAGE_Counter)
 # 기존 DNAmAge(x)의 all/default 옵션을 명시합니다. cell.count=TRUE도 유지합니다.
 # 단일 표본은 최종 실행에서 확인한 2/3개 임시 열 계산을 직접 적용합니다.
 if(nrow(KAGE_D)==1L) {
  stopifnot(all(is.finite(KAGE_Met[[2]])))
  KAGE_Trials <- list()
  for(KAGE_CopyN in c(2L,3L)) {
   KAGE_Temp <- KAGE_Met[,1,drop=FALSE]
   KAGE_TempIDs <- paste0(KAGE_D$ID,"_COMPUTATION_ONLY_",seq_len(KAGE_CopyN))
   for(KAGE_j in seq_len(KAGE_CopyN)) KAGE_Temp[[KAGE_TempIDs[KAGE_j]]] <- KAGE_Met[[2]]
   set.seed(312L)
   KAGE_Try <- as.data.frame(methylclock::DNAmAge(KAGE_Temp,clocks=KAGE_Clocks,toBetas=FALSE,fastImp=FALSE,normalize=FALSE,cell.count=FALSE,min.perc=0.8))
   stopifnot(all(c("id",KAGE_Clocks) %in% names(KAGE_Try)),!anyDuplicated(KAGE_Try$id),setequal(KAGE_Try$id,KAGE_TempIDs))
   KAGE_Trials[[as.character(KAGE_CopyN)]] <- KAGE_Try[match(KAGE_TempIDs,KAGE_Try$id),KAGE_Clocks,drop=FALSE]
  }
  for(KAGE_Name in KAGE_Clocks) {
   KAGE_Values <- c(KAGE_Trials[["2"]][[KAGE_Name]],KAGE_Trials[["3"]][[KAGE_Name]])
   stopifnot(all(is.finite(KAGE_Values)),diff(range(KAGE_Values))<1e-8)
  }
  KAGE_Score <- data.frame(id=KAGE_D$ID,KAGE_Trials[["2"]][1,,drop=FALSE],row.names=NULL)
  write.csv(data.frame(Stratum=KAGE_Tag,Clock=KAGE_Clocks,Score=as.numeric(unlist(KAGE_Score[1,KAGE_Clocks],use.names=FALSE)),TemporaryCopiesAgree=TRUE),file.path(KAGE_Run,paste0(KAGE_Tag,"_Singleton_Check.csv")),row.names=FALSE)
  rm(KAGE_Temp,KAGE_Try,KAGE_Trials)
 } else {
 KAGE_Score <- tryCatch(methylclock::DNAmAge(KAGE_Met,clocks="all",toBetas=FALSE,fastImp=FALSE,normalize=FALSE,cell.count=TRUE,cell.count.reference="blood gse35069 complete",min.perc=0.8),error=function(e)e)
 }

 if(inherits(KAGE_Score,"error")) {
  KAGE_Status <- rbind(KAGE_Status,data.frame(Stratum=KAGE_Tag,N=nrow(KAGE_D),Status="FAILED",Message=conditionMessage(KAGE_Score)))
 } else {
  KAGE_Score <- as.data.frame(KAGE_Score)
  stopifnot(all(c("id",KAGE_Clocks) %in% names(KAGE_Score)),!anyDuplicated(KAGE_Score$id),setequal(KAGE_Score$id,KAGE_D$ID))
  KAGE_Score <- KAGE_Score[match(KAGE_D$ID,KAGE_Score$id),,drop=FALSE]
  for(KAGE_Name in KAGE_Clocks) {
   KAGE_j <- match(paste(KAGE_Name,KAGE_Sex,sep=":"),KAGE_Ref$Key); stopifnot(!is.na(KAGE_j))
   KAGE_Pred <- KAGE_Ref$Intercept[KAGE_j]+KAGE_Ref$Age_Slope[KAGE_j]*KAGE_D$Actual_AGE
   KAGE_Resid <- KAGE_Score[[KAGE_Name]]-KAGE_Pred
   KAGE_AllScores <- rbind(KAGE_AllScores,data.frame(ID=KAGE_D$ID,CancerType=KAGE_Cancer,Tissue=KAGE_Tissue,Gender=KAGE_Sex,Actual_AGE=KAGE_D$Actual_AGE,Clock_Type=KAGE_Name,DNAmAge=KAGE_Score[[KAGE_Name]],Predicted_Age=KAGE_Pred,EAA_Ori=KAGE_Resid,EAA=KAGE_Resid-KAGE_Center,EAD=(KAGE_Resid-KAGE_Center)/KAGE_CommonSD,Z_ClockSex=KAGE_Resid/KAGE_Ref$Residual_SD[KAGE_j],Source_Barcode=KAGE_D$Barcode,Source_Column=KAGE_D$Column_Index))
  }
  KAGE_Status <- rbind(KAGE_Status,data.frame(Stratum=KAGE_Tag,N=nrow(KAGE_D),Status="COMPUTED",Message=""))
 }
 write.csv(KAGE_Status,file.path(KAGE_Run,"Clock_Status.csv"),row.names=FALSE)
 write.csv(KAGE_Coverage,file.path(KAGE_Run,"Clock_CpG_Coverage.csv"),row.names=FALSE)
 saveRDS(KAGE_AllScores,file.path(KAGE_Run,"Scores_Checkpoint.rds"))
 rm(KAGE_Met,KAGE_Score); gc()
}
if(any(KAGE_Status$Status=="FAILED")) stop("일부 층의 clock 계산 실패: Clock_Status.csv 확인. 완료 자료로 처리하지 않습니다.")
stopifnot(!anyDuplicated(KAGE_AllScores[c("CancerType","ID","Tissue","Clock_Type")]))
write.table(KAGE_AllScores,file.path(KAGE_Run,"Corrected_Clock_Individual.txt"),sep="\t",quote=FALSE,row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(KAGE_Run,"Session_End.txt"))
writeLines("Completed",file.path(KAGE_Run,"CLOCKS_COMPLETED.txt"))
cat("01 완료:",KAGE_Run,"\n")

writeLines(KAGE_Run,file.path(KAGE_Code,"LAST_CORRECTED_PATH.txt"))

#Module 99. 정상 종료 기록 ----
writeLines(capture.output(sessionInfo()),file.path(KAGE_LogDir,"Session_End.txt"))
cat("Finished:",as.character(Sys.time()),"\n")
sink(type="message");sink();close(KAGE_LogConnection);options(error=NULL)
writeLines(as.character(Sys.time()),file.path(KAGE_LogDir,"SCRIPT_FINISHED.txt"))
