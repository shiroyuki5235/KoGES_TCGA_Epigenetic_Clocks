#Module 00. 경로와 환경 ----
KAGE_Code <- normalizePath(Sys.getenv("KAGE_CODE_DIR", unset=getwd()), winslash="/", mustWork=TRUE)
stopifnot(file.exists(file.path(KAGE_Code,"00_Preflight.R")))
KAGE_Bundle <- Sys.getenv("KAGE_BUNDLE", unset=dirname(KAGE_Code))

#Module 00L. 이번 v1.0.0 실행 기록 ----
KAGE_LogDir <- file.path(KAGE_Code,"Execution_Records","New_Runs",paste0("00_Preflight_",format(Sys.time(),"%Y%m%d_%H%M%S")))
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
cat("Script: 00_Preflight.R\nStarted:",as.character(Sys.time()),"\n")

stopifnot(dir.exists(KAGE_Code))
KAGE_Mode <- "RAW_FULL" # FIGURES / ANALYSIS / RAW_FULL
KAGE_Output <- file.path(KAGE_Code,paste0("Preflight_",format(Sys.time(),"%Y%m%d_%H%M%S")))
stopifnot(!dir.exists(KAGE_Output));dir.create(KAGE_Output)
#Module 01. 모든 R 파일 구문 확인 ----
KAGE_RFiles <- list.files(KAGE_Code,pattern="[.]R$",full.names=TRUE)
KAGE_Syntax <- data.frame()
for(KAGE_File in KAGE_RFiles) {
 KAGE_Error <- tryCatch({parse(KAGE_File,encoding="UTF-8");""},error=function(e) conditionMessage(e))
 KAGE_Syntax <- rbind(KAGE_Syntax,data.frame(File=basename(KAGE_File),Parse_OK=!nzchar(KAGE_Error),Error=KAGE_Error))
}
write.csv(KAGE_Syntax,file.path(KAGE_Output,"Syntax_Check.csv"),row.names=FALSE)
stopifnot(all(KAGE_Syntax$Parse_OK))
#Module 02. 기존 라이브러리와 버전 기록; 자동 설치/업데이트 없음 ----
KAGE_Packages <- c("ggplot2","gridExtra")
if(KAGE_Mode %in% c("ANALYSIS","RAW_FULL")) KAGE_Packages <- unique(c(KAGE_Packages,"data.table","methylclock","lme4","lmerTest","clubSandwich"))
if(KAGE_Mode=="RAW_FULL") KAGE_Packages <- unique(c(KAGE_Packages,"dplyr","tidyr","minfi","mice","mediation","pheatmap","readxl","ggvenn","viridis","ggpubr"))
KAGE_Versions <- data.frame(Package=KAGE_Packages,Version=vapply(KAGE_Packages,function(z) if(requireNamespace(z,quietly=TRUE)) as.character(packageVersion(z)) else NA_character_,character(1)))
write.csv(KAGE_Versions,file.path(KAGE_Output,"Package_Versions.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(KAGE_Output,"SessionInfo.txt"))
stopifnot(!anyNA(KAGE_Versions$Version),capabilities("cairo"))
if(KAGE_Mode %in% c("ANALYSIS","RAW_FULL") && as.character(packageVersion("methylclock"))!="1.18.0") stop("검증 환경 methylclock 1.18.0과 다릅니다.")
if(KAGE_Mode=="RAW_FULL") stopifnot(dir.exists(file.path(KAGE_Bundle,"Input_20261116")))
print(KAGE_Versions)
writeLines("Syntax/environment check only; not a new analysis validation.",file.path(KAGE_Output,"PREFLIGHT_ONLY.txt"))

#Module 99. 정상 종료 기록 ----
writeLines(capture.output(sessionInfo()),file.path(KAGE_LogDir,"Session_End.txt"))
cat("Finished:",as.character(Sys.time()),"\n")
sink(type="message");sink();close(KAGE_LogConnection);options(error=NULL)
writeLines(as.character(Sys.time()),file.path(KAGE_LogDir,"SCRIPT_FINISHED.txt"))
