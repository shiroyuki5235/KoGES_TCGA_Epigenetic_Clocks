#Module 00. 경로와 환경 ----
KAGE_Code <- normalizePath(Sys.getenv("KAGE_CODE_DIR", unset=getwd()), winslash="/", mustWork=TRUE)
stopifnot(file.exists(file.path(KAGE_Code,"00_Preflight.R")))

#Module 00L. 이번 v1.0.0 실행 기록 ----
KAGE_LogDir <- file.path(KAGE_Code,"Execution_Records","New_Runs",paste0("08_Collect_Final_Outputs_",format(Sys.time(),"%Y%m%d_%H%M%S")))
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
cat("Script: 08_Collect_Final_Outputs.R\nStarted:",as.character(Sys.time()),"\n")

stopifnot(dir.exists(KAGE_Code))
#Module 01. 최종 원고 표와 그림 확인 ----
KAGE_Tables <- readLines(file.path(KAGE_Code,"LAST_TABLES_PATH.txt"),warn=FALSE)
KAGE_Figures <- readLines(file.path(KAGE_Code,"LAST_FIGURES_PATH.txt"),warn=FALSE)
KAGE_S2 <- readLines(file.path(KAGE_Code,"LAST_KOGES_FIGURE_PATH.txt"),warn=FALSE)
stopifnot(length(KAGE_Tables)==1L,length(KAGE_Figures)==1L,length(KAGE_S2)==1L)
KAGE_TableNames <- c("Table1_Sample_Counts.csv","Table2_Direction_Summary.csv","TableS1_Age_Sex_Distribution.csv","TableS2_Adjusted_Results.csv","TableS3_Paired_Results.csv","TableS4a_SplineAge.csv","TableS4b_BRCA_Female.csv","TableS5_KoGES_Reference.csv","TableS5_Scaling_Constants.csv","TableS6_Scenario_Summary.csv","TableS7_Expanded_Results.csv")
KAGE_TableFiles <- file.path(KAGE_Tables,KAGE_TableNames)
KAGE_FigureNames <- as.vector(outer(c("Figure1","Figure2","Figure3","FigureS1"),c(".pdf",".tiff"),paste0))
KAGE_FigureFiles <- c(file.path(KAGE_Figures,KAGE_FigureNames),
                     file.path(KAGE_S2,c("FigureS2.pdf","FigureS2.tiff")))
stopifnot(all(file.exists(c(KAGE_TableFiles,KAGE_FigureFiles))))

#Module 02. 번호에 맞춰 제출 파일 복사 ----
KAGE_Output <- file.path(KAGE_Code,paste0("Submission_",format(Sys.time(),"%Y%m%d_%H%M%S")))
stopifnot(!dir.exists(KAGE_Output));dir.create(KAGE_Output)
dir.create(file.path(KAGE_Output,"Tables"));dir.create(file.path(KAGE_Output,"Figures"))
stopifnot(all(file.copy(KAGE_TableFiles,file.path(KAGE_Output,"Tables"))),
          all(file.copy(KAGE_FigureFiles,file.path(KAGE_Output,"Figures"))))
#Module 03. 산출물 목록과 실행환경 ----
KAGE_Files <- list.files(KAGE_Output,recursive=TRUE,full.names=TRUE)
write.csv(data.frame(File=substring(KAGE_Files,nchar(KAGE_Output)+2L),Bytes=file.info(KAGE_Files)$size,MD5=unname(tools::md5sum(KAGE_Files))),file.path(KAGE_Output,"Output_Manifest.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(KAGE_Output,"Collection_Session.txt"))
cat("결과 모음:",KAGE_Output,"\n")

#Module 99. 정상 종료 기록 ----
writeLines(capture.output(sessionInfo()),file.path(KAGE_LogDir,"Session_End.txt"))
cat("Finished:",as.character(Sys.time()),"\n")
sink(type="message");sink();close(KAGE_LogConnection);options(error=NULL)
writeLines(as.character(Sys.time()),file.path(KAGE_LogDir,"SCRIPT_FINISHED.txt"))
