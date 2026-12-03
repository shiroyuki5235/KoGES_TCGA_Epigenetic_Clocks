#Module 00. 완료된 원자료 분석의 최종 KoGES 객체 읽기 ----
# 01번 VALIDATED 연결 또는 90번 완료 후 실행합니다.
# 최초 2711명 점수 파일을 읽어 2371명 최종 reference와 혼동하지 않습니다.
KAGE_Code <- normalizePath(Sys.getenv("KAGE_CODE_DIR", unset=getwd()), winslash="/", mustWork=TRUE)
stopifnot(file.exists(file.path(KAGE_Code,"00_Preflight.R")))

#Module 00L. 이번 v1.0.0 실행 기록 ----
KAGE_LogDir <- file.path(KAGE_Code,"Execution_Records","New_Runs",paste0("06_Draw_FigureS2_KoGES_",format(Sys.time(),"%Y%m%d_%H%M%S")))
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
cat("Script: 06_Draw_FigureS2_KoGES.R\nStarted:",as.character(Sys.time()),"\n")

KAGE_Raw <- readLines(file.path(KAGE_Code,"LAST_RAW_BASELINE.txt"),warn=FALSE)
stopifnot(length(KAGE_Raw)==1L,file.exists(file.path(KAGE_Raw,"RUN_REACHED_END.txt")))
KAGE_KoGES_RDS <- file.path(KAGE_Raw,"KoGES_Final_2371_Replay.rds")
if(!file.exists(KAGE_KoGES_RDS)) stop("최종 2371명 RDS가 필요합니다: ",KAGE_KoGES_RDS,". 최초 2711명 점수나 2373행 복원자료로 대체하지 마십시오. README의 Figure S2 복원 절차를 확인하십시오.")
KoGES_PlotData <- readRDS(KAGE_KoGES_RDS)
KAGE_Clocks <- c("Horvath","Hannum","Levine","skinHorvath")
stopifnot(all(c("ID","CLASS","AGE",KAGE_Clocks) %in% names(KoGES_PlotData)))
stopifnot(nrow(KoGES_PlotData)==2371L,!anyDuplicated(KoGES_PlotData$ID),all(is.finite(KoGES_PlotData$AGE)))
KoGES_PlotData$Gender <- ifelse(grepl("_M$",KoGES_PlotData$CLASS),"Male",ifelse(grepl("_F$",KoGES_PlotData$CLASS),"Female",NA))
stopifnot(!anyNA(KoGES_PlotData$Gender),sum(KoGES_PlotData$Gender=="Male")==1310L,sum(KoGES_PlotData$Gender=="Female")==1061L)
KoGES_PlotData$Cohort <- substr(KoGES_PlotData$CLASS,1,4)
stopifnot(setequal(KoGES_PlotData$Cohort,c("AS04","AS15","CT08")))
# 8 reference 회귀 계수와 일치 여부 확인. 다른 2371명 객체를 잘못 쓰지 않도록 합니다.
KAGE_Ref <- read.delim(file.path(KAGE_Raw,"Reference_Memo","KoGES_Reference_8Models.txt"))
for(KAGE_Clock in KAGE_Clocks) for(KAGE_Sex in c("Male","Female")) {
 KoGES_D <- KoGES_PlotData[KoGES_PlotData$Gender==KAGE_Sex,]
 stopifnot(all(is.finite(KoGES_D[[KAGE_Clock]])))
 KoGES_Fit <- lm(reformulate("AGE",response=KAGE_Clock),data=KoGES_D)
 KAGE_R <- KAGE_Ref[KAGE_Ref$Clock==KAGE_Clock & KAGE_Ref$Gender==KAGE_Sex,]
 stopifnot(nrow(KAGE_R)==1L,abs(coef(KoGES_Fit)[1]-KAGE_R$Intercept)<1e-5,abs(coef(KoGES_Fit)[2]-KAGE_R$Age_Slope)<1e-5,abs(sd(residuals(KoGES_Fit))-KAGE_R$Residual_SD)<1e-5)
}

#Module 01. Cohort별 산점도와 선형 추세 ----
stopifnot(requireNamespace("ggplot2",quietly=TRUE),requireNamespace("gridExtra",quietly=TRUE),capabilities("cairo"))
KAGE_DPI <- 1200L;KAGE_Width <- 9;KAGE_Height <- 6;KAGE_FontSize <- 10
KAGE_Colors <- c(AS04="#F8766D",AS15="#00BA38",CT08="#619CFF")
KAGE_Labels <- c("Horvath pan-tissue","Hannum","DNAm PhenoAge","Horvath Skin and Blood")
KAGE_Output <- file.path(KAGE_Code,paste0("FigureS2_",format(Sys.time(),"%Y%m%d_%H%M%S")))
stopifnot(!dir.exists(KAGE_Output));dir.create(KAGE_Output)
KAGE_Panels <- list()
for(KAGE_i in seq_along(KAGE_Clocks)) {
 KoGES_D <- data.frame(Age=KoGES_PlotData$AGE,DNAmAge=KoGES_PlotData[[KAGE_Clocks[KAGE_i]]],Cohort=KoGES_PlotData$Cohort)
 KAGE_Panels[[KAGE_i]] <- ggplot2::ggplot(KoGES_D,ggplot2::aes(x=Age,y=DNAmAge,color=Cohort))+ggplot2::geom_point(alpha=0.5,size=0.8)+ggplot2::geom_smooth(method="lm",formula=y~x,se=FALSE,linewidth=0.6)+ggplot2::scale_color_manual(values=KAGE_Colors)+ggplot2::labs(title=paste(letters[KAGE_i],KAGE_Labels[KAGE_i]),x="Chronological age (years)",y="DNAm age (years)")+ggplot2::theme_bw(base_size=KAGE_FontSize)+ggplot2::theme(panel.grid.minor=ggplot2::element_blank(),plot.title=ggplot2::element_text(size=11))
}
KAGE_FigureS2 <- gridExtra::arrangeGrob(grobs=KAGE_Panels,ncol=2)

#Module 02. 직접 렌더링하여 고해상도 저장 ----
ggplot2::ggsave(file.path(KAGE_Output,"FigureS2.pdf"),plot=KAGE_FigureS2,device=grDevices::cairo_pdf,width=KAGE_Width,height=KAGE_Height,units="in",bg="white")
if(requireNamespace("ragg",quietly=TRUE)) ragg::agg_tiff(file.path(KAGE_Output,"FigureS2.tiff"),width=KAGE_Width,height=KAGE_Height,units="in",res=KAGE_DPI,compression="lzw",background="white") else grDevices::tiff(file.path(KAGE_Output,"FigureS2.tiff"),width=KAGE_Width,height=KAGE_Height,units="in",res=KAGE_DPI,compression="lzw",type="cairo",bg="white")
grid::grid.newpage();grid::grid.draw(KAGE_FigureS2);grDevices::dev.off()
cat("Figure S2 저장:",KAGE_Output,"\n")

writeLines(KAGE_KoGES_RDS,file.path(KAGE_Output,"SOURCE_KOGES_PATH.txt"))
write.csv(data.frame(Name="FigureS2",Width=KAGE_Width,Height=KAGE_Height,DPI=KAGE_DPI,Width_Pixels=KAGE_Width*KAGE_DPI,Height_Pixels=KAGE_Height*KAGE_DPI),file.path(KAGE_Output,"Figure_Export_Settings.csv"),row.names=FALSE)

writeLines(KAGE_Output,file.path(KAGE_Code,"LAST_KOGES_FIGURE_PATH.txt"))

#Module 99. 정상 종료 기록 ----
writeLines(capture.output(sessionInfo()),file.path(KAGE_LogDir,"Session_End.txt"))
cat("Finished:",as.character(Sys.time()),"\n")
sink(type="message");sink();close(KAGE_LogConnection);options(error=NULL)
writeLines(as.character(Sys.time()),file.path(KAGE_LogDir,"SCRIPT_FINISHED.txt"))
