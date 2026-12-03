#Module 00. 그림 입력과 수정할 설정 ----
# 통계 모형을 재적합하지 않습니다. 기존 결과표에서 원고 그림을 다시 그립니다.
KAGE_Code <- normalizePath(Sys.getenv("KAGE_CODE_DIR", unset=getwd()), winslash="/", mustWork=TRUE)
stopifnot(file.exists(file.path(KAGE_Code,"00_Preflight.R")))
#Module 00L. 이번 v1.0.0 실행 기록 ----
KAGE_LogDir <- file.path(KAGE_Code,"Execution_Records","New_Runs",paste0("05_Draw_Figures_1_2_3_S1_",format(Sys.time(),"%Y%m%d_%H%M%S")))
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
cat("Script: 05_Draw_Figures_1_2_3_S1.R\nStarted:",as.character(Sys.time()),"\n")


KAGE_DataRoot <- readLines(file.path(KAGE_Code,"LAST_ANALYSIS_PATH.txt"),warn=FALSE) # 새 03번 결과로 바꾸려면 Analysis_... 폴더 지정
KAGE_Scenario <- "B_Restored15" # 최종 원고의 주분석
KAGE_Data <- file.path(KAGE_DataRoot,KAGE_Scenario)
KAGE_Output <- file.path(KAGE_Code,paste0("Figures_",KAGE_Scenario,"_",format(Sys.time(),"%Y%m%d_%H%M%S")))
stopifnot(dir.exists(KAGE_Data),any(file.exists(file.path(KAGE_Data,c("COMPLETED.txt","RESULT_TABLES_AVAILABLE.txt")))),!dir.exists(KAGE_Output));dir.create(KAGE_Output)
writeLines(KAGE_Data,file.path(KAGE_Output,"SOURCE_ANALYSIS_PATH.txt"))
stopifnot(requireNamespace("ggplot2",quietly=TRUE),requireNamespace("gridExtra",quietly=TRUE),capabilities("cairo"))
# 크기는 inch, 해상도는 TIFF에만 적용됩니다. PDF는 벡터로 저장합니다.
KAGE_DPI <- 1200L;KAGE_Width <- 9;KAGE_Height <- 8;KAGE_FontSize <- 10
KAGE_Font <- "sans";KAGE_PointSize <- 1.8;KAGE_LineWidth <- 0.4
KAGE_Pos <- "#2364AA";KAGE_Neg <- "#D97922"
KAGE_Normal <- "#2364AA";KAGE_Tumor <- "#C83D45"
KAGE_Clocks <- c("Horvath","Hannum","Levine","skinHorvath")
KAGE_Labels <- c("Horvath pan-tissue","Hannum","DNAm PhenoAge","Horvath Skin and Blood")
KAGE_Theme <- ggplot2::theme_bw(base_size=KAGE_FontSize,base_family=KAGE_Font)+ggplot2::theme(panel.grid=ggplot2::element_blank(),legend.position="top",plot.title=ggplot2::element_text(size=11),plot.margin=grid::unit(c(8,8,8,8),"pt"))

#Module 01. 공통 결과표 읽기 및 연결 확인 ----
TCGA_Counts <- read.delim(file.path(KAGE_Data,"Sample_Counts.txt"))
TCGA_Adjusted <- read.delim(file.path(KAGE_Data,"Adjusted_Results_All.txt"))
TCGA_Paired <- read.delim(file.path(KAGE_Data,"Paired_Results.txt"))
TCGA_Descriptive <- read.csv(file.path(KAGE_Data,"Descriptive_Contrasts.csv"))
TCGA_Primary <- TCGA_Adjusted[TCGA_Adjusted$Analysis=="Primary_LinearAge",]
TCGA_Cancers <- as.character(TCGA_Counts$Cancer)
stopifnot(!anyDuplicated(TCGA_Cancers),!anyDuplicated(TCGA_Primary[c("Cancer","Clock")]),nrow(TCGA_Primary)==4L*length(TCGA_Cancers))
stopifnot(all(is.finite(TCGA_Primary$Difference)),all(is.finite(TCGA_Primary$FDR)),setequal(TCGA_Primary$Clock,KAGE_Clocks))
if(KAGE_Scenario=="B_Restored15") {
 print(c(Specimens=sum(TCGA_Counts$N_Tumor+TCGA_Counts$N_Normal),Patients=sum(TCGA_Counts$N_Patients),Pairs=sum(TCGA_Counts$N_Pairs)))
 # 제공된 최종 자료의 기준: 6188 / 5517 / 671. 새 분석에서는 결과를 확인합니다.
}
KAGE_Figures <- list();KAGE_Dimensions <- data.frame(Name=character(),Width=numeric(),Height=numeric())

#Module 02. Figure 1 방향과 FDR 행렬 ----
TCGA_D <- TCGA_Primary
TCGA_D$Cancer <- factor(TCGA_D$Cancer,levels=rev(TCGA_Cancers))
TCGA_D$Clock <- factor(TCGA_D$Clock,levels=KAGE_Clocks,labels=c("Horvath","Hannum","PhenoAge","Skin and Blood"))
TCGA_D$Fill <- ifelse(TCGA_D$Difference>0,ifelse(TCGA_D$FDR<.05,KAGE_Pos,"#DCE9F5"),ifelse(TCGA_D$FDR<.05,KAGE_Neg,"#FBE7D3"))
TCGA_D$Label <- paste0(ifelse(TCGA_D$Difference>0,"+",ifelse(TCGA_D$Difference<0,"-","0")),ifelse(TCGA_D$FDR<.05,"*",""))
TCGA_D$TextColor <- ifelse(TCGA_D$FDR<.05,"white","black")
KAGE_Figures[["Figure1"]] <- ggplot2::ggplot(TCGA_D,ggplot2::aes(x=Clock,y=Cancer,fill=Fill))+ggplot2::geom_tile(color="white",linewidth=0.3)+ggplot2::geom_text(ggplot2::aes(label=Label,color=TextColor),size=4)+ggplot2::scale_fill_identity()+ggplot2::scale_color_identity()+ggplot2::labs(x=NULL,y=NULL,caption="+/-: sign of tissue contrast; *: FDR < .05")+KAGE_Theme+ggplot2::theme(panel.border=ggplot2::element_blank(),axis.ticks=ggplot2::element_blank())
KAGE_Dimensions <- rbind(KAGE_Dimensions,data.frame(Name="Figure1",Width=7,Height=7))

#Module 03. Figure 2 및 Figure 3 ----
# 색상은 부호, 채움은 해당 분석 FDR<.05. CI는 pointwise 95% CI입니다.
# 신뢰구간과 FDR를 다시 계산하지 않고 저장된 결과를 사용합니다.
for(KAGE_Variant in c("Primary_LinearAge","Paired")) {
 TCGA_Forest <- if(KAGE_Variant=="Paired") TCGA_Paired else TCGA_Adjusted[TCGA_Adjusted$Analysis==KAGE_Variant,]
 stopifnot(nrow(TCGA_Forest)>0,!anyDuplicated(TCGA_Forest[c("Cancer","Clock")]))
 if(any(!is.finite(TCGA_Forest$Difference)|!is.finite(TCGA_Forest$Lower95)|!is.finite(TCGA_Forest$Upper95)|!is.finite(TCGA_Forest$FDR))) stop("추정 불가 비교를 확인하십시오: ",KAGE_Variant)
 KAGE_Panels <- list()
 for(KAGE_i in seq_along(KAGE_Clocks)) {
  TCGA_D <- TCGA_Forest[TCGA_Forest$Clock==KAGE_Clocks[KAGE_i],]
  TCGA_D$Cancer <- factor(TCGA_D$Cancer,levels=rev(TCGA_Cancers[TCGA_Cancers %in% TCGA_D$Cancer]))
  TCGA_D$Direction <- ifelse(TCGA_D$Difference>0,"Positive","Negative")
  TCGA_D$PointFill <- ifelse(TCGA_D$FDR<.05,ifelse(TCGA_D$Difference>0,KAGE_Pos,KAGE_Neg),"white")
  KAGE_Panels[[KAGE_i]] <- ggplot2::ggplot(TCGA_D,ggplot2::aes(y=Cancer,color=Direction))+ggplot2::geom_vline(xintercept=0,linetype=3,color="grey60")+ggplot2::geom_segment(ggplot2::aes(x=Lower95,xend=Upper95,yend=Cancer),linewidth=KAGE_LineWidth)+ggplot2::geom_point(ggplot2::aes(x=Difference,fill=PointFill),shape=21,size=KAGE_PointSize)+ggplot2::scale_color_manual(values=c(Positive=KAGE_Pos,Negative=KAGE_Neg))+ggplot2::scale_fill_identity()+ggplot2::labs(title=paste(LETTERS[KAGE_i],KAGE_Labels[KAGE_i]),x="Tumor - adjacent normal clock score (years)",y=NULL)+KAGE_Theme+ggplot2::theme(legend.position="none")
 }
 KAGE_Name <- if(KAGE_Variant=="Paired") "Figure3" else "Figure2"
 KAGE_Figures[[KAGE_Name]] <- gridExtra::arrangeGrob(grobs=KAGE_Panels,ncol=2,top=grid::textGrob("Lines: 95% CI; filled points: FDR < .05",gp=grid::gpar(fontsize=KAGE_FontSize)))
 KAGE_Dimensions <- rbind(KAGE_Dimensions,data.frame(Name=KAGE_Name,Width=KAGE_Width,Height=KAGE_Height))
}

#Module 04. Figure S1 공통 EAD ----
KAGE_Panels <- list()
for(KAGE_i in seq_along(KAGE_Clocks)) {
 TCGA_D <- TCGA_Descriptive[TCGA_Descriptive$Scale=="EAD" & TCGA_Descriptive$Clock==KAGE_Clocks[KAGE_i],]
 stopifnot(nrow(TCGA_D)==length(TCGA_Cancers),!anyDuplicated(TCGA_D$Cancer),all(is.finite(TCGA_D$Delta)))
 TCGA_D <- TCGA_D[order(TCGA_D$Delta,TCGA_D$Cancer),];TCGA_D$Cancer <- factor(TCGA_D$Cancer,levels=TCGA_D$Cancer)
 KAGE_X <- "Mean EAD (common reference SD units)"
 KAGE_Panels[[KAGE_i]] <- ggplot2::ggplot(TCGA_D,ggplot2::aes(y=Cancer))+ggplot2::geom_vline(xintercept=0,linetype=3,color="grey60")+ggplot2::geom_segment(ggplot2::aes(x=Mean_Normal,xend=Mean_Tumor,yend=Cancer),color="grey70",linewidth=KAGE_LineWidth)+ggplot2::geom_point(ggplot2::aes(x=Mean_Normal,color="Adjacent normal"),size=KAGE_PointSize)+ggplot2::geom_point(ggplot2::aes(x=Mean_Tumor,color="Tumor"),size=KAGE_PointSize)+ggplot2::scale_color_manual(values=c("Adjacent normal"=KAGE_Normal,"Tumor"=KAGE_Tumor))+ggplot2::labs(title=paste(letters[KAGE_i],KAGE_Labels[KAGE_i]),x=KAGE_X,y=NULL,color=NULL)+KAGE_Theme
}
KAGE_Figures[["FigureS1"]] <- gridExtra::arrangeGrob(grobs=KAGE_Panels,ncol=2)
KAGE_Dimensions <- rbind(KAGE_Dimensions,data.frame(Name="FigureS1",Width=KAGE_Width,Height=KAGE_Height))

#Module 05. PDF 및 1200 dpi LZW TIFF 저장 ----
# ggsave/device는 그림 객체를 직접 렌더링합니다. PNG를 확대하지 않습니다.
for(KAGE_Name in names(KAGE_Figures)) {
 KAGE_j <- match(KAGE_Name,KAGE_Dimensions$Name)
 KAGE_W <- KAGE_Dimensions$Width[KAGE_j];KAGE_H <- KAGE_Dimensions$Height[KAGE_j]
 ggplot2::ggsave(file.path(KAGE_Output,paste0(KAGE_Name,".pdf")),plot=KAGE_Figures[[KAGE_Name]],device=grDevices::cairo_pdf,width=KAGE_W,height=KAGE_H,units="in",bg="white")
 if(requireNamespace("ragg",quietly=TRUE)) {
  ragg::agg_tiff(file.path(KAGE_Output,paste0(KAGE_Name,".tiff")),width=KAGE_W,height=KAGE_H,units="in",res=KAGE_DPI,compression="lzw",background="white")
 } else grDevices::tiff(file.path(KAGE_Output,paste0(KAGE_Name,".tiff")),width=KAGE_W,height=KAGE_H,units="in",res=KAGE_DPI,compression="lzw",type="cairo",bg="white")
 if(inherits(KAGE_Figures[[KAGE_Name]],"ggplot")) print(KAGE_Figures[[KAGE_Name]]) else {grid::grid.newpage();grid::grid.draw(KAGE_Figures[[KAGE_Name]])}
 grDevices::dev.off()
}
write.csv(transform(KAGE_Dimensions,DPI=KAGE_DPI,Width_Pixels=Width*KAGE_DPI,Height_Pixels=Height*KAGE_DPI),file.path(KAGE_Output,"Figure_Export_Settings.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(KAGE_Output,"Figure_Session.txt"))
cat("그림 저장:",KAGE_Output,"\n")

writeLines(KAGE_Output,file.path(KAGE_Code,"LAST_FIGURES_PATH.txt"))
#Module 99. 정상 종료 기록 ----
writeLines(capture.output(sessionInfo()),file.path(KAGE_LogDir,"Session_End.txt"))
cat("Finished:",as.character(Sys.time()),"\n")
sink(type="message");sink();close(KAGE_LogConnection);options(error=NULL)
writeLines(as.character(Sys.time()),file.path(KAGE_LogDir,"SCRIPT_FINISHED.txt"))
