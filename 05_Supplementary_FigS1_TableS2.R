# Supplementary Figure S1: HC vs all PD (not pain-selected PD)
# Standalone; same hospital workbook and row-alignment as Figure 2.
packages <- c('readxl','dplyr','tidyr','ggplot2','emmeans','purrr','readr','openxlsx')
missing <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) install.packages(missing)
suppressPackageStartupMessages(invisible(lapply(packages,library,character.only=TRUE)))
INPUT <- 'E:/Song/SIMOA/SIMOA_aligned_filled_indices_checked_W_AE_added.xlsx'
OUT <- 'E:/Song/SIMOA/Supplementary_FigS1_HC_PD_UPDRS3'
stopifnot(file.exists(INPUT))
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
MARKERS <- c('NfL','GFAP','UCHL1','total tau','BDNF')
a <- read_excel(INPUT,sheet='Sheet1'); b <- read_excel(INPUT,sheet='symptom'); c <- read_excel(INPUT,sheet='log')
stopifnot(nrow(a)==nrow(b),nrow(a)==nrow(c))
norm <- function(x) tolower(gsub('[. _]','',trimws(x)))
getcol <- function(d,key){ ix <- which(norm(names(d))==norm(key)); if(length(ix)!=1L) stop('Missing or ambiguous column: ',key); d[[ix]] }
num <- function(x) suppressWarnings(as.numeric(gsub(',','',trimws(as.character(x)))))
dc <- num(getcol(a,'Disease code'))
wide <- tibble(ID=seq_len(nrow(a)),Age=num(getcol(a,'Age')),Sex=factor(num(getcol(a,'Sex')),levels=c(0,1),labels=c('Female','Male')),Motor=num(getcol(b,'MD_Part III score')),Group=factor(case_when(dc==2~'HC',dc==1~'PD',TRUE~NA_character_),levels=c('HC','PD')))
for(i in seq_along(MARKERS)) wide[[MARKERS[i]]] <- num(getcol(c,c('Log NfL','Log GFAP','Log UCHL1','Log Tau','Log BDNF')[i]))
wide <- filter(wide,!is.na(Group))
qc <- wide %>% group_by(Group) %>% summarise(N=n(),N_Motor=sum(is.finite(Motor)),Motor_mean=mean(Motor,na.rm=TRUE),Motor_SD=sd(Motor,na.rm=TRUE),.groups='drop')
print(qc); write_csv(qc,file.path(OUT,'S1_Cohort_QC.csv'))
# Match counts by group name, not row order. Report mismatch without
# inventing exclusions or adding missing patients.
expected <- c(HC=37L, PD=146L)
actual <- setNames(qc$N, as.character(qc$Group))[names(expected)]
if(anyNA(actual)) stop('HC or PD group missing; check Disease code.')
qc$Expected_N <- unname(expected[as.character(qc$Group)])
qc$Difference <- qc$N - qc$Expected_N
write_csv(qc,file.path(OUT,'S1_Cohort_QC.csv'))
if(any(actual != expected)) {
 warning(paste0('Cohort differs from manuscript: HC=',actual['HC'],
 ', PD=',actual['PD'],'; expected HC=37, PD=146. ',
 'Continuing with observed cohort for QC only; reconcile before publication.'),call.=FALSE)
 OUT <- file.path(OUT,'QC_CohortMismatch')
 dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
 write_csv(qc,file.path(OUT,'S1_Cohort_QC.csv'))
}
print(qc)
if(any(qc$N_Motor==0)) stop('Part III unavailable in one group; do not impute zero.')
dat <- pivot_longer(wide,all_of(MARKERS),names_to='Marker',values_to='Value')
fit_one <- function(m,model){
 d <- filter(dat,Marker==m,is.finite(Value),is.finite(Age),!is.na(Sex))
 if(model!='AgeSex') d <- filter(d,is.finite(Motor))
 stopifnot(n_distinct(d$Group)==2)
 fit <- lm(if(model=='AgeSexMotor') Value~Group+Age+Sex+Motor else Value~Group+Age+Sex,data=d)
 if(anyNA(coef(fit))) stop('Rank-deficient model: ',m,' ',model)
 e <- contrast(emmeans(fit,~Group),method=list('PD - HC'=c(-1,1)),adjust='none')
 as_tibble(summary(e,infer=c(TRUE,TRUE),adjust='none')) %>% mutate(Marker=m,Model=model,N_HC=sum(d$Group=='HC'),N_PD=sum(d$Group=='PD'))
}
res <- map_dfr(MARKERS,function(m) map_dfr(c('AgeSex','AgeSexMotor','AgeSex_SameSample'),function(k) fit_one(m,k))) %>% group_by(Model) %>% mutate(Q=p.adjust(p.value,'BH',n=5)) %>% ungroup()
combined <- res %>% select(Marker,Model,N_HC,N_PD,estimate,lower.CL,upper.CL,p.value,Q) %>% pivot_wider(names_from=Model,values_from=c(N_HC,N_PD,estimate,lower.CL,upper.CL,p.value,Q))
desc <- dat %>% filter(is.finite(Value)) %>% group_by(Marker,Group) %>% summarise(N=n(),Mean=mean(Value),SD=sd(Value),.groups='drop')
# Table for merging former panel A into Supplementary Table S2.
tab <- desc %>% mutate(Mean_SD=sprintf('%.2f ± %.2f',Mean,SD)) %>% select(Marker,Group,Mean_SD) %>% pivot_wider(names_from=Group,values_from=Mean_SD) %>% left_join(combined,by='Marker') %>% arrange(match(Marker,MARKERS))
write_csv(res,file.path(OUT,'S1_All_Models.csv')); write_csv(tab,file.path(OUT,'TableS2_Biomarker_Combined.csv'))
write.xlsx(list(Cohort_QC=qc,Table=tab,All_Models=res,Descriptive=desc),file.path(OUT,'FigS1_TableS2_All_Results.xlsx'),overwrite=TRUE)
fmt <- function(q) if(is.na(q)) 'NA' else if(q<.001) '<0.001' else sprintf('%.3f',q)
star <- function(q) if(is.na(q)) '' else if(q<.001) '***' else if(q<.01) '**' else if(q<.05) '*' else ''
set.seed(20261213)
plots <- list()
for(m in MARKERS){
 d <- filter(dat,Marker==m,is.finite(Value)); r <- range(d$Value); span <- max(diff(r),.1)
 z <- filter(combined,Marker==m); q1 <- z$Q_AgeSex; q2 <- z$Q_AgeSexMotor
 label <- paste0('italic(q)~"',if(!is.na(q1) && q1<.001) '< 0.001' else paste0('= ',fmt(q1)),'"~"(',fmt(q2),')"')
 y <- r[2]+span*.10
 p <- ggplot(d,aes(Group,Value,fill=Group,colour=Group))+
  geom_boxplot(width=.58,outlier.shape=NA,alpha=.30,linewidth=1.05)+geom_jitter(width=.12,size=2.8,alpha=.78)+
  scale_fill_manual(values=c(HC='white',PD='#F39A8E'))+scale_colour_manual(values=c(HC='black',PD='#D9786F'))+
  labs(title=m,x=NULL,y='log10 serum concentration')+theme_classic(base_size=18)+theme(legend.position='none',plot.title=element_text(hjust=.5,face='bold'),axis.text.x=element_text(colour='black'))+
  annotate('segment',x=1,xend=2,y=y,yend=y,linewidth=.7)+annotate('segment',x=1,xend=1,y=y,yend=y-span*.035,linewidth=.7)+annotate('segment',x=2,xend=2,y=y,yend=y-span*.035,linewidth=.7)+
  annotate('text',x=1.5,y=y+span*.085,label=label,parse=TRUE,size=5.3,vjust=0)+
  annotate('text',x=1.5,y=y+span*.18,label=star(q1),size=6.5,vjust=0)+scale_y_continuous(expand=expansion(mult=c(.06,.16)))
 name <- paste0('S1_',gsub(' ','_',m)); plots[[m]] <- p
 ggsave(file.path(OUT,paste0(name,'.png')),p,width=5.5,height=5.6,dpi=600,bg='white')
 ggsave(file.path(OUT,paste0(name,'.pdf')),p,width=5.5,height=5.6,bg='white')
}
if(requireNamespace('patchwork',quietly=TRUE)){
 p <- patchwork::wrap_plots(plots,nrow=1)
 ggsave(file.path(OUT,'S1_Combined.png'),p,width=27.5,height=5.6,dpi=600,bg='white')
 ggsave(file.path(OUT,'S1_Combined.pdf'),p,width=27.5,height=5.6,bg='white')
}
print(tab,n=Inf,width=Inf)
cat('\nOutput: ',OUT,'\n',sep='')
