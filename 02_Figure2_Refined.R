# Figure 2: Hallym refined pain phenotypes (standalone)
# Original hospital data, grouping, palette and boxplot style retained.
# Pairwise BH across five markers within each contrast/model.
packages <- c('readxl','dplyr','tidyr','ggplot2','emmeans','purrr','readr')
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) install.packages(missing)
suppressPackageStartupMessages(invisible(lapply(packages,library,character.only=TRUE)))
INPUT <- 'E:/Song/SIMOA/SIMOA_aligned_filled_indices_checked_W_AE_added.xlsx'
OUT <- 'E:/Song/SIMOA/Fig2_Refined_Pain_Revision'
stopifnot(file.exists(INPUT))
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
MARKERS <- c('NfL','GFAP','UCHL1','total tau','BDNF')
GROUPS <- c('NP_PD','NSP_PD','PRP_PD')
a <- read_excel(INPUT,sheet='Sheet1')
b <- read_excel(INPUT,sheet='symptom')
c <- read_excel(INPUT,sheet='log')
stopifnot(nrow(a)==nrow(b),nrow(a)==nrow(c))
norm <- function(x) tolower(gsub('[. _]','',trimws(x)))
getcol <- function(d,key,last=FALSE){
  ix <- which(norm(names(d)) %in% norm(key))
  if(!length(ix)) stop('Missing column: ',paste(key,collapse='/'))
  d[[if(last) tail(ix,1) else ix[1]]]
}
num <- function(x) suppressWarnings(as.numeric(gsub(',','',trimws(as.character(x)))))
md <- num(getcol(b,'MD_1.9')); nm <- num(getcol(b,'NMSS27',TRUE)); dc <- num(getcol(a,'Disease code'))
wide <- tibble(ID=seq_len(nrow(a)),Age=num(getcol(a,'Age')),
 Sex=factor(num(getcol(a,'Sex')),levels=c(0,1),labels=c('Female','Male')),
 Motor=num(getcol(b,'MD_Part III score')),
 Group=factor(case_when(dc==1 & md==0 & nm==0 ~ 'NP_PD',dc==1 & md>=1 & nm==0 ~ 'NSP_PD',dc==1 & md>=1 & nm>0 ~ 'PRP_PD',TRUE ~ NA_character_),levels=GROUPS))
for(i in seq_along(MARKERS)) wide[[MARKERS[i]]] <- num(getcol(c,c('Log NfL','Log GFAP','Log UCHL1','Log Tau','Log BDNF')[i]))
wide <- filter(wide,!is.na(Group))
counts <- count(wide,Group,.drop=FALSE); print(counts)
write_csv(counts,file.path(OUT,'Fig2_Cohort_Counts.csv'))
if(!identical(as.integer(counts$n),c(42L,24L,27L))) stop('Refined cohort differs from manuscript (42/24/27).')
dat <- pivot_longer(wide,all_of(MARKERS),names_to='Marker',values_to='Value')
fit_marker <- function(marker,model){
 d <- filter(dat,Marker==marker,is.finite(Value),is.finite(Age),!is.na(Sex))
 if(model=='AgeSexMotor') d <- filter(d,is.finite(Motor))
 stopifnot(n_distinct(d$Group)==3)
 f <- if(model=='AgeSexMotor') Value~Group+Age+Sex+Motor else Value~Group+Age+Sex
 fit <- lm(f,data=d)
 em <- emmeans(fit,~Group)
 pw <- contrast(em,method=list('1 vs 0'=c(-1,1,0),'2 vs 0'=c(-1,0,1),'2 vs 1'=c(0,-1,1)),adjust='none')
 as_tibble(summary(pw,infer=c(TRUE,TRUE),adjust='none')) %>% mutate(Marker=marker,Model=model,N=nobs(fit))
}
pw <- map_dfr(MARKERS,function(m) bind_rows(fit_marker(m,'AgeSex'),fit_marker(m,'AgeSexMotor'))) %>% group_by(Model,contrast) %>% mutate(Q=p.adjust(p.value,'BH',n=5)) %>% ungroup()
write_csv(pw,file.path(OUT,'Fig2_Pairwise_All.csv'))
combined <- pw %>% select(Marker,contrast,Model,N,estimate,lower.CL,upper.CL,p.value,Q) %>% pivot_wider(names_from=Model,values_from=c(N,estimate,lower.CL,upper.CL,p.value,Q))
write_csv(combined,file.path(OUT,'Fig2_Pairwise_Combined.csv'))
print(combined,n=Inf,width=Inf)
fill <- c(NP_PD='#648FFF',NSP_PD='#F2B134',PRP_PD='#D94F4F')
outline <- c(NP_PD='#648FFF',NSP_PD='#C98A00',PRP_PD='#B52E31')
labels <- c(NP_PD='No pain',NSP_PD='Nonspecific pain',PRP_PD='Probable PD-related pain')
fmt <- function(q) if(q<0.001) '<0.001' else sprintf('%.3f',q)
set.seed(20261213)
for(m in MARKERS){
 d <- filter(dat,Marker==m,is.finite(Value))
 r <- range(d$Value); span <- max(diff(r),0.1)
 ann <- filter(combined,Marker==m,Q_AgeSex<0.05) %>% mutate(x1=case_when(contrast=='2 vs 1'~2,TRUE~1),x2=case_when(contrast=='1 vs 0'~2,TRUE~3)) %>% arrange(x1,x2)
 if(nrow(ann)){
  ann$y <- r[2]+span*(0.10+0.30*(seq_len(nrow(ann))-1))
  ann$star <- case_when(ann$Q_AgeSex < 0.001 ~ "***", ann$Q_AgeSex < 0.01 ~ "**", ann$Q_AgeSex < 0.05 ~ "*", TRUE ~ "")
  ann$label <- vapply(seq_len(nrow(ann)),function(i){
   q1 <- ann$Q_AgeSex[i]; q2 <- ann$Q_AgeSexMotor[i]
   paste0('italic(q)',if(q1<0.001) '~"< 0.001"' else paste0('~"= ',fmt(q1),'"'),'~"(',fmt(q2),')"')
  },character(1))
 }
 p <- ggplot(d,aes(Group,Value,fill=Group,colour=Group))+
  geom_boxplot(width=.58,outlier.shape=NA,alpha=.30,linewidth=1.05)+
  geom_jitter(width=.12,size=2.8,alpha=.78)+
  scale_fill_manual(values=fill,drop=FALSE)+scale_colour_manual(values=outline,drop=FALSE)+
  scale_x_discrete(labels=labels,drop=FALSE)+
  labs(title=m,x=NULL,y='log10 serum concentration')+
  theme_classic(base_size=18)+theme(legend.position='none',plot.title=element_text(hjust=.5,face='bold'),axis.text.x=element_text(angle=35,hjust=1,colour='black'))
 if(nrow(ann)){
  p <- p+geom_segment(data=ann,aes(x=x1,xend=x2,y=y,yend=y),inherit.aes=FALSE,colour='black',linewidth=.7)+
   geom_segment(data=ann,aes(x=x1,xend=x1,y=y,yend=y-span*.035),inherit.aes=FALSE,colour='black',linewidth=.7)+
   geom_segment(data=ann,aes(x=x2,xend=x2,y=y,yend=y-span*.035),inherit.aes=FALSE,colour='black',linewidth=.7)+
   geom_text(data=ann,aes(x=(x1+x2)/2,y=y+span*.085,label=label),parse=TRUE,inherit.aes=FALSE,colour='black',size=5.3,vjust=0)+
   geom_text(data=ann,aes(x=(x1+x2)/2,y=y+span*.18,label=star),inherit.aes=FALSE,colour='black',size=6.5,vjust=0)
 }
 p <- p+scale_y_continuous(expand=expansion(mult=c(.06,.16)))
 name <- paste0('Fig2_',gsub(' ','_',m))
 ggsave(file.path(OUT,paste0(name,'.png')),p,width=5.5,height=5.6,dpi=600,bg='white')
 ggsave(file.path(OUT,paste0(name,'.pdf')),p,width=5.5,height=5.6,bg='white')
}
cat('\nOutput: ',OUT,'\n',sep='')
