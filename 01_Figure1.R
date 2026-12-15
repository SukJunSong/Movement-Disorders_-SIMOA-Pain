# Figure 1: Hallym conventional pain phenotypes (standalone)
# Original hospital data, grouping, palette and boxplot style retained.
# Pairwise BH across five markers within each contrast/model.
packages <- c('readxl','dplyr','tidyr','ggplot2','emmeans','purrr','readr')
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) install.packages(missing)
suppressPackageStartupMessages(invisible(lapply(packages,library,character.only=TRUE)))
INPUT <- 'E:/Song/SIMOA/SIMOA_aligned_filled_indices_checked_W_AE_added.xlsx'
OUT <- 'E:/Song/SIMOA/Fig1_Conventional_Pain_Revision'
stopifnot(file.exists(INPUT))
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
MARKERS <- c('NfL','GFAP','UCHL1','total tau','BDNF')
GROUPS <- c('HC','NP_PD','P_PD')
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
md <- num(getcol(b,'MD_1.9')); dc <- num(getcol(a,'Disease code'))
wide <- tibble(ID=seq_len(nrow(a)),Age=num(getcol(a,'Age')),
 Sex=factor(num(getcol(a,'Sex')),levels=c(0,1),labels=c('Female','Male')),
 Motor=num(getcol(b,'MD_Part III score')),
 Group=factor(case_when(dc==2 ~ 'HC',dc==1 & md==0 ~ 'NP_PD',dc==1 & md>=1 ~ 'P_PD',TRUE ~ NA_character_),levels=GROUPS))
for(i in seq_along(MARKERS)) wide[[MARKERS[i]]] <- num(getcol(c,c('Log NfL','Log GFAP','Log UCHL1','Log Tau','Log BDNF')[i]))
wide <- filter(wide,!is.na(Group))
counts <- count(wide,Group,.drop=FALSE); print(counts)
write_csv(counts,file.path(OUT,'Fig1_Cohort_Counts.csv'))
if(!identical(as.integer(counts$n),c(37L,63L,71L))) stop('Conventional cohort differs from manuscript (37/63/71).')
dat <- pivot_longer(wide,all_of(MARKERS),names_to='Marker',values_to='Value')
fit_marker <- function(marker,model){
 d <- filter(dat,Marker==marker,is.finite(Value),is.finite(Age),!is.na(Sex))
 if(model=='AgeSexMotor') d <- filter(d,is.finite(Motor))
 if(n_distinct(d$Group)!=3) stop('Missing group in ',marker,' ',model,'; check measured Part III values.')
 stopifnot(n_distinct(d$Group)==3)
 f <- if(model=='AgeSexMotor') Value~Group+Age+Sex+Motor else Value~Group+Age+Sex
 fit <- lm(f,data=d)
 if(anyNA(coef(fit))) stop('Rank-deficient model: ',marker,' ',model)
 em <- emmeans(fit,~Group)
 pw <- contrast(em,method=list('1 vs 0'=c(-1,1,0),'2 vs 0'=c(-1,0,1),'2 vs 1'=c(0,-1,1)),adjust='none')
 as_tibble(summary(pw,infer=c(TRUE,TRUE),adjust='none')) %>% mutate(Marker=marker,Model=model,N=nobs(fit))
}
pw <- map_dfr(MARKERS,function(m) bind_rows(fit_marker(m,'AgeSex'),fit_marker(m,'AgeSexMotor'))) %>% group_by(Model,contrast) %>% mutate(Q=p.adjust(p.value,'BH',n=5)) %>% ungroup()
write_csv(pw,file.path(OUT,'Fig1_Pairwise_All.csv'))
combined <- pw %>% select(Marker,contrast,Model,N,estimate,lower.CL,upper.CL,p.value,Q) %>% pivot_wider(names_from=Model,values_from=c(N,estimate,lower.CL,upper.CL,p.value,Q))
write_csv(combined,file.path(OUT,'Fig1_Pairwise_Combined.csv'))
print(combined,n=Inf,width=Inf)
fill <- c(HC='#E8E8E8',NP_PD='#8FB1FF',P_PD='#F39A8E')
outline <- c(HC='#8F8F8F',NP_PD='#6E92E6',P_PD='#D9786F')
labels <- c(HC='HC',NP_PD='PD without pain',P_PD='PD with pain')
fmt <- function(q) if(is.na(q)) "NA" else if(q<0.001) '<0.001' else sprintf('%.3f',q)
set.seed(20261213)
plots <- list()
spacing_qc <- list()
for(m in MARKERS){
 d <- filter(dat,Marker==m,is.finite(Value))
 r <- range(d$Value); span <- diff(r); if(span <= 0) span <- 0.1
 ann <- filter(combined,Marker==m,Q_AgeSex<0.05) %>% mutate(x1=case_when(contrast=='2 vs 1'~2,TRUE~1),x2=case_when(contrast=='1 vs 0'~2,TRUE~3)) %>% arrange(x1,x2)
 # Fixed fractions of the FINAL visible panel height, not raw data range.
 # Common panel fractions: bracket -> q centre 7%; q -> star centre 7%.
 n_ann <- nrow(ann)
 if(n_ann){
  bottom_fraction <- 0.035
  first_gap <- 0.075
  bracket_step <- 0.250
  top_fraction <- 0.20
  data_fraction <- 1 - bottom_fraction - first_gap -
    bracket_step * (n_ann - 1) - top_fraction
  stopifnot(data_fraction > 0)
  panel_span <- span / data_fraction
  lower_limit <- r[1] - bottom_fraction * panel_span
  upper_limit <- lower_limit + panel_span
  q_gap <- 0.070 * panel_span
  star_gap <- 0.140 * panel_span
  cap_len <- 0.015 * panel_span
  ann$y <- r[2] + panel_span * (first_gap + bracket_step * (seq_len(n_ann)-1))
  # Store every coordinate inside the layer data: no loop variables in aes().
  ann$x_mid <- (ann$x1 + ann$x2)/2
  ann$y_cap <- ann$y - cap_len
  ann$y_q <- ann$y + q_gap
  ann$y_star <- ann$y + star_gap
  stopifnot(all(ann$y_star < upper_limit), all(ann$y_cap > lower_limit))
  spacing_qc[[m]] <- data.frame(Marker=m, contrast=ann$contrast, bracket=(ann$y-lower_limit)/panel_span, q=(ann$y_q-lower_limit)/panel_span, star=(ann$y_star-lower_limit)/panel_span, gap_bracket_q=(ann$y_q-ann$y)/panel_span, gap_q_star=(ann$y_star-ann$y_q)/panel_span)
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
  theme_classic(base_size=18)+theme(legend.position='none',plot.title=element_text(hjust=.5,face='bold'),axis.text.x=element_text(angle=30,hjust=1,colour='black',face='bold'))
 if(nrow(ann)){
  p <- p+geom_segment(data=ann,aes(x=x1,xend=x2,y=y,yend=y),inherit.aes=FALSE,colour='black',linewidth=.7)+
   geom_segment(data=ann,aes(x=x1,xend=x1,y=y,yend=y_cap),inherit.aes=FALSE,colour='black',linewidth=.7)+
   geom_segment(data=ann,aes(x=x2,xend=x2,y=y,yend=y_cap),inherit.aes=FALSE,colour='black',linewidth=.7)+
   geom_text(data=ann,aes(x=x_mid,y=y_q,label=label),parse=TRUE,inherit.aes=FALSE,colour='black',size=5.3,vjust=.5)+
   geom_text(data=ann,aes(x=x_mid,y=y_star,label=star),inherit.aes=FALSE,colour='black',size=6.5,vjust=.5)
 }
 if(n_ann){
  p <- p + scale_y_continuous(expand=expansion(mult=c(0,0))) +
    coord_cartesian(ylim=c(lower_limit,upper_limit), clip="on")
 } else {
  p <- p + scale_y_continuous(expand=expansion(mult=c(.06,.16)))
 }
 plots[[m]] <- p
 name <- paste0('Fig1_',gsub(' ','_',m))
 ggsave(file.path(OUT,paste0(name,'.png')),p,width=5.5,height=5.6,dpi=600,bg='white')
 ggsave(file.path(OUT,paste0(name,'.pdf')),p,width=5.5,height=5.6,bg='white')
}
if(requireNamespace('patchwork',quietly=TRUE)){
 p_all <- patchwork::wrap_plots(plots,nrow=1)
 ggsave(file.path(OUT,'Fig1_Combined.png'),p_all,width=27.5,height=5.6,dpi=600,bg='white')
 ggsave(file.path(OUT,'Fig1_Combined.pdf'),p_all,width=27.5,height=5.6,bg='white')
}
write_csv(bind_rows(spacing_qc),file.path(OUT,'Fig1_Annotation_Spacing_QC.csv'))
cat('\nOutput: ',OUT,'\n',sep='')
