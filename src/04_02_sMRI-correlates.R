################################################################################
################################################################################
rm(list = ls());gc()
device <- ifelse(grepl("/LSS/", system("cd &pwd", intern = T)), "IDAS", "argon")
source(paste0(ifelse(device == "IDAS", "~/LSS", "/Dedicated"),"/jmichaelson-wdata/msmuhammad/msmuhammad-source.R"))
################################################################################
################################################################################
project.dir <- correct_path("/Dedicated/jmichaelson-wdata/msmuhammad/git-repo/language-cognition-components")
setwd(project.dir)
################################################################################
################################################################################
# 0. DATA LOADING
################################################################################
################################################################################
load("data/derivatives/ages-sex-corrected-sMRI.rda")

fig.dir <- paste0(project.dir,"/figs/rgcca_results/")
data.dir <- paste0(project.dir,"/data/derivatives/rgcca-results/")

results <- read_rds(paste0(data.dir,"lang-cog-shared-and-specific-components.rds"))
lang.cog.c <- (results$components)[,-c(2,3)] %>%
  rename_at(.vars = vars(contains("lang_specific")),.funs=function(x)sub("lang_specific","language-specific",x))%>%
  rename_at(.vars = vars(contains("cog_specific")),.funs=function(x)sub("cog_specific","cognition-specific",x))%>%
  rename("shared language-cognition CC1"=lang_cog_CC1_sum)

################################################################################
################################################################################
# 1. CORRELATION WITH VOLUMETRICS
################################################################################
################################################################################
m123 <- inner_join(sMRI.resid$vols,lang.cog.c[,c(1:4,11)])
corr.table(m123[,-1],"spearman") %>%
  filter(V1 %in% colnames(lang.cog.c), V2 %in% colnames(sMRI.resid$vol)) %>%
  mutate(type=ifelse(grepl("ctx",V2),"ctx",""),
         hemisphere = case_when(grepl("left|lh-",V2)~"LH",grepl("right|rh-",V2)~"RH",T~""),
         V2=str_replace_all(sub("ctx-","",V2),"-|_", " "),
         V2=sub("lh |rh |left |right ","",V2),
         V1=factor(V1,colnames(lang.cog.c))) %>%
  ggplot(aes(V1,V2,fill=r,label=case_when(FDR<0.05~"*",pval<0.05~small.circle,T~"")))+
  geom_tile()+my.guides+redblu.col.gradient.2()+
  geom_text() + bw.theme+ theme(axis.text.x.bottom = element_text(angle=90,hjust=1,vjust=0.5))+
  ggh4x::facet_nested(rows=vars(type,hemisphere),scales="free",space="free",
                      nest_line = element_line(linewidth=0.6),solo_line = T)+
  null_labs+labs(caption=paste0("n(samples): ", nrow(m123),"\n",
                                "divided by total intracranial volume\nThen, corrected for age and sex effects"))
ggsave2(paste0(fig.dir,"PCs-to-select-volumetrics.pdf"),3,16)

################################################################################
################################################################################
# 2. CORRELATION WITH T1T2
################################################################################
################################################################################
m124 <- inner_join(sMRI.resid$t1t2,lang.cog.c[,c(1:4,11)])
corr.table(m124[,-1],"spearman") %>%
  filter(V1 %in% colnames(lang.cog.c), V2 %in% colnames(sMRI.resid$t1t2)) %>%
  mutate(type=ifelse(grepl("ctx",V2),"ctx",""),
         hemisphere = case_when(grepl("left|lh-",V2)~"LH",grepl("right|rh-",V2)~"RH",T~""),
         V2=str_replace_all(sub("ctx-","",V2),"-|_", " "),
         V2=sub("lh |rh |left |right ","",V2),
         V1=factor(V1,colnames(lang.cog.c))) %>%
  ggplot(aes(V1,V2,fill=r,label=case_when(FDR<0.05~"*",pval<0.05~small.circle,T~"")))+
  geom_tile()+my.guides+redblu.col.gradient.2()+
  geom_text() + bw.theme+ theme(axis.text.x.bottom = element_text(angle=90,hjust=1,vjust=0.5))+
  ggh4x::facet_nested(rows=vars(type,hemisphere),scales="free",space="free",
                      nest_line = element_line(linewidth=0.6),solo_line = T)+
  null_labs+labs(caption=paste0("n(samples): ", nrow(m124),"\n",
                                "median corrected for age and sex effects"))
ggsave2(paste0(fig.dir,"PCs-to-select-T1T2.pdf"),3,16)

################################################################################
################################################################################
# 1. CORRELATION WITH CORTICAL THICKNESS
################################################################################
################################################################################
m125 <- inner_join(sMRI.resid$sa.st,lang.cog.c[,c(1:4,11)])
corr.table(m125[,-1],"spearman") %>%
  filter(V1 %in% colnames(lang.cog.c), V2 %in% colnames(sMRI.resid$sa.st)) %>%
  mutate(type=ifelse(grepl("ctx",V2),"ctx",""),
         hemisphere = case_when(grepl("left|lh-",V2)~"LH",grepl("right|rh-",V2)~"RH",T~""),
         V2=str_replace_all(sub("ctx-","",V2),"-|_", " "),
         V2=sub("lh |rh |left |right ","",V2),
         V1=factor(V1,colnames(lang.cog.c))) %>%
  ggplot(aes(V1,V2,fill=r,label=case_when(FDR<0.05~"*",pval<0.05~small.circle,T~"")))+
  geom_tile()+my.guides+redblu.col.gradient.2()+
  geom_text() + bw.theme+ theme(axis.text.x.bottom = element_text(angle=90,hjust=1,vjust=0.5))+
  ggh4x::facet_nested(rows=vars(type,hemisphere),scales="free",space="free",
                      nest_line = element_line(linewidth=0.6),solo_line = T)+
  null_labs+labs(caption=paste0("n(samples): ", nrow(m125),"\n",
                                "thickness corrected for age and sex effects"))
ggsave2(paste0(fig.dir,"PCs-to-select-thickness.pdf"),3,16)

################################################################################
################################################################################