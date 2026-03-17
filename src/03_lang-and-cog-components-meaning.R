################################################################################
################################################################################
rm(list = ls());gc()
device <- ifelse(grepl("/LSS/", system("cd &pwd", intern = T)), "IDAS", "argon")
source(paste0(ifelse(device == "IDAS", "~/LSS", "/Dedicated"),"/jmichaelson-wdata/msmuhammad/msmuhammad-source.R"))
showtext::showtext_auto()
################################################################################
################################################################################
project.dir <- correct_path("/Dedicated/jmichaelson-wdata/msmuhammad/git-repo/language-cognition-components")
setwd(project.dir)
################################################################################
################################################################################
# 0. LOADING DATA
################################################################################
################################################################################
load("data/derivatives/ages-sex-corrected-cog-and-lang.rda")
categ.df <- read_rds("/wdata/msmuhammad/projects/RPOE/shared_data/data/vars-categories.rds")

fig.dir <- paste0(project.dir,"/figs/rgcca_results/")
data.dir <- paste0(project.dir,"/data/derivatives/rgcca-results/")

results <- read_rds(paste0(data.dir,"lang-cog-shared-and-specific-components.rds"))
lang.cog.c <- (results$components)[,-c(2,3)] %>%
  rename_at(.vars = vars(contains("lang_specific")),.funs=function(x)sub("lang_specific","language-specific",x))%>%
  rename_at(.vars = vars(contains("cog_specific")),.funs=function(x)sub("cog_specific","cognition-specific",x))%>%
  rename("shared language-cognition CC1"=lang_cog_CC1_sum)
################################################################################
################################################################################
# 1. CORRELATION BETWEEN LANGUAGE AND COGNITION COMPONENTS TO FEATURES
################################################################################
################################################################################
## cognition wise
m123 <- inner_join(lang.cog.c[,c(1:2,11)], all.resid$cog)
corr.table(m123[,-1],"spearman") %>%
  filter(!V1 %in% colnames(lang.cog.c),V2 %in% colnames(lang.cog.c)) %>%
  mutate(FDR = p.adjust(pval,"fdr"),V2=factor(V2,colnames(lang.cog.c))) %>%
  left_join(categ.df %>% rename(V1 = feature) %>% mutate(V1=sub("_age_corrected_standard_score","_NIH",V1))) %>%
  ggplot(aes(V2,feature_clean,fill=r,label=case_when(FDR<0.05~"*",pval<0.05~small.circle,T~"")))+
  geom_tile()+redblu.col.gradient.2()+my.guides+geom_text()+
  ggh4x::facet_grid2(rows = vars(cat),scales="free",space="free")+
  bw.theme+labs(x="",y="")+theme(axis.text.x.bottom = element_text(angle=90,hjust=1,vjust=0.5))
ggsave2(paste0(fig.dir,"PCs-to-cognition.pdf"),4,6)

## language wise
m124 <- inner_join(lang.cog.c[,c(1:4)], all.resid$language)
corr.table(m124[,-1],"spearman") %>%
  filter(!V1 %in% colnames(lang.cog.c),V2 %in% colnames(lang.cog.c)) %>%
  mutate(FDR = p.adjust(pval,"fdr"),V2=factor(V2,colnames(lang.cog.c)),
         task = sub("___.*","",V1), feature = sub(".*___","", V1),
         V1 = sub(".*___","",V1)) %>%
  left_join(categ.df %>% rename(V1 = feature)) %>%
  ggplot(aes(V2,feature_clean,fill=r,label=case_when(FDR<0.05~"*",pval<0.05~small.circle,T~"")))+
  geom_tile()+redblu.col.gradient.2()+my.guides+geom_text()+
  ggh4x::facet_nested(rows = vars(task,cat),scales="free",space="free",
                      nest_line=element_line(linewidth = 0.6))+
  bw.theme+labs(x="",y="")+theme(axis.text.x.bottom = element_text(angle=90,hjust=1,vjust=0.5),
                                 strip.text.y.right = element_text(angle=0))
ggsave2(paste0(fig.dir,"PCs-to-language.pdf"),7,30)

## language
psvc <- read_rds("/wdata/msmuhammad/projects/RPOE/language/data/derivatives/PSVC-USE-THIS.rds")
psvc$clean_tx %>% filter(te_id %in% paste0("2E_",c("060","048","133","085"))) %>%
  group_by(te_id,prompt) %>% arrange(start)%>% mutate(order=c(1:n())) %>% ungroup() %>% 
  mutate(participant = case_when(te_id=="2E_133"~"H1",te_id=="2E_085"~"H2",
                                 te_id=="2E_060"~"L1",te_id=="2E_048"~"L2")) %>%
  ggplot(aes(start,order,color=participant,label=response, group=participant))+
  geom_line()+ggrepel::geom_text_repel(max.overlaps = 4,angle=90,vjust=0.5,size=3,show.legend = F)+
  scale_color_manual(values = palette.1)+
  facet_wrap(~prompt,scales="free")+
  bw.theme
ggsave2(paste0(fig.dir,"lang-PC1-examples.pdf"),14,10)

psvc$clean_tx %>% filter(te_id %in% paste0("2E_",c("062","090","059","123"))) %>%
  group_by(te_id,prompt) %>% arrange(start)%>% mutate(order=c(1:n())) %>% ungroup() %>% 
  mutate(participant = case_when(te_id=="2E_062"~"H1",te_id=="2E_090"~"H2",
                                 te_id=="2E_059"~"L1",te_id=="2E_123"~"L2")) %>%
  ggplot(aes(start,order,color=participant,label=response, group=participant))+
  geom_line()+ggrepel::geom_text_repel(max.overlaps = 4,angle=90,vjust=0.5,size=3,show.legend = F)+
  scale_color_manual(values = palette.1)+
  facet_wrap(~prompt,scales="free")+
  bw.theme
ggsave2(paste0(fig.dir,"lang-PC2-examples.pdf"),14,10)

################################################################################
################################################################################
# 2. SAVE STATS TABLES
################################################################################
################################################################################
## stats tables
m0 <- inner_join(lang.cog.c, all.resid$cog) %>% inner_join(all.resid$language)
library(gtsummary);library(gt)
library(broom.helpers)

gtsave(as_gt(m0 %>%
               tbl_uvregression(method = glm, y = `shared language-cognition CC1`,
                                include = colnames(all.resid$cog)[-1],
                                pvalue_fun = label_style_pvalue(digits = 2)) %>%
               add_global_p() %>% add_q() %>% 
               bold_p(t = 0.10, q = TRUE) %>% bold_labels() %>%
               modify_caption(caption = "shared language-cognition CC1")), 
       filename = "shared-to-cog-stats.html",path = fig.dir)

gtsave(as_gt(m0 %>%
               tbl_uvregression(method = glm, y = `cognition-specific.PC1`,
                                include = colnames(all.resid$cog)[-1],
                                pvalue_fun = label_style_pvalue(digits = 2)) %>%
               add_global_p() %>% add_q() %>% 
               bold_p(t = 0.10, q = TRUE) %>% bold_labels() %>%
               modify_caption(caption = "cognition-specific PC1")), 
       filename = "cogPC1-to-cog-stats.html",path = fig.dir)

gtsave(as_gt(m0 %>%
               tbl_uvregression(method = glm, y = `language-specific.PC1`,
                                include = colnames(all.resid$cog)[-1],
                                pvalue_fun = label_style_pvalue(digits = 2)) %>%
               add_global_p() %>% add_q() %>% 
               bold_p(t = 0.10, q = TRUE) %>% bold_labels() %>%
               modify_caption(caption = "language-specific PC1")), 
       filename = "langPC1-to-cog-stats.html",path = fig.dir)

gtsave(as_gt(m0 %>%
               tbl_uvregression(method = glm, y = `language-specific.PC2`,
                                include = colnames(all.resid$cog)[-1],
                                pvalue_fun = label_style_pvalue(digits = 2)) %>%
               add_global_p() %>% add_q() %>% 
               bold_p(t = 0.10, q = TRUE) %>% bold_labels() %>%
               modify_caption(caption = "language-specific PC2")), 
       filename = "langPC2-to-cog-stats.html",path = fig.dir)


## save tables for components to language
registerDoMC(6)
lang.pc.corr.res <- foreach(li = 35:ncol(m0), .combine = rbind) %dopar% {
  lang.var <- colnames(m0)[li]
  
  foreach(vi = c(2:4,11), .combine = rbind) %dopar% {
    comp.var <- colnames(m0)[vi]
    coefs_table(lm(m0[,vi]~m0[,li]))[-1,] %>%
      mutate(x = lang.var, y = comp.var) %>% relocate(y) %>%
      mutate(feature = sub(".*___","",x),task = sub("___.*","",x))%>%
      mutate(task = case_when(task=="COWAT"~"phonemic fluency",
                              task=="WAT"~"semantic fluency", T~"")) %>%
      mutate_at(.vars = vars(-c(1:2, feature, task)), .funs= function(x) signif(x,3))
  }
} %>% left_join(categ.df)

lang.pc.corr.res %>% 
  mutate(ess = paste0(Estimate, " (",confin_min,"-",confin_max,")"), FDR=p.adjust(pval,"fdr"),
         y = str_replace_all(y,"\\."," "),pval = signif(pval,3), FDR = signif(FDR,3)) %>%
  select(component = y, task, feature_category = cat_detailed,feature = feature_clean2,
         `beta (LCI-UCI)`=ess, pval, FDR) %>% 
  arrange(component, task,feature_category, feature)%>%
  # filter(pval<0.05)%>% write_tsv(file.path(data.dir,"language-features-to-components--sig.tsv"))
  write_tsv(file.path(data.dir,"language-features-to-components.tsv"))

################################################################################
################################################################################