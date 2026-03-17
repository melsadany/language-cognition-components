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
load("data/derivatives/ages-sex-corrected-cog-and-lang.rda")
categ.df <- read_rds("/wdata/msmuhammad/projects/RPOE/shared_data/data/vars-categories.rds")
fig.dir <- paste0(project.dir,"/figs/rgcca_results/")
data.dir <- paste0(project.dir,"/data/derivatives/rgcca-results/")

results <- read_rds(paste0(data.dir,"complete_results.rds"))
################################################################################
################################################################################
# 1. DATA PREPARATION
################################################################################
################################################################################
lang.in <- scale(all.resid$language[,-1])
cog.in <- scale(all.resid$cog[,-1])

# Extract the shared component scores
shared.c <- data.frame(language_shared = lang.in %*% results$rgcca_model$a$language,
                       cog_shared = cog.in %*% results$rgcca_model$a$cognition) %>%
  mutate(lang_cog_CC1_sum = language_shared + cog_shared)

################################################################################
################################################################################
# 2. CORRECT DATA BLOCKS FOR SHARED COMPONENT
################################################################################
################################################################################

lang.resid <- as.data.frame(lang.in) %>% mutate_all(.funs = function(x)z_from_lm(y = x, x = shared.c$language_shared))
cog.resid <- as.data.frame(cog.in) %>%mutate_all(.funs = function(x)z_from_lm(y = x, x = shared.c$cog_shared))

## reduce residuals
lang.resid.pca <- prcomp(lang.resid,center = T,scale. = T)
plot(lang.resid.pca);summary(lang.resid.pca) 
# 0.1041 0.08034 0.06355 0.05653 0.04228 0.03492 0.03457 0.02816 0.02592 0.02529 (0.4957)
cog.resid.pca <- prcomp(cog.resid,center = T,scale. = T)
plot(cog.resid.pca);summary(cog.resid.pca) 
# 0.2036 0.1354 0.1263 0.09812 0.08676 0.05695 0.05595 0.05192 0.0402 0.03041 (0.88559)


## compare residuals plot before and after
pdf(paste0(fig.dir,"language-and-cog-PCs-screeplot-before-and-after-CCA-resid.pdf"),9,10,"in")
par(mfrow=c(2,2))
plot(summary(prcomp(lang.in))$importance[2,]*100,main = "language (before)",type="b",xlab = "PC",ylab="variance")
plot(summary(lang.resid.pca)$importance[2,]*100,main = "language (after)",type="b",xlab = "PC",ylab="variance",
     ylim = c(0,max(summary(prcomp(lang.in))$importance[2,]*100)))
plot(summary(prcomp(cog.in))$importance[2,]*100,main = "Cognition (before)",type="b",xlab = "PC",ylab="variance")
plot(summary(cog.resid.pca)$importance[2,]*100,main = "Cognition (after)",type="b",xlab = "PC",ylab="variance",
     ylim = c(0,max(summary(prcomp(cog.in))$importance[2,]*100)))
dev.off()
par(mfrow=c(1,1))

## combine all components
lang.cog.components <- cbind(te_id=all.resid$language$te_id, shared.c) %>% 
  cbind(lang_specific=lang.resid.pca$x[,1:8])%>%
  cbind(cog_specific=cog.resid.pca$x[,1:min(5,ncol(cog.resid.pca$x))]) %>%
  mutate_at(.vars = vars(-c(te_id)),.funs = function(x) scale(x)[,1])

## check component directionality
tmp <- inner_join(lang.cog.components,inner_join(all.resid$language,all.resid$cog))%>%
  select(te_id,colnames(lang.cog.components),FSIQ,semantic___unique_word_count,phonemic___unique_word_count)
lang.flips <- cor(tmp%>%select(starts_with("lang"),
                               contains("word_count")))[colnames(tmp)[grepl("lang",colnames(tmp))],
                                                        colnames(tmp)[grepl("word_count",colnames(tmp))]] %>%
  as.data.frame() %>% mutate(flip_sign = (semantic___unique_word_count<0)&(phonemic___unique_word_count<0))
cog.flips <- cor(tmp%>%select(starts_with("cog_s"),FSIQ))[colnames(tmp)[grepl("cog_s",colnames(tmp))],"FSIQ"] %>%
  as.data.frame() %>% rename("cor"=1) %>% mutate(flip_sign = cor<0)

lang.cog.components <- lang.cog.components %>% 
  mutate_at(.vars = vars(c(rownames(lang.flips)[lang.flips$flip_sign],rownames(cog.flips)[cog.flips$flip_sign])),
            .funs = function(x)x*-1)

list(cca = results$rgcca_model, lang_resid=lang.resid, lang_resid_pca = lang.resid.pca,
     cog_resid = cog.resid, cog_resid_pca=cog.resid.pca,
     components=lang.cog.components) %>% 
  write_rds(paste0(data.dir,"lang-cog-shared-and-specific-components.rds"),compress="gz")

################################################################################
################################################################################
# 3. PLOT
################################################################################
################################################################################
## correlations between components
p3 <- lang.cog.components %>% pivot_longer(cols = c(cog_specific.PC1,lang_specific.PC1)) %>%
  mutate(name=str_replace_all(sub("cog","cog",name),"_","-"))%>%
  ggplot(aes(x=lang_cog_CC1_sum,value))+geom_point(shape=1)+
  geom_smooth(method="lm",se=F,color=redblu.col.2[2])+
  ci_ribbon1+ggpubr::stat_cor(color=palette.1[1])+ggh4x::facet_grid2(rows=vars(name),scales = "free")+
  bw.theme+labs(x="PC1 on both CC1s",y="PC1")
p2 <- lang.cog.components %>% 
  ggplot(aes(cog_specific.PC1,lang_specific.PC1))+geom_point(shape=1)+
  geom_smooth(method="lm",se=F,color=redblu.col.2[2])+
  ci_ribbon1+ggpubr::stat_cor(color=palette.1[1])+
  bw.theme+labs(x="lang-specific PC1",y="cognition-specific PC1")
p1 <- lang.cog.components %>% 
  ggplot(aes(language_shared,cog_shared))+geom_point(shape=1)+
  geom_smooth(method="lm",se=F,color=redblu.col.2[2])+
  ci_ribbon1+ggpubr::stat_cor(color=palette.1[1])+
  bw.theme+labs(x="lang CC1",y="cognition CC1")
patchwork::wrap_plots(patchwork::wrap_plots(p1,p2,ncol = 1),p3,nrow=1)
ggsave2(paste0(fig.dir,"lang-and-cog-shared-and-specific.pdf"),6.5,5.8)


## colored figures
p3.2 <- lang.cog.components %>% pivot_longer(cols = c(cog_specific.PC1,lang_specific.PC1,lang_specific.PC2)) %>%
  mutate(name=str_replace_all(sub("cog","cog",name),"_","-"))%>%
  ggplot(aes(value,lang_cog_CC1_sum,color=sub("-specific","",sub("cog","cognition",name))))+
  geom_point(shape=1,alpha=0.3)+
  geom_smooth(method="lm",se=F)+ scale_color_manual(values = palette.1,name="")+
  ci_ribbon.multi+ggpubr::stat_cor(show.legend = F)+
  bw.theme+labs(y="shared language-cognition CC",x="PC score")
p2.2 <- lang.cog.components %>% pivot_longer(cols = c(lang_specific.PC1,lang_specific.PC2)) %>%
  ggplot(aes(value,cog_specific.PC1, color = sub(".*\\.","",name)))+geom_point(shape=1,alpha=0.3)+
  geom_smooth(method="lm",se=F)+
  ci_ribbon.multi+ggpubr::stat_cor(show.legend = F)+
  scale_color_manual(values = palette.1,name="")+
  bw.theme+labs(x="language-specific PC score",y="cognition-specific PC1 score")
p4 <- lang.cog.components %>% 
  ggplot(aes(lang_specific.PC1,lang_specific.PC2))+geom_point(shape=1,alpha=0.3)+
  geom_smooth(method="lm",se=F,color=palette.1[2])+
  ci_ribbon1+ggpubr::stat_cor(color=palette.1[1])+
  bw.theme+labs(x="language-specific PC1 score",y="language-specific PC2 score")
patchwork::wrap_plots(p3.2,p2.2,p4,nrow=3)
ggsave2(paste0(fig.dir,"lang-and-cog-shared-and-specific__V3.pdf"),4,10)


## feature contribution to components
tmp <- lang.cog.components %>% cbind(cog.in) %>% cbind(lang.in)
corr.table(tmp[,c(-1)],method="spearman")%>%
  filter(V1%in%colnames(lang.cog.components),!V2%in%colnames(lang.cog.components)) %>%
  mutate(task=case_when(grepl("___",V2)~sub("___.*","",V2), T~""),
         feature=sub(".*___","",V2),
         V1=factor(V1,colnames(lang.cog.components))) %>%
  left_join(categ.df %>% mutate(feature = sub("_age_corr.*","_NIH",feature)))%>%
  group_by(V1) %>% filter(pval < 0.05) %>% slice_max(order_by = abs(r),n=10) %>%
  ggplot(aes(V1,feature_clean2,fill=r))+geom_tile()+redblu.col.gradient.2()+my.guides+
  ggh4x::facet_nested(rows=vars(task,cat),scales="free",space="free",nest_line=element_line(linewidth=0.6))+
  bw.theme+labs(x="component",y="",title="top 10 correlation per componenet")+
  theme(axis.text.x.bottom = element_text(angle=90,hjust=1,vjust=0.5),
        strip.text.y.right = element_text(angle=0))
ggsave2(paste0(fig.dir,"lang-and-cog-shared-and-specific-explanation.pdf"),8,16)


## correlation age, sex, and dx
demo <- read_csv("data/demo-full.csv")
lang.cog.all <- lang.cog.components %>% inner_join(demo) %>% 
  pivot_longer(cols = c(lang_cog_CC1_sum, cog_specific.PC1, lang_specific.PC1, lang_specific.PC2)) %>% 
  mutate(name=case_when(name=="lang_cog_CC1_sum"~"shared cognition-language",
                        grepl("lang_",name)~sub("lang_", "language-",name),
                        grepl("cog_",name)~sub("cog_", "cog-",name),
                        T~name),
         name = sub("\\."," ",name),
         name = factor(name, c("shared cognition-language", "cog-specific PC1", 
                               "language-specific PC1", "language-specific PC2")))
p1 <- lang.cog.all %>%
  ggplot(aes(scale(MRI_age), value,color=name))+geom_point(shape=1,alpha=0.4)+geom_smooth(method="lm",se=F)+
  ci_ribbon.multi + ggpubr::stat_cor(show.legend = F)+ scale_color_manual(values = palette.1,name="") +
  bw.theme + labs(x="age (Z-scaled)", y="score") +theme(legend.position = "right")

p2 <- lang.cog.all %>% pivot_longer(cols = c(ADHD_dx, ASD_dx),names_to = "cat",values_to = "p") %>%
  ggplot(aes(p, value,fill=p))+geom_boxplot(width=0.4,show.legend = F)+
  ggpubr::stat_compare_means(show.legend = F,label.y.npc = 0.95,color=palette.1[1],size=3)+ scale_fill_manual(values = palette.1,name="") +
  ggh4x::facet_grid2(cols=vars(cat),rows=vars(name))+
  bw.theme + labs(x="", y="score") 
p3 <- lang.cog.all %>%
  ggplot(aes(sex, value,fill=sex))+geom_boxplot(width=0.4,show.legend = F)+
  ggpubr::stat_compare_means(show.legend = F,label.y.npc = 0.95,color=palette.1[1],size=3)+ scale_fill_manual(values = palette.1,name="") +
  ggh4x::facet_grid2(rows=vars(name))+
  bw.theme + labs(x="", y="score") 
patchwork::wrap_plots(patchwork::wrap_plots(p2,p3,widths = c(2,1)),
                      patchwork::wrap_plots(p1,patchwork::plot_spacer(),widths = c(5,1)),heights = c(3,1))
ggsave2(paste0(fig.dir,"PCs-to-demographics.pdf"),6,10.5)
tmp <- lang.cog.components %>%
  inner_join(demo%>%mutate_at(.vars=vars(c(ADHD_dx,ASD_dx,handedness,sex)),.funs=function(x)as.numeric(as.factor(x))))
corr.table(tmp[,-c(1,18,25,28,30:33)],method = "spearman")%>%
  filter(V1%in%colnames(demo),!V2%in%colnames(demo))%>%
  mutate(V2=factor(V2,colnames(lang.cog.components))) %>%
  ggplot(aes(V1,V2,fill=r,label=case_when(FDR<0.05~"*",pval<0.05~".",T~"")))+
  geom_tile()+my.guides+redblu.col.gradient.2()+
  geom_text()+null_labs+bw.theme+theme(axis.text.x.bottom = element_text(angle=90,hjust=1,vjust=0.5))
ggsave2(paste0(fig.dir,"PCs-to-demographics-all.pdf"),6,7)

################################################################################
################################################################################
# 4. PERMUTATION TESTING FOR LANGUAGE-SPECIFIC PC1  
################################################################################
################################################################################
## extra analysis to make sure the 9% for lang-specific are not noise
n_perm <- 1000
observed_var <- lang.resid.pca$sdev^2 / sum(lang.resid.pca$sdev^2)
permuted_pc1_var <- numeric(n_perm)

set.seed(123)
for (i in 1:n_perm) {
  permuted_data <- apply(lang.resid, 2, sample)
  perm_pca <- prcomp(permuted_data, scale. = FALSE)  # Already scaled
  perm_var <- perm_pca$sdev^2 / sum(perm_pca$sdev^2)
  permuted_pc1_var[i] <- perm_var[1]
}
# Calculate p-value: proportion of permutations with PC1 variance >= observed
p_value <- sum(permuted_pc1_var >= observed_var[1]) / n_perm
cat(sprintf("Observed PC1 variance: %.3f\n", observed_var[1]))
cat(sprintf("Permutation p-value: %.4f\n", p_value))
cat(sprintf("95%% of permuted PC1 variances are below: %.3f\n", quantile(permuted_pc1_var, 0.95)))
# Visualize
data.frame(perm_var = permuted_pc1_var) %>%
  ggplot(aes(x=perm_var)) + geom_histogram(bins = 30, fill = redblu.col.2[2]) +
  geom_vline(xintercept = observed_var[1], color = redblu.col.2[1], size = 1) +
  labs(x = "PC1 Variance (Permuted Data)", y = "Count",
       title = sprintf("Permutation Test: p = %.3f", p_value)) +
  bw.theme
ggsave2(paste0(fig.dir,"lang-specific-true-signal-PC1.pdf"),5,4)

################################################################################
################################################################################