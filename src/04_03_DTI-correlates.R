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
load("data/derivatives/ages-sex-corrected-DTI.rda")
load("data/derivatives/ages-sex-corrected-cog-and-lang.rda")
demo <- read_csv("data/demo-full.csv")

fig.dir <- paste0(project.dir,"/figs/rgcca_results/")
data.dir <- paste0(project.dir,"/data/derivatives/rgcca-results/")

results <- read_rds(paste0(data.dir,"lang-cog-shared-and-specific-components.rds"))
lang.cog.c <- (results$components)[,-c(2,3)] %>%
  rename_at(.vars = vars(contains("lang_specific")),.funs=function(x)sub("lang_specific","language-specific",x))%>%
  rename_at(.vars = vars(contains("cog_specific")),.funs=function(x)sub("cog_specific","cognition-specific",x))%>%
  rename("shared language-cognition CC1"=lang_cog_CC1_sum)

## select DTI features to keep
dti.feat.1 <- colnames(DTI.resid)[grepl("AD__|FA__|MD__",colnames(DTI.resid))]
dti.feat.2 <- colnames(DTI.resid)[grepl("mean_length__|number_of_tracts_|total_area_of_end_regions__|total_radius_of_end_regions__|total_surface_area_",colnames(DTI.resid))]
dti.feat <- c(dti.feat.1,dti.feat.2)

## combine all data
all.data <- inner_join(lang.cog.c,DTI.resid %>% select(te_id,dti.feat))

################################################################################
################################################################################
# 1. UNIVARIATE CORRELATIONS
################################################################################
################################################################################
# PCs to DTI
corr.table(all.data[,-1],method = "spearman") %>% 
  filter(V1 %in% colnames(lang.cog.c)[c(2:4,11)],!V2 %in% colnames(lang.cog.c)) %>%
  group_by(V1) %>% mutate(FDR=p.adjust(pval,"fdr")) %>% ungroup() %>%
  mutate(V1 = factor(V1,colnames(lang.cog.c))) %>%
  separate(V2, into=c("metric","tract"),remove=F,sep="___") %>%
  mutate(hemisphere=case_when(grepl("R$",tract)~"RH",grepl("L$",tract)~"LH",T~""),
         tract=sub("R$|L$","",tract)) %>%
  ggplot(aes(metric,tract,fill=r,label=case_when(FDR<0.05~"*",pval<0.05~small.circle,T~"")))+
  geom_tile()+my.guides+redblu.col.gradient.2()+geom_text()+
  ggh4x::facet_nested(rows = vars(hemisphere),cols=vars(V1),scales = "free",space="free")+
  bw.theme+theme(axis.text.x.bottom = element_text(angle=90,hjust=1,vjust=0.5))+
  labs(x="",y="", caption=paste0("n(samples): ", nrow(all.data)))
ggsave2(paste0(fig.dir,"PCs-to-dti-spearman_select.pdf"),11,6.5)

# IQ to DTI
corr.table((inner_join(all.resid$cog,DTI.resid %>% select(te_id,dti.feat)))[,-1],method = "spearman") %>% 
  filter(V1 %in% colnames(all.resid$cog),!V2 %in% colnames(all.resid$cog)) %>%
  group_by(V1) %>% mutate(FDR=p.adjust(pval,"fdr")) %>% ungroup() %>%
  mutate(V1 = factor(V1,colnames(all.resid$cog))) %>%
  separate(V2, into=c("metric","tract"),remove=F,sep="___") %>%
  mutate(hemisphere=case_when(grepl("R$",tract)~"RH",grepl("L$",tract)~"LH",T~""),
         tract=sub("R$|L$","",tract)) %>%
  ggplot(aes(metric,tract,fill=r,label=case_when(FDR<0.05~"*",pval<0.05~small.circle,T~"")))+
  geom_tile()+my.guides+redblu.col.gradient.2()+geom_text()+
  ggh4x::facet_nested(rows = vars(hemisphere),cols=vars(V1),scales = "free",space="free")+
  bw.theme+theme(axis.text.x.bottom = element_text(angle=90,hjust=1,vjust=0.5))+
  labs(x="",y="")
ggsave2(paste0(fig.dir,"Cog-to-dti-spearman_select.pdf"),30,6.5)

# handedness to DTI
table(demo$handedness[demo$te_id %in% all.data$te_id])
corr.table(inner_join(demo %>% select(te_id, handedness),DTI.resid %>% select(te_id,dti.feat)) %>%
             select(-te_id) %>% mutate(handedness=as.numeric(handedness=="R")),"spearman") %>%
  filter(V1=="handedness", V2!="handedness") %>%
  separate(V2, into=c("metric","tract"),remove=F,sep="___") %>%
  mutate(hemisphere=case_when(grepl("R$",tract)~"RH",grepl("L$",tract)~"LH",T~""),
         tract=sub("R$|L$","",tract), FDR=p.adjust(pval,"fdr")) %>%
  ggplot(aes(metric,tract,fill=r,label=case_when(FDR<0.05~"*",pval<0.05~small.circle,T~"")))+
  geom_tile()+my.guides+redblu.col.gradient.2()+geom_text()+
  ggh4x::facet_nested(rows = vars(hemisphere),cols=vars(V1),scales = "free",space="free")+
  bw.theme+theme(axis.text.x.bottom = element_text(angle=90,hjust=1,vjust=0.5))+
  labs(x="",y="",caption = paste0("n(samples): ", nrow(all.data),
                                  "\nn(left-handed): ",sum(demo$handedness[demo$te_id %in% all.data$te_id]=="L"),
                                  "\ncorrelating right handedness to DTI metrics"))
ggsave2(paste0(fig.dir,"handedness-to-dti-spearman_select.pdf"),5,7)

################################################################################
################################################################################
# 2. RANDOM FOREST IMPORTANCE
################################################################################
################################################################################
library(partykit);library(party)
registerDoMC(30)
dti.rf.imp <- foreach(feat.n=colnames(lang.cog.c)[-c(1)],.combine = rbind)%dopar% {
  df <- scale(all.data %>% select(y=feat.n,dti.feat) %>% drop_na())%>%as.data.frame()
  cf.model <- cforest(y ~ .,data = df,controls = cforest_unbiased(ntree = 2000,mtry = floor(sqrt(ncol(df) - 1))))
  imp.cond <- varimp(cf.model, conditional = T)
  imp.uncond <- varimp(cf.model, conditional = F)
  imp <- data.frame(imp_cond=imp.cond, imp_uncond=imp.uncond, y=feat.n)%>%rownames_to_column("feature")
  return(imp)
}
dti.rf.imp %>% write_rds(paste0(data.dir,"dti-select-RF-to-PCs.rds"),compress = "gz")
dti.rf.imp %>% filter(y %in% colnames(lang.cog.c)[c(2:4,11)]) %>% 
  separate(feature, into = c("feature", "tract"),sep="___") %>%
  mutate_at(.vars = vars(c(imp_cond, imp_uncond)), .funs = function(x) signif(x,4)) %>%
  write_tsv(paste0(data.dir,"dti-select-RF-to-PCs-select.tsv"))
tt <- read_tsv(paste0(data.dir,"dti-select-RF-to-PCs-select.tsv"))
tt %>% select(component = y, feature, tract, importance = imp_cond) %>%
  filter(importance > 0.0005)%>%
  write_tsv(paste0(data.dir,"dti-select-RF-to-PCs-select-filtered.tsv"))

## plot
dti.rf.imp <- read_rds(paste0(data.dir,"dti-select-RF-to-PCs.rds"))
dti.feat.clean <- data.frame(feature=dti.feat) %>%
  mutate(metric=sub("__.*","",feature),tract=sub(".*__","",feature),
         hemisphere = case_when(grepl("R$",feature)~"RH",grepl("L$",feature)~"LH",T~"CC"),
         tract=str_replace_all(tract,"R$|L$",""))

y.keep <- c("shared language-cognition CC1", "cognition-specific.PC1", "language-specific.PC1", "language-specific.PC2")
dti.rf.imp %>% left_join(dti.feat.clean) %>% 
  filter(y %in% y.keep) %>% mutate(y=factor(y,y.keep))%>%
  ggplot(aes(imp_cond,tract,fill=metric))+
  geom_bar(stat="identity",width=0.5,position=position_dodge(0.6))+scale_fill_manual(values = c(palette.1,abstract.colors))+
  ggh4x::facet_nested(rows=vars(hemisphere),cols=vars(y),scales="free_y",
                      space="free",nest_line=element_line(linewidth=0.6))+
  bw.theme+theme(strip.text.y.right = element_text(angle=0))+
  labs(x="%IncMSE",y="", caption = paste0("n(samples): ", nrow(all.data)))
ggsave2(paste0(fig.dir,"PCs-to-dti-RF_select.pdf"),11,9)

################################################################################
################################################################################
# 3. ELASTIC NET MODEL WITH LOOCV
################################################################################
################################################################################
library(glmnet)
library(caret)
# Simple, robust feature selection
simple_selection <- function(outcome_var, features, data) {
  # Prepare data
  df <- data %>% select(all_of(c(outcome_var, features))) %>% drop_na()
  y <- df[[outcome_var]]
  X <- as.matrix(df[, features])
  
  # elastic net with LOOCV
  cv_fit <- cv.glmnet(X, y, alpha = 0.5,  # Elastic net (mix of ridge and lasso)
                      nfolds = nrow(df),  # Leave-one-out cross-validation
                      standardize = TRUE)
  
  # Get coefficients at lambda.min (most predictive)
  coefs <- as.matrix(coef(cv_fit, s = "lambda.min"))
  
  # Return non-zero coefficients
  selected <- rownames(coefs)[coefs != 0]
  selected <- selected[selected != "(Intercept)"]
  
  return(list(selected = selected, coefs = coefs, lambda = cv_fit$lambda.min,
              cv_error = cv_fit$cvm[which.min(cv_fit$lambda)]))
}
# Apply to data
glmn.results <- list()
for(outcome in colnames(lang.cog.c)[-c(1)]) {
  cat("Processing", outcome, "...\n")
  res <- simple_selection(outcome, dti.feat, all.data)
  glmn.results[[outcome]] <- res
}
# Check results
glmn.results %>% write_rds(paste0(data.dir,"dti-glmnet-selected-number-of-features.rds"),compress = "gz")
glmn.results <- read_rds(paste0(data.dir,"dti-glmnet-selected-number-of-features.rds"))
capture.output(do.call(rbind,lapply(glmn.results, function(x) length(x$selected)))) %>% 
  write_lines(paste0(data.dir,"dti-glmnet-selected-number-of-features.txt"))

################################################################################
################################################################################
# 4. CONVERGENT RESULTS
################################################################################
################################################################################
## IDENTIFY FEATURES IDENTIFIED BY MULTIPLE METHODS

# 1. Get elastic net selected features with coefficients
en_selected_features <- list()
for(outcome in names(glmn.results)) {
  if(length(glmn.results[[outcome]]$selected) > 0) {
    coefs <- glmn.results[[outcome]]$coefs
    en_features <- data.frame(
      outcome = outcome,
      feature = glmn.results[[outcome]]$selected,
      en_coef = as.numeric(coefs[glmn.results[[outcome]]$selected, ])
    )
    en_selected_features[[outcome]] <- en_features
  }
}
en_df <- bind_rows(en_selected_features)
en_df %>% filter(outcome %in% colnames(lang.cog.c)[c(2:4,11)]) %>%
  separate(feature, into=c("metric", "tract"), sep="___") %>%
  write_tsv(paste0(data.dir,"dti-glmnet-selected-features-per-pc.tsv"))

# 2. Get RF importance for these same features
rf_en_overlap <- dti.rf.imp %>%
  right_join(en_df, by = c("y" = "outcome", "feature")) %>%
  arrange(y, desc(abs(en_coef)))

# 3. Get correlation p-values for these features
corr_pvals <- corr.table(all.data[,-1], method = "spearman") %>%
  filter(V1 %in% colnames(lang.cog.c)[-c(1)],
         !V2 %in% colnames(lang.cog.c)) %>%
  rename(outcome = V1, feature = V2, spearman_r = r, pval = pval) %>%
  select(outcome, feature, spearman_r, pval)

# 4. Combine all evidence
converging_features <- rf_en_overlap %>%
  left_join(corr_pvals, by = c("y" = "outcome", "feature")) %>%
  mutate(tract = gsub(".*__", "", feature),
         tract = str_replace_all(tract, "R$|L$", ""),
         hemisphere = case_when(grepl("R$", feature) ~ "RH",
                                grepl("L$", feature) ~ "LH",
                                TRUE ~ "CC"),
         measure = sub("__.*", "", feature),
         # Mark as "converging" if significant by multiple methods
         converging = (pval < 0.05 & imp_cond > median(dti.rf.imp$imp_cond))) %>%
  arrange(y, desc(imp_cond))

# Save converging features
write_csv(converging_features, paste0(data.dir, "DTI-converging_features_multiple_methods.csv"))
converging_features %>% 
  select(metric=measure, tract, hemisphere, component=y, spearman_r, pval, 
         en_coef, imp_cond, imp_uncond, converging) %>% 
  mutate_at(.vars = vars(c(5:9)), .funs=function(x)signif(x,4)) %>%
  write_tsv(paste0(data.dir, "converging_features_multiple_methods_clean.tsv"))

# 5. Summarize by tract
converging_by_tract <- converging_features %>%
  group_by(y, tract, hemisphere) %>%
  summarise(n_features = n(),
            n_converging = sum(converging),
            avg_RF_imp = mean(imp_cond),
            avg_en_coef = mean(abs(en_coef)),
            best_feature = feature[which.max(imp_cond)],
            best_RF_imp = max(imp_cond),
            best_spearman = spearman_r[which.max(abs(spearman_r))]) %>%
  filter(n_converging > 0) %>%
  arrange(y, desc(n_converging))
print(knitr::kable(converging_by_tract, digits = 3))

## plot
library(ggrepel)
converging_features %>%
  filter(pval < 0.05) %>%  # Only show nominally significant
  mutate(evidence_strength = imp_cond * abs(en_coef) * 100,  # Combine evidence
         feature_label = paste0(tract, "\n", measure)) %>%
  filter(y %in% colnames(lang.cog.c)[c(2:4,11)]) %>% mutate(y=factor(y,colnames(lang.cog.c))) %>%
  ggplot(aes(x = imp_cond, y = en_coef, size = -log10(pval), color = hemisphere)) +
  geom_point(alpha = 0.7) +
  geom_hline(yintercept = 0, linetype = 2, alpha = 0.3) + geom_vline(xintercept = 0, linetype = 2, alpha = 0.3) +
  geom_text_repel(aes(label=ifelse(converging,feature_label,"")),show.legend = F,size=2)+
  ggh4x::facet_grid2(rows = vars(y), scales = "free") +
  scale_color_manual(values = c("LH" = palette.1[2], "RH" = palette.1[1], "CC" = palette.1[3])) +
  scale_size_continuous(range = c(2, 6)) + bw.theme +
  labs(x = "Random Forest Importance (%IncMSE)",y = "Elastic Net Coefficient",
       size = "-log10(p)",color = "Hemisphere",
       title = "Features Identified by Multiple Methods",
       subtitle = "Size shows -log10(p-value) from Spearman correlation")
ggsave2(paste0(fig.dir, "converging_evidence_plot.pdf"),6.5,10)

################################################################################
################################################################################