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
load("data/derivatives/ages-sex-corrected-cog-and-lang.rda")

fig.dir <- paste0(project.dir,"/figs/rgcca_results/")
data.dir <- paste0(project.dir,"/data/derivatives/rgcca-results/")

results <- read_rds(paste0(data.dir,"lang-cog-shared-and-specific-components.rds"))
lang.cog.c <- (results$components)[,-c(2,3)] %>%
  rename_at(.vars = vars(contains("lang_specific")),.funs=function(x)sub("lang_specific","language-specific",x))%>%
  rename_at(.vars = vars(contains("cog_specific")),.funs=function(x)sub("cog_specific","cognition-specific",x))%>%
  rename("shared language-cognition CC1"=lang_cog_CC1_sum)

################################################################################
################################################################################
# 1. GET fMRI MAPS OF REFERENCE
################################################################################
################################################################################
source("/wdata/msmuhammad/workbench/customized-functions/make-nifti-array.R")
# MDN
mdn_df <- make_img_array_V2("/wdata/msmuhammad/refs/lipkin-MDN/MDloc_n691_top10%_atlas.nii") %>% select(-starts_with("mni")) %>%
  inner_join(read_rds("/wdata/msmuhammad/refs/labeled-MNI/2mm/voxels-w-labels-R.rds")) %>% select(starts_with("mni"), MDN=intensity) %>%
  rename_at(.vars = vars(starts_with("mni")), .funs = function(x) tolower(sub("mni_","",x)))
# Language Network from NeuroSynth
lang_df_NS <- make_img_array_V2("/wdata/msmuhammad/data/neurosynth/language_network_association-test_z_FDR_0.01.nii.gz") %>% select(-starts_with("mni")) %>%
  inner_join(read_rds("/wdata/msmuhammad/refs/labeled-MNI/2mm/voxels-w-labels-R.rds")) %>% select(starts_with("mni"), language_network_NS=intensity) %>%
  rename_at(.vars = vars(starts_with("mni")), .funs = function(x) tolower(sub("mni_","",x)))
# Language probability map from Lipkin
lang_df_lipkin <- make_img_array_V2("/wdata/msmuhammad/refs/lipkin-language/atlases (alternative)/langloc_n806_p<0.001_atlas.nii") %>% select(-starts_with("mni")) %>%
  inner_join(read_rds("/wdata/msmuhammad/refs/labeled-MNI/2mm/voxels-w-labels-R.rds")) %>% select(starts_with("mni"), language_network_lipkin=intensity) %>%
  rename_at(.vars = vars(starts_with("mni")), .funs = function(x) tolower(sub("mni_","",x)))
# Mitochondrial Respiratory Activity map
Mit_df <- read_rds("/wdata/msmuhammad/data/mitochondria-brain-maps/derivatives/all-data-2mm.rds") %>% select(-starts_with("mni")) %>%
  inner_join(read_rds("/wdata/msmuhammad/refs/labeled-MNI/2mm/voxels-w-labels-R.rds")) %>% select(starts_with("mni"),CI,CII,CIV,MitoD,TRC,MRC) %>%
  rename_at(.vars = vars(starts_with("mni")), .funs = function(x) tolower(sub("mni_","",x)))
all.refs <- full_join(mdn_df,lang_df_lipkin) %>% full_join(lang_df_NS) %>% full_join(Mit_df)

################################################################################
################################################################################
# 2. GET PARTICIPANTS' fMRI MAPS
################################################################################
################################################################################
## for each subject-level map (fALFF, task t-statistic, and residuals), 
pload("/wdata/msmuhammad/projects/RPOE/mri/data/derivatives/R-func/psvc-subject-level-task-Tstats-from-afni.rda.pxz")
task_t_df <- afni.res %>% select(starts_with("mni"), contains("word_association__word")) %>% rename_all(.funs=function(x)sub("word_association__word___","",x))%>%drop_na() %>%
  rename_at(.vars = vars(starts_with("mni")), .funs = function(x) tolower(sub("mni_","",x)))
resid_df <- read_rds("/wdata/msmuhammad/projects/RPOE/mri/data/derivatives/R-func/psvc-subject-level-wat-task-afni-resids.rds") %>% select(starts_with(c("mni","2E_"))) %>%
  rename_at(.vars = vars(starts_with("mni")), .funs = function(x) tolower(sub("mni_","",x)))
fALFF_df <- read_rds("/wdata/msmuhammad/projects/RPOE/mri/data/derivatives/R-func/REST-fALFF-voxel-wise.rds") %>%
  select(starts_with(c("mni","sub"))) %>% rename_all(.funs = function(x) sub("sub__","",x)) %>%
  select(starts_with("mni"), any_of(colnames(task_t_df))) %>%
  rename_at(.vars = vars(starts_with("mni")), .funs = function(x) tolower(sub("mni_","",x))) %>% drop_na()

################################################################################
################################################################################
################################################################################
# fMRI DERIVED METRICS AND QUESTIONS
################################################################################
################################################################################
################################################################################
### possible questions that can be answered using this data and functions we made:
## 1. task vs fALFF 
##    whole brain euclidean distance
##    network-restricted distance by putting a threshold on the network map
## 2. network-weighted engagement scores
##    task, residual, and fALFF weighted activations.
##    selectivity indices (MDN vs language)
## 3. peak-based metrics and spatial focus
##    network-specific peaks
## 4. spatial heterogeneity and overlaps
##    coefficient of variation
##    Dice overlap with networks ||| could be replaced with network engagement 
## 5. task-rest modulation metrics
##    amplitude modulation within network
## 6. residual-based individual differences
##    mean absolute resids in networks

# ====================== # prep
subj.maps <- list(task = task_t_df, resids = resid_df, falff = fALFF_df)
network.maps <- list(mdn = mdn_df %>% rename(weight=MDN),
                     lang_NS = lang_df_NS %>% rename(weight=language_network_NS),
                     lang_lipkin = lang_df_lipkin %>% rename(weight=language_network_lipkin),
                     mit_MRC = Mit_df %>% select(1:3,weight = MRC))
source("src/04_01_00_fMRI-correlates_metrics-derivation-functions.R")


# ====================== # question 1.A
q1.a <- compute_map_distance(subj.maps[["task"]], subj.maps[["falff"]], "euclidean") %>%
  rename("task to resting-state euclidean_-_entire brain"=2)

# ====================== # question 1.B
q1.b <- lapply(seq_along(network.maps), function(n){
  threshold <- as.numeric(quantile(abs(network.maps[[n]]$weight),0.75))
  net.thr <- network.maps[[n]] %>% mutate(weight = ifelse(abs(weight)>threshold, weight, 0))
  task.thr <- inner_join(net.thr, subj.maps[["task"]]) %>%
    mutate(across(starts_with("2E"),function(s) ifelse(weight==0,0,s))) %>% select(-weight)
  falff.thr <- inner_join(net.thr, subj.maps[["falff"]]) %>%
    mutate(across(starts_with("2E"),function(s) ifelse(weight==0,0,s))) %>% select(-weight)
  ddff <- compute_map_distance(task.thr, falff.thr, "euclidean")
  colnames(ddff)[2] <- names(network.maps)[[n]]
  return(ddff)
}) %>% reduce(full_join, by="subject") %>%
  rename_at(.vars = vars(-subject), .funs=function(x) paste0("task to resting-state euclidean_-_",x))

# ====================== # question 2.A
q2.a <- lapply(seq_along(subj.maps), function(s){
  lapply(seq_along(network.maps), function(n){
    compute_network_weighted_activation(
      participant_df = subj.maps[[s]],
      network_df = network.maps[[n]], network_name = names(network.maps)[[n]],
      network_type = "auto")
  }) %>% reduce(full_join, by="subject") %>%
    rename_at(.vars = vars(-subject), .funs=function(x) paste0("network-weighted engagement score_-_",sub("_score","",x)))
})
names(q2.a) <- names(subj.maps)

# ====================== # question 2.B
q2.b <- lapply(seq_along(q2.a), function(s){
  inner_join(compute_selectivity_index(q2.a[[s]][,c("subject","network-weighted engagement score_-_mdn")], 
                                       q2.a[[s]][,c("subject","network-weighted engagement score_-_lang_lipkin")]) %>%
               rename("MDN_to_lang_lipkin"=selectivity),
             compute_selectivity_index(q2.a[[s]][,c("subject","network-weighted engagement score_-_mdn")], 
                                       q2.a[[s]][,c("subject","network-weighted engagement score_-_lang_NS")]) %>%
               rename("MDN_to_lang_NS"=selectivity)) %>%
    rename_at(.vars = vars(-subject), .funs=function(x) paste0("selectivity_-_",x))
})
names(q2.b) <- names(q2.a)

# ====================== # question 3
q3 <- lapply(seq_along(subj.maps), function(s){
  lapply(seq_along(network.maps), function(n){
    compute_peak_metrics(
      participant_df = subj.maps[[s]],
      network_df = network.maps[[n]], network_name = names(network.maps)[[n]],
      network_type = "auto")
  }) %>% reduce(full_join, by="subject") %>%
    rename_at(.vars = vars(-subject), .funs=function(x) paste0("peak-based_-_",x))
})
names(q3) <- names(subj.maps)

# ====================== # question 4.A
q4.a <- lapply(seq_along(subj.maps), function(s){
  lapply(seq_along(network.maps), function(n){
    compute_network_cv(
      participant_df = subj.maps[[s]],
      network_df = network.maps[[n]], network_name = names(network.maps)[[n]],
      network_type = "auto")
  }) %>% reduce(full_join, by="subject") %>%
    rename_at(.vars = vars(-subject), .funs=function(x) paste0("coefficient of variation_-_",sub("_cv","",x)))
})
names(q4.a) <- names(subj.maps)

# ====================== # question 4.B
q4.b <- lapply(seq_along(subj.maps), function(s){
  lapply(seq_along(network.maps), function(n){
    compute_dice(
      participant_df = subj.maps[[s]],
      network_df = network.maps[[n]], network_name = names(network.maps)[[n]],
      network_type = "auto")
  }) %>% reduce(full_join, by="subject") %>%
    rename_at(.vars = vars(-subject), .funs=function(x) paste0("Dice coefficient_-_",sub("_dice","",x)))
})
names(q4.b) <- names(subj.maps)

# ====================== # question 5
q5 <- lapply(seq_along(network.maps), function(n){
  compute_amplitude_modulation(
    task_df = subj.maps$task,  rest_df = subj.maps$falff,
    network_df = network.maps[[n]], network_name = names(network.maps)[[n]],
    network_type = "auto")
}) %>% reduce(full_join, by="subject") %>%
  rename_at(.vars = vars(-subject), .funs=function(x) paste0("task-rest amplitude modulation_-_",sub("_amp_mod","",x)))

# ====================== # question 6
q6 <- lapply(seq_along(network.maps), function(n){
  compute_mean_abs_residual(
    residual_df = subj.maps$resids, 
    network_df = network.maps[[n]], network_name = names(network.maps)[[n]],
    network_type = "auto")
}) %>% reduce(full_join, by="subject") %>%
  rename_at(.vars = vars(-subject), .funs=function(x) paste0("mean(|residuals|)_-_",sub("_mar","",x)))

###############
# combine all #
###############
sub.A <- list(q1.a, q1.b, q5,q6) %>% reduce(full_join, by = "subject")
sub.B.task <- list(q2.a$task, q2.b$task, q3$task, q4.a$task, q4.b$task) %>% reduce(full_join, by = "subject") %>%
  rename_at(.vars = vars(-c(subject)), .funs=function(x)paste0("task___",x))
sub.B.resids <- list(q2.a$resids, q2.b$resids, q3$resids, q4.a$resids, q4.b$resids) %>% reduce(full_join, by = "subject") %>%
  rename_at(.vars = vars(-c(subject)), .funs=function(x)paste0("resids___",x))
sub.B.falff <- list(q2.a$falff, q2.b$falff, q3$falff, q4.a$falff, q4.b$falff) %>% reduce(full_join, by = "subject") %>%
  rename_at(.vars = vars(-c(subject)), .funs=function(x)paste0("falff___",x))

all.metrics <- list(sub.A, sub.B.task, sub.B.resids, sub.B.falff) %>% reduce(full_join,by="subject")

## correct for age and sex
demo <- read_csv("data/demo-full.csv")
all.metrics.2 <- all.metrics[,-c(113:116)] %>% inner_join(demo %>% select(subject=te_id, MRI_age, sex)) %>%
  relocate(MRI_age, sex, .after = subject)
summary(all.metrics.2)
all.metrics.3 <- cbind(all.metrics.2[,1],
                       all.metrics.2[,-c(1:3)] %>% mutate_all(.funs = function(xx){
                         df <- all.metrics.2[,2:3] %>% mutate(y=xx, sex = as.numeric(sex=="Male"))
                         z_from_lm(df[,3],df[,1:2])
                       }))
write_rds(list(Q1A = q1.a, Q1B = q1.b, Q2A = q2.a, Q2B = q2.b, Q3 = q3, 
               Q4A= q4.a, Q4B = q4.b,Q5 = q5, Q6 = q6, all = all.metrics, all_corrected = all.metrics.3), 
          file = paste0(data.dir, "all-new-fMRI-metrics.rds"),compress = "gz")

################################################################################
################################################################################
# 3. CORRELATE METRICS TO LANGUAGE/COGNITION COMPONENTS
################################################################################
################################################################################
m123 <- inner_join(lang.cog.c, all.metrics.3 %>% rename(te_id = subject)) %>%
  select(-c(contains(c("_x","_y","_z","dice"))))
df.res <- corr.table(m123[,-c(1)]) %>%
  filter(V1 %in% colnames(lang.cog.c), !V2 %in% colnames(lang.cog.c)) %>%
  filter(V1 %in% colnames(lang.cog.c)[c(2:4,11)]) %>%
  mutate(FDR = p.adjust(pval,"fdr"),
         V1=factor(V1, colnames(lang.cog.c)),
         cat2 = case_when(grepl("task___",V2)~"task",
                          grepl("resids___",V2)~"resids",
                          grepl("falff___",V2)~"falff",
                          T~""), 
         cat1 = case_when(grepl("shared",V1)~"",grepl("language",V1)~"language",grepl("cognition",V1)~"cognition"),
         V2 = sub(".*___","",V2),
         metric = sub("_-_.*","",V2),V2 = sub(".*_-_","",V2),
         V2 = sub("lang_NS", "LNS",sub("lang_lipkin","LL",sub("mdn","MDN",V2))))
  
df.res %>%
  ggplot(aes(V1,V2,fill=r,label=case_when(FDR<0.05~"*",pval<0.05~small.circle,T~"")))+
  geom_tile()+redblu.col.gradient.2(label="r")+my.guides+geom_text()+
  ggh4x::facet_nested(rows = vars(metric,cat2),scales="free",space="free",
                      nest_line = element_line(linewidth = 0.6),solo_line = T)+
  bw.theme+theme(axis.text.x.bottom = element_text(angle=90,hjust=1,vjust=0.5),
                 strip.text.y.right = element_text(angle = 0))+
  labs(x="",y="",caption = paste0("n(samples): ",nrow(m123),"\n",
                                  "LL: language network probability map (Lipkin)\n",
                                  "LNS: language network thresholded statistic map (Neurosynth)\n",
                                  "MDN: Multiple Demant Network probability map\n",
                                  "mito_MRC: mitochondrial respiratory capacity\n",
                                  "methods:\n",
                                  "    network-weighted angagement: High values indicate stronger engagement in that network\n",
                                  "    coefficient of variation: (standard deviation divided by absolute mean); high mean activation is spatially heterogeneous\n",
                                  "    peak-based: highest peaks/values indicating focal “hotspots” \n",
                                  "    selectivity: engagement score (NetA - NetB)/(NetA + NetB)\n",
                                  "    task-rest amplitude modulation: average proportional change from rest to task; averaging (task−rest)/rest across voxels\n"))
ggsave2(paste0(fig.dir,"PCs-to-all-new-fMRI-metrics.pdf"),9.5,20)


## scatterplot for select
p1 <- m123 %>% pivot_longer(cols = starts_with("task to resting-state euclidean")) %>% 
  pivot_longer(cols = c(`language-specific.PC1`, `language-specific.PC2`, 
                        `cognition-specific.PC1`, `shared language-cognition CC1`), 
               names_to = "comp", values_to = "comp_score") %>%
  filter(!grepl("MRC",name)) %>%
  mutate(name=sub(".*_","",name),
         name = case_when(grepl("mdn",name)~"MDN",
                          grepl("lipkin",name)~"language (Lipkin)",
                          grepl("NS",name)~"language (Neurosynth)",T~name)) %>%
  select(name, value,comp, comp_score) %>%
  ggplot(aes(comp_score,value,color=name))+
  geom_point(shape=1,alpha=0.3)+geom_smooth(method="lm",se=F)+ci_ribbon.multi+
  ggpubr::stat_cor(show.legend = F,size=2.5)+
  scale_color_manual(values = palette.1,name="")+ 
  ggh4x::facet_grid2(cols = vars(comp))+
  bw.theme+labs(x="Component Score",y="Euclidean Distance")

p2 <- m123 %>% pivot_longer(cols = starts_with("mean(|residuals|)")) %>% 
  pivot_longer(cols = c(`language-specific.PC1`, `language-specific.PC2`, 
                        `cognition-specific.PC1`, `shared language-cognition CC1`), 
               names_to = "comp", values_to = "comp_score") %>%
  filter(!grepl("MRC",name)) %>%
  mutate(name=sub(".*_","",name),
         name = case_when(grepl("mdn",name)~"MDN",
                          grepl("lipkin",name)~"language (Lipkin)",
                          grepl("NS",name)~"language (Neurosynth)",T~name)) %>%
  select(name, value,comp, comp_score) %>%
  ggplot(aes(comp_score,value,color=name))+
  geom_point(shape=1,alpha=0.3)+geom_smooth(method="lm",se=F)+ci_ribbon.multi+
  ggpubr::stat_cor(show.legend = F,size=2.5)+
  scale_color_manual(values = palette.1[-1],name="")+ 
  ggh4x::facet_grid2(cols = vars(comp))+
  bw.theme+labs(x="Component Score",y="Mean of Residuals")

patchwork::wrap_plots(p1,p2,nrow = 2)
ggsave2(paste0(fig.dir,"PCs-to-select-new-fMRI-metrics.pdf"),9,6.5)

df.res %>% filter(!grepl("MRC",V2)) %>% 
  mutate(V2=sub(".*_","",V2),
         V2 = case_when(grepl("MDN",V2)~"MDN",
                        grepl("LL",V2)~"language (Lipkin)",
                        grepl("NS",V2)~"language (Neurosynth)",T~V2),
         r=signif(r,4),pval=signif(pval,4)) %>%
  select(component = V1, metric, source = cat2, ROI = V2, pearson=r, `p-value`=pval) %>%
  write_tsv("data/derivatives/tables/pcs-to-fmri-metrics.tsv")

################################################################################
################################################################################
# 4. CORRELATIONS OF CONNECTIVITY MEASURES TO COMPONENTS
################################################################################
################################################################################
load("data/derivatives/ages-sex-corrected-fMRI.rda")
## get connectivity values from resting-state and task-based
rest.conn.corr <- corr.table(inner_join(fMRI.resid$rest_conn,lang.cog.c[c(1:4,11)])%>%
                               select(-te_id),"spearman") %>%
  filter(V1 %in% colnames(fMRI.resid$rest_conn),!V2 %in% colnames(fMRI.resid$rest_conn))

task.conn.corr <- corr.table(inner_join(fMRI.resid$task_c,lang.cog.c[c(1:4,11)])%>%
                               select(-te_id),"spearman") %>%
  filter(V1 %in% colnames(fMRI.resid$task_conn), !V2 %in% colnames(fMRI.resid$task_conn))

########################
## connectivity plots ##
########################
# shaping the matrix
library(brainconn)
custom_atlas <- read.csv("/wdata/msmuhammad/refs/Schaefer2018/Parcellations/MNI/Centroid_coordinates/Schaefer2018_100Parcels_17Networks_order_FSLMNI152_2mm.Centroid_RAS.csv")%>%
  select(ROI.Name=2, x.mni=3,y.mni=4,z.mni=5) %>% mutate(ROI.Name=sub("17Networks_","",ROI.Name))
make_sq_mat <- function(df) {
  df1 <- df %>% separate(V1, into=c("roi1","roi2"),sep="--") %>% mutate(r=ifelse(FDR<0.01,r,0)) %>%
    select(roi1,roi2,val=r)
  df2 <- rbind(df1,df1%>%rename(roi1=roi2,roi2=roi1),
               data.frame(roi1=unique(c(df1$roi1,df1$roi2)),roi2=unique(c(df1$roi1,df1$roi2)),val=0))
  df3 <- df2 %>% pivot_wider(names_from = roi2,values_from = val,id_cols = roi1)%>%column_to_rownames("roi1")
  return(df3[rownames(df3),rownames(df3)])
}
nets.cols <- c(palette.1[1:7]);names(nets.cols) <- c("Cont","Default","DorsAttn","Limbic","SalVentAttn","SomMot","Vis")


## resting-state
p1 <- brainconn(atlas = "schaefer100_n7", view = "top", all.nodes = F, 
                conmat = make_sq_mat(rest.conn.corr %>% filter(V2=="shared language-cognition CC1")) %>% mutate_all(.funs = abs) %>% as.data.frame(),
                edge.color = palette.2[3],labels = F,edge.color.weighted = F,scale.edge.width = c(0.5,2))+
  scale_color_manual(values = nets.cols)+labs(color="network",title = "shared language-cognition CC1")

p2 <- brainconn(atlas = "schaefer100_n7", view = "top", all.nodes = F, 
                conmat = make_sq_mat(rest.conn.corr %>% filter(V2=="language-specific.PC1")) %>% mutate_all(.funs = abs) %>% as.data.frame(),
                edge.color = palette.2[3],labels = F,edge.color.weighted = F,scale.edge.width = c(0.5,2))+
  scale_color_manual(values = nets.cols)+labs(color="network",title = "language-specific PC1")

p3 <- brainconn(atlas = "schaefer100_n7", view = "top", all.nodes = F, 
                conmat = make_sq_mat(rest.conn.corr %>% filter(V2=="language-specific.PC2")) %>% mutate_all(.funs = abs) %>% as.data.frame(),
                edge.color = palette.2[3],labels = F,edge.color.weighted = F,scale.edge.width = c(0.5,2))+
  scale_color_manual(values = nets.cols)+labs(color="network",title = "language-specific PC2")

p4 <- brainconn(atlas = "schaefer100_n7", view = "top", all.nodes = F, 
                conmat = make_sq_mat(rest.conn.corr %>% filter(V2=="cognition-specific.PC1")) %>% mutate_all(.funs = abs) %>% as.data.frame(),
                edge.color = palette.2[3],labels = F,edge.color.weighted = F,scale.edge.width = c(0.5,2))+
  scale_color_manual(values = nets.cols)+labs(color="network",title = "cognition-specific PC1")

## task-based
p5 <- brainconn(atlas = "schaefer100_n7", view = "top", all.nodes = F, 
                conmat = make_sq_mat(task.conn.corr %>% filter(V2=="shared language-cognition CC1")) %>% mutate_all(.funs = abs) %>% as.data.frame(),
                edge.color = palette.2[3],labels = F,edge.color.weighted = F,scale.edge.width = c(0.5,2))+
  scale_color_manual(values = nets.cols)+labs(color="network",title = "shared language-cognition CC1")

p6 <- brainconn(atlas = "schaefer100_n7", view = "top", all.nodes = F, 
                conmat = make_sq_mat(task.conn.corr %>% filter(V2=="language-specific.PC1")) %>% mutate_all(.funs = abs) %>% as.data.frame(),
                edge.color = palette.2[3],labels = F,edge.color.weighted = F,scale.edge.width = c(0.5,2))+
  scale_color_manual(values = nets.cols)+labs(color="network",title = "language-specific PC1")

p7 <- brainconn(atlas = "schaefer100_n7", view = "top", all.nodes = F, 
                conmat = make_sq_mat(task.conn.corr %>% filter(V2=="language-specific.PC2")) %>% mutate_all(.funs = abs) %>% as.data.frame(),
                edge.color = palette.2[3],labels = F,edge.color.weighted = F,scale.edge.width = c(0.5,2))+
  scale_color_manual(values = nets.cols)+labs(color="network",title = "language-specific PC2")

p8 <- brainconn(atlas = "schaefer100_n7", view = "top", all.nodes = F, 
                conmat = make_sq_mat(task.conn.corr %>% filter(V2=="cognition-specific.PC1")) %>% mutate_all(.funs = abs) %>% as.data.frame(),
                edge.color = palette.2[3],labels = F,edge.color.weighted = F,scale.edge.width = c(0.5,2))+
  scale_color_manual(values = nets.cols)+labs(color="network",title = "cognition-specific PC1")


patchwork::wrap_plots(p1,p4,p2,p3,ncol = 1)
ggsave2(paste0(fig.dir,"PCs-to-rest-conn_brain.pdf"),6,17)
patchwork::wrap_plots(p5,p8,p6,p7,ncol = 1)
ggsave2(paste0(fig.dir,"PCs-to-task-conn_brain.pdf"),6,17)
patchwork::wrap_plots(p5,p8,p6,p7,ncol = 2)
ggsave2(paste0(fig.dir,"PCs-to-task-conn_brain_V2.pdf"),10,10)

patchwork::wrap_plots(patchwork::wrap_plots(p1,p4,p2,p3,ncol = 1),
                      patchwork::wrap_plots(p5,p8,p6,p7,ncol = 1),ncol=2)
ggsave2(paste0(fig.dir,"PCs-to-rest-and-task-conn_brain.pdf"),10,17)

################################################################################
################################################################################