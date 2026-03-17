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
# 0. LOAD NEEDED DATA
################################################################################
################################################################################
## get demographics data
demo <- read_csv("data/demo-full.csv") %>% mutate(devGenes_id=sub("_1","",devGenes_id))

## get starting data (ISS features and cognition)
cog.raw <- read_rds("data/m1m2.rds")[,c(1,3:9,15:26)] %>% 
  rename_all(.funs = function(x)sub("_age_corrected_standard_score","_NIH",x))
iss.0 <- read_rds(correct_path("/wdata/msmuhammad/projects/RPOE/language/data/derivatives/PSVC-USE-THIS.rds"))
iss.features <- iss.0$task_based_features %>% pivot_longer(cols = -c(1:2)) %>% 
  mutate(new_n=paste0(case_when(task=="COWAT"~"phonemic",task=="WAT"~"semantic"),"___",name)) %>% filter(!is.infinite(value))%>%
  pivot_wider(names_from = new_n,values_from = value,id_cols = te_id) %>%
  inner_join(iss.0$raw_features$RAN_duration %>% 
               rename_at(.vars=vars(starts_with("RAN")), .funs=function(c) sub("RAN_duration_","RAN___",c)) %>% 
               inner_join(iss.0$raw_features$PS_faces_duration %>% rename("face_matching___duration"=2)))
colnames(iss.features)
ids.to.keep <- intersect(iss.features$te_id, cog.raw$te_id)

all.raw <- list("iq" = cog.raw %>% select(-c(ends_with("NIH"))) %>% filter(te_id %in% ids.to.keep),
                "nih" = cog.raw %>% select(te_id, ends_with("NIH")) %>% filter(te_id %in% ids.to.keep),
                "language" = iss.features %>% filter(te_id %in% ids.to.keep))

################################################################################
################################################################################
# 1. CORRECT FOR AGE AND SEX EFFECTS
################################################################################
################################################################################
registerDoMC(5)
all.resid <- lapply(all.raw,function(b){
  if (any(grepl("unique_word_co|oral_reading",colnames(b)))) {
    demo.clean <- demo %>% select(te_id, sexM=sex, nih_age) %>% mutate(sexM=as.numeric(sexM=="Male"))
  } else if(any(grepl("VCI_composite",colnames(b)))) {
    demo.clean <- demo %>% mutate(iq_age=ifelse(is.na(iq_age),nih_age,iq_age),sexM=as.numeric(sex=="Male")) %>% select(te_id, sexM=sex, nih_age)
  } else{demo.clean <- demo %>% select(te_id, sexM=sex, MRI_age) %>% mutate(sexM=as.numeric(sexM=="Male"))}
  df <- inner_join(demo.clean, b)
  cbind(te_id=df[,1],do.call(cbind,lapply(df[,-c(1:3)], function(y) z_from_lm(y,df[,2:3]))))
})
all.resid[["cog"]] <- inner_join(all.resid$iq,all.resid$nih)
all.resid <- lapply(all.resid, function(xx) xx %>% filter(te_id %in% iss.features$te_id))
save(all.raw, all.resid, file = ("data/derivatives/ages-sex-corrected-cog-and-lang.rda"))
load(file = ("data/derivatives/ages-sex-corrected-cog-and-lang.rda"))
################################################################################
################################################################################
# 2. CORRECT fMRI DATA
################################################################################
################################################################################
roi.meta <- read_rds("/wdata/msmuhammad/refs/Schaefer2018/Parcellations/MNI/roi-meta.rds")
falff.net <- read_rds("/wdata/msmuhammad/projects/RPOE/mri/data/derivatives/R-func/REST-fALFF-voxel-wise.rds") %>% 
  drop_na(roi_name) %>% mutate(roi_name=sub("17Networks_","",roi_name)) %>%
  inner_join(roi.meta %>% select(roi_name, network=final_network_hem)) %>%
  group_by(network) %>% summarise_at(.vars = vars(starts_with("sub")), .funs = function(x) mean(x, na.rm=T)) %>%
  rename_all(.funs = function(x) sub("sub__","",x)) %>% 
  column_to_rownames("network") %>% t() %>% as.data.frame() %>% rownames_to_column("te_id")
reho.net <- read_rds("/wdata/msmuhammad/projects/RPOE/mri/data/derivatives/R-func/REST-ReHo-voxel-wise.rds") %>%
  drop_na(roi_name) %>% mutate(roi_name=sub("17Networks_","",roi_name)) %>%
  inner_join(roi.meta %>% select(roi_name, network=final_network_hem)) %>%
  group_by(network) %>% summarise_at(.vars = vars(starts_with("sub")), .funs = function(x) mean(x, na.rm=T)) %>%
  rename_all(.funs = function(x) sub("sub__","",x)) %>% 
  column_to_rownames("network") %>% t() %>% as.data.frame() %>% rownames_to_column("te_id")
roi.conn <- read_rds("/wdata/msmuhammad/projects/RPOE/mri/data/derivatives/R-func/functional-connectivity-rest-and-task-pc-corr.rds")
rest.conn <- t(roi.conn$`resting-state` %>% column_to_rownames("index") %>% select(-ROI1, -ROI2)) %>% as.data.frame() %>% rownames_to_column("te_id")
task.conn <- t(roi.conn$task %>% column_to_rownames("index") %>% select(-ROI1, -ROI2)) %>% as.data.frame() %>% rownames_to_column("te_id")
task.falff.euc <- read_rds("/wdata/msmuhammad/projects/RPOE/mri/data/derivatives/R-func/task-falff-euc-or-dotprod-to-others-and-themselves.rds")$raw

fMRI.raw <- list("rest_conn"=rest.conn,"task_conn"=task.conn,
                 "falff_net"=falff.net, "reho_net"=reho.net)
fMRI.resid <- lapply(fMRI.raw,function(b){
  demo.clean <- demo %>% select(te_id, sexM=sex, MRI_age) %>% mutate(sexM=as.numeric(sexM=="Male"))
  df <- inner_join(demo.clean, b)
  cbind(te_id=df[,1],do.call(cbind,lapply(df[,-c(1:3)], function(y) z_from_lm(y,df[,2:3]))))
})
fMRI.resid <- lapply(fMRI.resid, function(xx) xx %>% filter(te_id %in% iss.features$te_id))
save(fMRI.raw, fMRI.resid, file = ("data/derivatives/ages-sex-corrected-fMRI.rda"))
load(file = ("data/derivatives/ages-sex-corrected-fMRI.rda"))

################################################################################
################################################################################
# 3. CORRECT sMRI DATA
################################################################################
################################################################################
vols <- read_rds("/wdata/msmuhammad/projects/RPOE/mri/data/derivatives/brain-vols-synthreg-raw.rds") %>%
  rename_all(.funs = function(x)str_replace_all(x,pattern = " ","_"))
vols <- vols %>% mutate_at(.vars = vars(-c(te_id,total_intracranial)), .funs = function(x) x/vols$total_intracranial)
t1t2 <- read_rds("/wdata/msmuhammad/projects/RPOE/mri/data/derivatives/t1t2-ratios-raw.rds") %>%
  mutate(structures=str_replace_all(structures," ","_")) %>%
  pivot_wider(names_from = structures, values_from = NZMed, id_cols = te_id)
sa.st <- read_rds("/wdata/msmuhammad/projects/RPOE/mri/data/derivatives/brain-thickness-dldirect-raw.rds")

sMRI.raw <- list("vols"=vols,"t1t2"=t1t2,"sa.st"=sa.st)
sMRI.resid <- lapply(sMRI.raw,function(b){
  demo.clean <- demo %>% select(te_id, sexM=sex, MRI_age) %>% mutate(sexM=as.numeric(sexM=="Male"))
  df <- inner_join(demo.clean, b)
  cbind(te_id=df[,1],do.call(cbind,lapply(df[,-c(1:3)], function(y) z_from_lm(y,df[,2:3]))))
})
sMRI.resid <- lapply(sMRI.resid, function(xx) xx %>% filter(te_id %in% iss.features$te_id))
save(sMRI.raw, sMRI.resid, file = ("data/derivatives/ages-sex-corrected-sMRI.rda"))
load(file = ("data/derivatives/ages-sex-corrected-sMRI.rda"))

################################################################################
################################################################################
# 4. CORRECT DTI DATA
################################################################################
################################################################################
DTI.raw <- read_rds("/wdata/msmuhammad/projects/RPOE/dwi/data/derivatives/recognized-tracts-summary-stats-DSI_RAW.rds") %>%
  mutate(roi=sub("ProjectionBasalGanglia","BG",str_replace_all(roi,"Association_","")))%>%
  pivot_wider(names_from = roi,values_from = value,id_cols = c(te_id,feature)) %>%
  select_if(function(x)sum(is.na(x))==0) %>%
  mutate(feature = str_replace_all(str_replace_all(feature,"\\(mm\\)|\\(mm\\^3\\)|\\(mm\\^2\\)","")," ","_"))%>%
  filter(!feature %in% c("1st_quarter_volume","2nd_and_3rd_quarter_volume","4th_quarter_volume",
                         "area_of_end_region_1","radius_of_end_region_1","volume_of_end_branches_1",
                         "area_of_end_region_2","radius_of_end_region_2","volume_of_end_branches_2",
                         "rd","iso","rdi"))%>%
  mutate(feature=ifelse(feature=="dti_fa", "FA",ifelse(nchar(feature)==2,toupper(feature),feature)))%>%
  pivot_longer(cols = -c(1:2)) %>% mutate(new_name = paste0(feature,"___",name)) %>%
  pivot_wider(names_from = new_name, values_from = value, id_cols = te_id)

DTI.resid <- function(b=DTI.raw){
  demo.clean <- demo %>% select(te_id, sexM=sex, MRI_age) %>% mutate(sexM=as.numeric(sexM=="Male"))
  df <- inner_join(demo.clean, b)
  cbind(te_id=df[,1],do.call(cbind,lapply(df[,-c(1:3)], function(y) z_from_lm(y,df[,2:3]))))
}
DTI.resid <- DTI.resid(DTI.raw) %>% filter(te_id %in% iss.features$te_id)
save(DTI.raw, DTI.resid, file = ("data/derivatives/ages-sex-corrected-DTI.rda"))
load(file = ("data/derivatives/ages-sex-corrected-DTI.rda"))

################################################################################
################################################################################

################################################################################
################################################################################
