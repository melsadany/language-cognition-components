################################################################################
################################################################################
rm(list = ls());gc()
device <- ifelse(grepl("/LSS/", system("cd &pwd", intern = T)), "IDAS", "argon")
source(paste0(ifelse(device == "IDAS", "~/LSS", "/Dedicated"),"/jmichaelson-wdata/msmuhammad/msmuhammad-source.R"))

library(RGCCA);library(purrr);library(psych)
library(future);library(future.apply);plan(multisession, workers = 30)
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

## get starting data (ISS features and cognition (corrected for age and sex))
load(file = "data/derivatives/ages-sex-corrected-cog-and-lang.rda")


################################################################################
################################################################################
# 1. PREP FOR CCA
################################################################################
################################################################################
# Create results (data and figs) directory if it doesn't exist
fig.dir <- paste0(project.dir,"/figs/rgcca_results/")
data.dir <- paste0(project.dir,"/data/derivatives/rgcca-results/")
lapply(c(fig.dir,data.dir), function(fn) dir.create(fn, recursive = T, showWarnings = F))

# Scale features (important for RGCCA)
lang.scaled <- scale(all.resid$language[,-1])
cog.scaled <- scale(all.resid$cog[,-1])

cat(paste("Final dimensions:",
          paste0("  Samples: ", nrow(lang.scaled)),
          paste0("  Language features: ", ncol(lang.scaled)),
          paste0("  cog features: ", ncol(cog.scaled)),
          sep="\n"))

################################################################################
################################################################################
# 2. RGCCA IMPLEMENTATION WITH CROSS-VALIDATION
################################################################################
################################################################################
# Prepare data blocks
blocks <- list(language = as.matrix(lang.scaled),cognition = as.matrix(cog.scaled))

# Connection matrix (maximize correlation between blocks)
connection_matrix <- matrix(c(0, 1, 1, 0), nrow = 2)

# Define tau grid for regularization
# Tau = 0: No regularization (risky with N < p)
# Tau = 1: Maximum regularization
tau_grid <- expand.grid(
  tau_lang = seq(0.1, 0.9, by = 0.2),  # More regularization for language
  tau_cog = seq(0.1, 0.7, by = 0.2)    # Less regularization for cognition/IQ
)

################################################################################
################################################################################
# 3. NESTED CROSS-VALIDATION FOR PARAMETER TUNING
################################################################################
################################################################################

cv_rgcca <- function(tau_lang, tau_cog, n_folds = 5, n_repeats = 10) {
  # Repeated k-fold CV
  n <- nrow(lang.scaled)
  cv_scores <- numeric(n_repeats)
  
  for (r in 1:n_repeats) {
    set.seed(123 + r)
    folds <- sample(rep(1:n_folds, length.out = n))
    fold_scores <- numeric(n_folds)
    
    for (fold in 1:n_folds) {
      # Split data
      test_idx <- which(folds == fold)
      train_idx <- which(folds != fold)
      
      # Training blocks
      train_blocks <- list(language = as.matrix(lang.scaled[train_idx, ]),
                           cognition = as.matrix(iq.scaled[train_idx, ]))
      
      # Fit RGCCA on training
      rgcca_train <- tryCatch({
        rgcca(blocks = train_blocks,
              connection = connection_matrix,
              tau = c(tau_lang, tau_cog),
              ncomp = c(1, 1),
              scheme = "horst",  # Maximize correlation
              verbose = FALSE,
              scale = FALSE,     # Already scaled
              init = "svd")
      }, error = function(e) NULL)
      
      if (!is.null(rgcca_train)) {
        # Calculate canonical correlation on training
        train_corr <- cor(rgcca_train$Y$language[, 1],
                          rgcca_train$Y$cognition[, 1])[1]
        fold_scores[fold] <- train_corr
      }
    }
    cv_scores[r] <- mean(fold_scores, na.rm = TRUE)
  }
  return(mean(cv_scores, na.rm = TRUE))
}

# Run CV in parallel (this takes time but is essential)
cat("Running cross-validation for parameter tuning...\n")
cv_results <- future_apply(tau_grid, 1, function(row) {
  cv_rgcca(row[1], row[2], n_folds = 5, n_repeats = 10)
})

tau_grid$cv_score <- cv_results
best_idx <- which.max(tau_grid$cv_score)
best_tau <- tau_grid[best_idx, ]

cat(paste("=== Best Parameters from CV ===",
          paste0("Tau (language): ", best_tau$tau_lang),
          paste0("Tau (cognition): ", best_tau$tau_cog),
          paste0("CV canonical correlation: ", best_tau$cv_score),
          sep = "\n"))

################################################################################
################################################################################
# 4. FINAL RGCCA MODEL WITH OPTIMAL PARAMETERS
################################################################################
################################################################################
# Fit final model with all data
rgcca_final <- rgcca(blocks = blocks,
                     connection = connection_matrix,
                     tau = c(best_tau$tau_lang, best_tau$tau_cog),
                     ncomp = c(1, 1),
                     scheme = "horst",
                     verbose = TRUE,
                     scale = FALSE,
                     init = "svd")

# Extract canonical variates
lang_canonical <- rgcca_final$Y$language[, 1]
cog_canonical <- rgcca_final$Y$cognition[, 1]

# Calculate final canonical correlation
final_corr <- cor(lang_canonical, cog_canonical)[1]
cat(sprintf("\nFinal canonical correlation: %.4f\n", final_corr))

################################################################################
################################################################################
# 5. VARIANCE EXPLAINED 
################################################################################
################################################################################
lang_var <- rgcca_final$AVE$AVE_X$language
cog_var <- rgcca_final$AVE$AVE_X$cognition

cat(paste("=== Variance Explained ==="),
          sprintf("Language features: %.2f%%", lang_var * 100),
          sprintf("Cognition features: %.2f%%", cog_var * 100),
          sep="\n")

# Top contributing features
top_lang_features <- rgcca_final$a$language[order(abs(rgcca_final$a$language),decreasing = T),][1:20] %>%
  as.data.frame() %>% rownames_to_column("feature") %>% rename("loading" = 2)
top_cog_features <- rgcca_final$a$cognition[order(abs(rgcca_final$a$cognition),decreasing = T),] %>%
  as.data.frame() %>% rownames_to_column("feature") %>% rename("loading" = 2)

################################################################################
################################################################################
# 6. STABILITY ASSESSMENT - SPLIT-HALF RELIABILITY
################################################################################
################################################################################

split_half_reliability <- function(n_splits = 1000) {
  n <- nrow(lang.scaled)
  reliability_scores <- numeric(n_splits)
  loading_correlations <- numeric(n_splits)
  
  for (i in 1:n_splits) {
    # Random split
    split1 <- sample(1:n, floor(n/2))
    split2 <- setdiff(1:n, split1)
    
    # Check minimum sample size
    if (length(split1) < 20 || length(split2) < 20) next
    
    # Fit RGCCA on both splits with same parameters
    blocks1 <- list(language = as.matrix(lang.scaled[split1, ]),
                    cognition = as.matrix(iq.scaled[split1, ]))
    
    blocks2 <- list(language = as.matrix(lang.scaled[split2, ]),
                    cognition = as.matrix(iq.scaled[split2, ]))
    
    rgcca1 <- rgcca(blocks = blocks1,
                    connection = connection_matrix,
                    tau = c(best_tau$tau_lang, best_tau$tau_cog),
                    ncomp = c(1, 1),
                    scheme = "horst",
                    verbose = F,
                    scale = F)
    
    rgcca2 <- rgcca(blocks = blocks2,
                    connection = connection_matrix,
                    tau = c(best_tau$tau_lang, best_tau$tau_cog),
                    ncomp = c(1, 1),
                    scheme = "horst",
                    verbose = F,
                    scale = F)
    
    # Align directions (sign can flip)
    if (cor(rgcca1$a$language[, 1], rgcca_final$a$language[, 1]) < 0) {
      rgcca1$a$language[, 1] <- -rgcca1$a$language[, 1]
    }
    if (cor(rgcca2$a$language[, 1], rgcca_final$a$language[, 1]) < 0) {
      rgcca2$a$language[, 1] <- -rgcca2$a$language[, 1]
    }
    
    # Calculate loading correlation
    load_corr <- cor(rgcca1$a$language[, 1], rgcca2$a$language[, 1])
    loading_correlations[i] <- load_corr
    
    # Spearman-Brown prophecy formula
    reliability_scores[i] <- (2 * load_corr) / (1 + load_corr)
  }
  
  return(list(reliability = reliability_scores[!is.na(reliability_scores)],
              loading_correlations = loading_correlations[!is.na(loading_correlations)]))
}

cat("\nCalculating split-half reliability...\n")
reliability_results <- split_half_reliability(n_splits = 500)

cat(paste("=== Split-Half Reliability ===",
          (sprintf("Mean reliability: %.3f", mean(reliability_results$reliability, na.rm = TRUE))),
          (sprintf("SD reliability: %.3f", sd(reliability_results$reliability, na.rm = TRUE))),
          (sprintf("95%% CI: [%.3f, %.3f]",
                   quantile(reliability_results$reliability, 0.025, na.rm = TRUE),
                   quantile(reliability_results$reliability, 0.975, na.rm = TRUE))),
          sep="\n"))

################################################################################
################################################################################
# 7. LEAVE-ONE-OUT STABILITY ANALYSIS
################################################################################
################################################################################
loocv_stability <- function() {
  n <- nrow(lang.scaled)
  canonical_corrs <- numeric(n)
  
  for (i in 1:n) {
    train_idx <- setdiff(1:n, i)
    train_blocks <- list(language = as.matrix(lang.scaled[train_idx, ]),
                         cognition = as.matrix(iq.scaled[train_idx, ]))
    
    rgcca_loo <- rgcca(blocks = train_blocks,
                       connection = connection_matrix,
                       tau = c(best_tau$tau_lang, best_tau$tau_cog),
                       ncomp = c(1, 1),
                       scheme = "horst",
                       verbose = FALSE,
                       scale = FALSE)
    
    canonical_corrs[i] <- cor(rgcca_loo$Y$language[, 1],rgcca_loo$Y$cognition[, 1])[1]
  }
  return(canonical_corrs)
}

cat("\nRunning LOOCV stability analysis...\n")
loocv_corrs <- loocv_stability()

cat(paste("=== LOOCV Stability ===",
          (sprintf("Mean canonical correlation: %.4f", mean(loocv_corrs, na.rm = TRUE))),
          (sprintf("SD canonical correlation: %.4f", sd(loocv_corrs, na.rm = TRUE))),
          (sprintf("Range: [%.4f, %.4f]", min(loocv_corrs, na.rm = TRUE), max(loocv_corrs, na.rm = TRUE))),
          sep="\n"))

################################################################################
################################################################################
# 8. RESULTS VISUALIZATION
################################################################################
################################################################################

# 1. Parameter tuning results
ggplot(tau_grid, aes(x = tau_lang, y = tau_cog, fill = cv_score)) +
  geom_tile() +
  geom_point(data = best_tau, color = "red", size = 3) +
  scale_fill_viridis_c(name = "Canonical\nCorrelation") +
  labs(title = "RGCCA Parameter Tuning",x = "Tau (Language)", y = "Tau (Cognition)",
       subtitle = sprintf("Best: tau_lang=%.2f, tau_cog=%.2f", best_tau$tau_lang, best_tau$tau_cog)) +
  bw.theme+theme(legend.position = "right")
ggsave2(paste0(fig.dir,"parameter_tuning.pdf"),5,4.3,)

# 2. Canonical variates scatter plot
canonical_df <- data.frame(Language = lang_canonical, Cognition = cog_canonical,
                           te_id = all.resid$language$te_id) %>% relocate(te_id)
ggplot(canonical_df, aes(x = Language, y = Cognition)) +
  geom_point(shape=1,alpha = 0.7, size = 2) +
  geom_smooth(method = "lm", se = FALSE, color = redblu.col.2[2]) +
  ci_ribbon1 + ggpubr::stat_cor(color=palette.1[1])+
  labs(x = "Language Canonical Variate",y = "Cognition Canonical Variate") +
  bw.theme
ggsave(paste0(fig.dir,"canonical_variates.pdf"), width = 4, height = 4, dpi = 300)

# 3. Top feature loadings
top_lang_features$feature <- factor(top_lang_features$feature, levels = top_lang_features$feature[order(top_lang_features$loading)])
top_lang_features %>% 
  mutate(task = sub("___.*","",feature),
         feature2 = sub(".*___","",feature),
         feature = factor(feature, feature[order(loading)])) %>%
  group_by(task) %>% mutate(feature2 = factor(feature2, feature2[order(loading)])) %>%
  ggplot(aes(x = loading, y = feature2)) +
  geom_col(fill = palette.1[3]) + ggh4x::facet_grid2(rows = vars(task),scales = "free",space = "free")+
  labs(title = "Top 20 Language Feature Loadings",x = "Canonical Loading", y = "") +
  bw.theme +theme(axis.text.y = element_text(size = 8))
ggsave(paste0(fig.dir,"top_language_loadings.pdf"), width = 10, height = 8, dpi = 300)

# 4. Reliability distribution
reliability_df <- data.frame(Reliability = reliability_results$reliability)
reliability_df %>% ggplot(aes(x = Reliability)) +
  geom_histogram(bins = 30, fill = "lightblue", color = "black") +
  geom_vline(xintercept = mean(reliability_df$Reliability), 
             color = "red", linetype = "dashed", linewidth = 1) +
  labs(title = "Split-Half Reliability Distribution",
       subtitle = sprintf("Mean = %.3f", mean(reliability_df$Reliability)),
       x = "Spearman-Brown Corrected Reliability",y = "Count") +
  bw.theme
ggsave(paste0(fig.dir,"reliability_distribution.pdf"), width = 6, height = 5, dpi = 300)

################################################################################
################################################################################
# 9. SAVE COMPREHENSIVE RESULTS
################################################################################
################################################################################

results <- list(
  # Model parameters
  tau_parameters = best_tau,
  final_correlation = final_corr,
  
  # Model components
  rgcca_model = rgcca_final,
  canonical_variates = list(language = lang_canonical,cognition = cog_canonical),
  
  # Variance explained
  variance_explained = list(language = lang_var,cognition = cog_var),
  
  # Feature loadings
  loadings = list(language = rgcca_final$a$language[, 1],
                  cognition = rgcca_final$a$cognition[, 1]),
  
  # Top features
  top_features = list(language = top_lang_features,
                      language_morethan_mean_plus_sd_of_abs_loadings = (abs(rgcca_final$a$language) > mean(abs(rgcca_final$a$language))+(sd(abs(rgcca_final$a$language)))),
                      cognition = top_cog_features,
                      cognition_morethan_mean_plus_sd_of_abs_loadings = (abs(rgcca_final$a$cognition) > mean(abs(rgcca_final$a$cognition))+(sd(abs(rgcca_final$a$cognition))))),
  
  # Stability results
  stability = list(cv_results = tau_grid,
                   loocv_correlations = loocv_corrs,
                   split_half_reliability = reliability_results),
  
  # Data information
  data_info = list(n_samples = nrow(lang.scaled),
                   n_language_features = ncol(lang.scaled),
                   n_cognition_features = ncol(iq.scaled))
)

# Save results
write_rds(results, paste0(data.dir,"complete_results.rds"), compress = "gz")

################################################################################
################################################################################
# 10. GENERATE FINAL REPORT
################################################################################
################################################################################

report <- function(){
  cat("\n");cat(rep("=", 50));cat("\n")
  cat("RGCCA ANALYSIS COMPLETE - FINAL REPORT\n")
  cat(rep("=", 50));cat("\n\n")
  
  cat("DATA SUMMARY:\n")
  cat(sprintf("  Samples: %d\n", results$data_info$n_samples))
  cat(sprintf("  Language features: %d\n", results$data_info$n_language_features))
  cat(sprintf("  Cognition features: %d\n\n", results$data_info$n_cognition_features))
  
  cat("MODEL PARAMETERS:\n")
  cat(sprintf("  Tau (language): %.2f\n", results$tau_parameters$tau_lang))
  cat(sprintf("  Tau (cognition): %.2f\n", results$tau_parameters$tau_cog))
  cat(sprintf("  Canonical correlation: %.4f\n\n", results$final_correlation))
  
  cat("VARIANCE EXPLAINED:\n")
  cat(sprintf("  Language features: %.2f%%\n", results$variance_explained$language * 100))
  cat(sprintf("  Cognition features: %.2f%%\n\n", results$variance_explained$cognition * 100))
  
  cat("STABILITY ASSESSMENT:\n")
  cat(sprintf("  LOOCV correlation: %.4f ± %.4f\n", 
              mean(results$stability$loocv_correlations),
              sd(results$stability$loocv_correlations)))
  cat(sprintf("  Split-half reliability: %.3f (95%% CI: [%.3f, %.3f])\n\n",
              mean(results$stability$split_half_reliability$reliability),
              quantile(results$stability$split_half_reliability$reliability, 0.025),
              quantile(results$stability$split_half_reliability$reliability, 0.975)))
  
  cat(paste0("COUNT OF TOP FEATURES (|LOADING| > MEAN(|ALL LOADINGS|) + SD(|ALL LOADINGS|)):\n",
             "language CCA block: \n\tmean: ", round(mean(abs(rgcca_final$a$language)),3),
             "\n\tSD: ", round((sd(abs(rgcca_final$a$language))),3),
             "\n\tthreshold: ", round((mean(abs(rgcca_final$a$language))+(sd(abs(rgcca_final$a$language)))),3),
             "\n\tcount: ",sum(results$top_features$language_morethan_mean_plus_sd_of_abs_loadings)),
      paste0("\ncognition CCA block: \n\tmean: ", round(mean(abs(rgcca_final$a$cognition)),3),
             "\n\tSD: ", round((sd(abs(rgcca_final$a$cognition))),3),
             "\n\tthreshold: ", round((mean(abs(rgcca_final$a$cognition))+(sd(abs(rgcca_final$a$cognition)))),3),
             "\n\tcount: ",sum(results$top_features$cognition_morethan_mean_plus_sd_of_abs_loadings)))
  
  
  cat("\n\nTOP LANGUAGE FEATURES (by loading magnitude):\n")
  print(head(results$top_features$language, 10))
  
  cat("\n");cat(rep("=", 50));cat("\n")
  cat(paste0("All results saved to '",data.dir,"rgcca_complete_results.rds'\n"))
  cat(paste0("Visualizations saved to '",fig.dir,"'\n"))
  cat(rep("=", 50));cat("\n")
}
capture.output(report()) %>% write_lines(file = paste0(fig.dir,"report.txt"))

# Reset parallel plan
plan(sequential)
################################################################################
################################################################################
