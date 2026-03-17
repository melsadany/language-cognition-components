# ============================================================================
# Neuroimaging Metrics Framework: Generalized Implementation
# ============================================================================
# 
# FULLY GENERALIZED: Works with ANY participant map + ANY reference network
# Automatic type detection: probability, t-statistic, or unbounded values
# Proper mathematical handling with explicit directionality rules
# 
# Created: January 12, 2026
# For: PhD research (University of Iowa, Genetics/Computational Track)
# ============================================================================

library(dplyr)
library(purrr)
library(tidyr)

# ============================================================================
# SECTION 1: VALUE TYPE & ALIGNMENT UTILITIES
# ============================================================================

classify_value_type <- function(x) {
  # Purpose: Heuristically label a vector as probability, tstat, or unbounded based on range.
  x_clean <- x[is.finite(x)]
  if (length(x_clean) == 0) return(NA_character_)
  min_val <- min(x_clean)
  max_val <- max(x_clean)
  range_val <- max_val - min_val
  if (min_val >= 0 && max_val <= 1 && range_val < 1.1) {
    "probability"
  } else if (min_val < 0 && max_val > 0 && range_val > 2) {
    "tstat"
  } else {
    "unbounded"
  }
}

normalize_tstat <- function(t_vec) {
  # Purpose: Convert arbitrary t-statistics to a ** weight** while discarding sign (for overlap/weighting)
  a <- abs(t_vec)
  m <- max(a, na.rm = TRUE)
  if (!is.finite(m) || m == 0) return(rep(0, length(a)))
  a / m
}


# ============================================================================
# SECTION 2: NETWORK-WEIGHTED ACTIVATION (GENERALIZED)
# ============================================================================
### For each subject, this computes a weighted average of voxel values inside a network, 
###   where each voxel’s contribution is scaled by the network weight (probability or normalized |t|). 
### High values indicate stronger average engagement of that subject in that network 
###   (e.g., more positive task activation or higher residuals), 
### while low or negative values indicate weaker or deactivated responses in that network.
compute_network_weighted_activation <- function(
    participant_df,
    network_df,
    network_name = "network",
    network_type = c("auto", "probability", "tstat"),
    prob_thresh = NULL) {
  # Purpose: For each subject, compute a network-weighted mean activation inside a network mask
  # subject map is 0-1 multiply by map 
  network_type <- match.arg(network_type)
  
  if (!"weight" %in% names(network_df)) {
    stop("network_df must have a 'weight' column named 'weight'")
  }
  
  df <- participant_df %>%
    left_join(network_df[, c("x", "y", "z", "weight")],
              by = c("x", "y", "z"))
  
  w <- df$weight
  
  if (network_type == "auto") {
    net_sample <- w[is.finite(w)]
    network_type <- classify_value_type(net_sample)
    if (is.na(network_type)) network_type <- "probability"
  }
  
  if (network_type == "tstat") {
    w <- normalize_tstat(w)
  }
  
  if (!is.null(prob_thresh)) {
    w[w < prob_thresh] <- 0
  }
  
  mask <- w > 0 & is.finite(w)
  
  subj_ids <- setdiff(names(participant_df), c("x", "y", "z"))
  
  res <- map_dfr(subj_ids, function(sid) {
    vals <- df[[sid]]
    ok <- mask & is.finite(vals)
    
    if (!any(ok)) {
      tibble(subject = sid, score = NA_real_)
    } else {
      score <- sum(vals[ok] * w[ok]) / sum(w[ok])
      tibble(subject = sid, score = score)
    }
  })
  
  res %>% rename(!!paste0(network_name, "_score") := score)
}

# ============================================================================
# SECTION 3: DISTANCE METRICS
# ============================================================================
### For each subject, this summarizes how different two whole-brain maps are by either 
###   Euclidean distance (sum of squared differences under a square root) 
###   or cosine distance (1 minus pattern similarity). 
### High distances mean the two brain states (e.g., task vs rest) are very different across voxels; 
###   low distances mean they are very similar, indicating little state change.
compute_map_distance <- function(map_A_df, map_B_df,
                                 metric = c("euclidean", "cosine")) {
  # Purpose: For each subject, quantify how different two whole-brain maps are.
  # wo maps A and B with same subjects; joined on (x,y,z)(x,y,z).
  metric <- match.arg(metric)
  
  # Align voxel sets by xyz (inner join)
  df <- map_A_df %>%
    inner_join(map_B_df, by = c("x", "y", "z"),
               suffix = c("_A", "_B"))
  
  subj_ids <- intersect(
    setdiff(names(map_A_df), c("x", "y", "z")),
    setdiff(names(map_B_df), c("x", "y", "z"))
  )
  
  res <- map_dfr(subj_ids, function(sid) {
    a <- df[[paste0(sid, "_A")]]
    b <- df[[paste0(sid, "_B")]]
    
    ok <- is.finite(a) & is.finite(b)
    if (!any(ok)) {
      tibble(subject = sid, distance = NA_real_)
    } else {
      a <- a[ok]; b <- b[ok]
      d <- if (metric == "euclidean") {
        sqrt(sum((a - b)^2))
      } else {
        num <- sum(a * b)
        denom <- sqrt(sum(a^2)) * sqrt(sum(b^2))
        if (denom == 0) NA_real_ else 1 - (num / denom)
      }
      tibble(subject = sid, distance = d)
    }
  })
  
  res
}

# ============================================================================
# SECTION 4: SELECTIVITY & COMPARATIVE METRICS
# ============================================================================
### This function compares two scalar scores (A and B) and returns a normalized 
###   contrast (A−B)/(A+B)(A−B)/(A+B). 
### High positive values mean A is much larger than B (e.g., stronger MDN than language engagement); 
###   high negative values mean B dominates; 
###   values near zero mean the subject engages both systems to a similar degree.
compute_selectivity_index <- function(scores_A, scores_B) {
  # Purpose: Compare two scalar scores (e.g., MDN vs language) into a normalized selectivity index.
  # (scoreA - scoreB)/(scoreA + scoreB)
  # Interpretation: positive → A > B; negative → B > A; magnitude indicates relative dominance.
  scores_A <- scores_A %>% rename(score_A = contains("score"))
  scores_B <- scores_B %>% rename(score_B = contains("score"))
  
  left_join(scores_A, scores_B, by = "subject") %>%
    mutate(
      denom = score_A + score_B,
      selectivity = ifelse(abs(denom) < 1e-10, NA_real_,
                           (score_A - score_B) / denom)
    ) %>%
    select(subject, selectivity)
}

# ============================================================================
# SECTION 5: PEAK METRICS
# ============================================================================
### Within a network, this function finds each subject’s mean activation, 
###   the single voxel with the largest absolute activation, the ratio of peak to mean, 
###   and that voxel’s coordinates. 
### High peak values and peak-to-mean ratios indicate focal “hotspots” of 
###     very strong activation relative to the network average; 
###   low values indicate more uniform, moderate activation without a standout peak. 
### Peak coordinates localize where in the network that subject’s strongest effect lies.
compute_peak_metrics <- function(participant_df, network_df,
                                 network_name = "network",
                                 network_type = c("auto", "probability", "tstat"),
                                 prob_thresh = NULL) {
  # Purpose: For each subject, within a network, summarize:
  #   Mean activation.
  #   Peak activation (largest |value|).
  #   Peak-to-mean ratio.
  #   Coordinates of the peak.
  
  
  network_type <- match.arg(network_type)
  
  if (!"weight" %in% names(network_df)) {
    stop("network_df must have a 'weight' column")
  }
  
  df <- participant_df %>%
    left_join(network_df[, c("x", "y", "z", "weight")],
              by = c("x", "y", "z"))
  
  w <- df$weight
  
  if (network_type == "auto") {
    net_sample <- w[is.finite(w)]
    network_type <- classify_value_type(net_sample)
    if (is.na(network_type)) network_type <- "probability"
  }
  
  if (network_type == "tstat") {
    w <- normalize_tstat(w)
  }
  
  if (!is.null(prob_thresh)) {
    w[w < prob_thresh] <- 0
  }
  
  mask <- w > 0 & is.finite(w)
  coords <- df[, c("x", "y", "z")]
  subj_ids <- setdiff(names(participant_df), c("x", "y", "z"))
  
  res <- map_dfr(subj_ids, function(sid) {
    vals <- df[[sid]]
    vals[!mask] <- NA
    
    ok <- is.finite(vals)
    if (!any(ok)) {
      return(tibble(
        subject = sid,
        peak_value = NA_real_, mean_value = NA_real_,
        # peak_to_mean = NA_real_,
        peak_x = NA_real_, peak_y = NA_real_, peak_z = NA_real_
      ))
    }
    
    v_ok   <- vals[ok]
    meanv  <- mean(v_ok)
    pk_idx <- which.max(abs(v_ok))
    pk_val <- v_ok[pk_idx]
    
    pk_coord_idx <- which(ok)[pk_idx]
    pk_coord <- coords[pk_coord_idx, ]
    
    tibble(
      subject = sid,
      peak_value  = pk_val,
      mean_value  = meanv,
      # peak_to_mean = ifelse(meanv == 0, NA_real_, pk_val / meanv),
      peak_x = pk_coord$x,
      peak_y = pk_coord$y,
      peak_z = pk_coord$z
    )
  })
  
  res %>%
    rename_with(
      ~ gsub("^(peak|mean)", paste0(network_name, "_\\1"), .),
      -subject
    )
}


# ============================================================================
# SECTION 6: SPATIAL DISTRIBUTION METRICS
# ============================================================================
### This computes the coefficient of variation (standard deviation divided by absolute mean) 
###   of voxel values within a network for each subject. 
### High values mean activation is spatially heterogeneous (some voxels much higher or lower than the mean), 
###     suggesting patchy or uneven engagement; 
###   low values mean activation is relatively homogeneous across the network.
compute_network_cv <- function(participant_df, network_df,
                               network_name = "network",
                               network_type = c("auto", "probability", "tstat"),
                               prob_thresh = NULL) {
  # Purpose: For each subject, quantify spatial heterogeneity of activation within a network via coefficient of variation.
  # Interpretation: higher CV → more spatial variability relative to mean level.
  network_type <- match.arg(network_type)
  
  if (!"weight" %in% names(network_df)) {
    stop("network_df must have a 'weight' column")
  }
  
  df <- participant_df %>%
    dplyr::left_join(network_df[, c("x", "y", "z", "weight")],
                     by = c("x", "y", "z"))
  
  w <- df$weight
  
  # Classify network type if auto
  if (network_type == "auto") {
    net_sample <- w[is.finite(w)]
    network_type <- classify_value_type(net_sample)
    if (is.na(network_type)) network_type <- "probability"
  }
  
  # Normalize t-stat networks
  if (network_type == "tstat") {
    w <- normalize_tstat(w)
  }
  
  if (!is.null(prob_thresh)) {
    w[w < prob_thresh] <- 0
  }
  
  mask <- w > 0 & is.finite(w)
  
  subj_ids <- setdiff(names(participant_df), c("x", "y", "z"))
  
  res <- purrr::map_dfr(subj_ids, function(sid) {
    vals <- df[[sid]]
    vals[!mask] <- NA
    
    ok <- is.finite(vals)
    if (!any(ok)) {
      return(tibble::tibble(subject = sid, cv = NA_real_))
    }
    
    v_ok <- vals[ok]
    m <- mean(v_ok)
    s <- sd(v_ok)
    cv <- if (m == 0) NA_real_ else s / abs(m)
    
    tibble::tibble(subject = sid, cv = cv)
  })
  
  res %>% dplyr::rename(!!paste0(network_name, "_cv") := cv)
}
# ------------------------------------------------
### This function binarizes the subject’s activation (above a threshold) and the 
###   network (above a threshold) and computes the Dice coefficient of overlap 
###   between the two binary masks. 
### High Dice values mean that a large fraction of suprathreshold subject voxels 
###     coincide with the network voxels (good spatial alignment); 
###   low values mean the subject’s strong activations fall largely outside the canonical network.
compute_dice <- function(participant_df, network_df,
                         network_name = "network",
                         participant_thresh = 2,
                         network_type = c("auto", "probability", "tstat"),
                         network_thresh = 0.5) {
  # Purpose: For each subject, compute Dice overlap between:
  #   A binarized activation map (above a t/stat threshold).
  #   A binarized network map (probability/t-stat threshold).
  
  network_type <- match.arg(network_type)
  
  if (!"weight" %in% names(network_df)) {
    stop("network_df must have a 'weight' column")
  }
  
  df <- participant_df %>%
    dplyr::left_join(network_df[, c("x", "y", "z", "weight")],
                     by = c("x", "y", "z"))
  
  w <- df$weight
  
  if (network_type == "auto") {
    net_sample <- w[is.finite(w)]
    network_type <- classify_value_type(net_sample)
    if (is.na(network_type)) network_type <- "probability"
  }
  
  if (network_type == "tstat") {
    w <- normalize_tstat(w)
  }
  
  net_bin <- w >= network_thresh & is.finite(w)
  
  subj_ids <- setdiff(names(participant_df), c("x", "y", "z"))
  
  res <- purrr::map_dfr(subj_ids, function(sid) {
    vals <- df[[sid]]
    part_bin <- abs(vals) >= participant_thresh & is.finite(vals)
    
    ok <- !is.na(net_bin)
    A <- part_bin & ok
    B <- net_bin & ok
    
    inter <- sum(A & B)
    union <- sum(A) + sum(B)
    
    dice <- if (union == 0) NA_real_ else (2 * inter) / union
    
    tibble::tibble(subject = sid, dice = dice)
  })
  
  res %>% dplyr::rename(!!paste0(network_name, "_dice") := dice)
}


# ============================================================================
# SECTION 7: TASK-REST MODULATION METRICS
# ============================================================================
### For each subject, this summarizes average proportional change from rest to task, 
###     optionally within a network, by averaging (task−rest)/rest across voxels. 
### High positive values mean strong up-regulation from rest to task 
###     (large percentage increase in signal); 
###   values near zero mean little change; 
###   negative values mean the signal tends to decrease during the task relative to rest.
compute_amplitude_modulation <- function(task_df, rest_df,
                                         network_df = NULL,
                                         network_name = NULL,
                                         network_type = c("auto", "probability", "tstat")) {
  # Purpose: For each subject, summarize average relative change from rest to task, optionally within a network.
  # on a voxel-level: (task-rest)/rest
  # then average all voxels values
  network_type <- match.arg(network_type)
  
  # Align task and rest on xyz
  df <- task_df %>%
    dplyr::inner_join(rest_df,
                      by = c("x", "y", "z"),
                      suffix = c("_task", "_rest"))
  
  # Optional network mask
  if (!is.null(network_df)) {
    if (!"weight" %in% names(network_df)) {
      stop("network_df must have a 'weight' column")
    }
    
    df <- df %>%
      dplyr::left_join(network_df[, c("x", "y", "z", "weight")],
                       by = c("x", "y", "z"))
    
    w <- df$weight
    
    if (network_type == "auto") {
      net_sample <- w[is.finite(w)]
      network_type <- classify_value_type(net_sample)
      if (is.na(network_type)) network_type <- "probability"
    }
    
    if (network_type == "tstat") {
      w <- normalize_tstat(w)
    }
    
    mask <- w > 0 & is.finite(w)
  } else {
    mask <- rep(TRUE, nrow(df))
  }
  
  # Subject IDs: intersect task and rest names
  subj_ids <- intersect(
    sub("_task$", "", grep("_task$", names(df), value = TRUE)),
    sub("_rest$", "", grep("_rest$", names(df), value = TRUE))
  )
  
  res <- purrr::map_dfr(subj_ids, function(sid) {
    t_vals <- df[[paste0(sid, "_task")]]
    r_vals <- df[[paste0(sid, "_rest")]]
    
    t_vals[!mask] <- NA
    r_vals[!mask] <- NA
    
    ok <- is.finite(t_vals) & is.finite(r_vals) & r_vals != 0
    
    if (!any(ok)) {
      amp <- NA_real_
    } else {
      mods <- (t_vals[ok] - r_vals[ok]) / r_vals[ok]
      amp <- mean(mods)
    }
    
    tibble::tibble(subject = sid, amp_mod = amp)
  })
  
  col_name <- if (!is.null(network_name)) {
    paste0(network_name, "_amp_mod")
  } else {
    "amp_mod"
  }
  
  res %>% dplyr::rename(!!col_name := amp_mod)
}


# ============================================================================
# SECTION 8: RESIDUAL METRICS
# ============================================================================
### Within a network, this function computes the mean absolute residual 
###   (absolute deviation from whatever model produced the residuals) 
###   across voxels for each subject. 
### High values mean large, widespread deviations from the group or 
###   model pattern in that network (idiosyncratic organization or noise); 
### low values mean the subject closely follows the modeled or group-average pattern in that region.
compute_mean_abs_residual <- function(residual_df, network_df,
                                      network_name = "network",
                                      network_type = c("auto", "probability", "tstat"),
                                      prob_thresh = NULL) {
  # Purpose: For each subject, quantify average magnitude of residuals (individual deviations) within a network.
  network_type <- match.arg(network_type)
  
  if (!"weight" %in% names(network_df)) {
    stop("network_df must have a 'weight' column")
  }
  
  df <- residual_df %>%
    dplyr::left_join(network_df[, c("x", "y", "z", "weight")],
                     by = c("x", "y", "z"))
  
  w <- df$weight
  
  if (network_type == "auto") {
    net_sample <- w[is.finite(w)]
    network_type <- classify_value_type(net_sample)
    if (is.na(network_type)) network_type <- "probability"
  }
  
  if (network_type == "tstat") {
    w <- normalize_tstat(w)
  }
  
  if (!is.null(prob_thresh)) {
    w[w < prob_thresh] <- 0
  }
  
  mask <- w > 0 & is.finite(w)
  
  subj_ids <- setdiff(names(residual_df), c("x", "y", "z"))
  
  res <- purrr::map_dfr(subj_ids, function(sid) {
    vals <- df[[sid]]
    vals[!mask] <- NA
    
    ok <- is.finite(vals)
    if (!any(ok)) {
      tibble::tibble(subject = sid, mar = NA_real_)
    } else {
      tibble::tibble(subject = sid, mar = mean(abs(vals[ok])))
    }
  })
  
  res %>% dplyr::rename(!!paste0(network_name, "_mar") := mar)
}


# ============================================================================
# EXAMPLE USAGE
# ============================================================================

# Load data
# task_t_df <- read.csv("task_tstats.csv")
# rest_df <- read.csv("fALFF.csv")
# residuals_df <- read.csv("residuals.csv")
# mito_df <- read.csv("mitochondrial.csv")
# 
# mdn_df <- read.csv("mdn_probability.csv")
# lang_df <- read.csv("language_tstat.csv")
# 
# Compute metrics
# mdn_task <- compute_network_weighted_activation(task_t_df, mdn_df, "mdn")
# lang_task <- compute_network_weighted_activation(task_t_df, lang_df, "lang", network_type = "tstat")
# 
# dist_task_rest <- compute_map_distance(task_t_df, rest_df, metric = "euclidean")
# 
# selectivity <- compute_selectivity_index(mdn_task, lang_task)
# 
# peaks <- compute_peak_metrics(task_t_df, mdn_df, "mdn")
# 
# Combine
# features <- list(mdn_task, lang_task, dist_task_rest, selectivity, peaks) %>%
#   reduce(full_join, by = "subject")
# 
# Correlate
# behavior <- read.csv("IQ_language_scores.csv")
# combined <- left_join(features, behavior, by = "subject")
# cor.test(combined$mdn_score, combined$IQ)