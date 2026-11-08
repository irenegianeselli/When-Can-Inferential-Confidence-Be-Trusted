# MANUSCRIPT AND CODE METADATA
# Manuscript title: When Can Inferential Confidence Be Trusted? Identifiability
#                   and Observational Equivalence in Latent-Procedure Models
# Journal: Behavior Research Methods
# Code updated: 2026-10-20
# Author: Irene Gianeselli
# ORCID: https://orcid.org/0000-0002-8689-3035

# BLOCK 1/7 — Setup and data-generating mechanisms (Section 3.1)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(progress)
})

CFG <- list(
  seed_pilot = 20260923,
  seed_final = 20260924,
  N_levels = c(50, 200),
  T_levels = c(5, 20, 50),
  R_pilot = 100,
  target_mcse_prob = 0.010,
  B_predictive = 500,
  classes = c("SW", "ST", "PM", "RN"),
  p_class = c(SW = 1, ST = 0, PM = 2/3, RN = 1/2),
  eps_grid = seq(0, 1, by = 0.05),
  em_tol = 1e-10,
  em_max_iter = 1000,
  predictive_alpha = 0.05,
  out_dir = "simulation_output"
)

dir.create(CFG$out_dir, showWarnings = FALSE, recursive = TRUE)

design <- expand.grid(
  N = CFG$N_levels,
  T = CFG$T_levels,
  KEEP.OUT.ATTRS = FALSE
) |>
  arrange(N, T)

simulate_QSW <- function(N, T) {
  theta <- rep(0.80, N)
  K <- rbinom(N, size = T, prob = theta)
  data.frame(id = seq_len(N), theta = theta, K = K, T = T)
}

simulate_HOM <- function(N, T) {
  theta <- rep(0.94, N)
  K <- rbinom(N, size = T, prob = theta)
  data.frame(id = seq_len(N), theta = theta, K = K, T = T)
}

simulate_HET <- function(N, T) {
  is_SW <- rbinom(N, size = 1, prob = 0.70) == 1
  theta <- ifelse(is_SW, 1.00, 0.80)
  K <- rbinom(N, size = T, prob = theta)
  data.frame(id = seq_len(N), theta = theta, K = K, T = T)
}

analytical_values <- data.frame(
  DGM = c("HOM", "HET"),
  mean_theta = c(0.94, 0.94),
  var_between = c(
    0,
    0.70 * (1.00 - 0.94)^2 + 0.30 * (0.80 - 0.94)^2
  ),
  E_theta_one_minus_theta = c(
    0.94 * 0.06,
    0.70 * 1.00 * 0.00 + 0.30 * 0.80 * 0.20
  )
)

stopifnot(abs(analytical_values$var_between[2] - 0.0084) < 1e-12)
stopifnot(abs(analytical_values$E_theta_one_minus_theta[2] - 0.048) < 1e-12)

# BLOCK 2/7 — RQ1: observable-propensity model (Section 3.2)

beta_posterior_summary <- function(K, T) {
  a <- 1 + K
  b <- 1 + T - K
  post_mean <- a / (a + b)
  post_var <- (a * b) / ((a + b)^2 * (a + b + 1))
  data.frame(
    posterior_mean_theta = post_mean,
    posterior_var_theta = post_var
  )
}

run_RQ1 <- function(dat) {
  post <- beta_posterior_summary(dat$K, dat$T[1])
  data.frame(
    mean_posterior_var_theta = mean(post$posterior_var_theta),
    mean_posterior_mean_theta = mean(post$posterior_mean_theta)
  )
}

procedural_indicator_variance <- 0.25

# BLOCK 3/7 — RQ2: restricted procedural Model P (Section 3.2)

effective_p <- function(p, eps) {
  (1 - eps) * p + eps / 2
}

fit_pi_given_eps <- function(K, T, eps,
                             p_class = CFG$p_class,
                             tol = CFG$em_tol,
                             max_iter = CFG$em_max_iter) {
  theta_c <- effective_p(p_class, eps)
  component <- sapply(
    theta_c,
    function(th) dbinom(K, size = T, prob = th)
  )
  if (is.vector(component)) {
    component <- matrix(component, ncol = length(theta_c))
  }
  colnames(component) <- names(theta_c)
  
  pi_hat <- rep(1 / length(theta_c), length(theta_c))
  names(pi_hat) <- names(theta_c)
  converged <- FALSE
  
  for (iter in seq_len(max_iter)) {
    weighted <- sweep(component, 2, pi_hat, "*")
    denom <- rowSums(weighted)
    if (any(!is.finite(denom)) || any(denom <= 0)) {
      stop("Invalid Model P mixture likelihood.")
    }
    gamma <- weighted / denom
    pi_new <- colMeans(gamma)
    
    if (max(abs(pi_new - pi_hat)) < tol) {
      pi_hat <- pi_new
      converged <- TRUE
      break
    }
    pi_hat <- pi_new
  }
  
  weighted <- sweep(component, 2, pi_hat, "*")
  denom <- rowSums(weighted)
  gamma <- weighted / denom
  loglik <- sum(log(denom))
  
  list(
    eps = eps,
    pi = pi_hat,
    gamma = gamma,
    loglik = loglik,
    converged = converged,
    iterations = iter
  )
}

fit_model_P <- function(K, T) {
  grid_fits <- lapply(
    CFG$eps_grid,
    function(eps) fit_pi_given_eps(K, T, eps)
  )
  grid_ll <- vapply(grid_fits, `[[`, numeric(1), "loglik")
  best_i <- which.max(grid_ll)
  
  left_i <- max(1, best_i - 1)
  right_i <- min(length(CFG$eps_grid), best_i + 1)
  lower <- CFG$eps_grid[left_i]
  upper <- CFG$eps_grid[right_i]
  
  if (lower == upper) {
    final_fit <- grid_fits[[best_i]]
  } else {
    objective <- function(eps) {
      -fit_pi_given_eps(K, T, eps)$loglik
    }
    opt <- optimize(
      objective,
      interval = c(lower, upper),
      tol = 1e-8
    )
    candidates <- list(
      grid_fits[[best_i]],
      fit_pi_given_eps(K, T, opt$minimum)
    )
    candidate_ll <- vapply(candidates, `[[`, numeric(1), "loglik")
    final_fit <- candidates[[which.max(candidate_ll)]]
  }
  
  final_fit$grid_all_converged <-
    all(vapply(grid_fits, `[[`, logical(1), "converged"))
  final_fit
}

run_RQ2 <- function(dat) {
  T <- dat$T[1]
  fit <- fit_model_P(dat$K, T)
  gamma <- fit$gamma
  
  mean_membership <- colMeans(gamma)
  indicator_var <- colMeans(gamma * (1 - gamma))
  max_membership <- apply(gamma, 1, max)
  entropy <- -rowSums(gamma * log(pmax(gamma, 1e-15)))
  
  data.frame(
    eps_hat_modelP = fit$eps,
    membership_SW = mean_membership["SW"],
    membership_ST = mean_membership["ST"],
    membership_PM = mean_membership["PM"],
    membership_RN = mean_membership["RN"],
    indicator_var_SW = indicator_var["SW"],
    indicator_var_ST = indicator_var["ST"],
    indicator_var_PM = indicator_var["PM"],
    indicator_var_RN = indicator_var["RN"],
    mean_max_membership = mean(max_membership),
    mean_entropy = mean(entropy),
    modelP_converged = fit$converged,
    modelP_grid_all_converged = fit$grid_all_converged
  )
}

# BLOCK 4/7 — RQ3: class-specific lapse analysis (Section 3.2)

sw_loglik <- function(eps, K, T) {
  theta <- 1 - eps / 2
  sum(dbinom(K, size = T, prob = theta, log = TRUE))
}

fit_SW_lapse <- function(K, T) {
  opt <- optimize(
    function(eps) -sw_loglik(eps, K, T),
    interval = c(0, 1),
    tol = 1e-10
  )
  data.frame(
    eps_hat_SW = opt$minimum,
    loglik_SW_max = -opt$objective
  )
}

sw_relative_likelihood <- function(K, T,
                                   eps_values = seq(0, 1, length.out = 201)) {
  ll <- vapply(eps_values, sw_loglik, numeric(1), K = K, T = T)
  data.frame(
    eps = eps_values,
    relative_likelihood = exp(ll - max(ll))
  )
}

# RN is analytical and is not simulated:
# theta_RN(eps) = .50 for every eps, so its lapse likelihood is flat.

# BLOCK 5/7 — RQ4: observable variance diagnostic (Section 3.2)

variance_decomposition <- function(K, T) {
  theta_hat <- K / T
  total_variance <- var(theta_hat)
  
  if (T <= 1) stop("RQ4 requires T > 1.")
  
  q_hat <- K * (T - K) / (T * (T - 1))
  finite_trial_component <- mean(q_hat) / T
  between_variance_hat <- total_variance - finite_trial_component
  
  data.frame(
    total_variance = total_variance,
    finite_trial_component = finite_trial_component,
    between_variance_hat = between_variance_hat
  )
}

predictive_variance_check <- function(K, T, B = CFG$B_predictive) {
  N <- length(K)
  pooled_theta <- sum(K) / (N * T)
  observed_var <- var(K / T)
  
  replicated_var <- replicate(
    B,
    {
      K_rep <- rbinom(N, size = T, prob = pooled_theta)
      var(K_rep / T)
    }
  )
  
  cutoff <- unname(
    quantile(
      replicated_var,
      probs = 1 - CFG$predictive_alpha,
      type = 8
    )
  )
  
  data.frame(
    pooled_theta = pooled_theta,
    observed_variance = observed_var,
    predictive_cutoff = cutoff,
    flagged = observed_var > cutoff
  )
}

run_RQ4 <- function(dat) {
  T <- dat$T[1]
  bind_cols(
    variance_decomposition(dat$K, T),
    predictive_variance_check(dat$K, T)
  )
}

# BLOCK 6/7 — Monte Carlo design, precision, MCSE (Sections 3.3-3.4)

run_one_condition <- function(N, T, rep_id, stage) {
  QSW <- simulate_QSW(N, T)
  
  out_QSW <- bind_cols(
    data.frame(stage = stage, rep = rep_id, N = N, T = T, DGM = "QSW"),
    run_RQ1(QSW),
    run_RQ2(QSW),
    fit_SW_lapse(QSW$K, T)
  )
  
  HOM <- simulate_HOM(N, T)
  HET <- simulate_HET(N, T)
  
  out_HOM <- bind_cols(
    data.frame(stage = stage, rep = rep_id, N = N, T = T, DGM = "HOM"),
    run_RQ4(HOM)
  )
  
  out_HET <- bind_cols(
    data.frame(stage = stage, rep = rep_id, N = N, T = T, DGM = "HET"),
    run_RQ4(HET)
  )
  
  list(QSW = out_QSW, RQ4 = bind_rows(out_HOM, out_HET))
}

run_simulation <- function(R, seed, stage) {
  set.seed(seed)
  
  QSW_results <- vector("list", nrow(design) * R)
  V_results <- vector("list", nrow(design) * R)
  index <- 1L
  
  total_steps <- nrow(design) * R
  
  pb <- progress::progress_bar$new(
    format = paste0(
      stage,
      " [:bar] :percent | ",
      ":current/:total | ",
      "N=:N T=:T rep=:rep | ",
      "elapsed: :elapsed | eta: :eta"
    ),
    total = total_steps,
    clear = FALSE,
    width = 100
  )
  
  for (i in seq_len(nrow(design))) {
    N <- design$N[i]
    T <- design$T[i]
    
    for (r in seq_len(R)) {
      ans <- run_one_condition(N, T, r, stage)
      
      QSW_results[[index]] <- ans$QSW
      V_results[[index]] <- ans$RQ4
      index <- index + 1L
      
      pb$tick(tokens = list(
        N = N,
        T = T,
        rep = r
      ))
    }
  }
  
  list(
    QSW = bind_rows(QSW_results),
    RQ4 = bind_rows(V_results)
  )
}

pilot <- run_simulation(
  R = CFG$R_pilot,
  seed = CFG$seed_pilot,
  stage = "pilot"
)

pilot_prob <- pilot$RQ4 |>
  group_by(N, T, DGM) |>
  summarise(
    p_hat = mean(flagged),
    .groups = "drop"
  ) |>
  mutate(
    R_required = ceiling(
      p_hat * (1 - p_hat) / CFG$target_mcse_prob^2
    )
  )

# The final replication count is dimensioned on the worst-case pilot
# MCSE requirement among the HOM reference-flagging and HET detection
# probabilities across all N x T cells.
worst_precision_cell <- pilot_prob |>
  slice_max(R_required, n = 1, with_ties = FALSE)

R_final <- max(CFG$R_pilot, worst_precision_cell$R_required)

message(
  "Final Monte Carlo replication count R = ", R_final,
  " (target probability MCSE <= ", CFG$target_mcse_prob, ")"
)

final <- run_simulation(
  R = R_final,
  seed = CFG$seed_final,
  stage = "final"
)

simulation_metadata <- list(
  R_pilot = CFG$R_pilot,
  target_mcse_prob = CFG$target_mcse_prob,
  precision_basis =
    "Worst-case pilot MCSE requirement for HOM/HET flagging probabilities",
  worst_precision_cell = worst_precision_cell,
  R_final = R_final,
  B_predictive = CFG$B_predictive,
  predictive_alpha = CFG$predictive_alpha,
  rq1_procedural_indicator_variance =
    procedural_indicator_variance
)

mc_continuous <- function(x) {
  c(
    mean = mean(x),
    mcse = sd(x) / sqrt(length(x))
  )
}

mc_probability <- function(x) {
  p <- mean(x)
  c(
    mean = p,
    mcse = sqrt(p * (1 - p) / length(x))
  )
}

# BLOCK 7/7 — Final outputs, diagnostics, and figures

if (!requireNamespace("patchwork", quietly = TRUE)) {
  stop("Package 'patchwork' is required.")
}


# HELPERS

mean_finite <- function(x) {
  x <- x[is.finite(x)]
  
  if (length(x) == 0L) {
    return(NA_real_)
  }
  
  mean(x)
}

mcse_finite <- function(x) {
  x <- x[is.finite(x)]
  
  if (length(x) <= 1L) {
    return(NA_real_)
  }
  
  stats::sd(x) / sqrt(length(x))
}

max_abs_finite <- function(x) {
  x <- abs(x[is.finite(x)])
  
  if (length(x) == 0L) {
    return(NA_real_)
  }
  
  max(x)
}

save_figure <- function(plot, name, width, height) {
  
  ggsave(
    file.path(CFG$out_dir, paste0(name, ".pdf")),
    plot = plot,
    width = width,
    height = height,
    units = "in"
  )
  
  ggsave(
    file.path(CFG$out_dir, paste0(name, ".tiff")),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    compression = "lzw"
  )
}


# TABLE 3 — RQ1–RQ3 PRIMARY SUMMARIES

table3 <- final$QSW |>
  group_by(N, T) |>
  summarise(
    R = n(),
    
    posterior_var_theta =
      mean_finite(mean_posterior_var_theta),
    
    MCSE_posterior_var_theta =
      mcse_finite(mean_posterior_var_theta),
    
    max_membership =
      mean_finite(mean_max_membership),
    
    MCSE_max_membership =
      mcse_finite(mean_max_membership),
    
    entropy =
      mean_finite(mean_entropy),
    
    MCSE_entropy =
      mcse_finite(mean_entropy),
    
    MCSE_eps_hat_modelP =
      mcse_finite(eps_hat_modelP),
    
    eps_hat_modelP =
      mean_finite(eps_hat_modelP),
    
    MCSE_eps_hat_SW =
      mcse_finite(eps_hat_SW),
    
    eps_hat_SW =
      mean_finite(eps_hat_SW),
    
    modelP_final_convergence =
      mean(modelP_converged),
    
    modelP_grid_convergence =
      mean(modelP_grid_all_converged),
    
    .groups = "drop"
  )

write.csv(
  table3,
  file.path(
    CFG$out_dir,
    "Table3_RQ1_RQ3_primary_summaries.csv"
  ),
  row.names = FALSE
)


# TABLE 4 — RQ2 CLASS-SPECIFIC SUMMARIES

table4 <- final$QSW |>
  group_by(N, T) |>
  summarise(
    R = n(),
    
    SW_membership =
      mean_finite(membership_SW),
    
    ST_membership =
      mean_finite(membership_ST),
    
    PM_membership =
      mean_finite(membership_PM),
    
    RN_membership =
      mean_finite(membership_RN),
    
    SW_indicator_variance =
      mean_finite(indicator_var_SW),
    
    ST_indicator_variance =
      mean_finite(indicator_var_ST),
    
    PM_indicator_variance =
      mean_finite(indicator_var_PM),
    
    RN_indicator_variance =
      mean_finite(indicator_var_RN),
    
    MCSE_SW_membership =
      mcse_finite(membership_SW),
    
    MCSE_ST_membership =
      mcse_finite(membership_ST),
    
    MCSE_PM_membership =
      mcse_finite(membership_PM),
    
    MCSE_RN_membership =
      mcse_finite(membership_RN),
    
    MCSE_SW_indicator_variance =
      mcse_finite(indicator_var_SW),
    
    MCSE_ST_indicator_variance =
      mcse_finite(indicator_var_ST),
    
    MCSE_PM_indicator_variance =
      mcse_finite(indicator_var_PM),
    
    MCSE_RN_indicator_variance =
      mcse_finite(indicator_var_RN),
    
    .groups = "drop"
  )

write.csv(
  table4,
  file.path(
    CFG$out_dir,
    "Table4_RQ2_class_specific.csv"
  ),
  row.names = FALSE
)


# TABLE 5 — RQ4 OBSERVABLE VARIANCE DIAGNOSTIC

table5 <- final$RQ4 |>
  group_by(N, T, DGM) |>
  summarise(
    R = n(),
    
    MCSE_between_variance_hat =
      mcse_finite(between_variance_hat),
    
    between_variance_hat =
      mean_finite(between_variance_hat),
    
    MCSE_total_variance =
      mcse_finite(total_variance),
    
    total_variance =
      mean_finite(total_variance),
    
    MCSE_finite_trial_component =
      mcse_finite(finite_trial_component),
    
    finite_trial_component =
      mean_finite(finite_trial_component),
    
    flag_rate =
      mean(flagged),
    
    .groups = "drop"
  ) |>
  mutate(
    MCSE_flag_rate =
      sqrt(
        flag_rate *
          (1 - flag_rate) /
          R
      )
  )

write.csv(
  table5,
  file.path(
    CFG$out_dir,
    "Table5_RQ4_variance_diagnostic.csv"
  ),
  row.names = FALSE
)


# MONTE CARLO PRECISION DESIGN

precision_design_summary <- data.frame(
  R_pilot =
    CFG$R_pilot,
  
  target_MCSE_probability =
    CFG$target_mcse_prob,
  
  R_final =
    R_final,
  
  predictive_replications =
    CFG$B_predictive,
  
  predictive_upper_tail =
    CFG$predictive_alpha
)

write.csv(
  pilot_prob,
  file.path(
    CFG$out_dir,
    "Pilot_MCSE_precision_by_condition.csv"
  ),
  row.names = FALSE
)

write.csv(
  worst_precision_cell,
  file.path(
    CFG$out_dir,
    "Pilot_MCSE_worst_precision_cell.csv"
  ),
  row.names = FALSE
)

write.csv(
  precision_design_summary,
  file.path(
    CFG$out_dir,
    "Monte_Carlo_precision_design.csv"
  ),
  row.names = FALSE
)


# CONVERGENCE AND SENSITIVITY

modelP_convergence_check <- final$QSW |>
  group_by(N, T) |>
  summarise(
    R = n(),
    
    final_convergence =
      mean(modelP_converged),
    
    grid_convergence =
      mean(modelP_grid_all_converged),
    
    final_nonconvergence_n =
      sum(!modelP_converged),
    
    grid_nonconvergence_n =
      sum(!modelP_grid_all_converged),
    
    .groups = "drop"
  )

modelP_all <- final$QSW |>
  group_by(N, T) |>
  summarise(
    all_eps_hat_modelP =
      mean_finite(eps_hat_modelP),
    
    all_max_membership =
      mean_finite(mean_max_membership),
    
    all_entropy =
      mean_finite(mean_entropy),
    
    all_SW_membership =
      mean_finite(membership_SW),
    
    .groups = "drop"
  )

modelP_converged_only <- final$QSW |>
  filter(modelP_converged) |>
  group_by(N, T) |>
  summarise(
    converged_n = n(),
    
    converged_eps_hat_modelP =
      mean_finite(eps_hat_modelP),
    
    converged_max_membership =
      mean_finite(mean_max_membership),
    
    converged_entropy =
      mean_finite(mean_entropy),
    
    converged_SW_membership =
      mean_finite(membership_SW),
    
    .groups = "drop"
  )

modelP_convergence_sensitivity <- modelP_all |>
  left_join(
    modelP_converged_only,
    by = c("N", "T")
  ) |>
  mutate(
    delta_eps_hat_modelP =
      converged_eps_hat_modelP -
      all_eps_hat_modelP,
    
    delta_max_membership =
      converged_max_membership -
      all_max_membership,
    
    delta_entropy =
      converged_entropy -
      all_entropy,
    
    delta_SW_membership =
      converged_SW_membership -
      all_SW_membership
  )

modelP_sensitivity_summary <-
  modelP_convergence_sensitivity |>
  summarise(
    max_abs_delta_eps_hat_modelP =
      max_abs_finite(
        delta_eps_hat_modelP
      ),
    
    max_abs_delta_max_membership =
      max_abs_finite(
        delta_max_membership
      ),
    
    max_abs_delta_entropy =
      max_abs_finite(
        delta_entropy
      ),
    
    max_abs_delta_SW_membership =
      max_abs_finite(
        delta_SW_membership
      )
  )

mcse_check <- table5 |>
  summarise(
    max_MCSE_flag_rate =
      max(
        MCSE_flag_rate,
        na.rm = TRUE
      ),
    
    target_MCSE =
      CFG$target_mcse_prob,
    
    excess_over_target =
      max_MCSE_flag_rate -
      target_MCSE
  )

write.csv(
  modelP_convergence_check,
  file.path(
    CFG$out_dir,
    "ModelP_convergence_check.csv"
  ),
  row.names = FALSE
)

write.csv(
  modelP_convergence_sensitivity,
  file.path(
    CFG$out_dir,
    "ModelP_convergence_sensitivity.csv"
  ),
  row.names = FALSE
)

write.csv(
  modelP_sensitivity_summary,
  file.path(
    CFG$out_dir,
    "ModelP_convergence_sensitivity_summary.csv"
  ),
  row.names = FALSE
)

write.csv(
  mcse_check,
  file.path(
    CFG$out_dir,
    "MCSE_precision_check.csv"
  ),
  row.names = FALSE
)


# GRAPHIC STYLE

g_black <- "black"
g_dark  <- "grey25"
g_mid   <- "grey48"
g_light <- "grey72"
g_pale  <- "grey88"

theme_brm <- theme_classic(
  base_size = 10.5,
  base_family = "sans"
) +
  theme(
    axis.line =
      element_line(
        linewidth = 0.35,
        colour = g_black
      ),
    
    axis.ticks =
      element_line(
        linewidth = 0.30,
        colour = g_black
      ),
    
    axis.ticks.length =
      grid::unit(
        1.4,
        "mm"
      ),
    
    axis.title =
      element_text(
        size = 10.5,
        colour = g_black
      ),
    
    axis.text =
      element_text(
        size = 9.2,
        colour = g_black
      ),
    
    strip.background =
      element_blank(),
    
    strip.text =
      element_text(
        size = 10,
        colour = g_black,
        hjust = 0
      ),
    
    plot.title =
      element_text(
        size = 10,
        face = "plain",
        hjust = 0,
        colour = g_black
      ),
    
    legend.position =
      "bottom",
    
    legend.title =
      element_text(
        size = 9.2
      ),
    
    legend.text =
      element_text(
        size = 9
      ),
    
    legend.key.width =
      grid::unit(
        0.9,
        "cm"
      ),
    
    panel.spacing =
      grid::unit(
        1.0,
        "lines"
      ),
    
    plot.margin =
      margin(
        6,
        8,
        6,
        6
      )
  )


# FIGURE 1 — IDENTIFIABILITY AND OBSERVABLE PRECISION

# Panel A: observation map

fig1_map <- tidyr::crossing(
  epsilon =
    seq(
      0,
      1,
      length.out = 401
    ),
  
  procedure =
    factor(
      c(
        "SW",
        "ST",
        "PM",
        "RN"
      ),
      levels =
        c(
          "SW",
          "ST",
          "PM",
          "RN"
        )
    )
) |>
  mutate(
    p =
      case_when(
        procedure == "SW" ~ 1,
        procedure == "ST" ~ 0,
        procedure == "PM" ~ 2 / 3,
        procedure == "RN" ~ 1 / 2
      ),
    
    theta =
      (1 - epsilon) * p +
      epsilon / 2
  )

fig1_points <- tibble(
  representation =
    c(
      "QSW",
      "SW",
      "PM",
      "SW"
    ),
  
  epsilon =
    c(
      0,
      0.40,
      0,
      2 / 3
    ),
  
  theta =
    c(
      0.80,
      0.80,
      2 / 3,
      2 / 3
    )
)

p1A <- ggplot(
  fig1_map,
  aes(
    x = epsilon,
    y = theta,
    colour = procedure,
    linetype = procedure
  )
) +
  
  geom_line(
    linewidth = 0.85
  ) +
  
  geom_hline(
    yintercept = 0.80,
    linetype = "dotted",
    linewidth = 0.28,
    colour = g_light
  ) +
  
  geom_hline(
    yintercept = 2 / 3,
    linetype = "dotted",
    linewidth = 0.28,
    colour = g_light
  ) +
  
  geom_point(
    data = fig1_points,
    aes(
      x = epsilon,
      y = theta
    ),
    inherit.aes = FALSE,
    shape = 21,
    size = 2.5,
    stroke = 0.60,
    fill = "white",
    colour = g_black
  ) +
  
  scale_colour_manual(
    values =
      c(
        "SW" = g_black,
        "ST" = g_dark,
        "PM" = g_mid,
        "RN" = g_light
      )
  ) +
  
  scale_linetype_manual(
    values =
      c(
        "SW" = "solid",
        "ST" = "longdash",
        "PM" = "dotdash",
        "RN" = "dotted"
      )
  ) +
  
  scale_x_continuous(
    breaks =
      seq(
        0,
        1,
        0.2
      ),
    limits =
      c(
        0,
        1
      ),
    expand =
      expansion(
        mult = 0
      )
  ) +
  
  scale_y_continuous(
    breaks =
      seq(
        0,
        1,
        0.2
      ),
    limits =
      c(
        0,
        1
      ),
    expand =
      expansion(
        mult = 0
      )
  ) +
  
  labs(
    x =
      expression(
        "Lapse parameter (" *
          epsilon *
          ")"
      ),
    
    y =
      expression(
        "Observable switching probability (" *
          theta *
          ")"
      ),
    
    colour =
      "Procedure",
    
    linetype =
      "Procedure",
    
    title =
      "A   Observation map"
  ) +
  
  theme_brm


# Panel B: RQ1 observable precision + Monte Carlo uncertainty

fig1_precision <- table3 |>
  transmute(
    N =
      factor(
        N,
        levels =
          c(
            50,
            200
          )
      ),
    
    T,
    
    estimate =
      posterior_var_theta,
    
    lower =
      pmax(
        0,
        posterior_var_theta -
          1.96 *
          MCSE_posterior_var_theta
      ),
    
    upper =
      posterior_var_theta +
      1.96 *
      MCSE_posterior_var_theta
  )

p1B <- ggplot(
  fig1_precision,
  aes(
    x = T,
    y = estimate,
    colour = N,
    linetype = N,
    shape = N,
    group = N
  )
) +
  
  geom_errorbar(
    aes(
      ymin = lower,
      ymax = upper
    ),
    width = 0,
    linewidth = 0.48
  ) +
  
  geom_line(
    linewidth = 0.82
  ) +
  
  geom_point(
    size = 2.4,
    stroke = 0.55
  ) +
  
  scale_x_continuous(
    breaks =
      c(
        5,
        20,
        50
      )
  ) +
  
  scale_colour_manual(
    values =
      c(
        "50" = g_black,
        "200" = g_mid
      )
  ) +
  
  scale_linetype_manual(
    values =
      c(
        "50" = "solid",
        "200" = "longdash"
      )
  ) +
  
  scale_shape_manual(
    values =
      c(
        "50" = 16,
        "200" = 17
      )
  ) +
  
  labs(
    x =
      "Trials per participant (T)",
    
    y =
      expression(
        "Mean posterior variance of " *
          theta
      ),
    
    colour =
      "Participants (N)",
    
    linetype =
      "Participants (N)",
    
    shape =
      "Participants (N)",
    
    title =
      "B   Observable-propensity precision"
  ) +
  
  theme_brm

fig1 <-
  p1A +
  p1B +
  patchwork::plot_layout(
    widths =
      c(
        1.12,
        0.88
      ),
    guides =
      "collect"
  ) &
  theme(
    legend.position =
      "bottom"
  )

save_figure(
  fig1,
  "Figure1_identifiability_and_observable_precision",
  width = 8.4,
  height = 4.5
)


# FIGURE 2 — CANDIDATE-SPACE CONCENTRATION AND LAPSE

# Panels A/B: Monte Carlo operating characteristics

fig2_ab <- bind_rows(
  
  table3 |>
    transmute(
      N,
      T,
      
      panel =
        "Maximum fitted membership probability",
      
      estimate =
        max_membership,
      
      se =
        MCSE_max_membership
    ),
  
  table3 |>
    transmute(
      N,
      T,
      
      panel =
        "Membership entropy",
      
      estimate =
        entropy,
      
      se =
        MCSE_entropy
    )
) |>
  mutate(
    N =
      factor(
        N,
        levels =
          c(
            50,
            200
          )
      ),
    
    lower =
      pmax(
        0,
        estimate -
          1.96 *
          se
      ),
    
    upper =
      ifelse(
        panel ==
          "Maximum fitted membership probability",
        
        pmin(
          1,
          estimate +
            1.96 *
            se
        ),
        
        estimate +
          1.96 *
          se
      )
  )


p2A <- ggplot(
  filter(
    fig2_ab,
    panel ==
      "Maximum fitted membership probability"
  ),
  
  aes(
    x = T,
    y = estimate,
    colour = N,
    linetype = N,
    shape = N,
    group = N
  )
) +
  
  geom_errorbar(
    aes(
      ymin = lower,
      ymax = upper
    ),
    width = 0,
    linewidth = 0.48
  ) +
  
  geom_line(
    linewidth = 0.82
  ) +
  
  geom_point(
    size = 2.4,
    stroke = 0.55
  ) +
  
  scale_x_continuous(
    breaks =
      c(
        5,
        20,
        50
      )
  ) +
  
  scale_y_continuous(
    limits =
      c(
        0,
        1
      )
  ) +
  
  scale_colour_manual(
    values =
      c(
        "50" = g_black,
        "200" = g_mid
      )
  ) +
  
  scale_linetype_manual(
    values =
      c(
        "50" = "solid",
        "200" = "longdash"
      )
  ) +
  
  scale_shape_manual(
    values =
      c(
        "50" = 16,
        "200" = 17
      )
  ) +
  
  labs(
    x =
      "Trials per participant (T)",
    
    y =
      "Maximum fitted membership probability",
    
    colour =
      "Participants (N)",
    
    linetype =
      "Participants (N)",
    
    shape =
      "Participants (N)",
    
    title =
      "A   Candidate-space concentration"
  ) +
  
  theme_brm


p2B <- ggplot(
  filter(
    fig2_ab,
    panel ==
      "Membership entropy"
  ),
  
  aes(
    x = T,
    y = estimate,
    colour = N,
    linetype = N,
    shape = N,
    group = N
  )
) +
  
  geom_errorbar(
    aes(
      ymin = lower,
      ymax = upper
    ),
    width = 0,
    linewidth = 0.48
  ) +
  
  geom_line(
    linewidth = 0.82
  ) +
  
  geom_point(
    size = 2.4,
    stroke = 0.55
  ) +
  
  scale_x_continuous(
    breaks =
      c(
        5,
        20,
        50
      )
  ) +
  
  scale_y_continuous(
    limits =
      c(
        0,
        log(4)
      )
  ) +
  
  scale_colour_manual(
    values =
      c(
        "50" = g_black,
        "200" = g_mid
      )
  ) +
  
  scale_linetype_manual(
    values =
      c(
        "50" = "solid",
        "200" = "longdash"
      )
  ) +
  
  scale_shape_manual(
    values =
      c(
        "50" = 16,
        "200" = 17
      )
  ) +
  
  labs(
    x =
      "Trials per participant (T)",
    
    y =
      "Membership entropy",
    
    colour =
      "Participants (N)",
    
    linetype =
      "Participants (N)",
    
    shape =
      "Participants (N)",
    
    title =
      "B   Classification entropy"
  ) +
  
  theme_brm


# Panels C/D: deterministic RQ3 expected-count profiles

eps_profile <-
  seq(
    0,
    1,
    length.out = 401
  )

sw_profile_summary <-
  tidyr::crossing(
    N =
      CFG$N_levels,
    
    T =
      CFG$T_levels
  ) |>
  group_by(
    N,
    T
  ) |>
  group_modify(
    ~ {
      
      N_now <-
        .y$N
      
      T_now <-
        .y$T
      
      K_expected <-
        rep(
          0.80 *
            T_now,
          N_now
        )
      
      sw_relative_likelihood(
        K =
          K_expected,
        
        T =
          T_now,
        
        eps_values =
          eps_profile
      )
    }
  ) |>
  ungroup() |>
  mutate(
    N =
      factor(
        N,
        levels =
          c(
            50,
            200
          )
      ),
    
    T =
      factor(
        T,
        levels =
          c(
            5,
            20,
            50
          )
      )
  )


p2C <- ggplot(
  filter(
    sw_profile_summary,
    N == "50"
  ),
  
  aes(
    x = eps,
    y = relative_likelihood,
    colour = T,
    linetype = T,
    group = T
  )
) +
  
  geom_hline(
    yintercept = 1,
    linetype = "longdash",
    linewidth = 0.32,
    colour = g_light
  ) +
  
  geom_vline(
    xintercept = 0.40,
    linetype = "dotted",
    linewidth = 0.30,
    colour = g_mid
  ) +
  
  geom_line(
    linewidth = 0.85
  ) +
  
  annotate(
    "text",
    x = 0.98,
    y = 0.965,
    label =
      "RN: flat relative likelihood",
    hjust = 1,
    vjust = 1,
    size = 2.75,
    colour = g_mid
  ) +
  
  scale_x_continuous(
    breaks =
      seq(
        0,
        1,
        0.2
      ),
    limits =
      c(
        0,
        1
      )
  ) +
  
  scale_y_continuous(
    limits =
      c(
        0,
        1.02
      )
  ) +
  
  scale_colour_manual(
    values =
      c(
        "5" = g_light,
        "20" = g_mid,
        "50" = g_black
      )
  ) +
  
  scale_linetype_manual(
    values =
      c(
        "5" = "dotted",
        "20" = "longdash",
        "50" = "solid"
      )
  ) +
  
  labs(
    x =
      expression(
        "Lapse parameter (" *
          epsilon *
          ")"
      ),
    
    y =
      "Relative likelihood",
    
    colour =
      "Trials (T)",
    
    linetype =
      "Trials (T)",
    
    title =
      "C   Conditional lapse likelihood (N = 50)"
  ) +
  
  theme_brm


p2D <- ggplot(
  filter(
    sw_profile_summary,
    N == "200"
  ),
  
  aes(
    x = eps,
    y = relative_likelihood,
    colour = T,
    linetype = T,
    group = T
  )
) +
  
  geom_hline(
    yintercept = 1,
    linetype = "longdash",
    linewidth = 0.32,
    colour = g_light
  ) +
  
  geom_vline(
    xintercept = 0.40,
    linetype = "dotted",
    linewidth = 0.30,
    colour = g_mid
  ) +
  
  geom_line(
    linewidth = 0.85
  ) +
  
  annotate(
    "text",
    x = 0.98,
    y = 0.965,
    label =
      "RN: flat relative likelihood",
    hjust = 1,
    vjust = 1,
    size = 2.75,
    colour = g_mid
  ) +
  
  scale_x_continuous(
    breaks =
      seq(
        0,
        1,
        0.2
      ),
    limits =
      c(
        0,
        1
      )
  ) +
  
  scale_y_continuous(
    limits =
      c(
        0,
        1.02
      )
  ) +
  
  scale_colour_manual(
    values =
      c(
        "5" = g_light,
        "20" = g_mid,
        "50" = g_black
      )
  ) +
  
  scale_linetype_manual(
    values =
      c(
        "5" = "dotted",
        "20" = "longdash",
        "50" = "solid"
      )
  ) +
  
  labs(
    x =
      expression(
        "Lapse parameter (" *
          epsilon *
          ")"
      ),
    
    y =
      "Relative likelihood",
    
    colour =
      "Trials (T)",
    
    linetype =
      "Trials (T)",
    
    title =
      "D   Conditional lapse likelihood (N = 200)"
  ) +
  
  theme_brm


fig2 <-
  (p2A + p2B) /
  (p2C + p2D) +
  patchwork::plot_layout(
    guides = "collect"
  ) &
  theme(
    legend.position =
      "bottom"
  )

save_figure(
  fig2,
  "Figure2_candidate_concentration_and_lapse",
  width = 8.6,
  height = 7.0
)

# FIGURE 3 — OBSERVABLE HETEROGENEITY AND DETECTION

# Panel A: Monte Carlo intervals
fig3_A <- table5 |>
  transmute(
    N = factor(N, levels = c(50, 200)),
    T,
    DGM = factor(DGM, levels = c("HOM", "HET")),
    estimate = between_variance_hat,
    lower = between_variance_hat -
      1.96 * MCSE_between_variance_hat,
    upper = between_variance_hat +
      1.96 * MCSE_between_variance_hat
  )

p3A <- ggplot(
  fig3_A,
  aes(
    x = T,
    y = estimate,
    colour = DGM,
    linetype = N,
    shape = N,
    group = interaction(DGM, N)
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dotted",
    linewidth = 0.30,
    colour = g_light,
    show.legend = FALSE
  ) +
  geom_hline(
    yintercept = 0.0084,
    linetype = "dotted",
    linewidth = 0.30,
    colour = g_mid,
    show.legend = FALSE
  ) +
  geom_line(
    linewidth = 0.82
  ) +
  geom_point(
    size = 2.0,
    stroke = 0.55
  ) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    width = 0.8,
    linewidth = 0.48,
    linetype = "solid",
    show.legend = FALSE
  ) +
  scale_x_continuous(
    breaks = c(5, 20, 50)
  ) +
  scale_colour_manual(
    values = c("HOM" = g_mid, "HET" = g_black)
  ) +
  scale_linetype_manual(
    values = c("50" = "solid", "200" = "longdash")
  ) +
  scale_shape_manual(
    values = c("50" = 16, "200" = 17)
  ) +
  labs(
    x = "Trials per participant (T)",
    y = "Estimated between-participant variance",
    colour = "DGM",
    linetype = "Participants (N)",
    shape = "Participants (N)",
    title = "A   Between-participant heterogeneity"
  ) +
  theme_brm


# Panel B: 95% Wilson binomial intervals
fig3_B <- table5 |>
  mutate(
    z = qnorm(0.975),
    denominator = 1 + z^2 / R,
    centre = (flag_rate + z^2 / (2 * R)) / denominator,
    half_width = z * sqrt(
      flag_rate * (1 - flag_rate) / R +
        z^2 / (4 * R^2)
    ) / denominator
  ) |>
  transmute(
    N = factor(N, levels = c(50, 200)),
    T,
    DGM = factor(DGM, levels = c("HOM", "HET")),
    estimate = flag_rate,
    lower = pmax(0, centre - half_width),
    upper = pmin(1, centre + half_width)
  )

p3B <- ggplot(
  fig3_B,
  aes(
    x = T,
    y = estimate,
    colour = DGM,
    linetype = N,
    shape = N,
    group = interaction(DGM, N)
  )
) +
  geom_line(
    linewidth = 0.82,
    show.legend = FALSE
  ) +
  geom_point(
    size = 2.0,
    stroke = 0.55,
    show.legend = FALSE
  ) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    width = 0.8,
    linewidth = 0.48,
    linetype = "solid",
    show.legend = FALSE
  ) +
  scale_x_continuous(
    breaks = c(5, 20, 50)
  ) +
  scale_y_continuous(
    limits = c(0, 1)
  ) +
  scale_colour_manual(
    values = c("HOM" = g_mid, "HET" = g_black)
  ) +
  scale_linetype_manual(
    values = c("50" = "solid", "200" = "longdash")
  ) +
  scale_shape_manual(
    values = c("50" = 16, "200" = 17)
  ) +
  labs(
    x = "Trials per participant (T)",
    y = "Predictive-check flag probability",
    colour = "DGM",
    linetype = "Participants (N)",
    shape = "Participants (N)",
    title = "B   Detection of observable heterogeneity"
  ) +
  guides(
    colour = "none",
    linetype = "none",
    shape = "none"
  ) +
  theme_brm


# Combine panels; collect guides from Panel A only
fig3 <- (
  p3A +
    p3B +
    patchwork::plot_layout(guides = "collect")
) &
  theme(legend.position = "bottom")

save_figure(
  fig3,
  "Figure3_observable_heterogeneity_and_detection",
  width = 8.0,
  height = 4.4
)

# SAVE FINAL OBJECT

figure_data <- list(
  figure1_map =
    fig1_map,
  
  figure1_points =
    fig1_points,
  
  figure1_precision =
    fig1_precision,
  
  figure2_AB =
    fig2_ab,
  
  figure2_SW_profiles =
    sw_profile_summary,
  
  figure3 =
    table5
)

saveRDS(
  list(
    results =
      final,
    
    pilot_precision =
      pilot_prob,
    
    metadata =
      simulation_metadata,
    
    precision_design_summary =
      precision_design_summary,
    
    tables =
      list(
        table3 = table3,
        table4 = table4,
        table5 = table5
      ),
    
    diagnostics =
      list(
        modelP_convergence_check =
          modelP_convergence_check,
        
        modelP_convergence_sensitivity =
          modelP_convergence_sensitivity,
        
        modelP_sensitivity_summary =
          modelP_sensitivity_summary,
        
        mcse_check =
          mcse_check
      ),
    
    figure_data =
      figure_data
  ),
  
  file.path(
    CFG$out_dir,
    "final_simulation_results.rds"
  )
)


# FINAL CONSOLE OUTPUT

options(
  tibble.print_max = Inf,
  tibble.width = Inf
)

cat(
  "\n",
  "Final Monte Carlo replication count: ",
  R_final,
  "\n",
  sep = ""
)

cat(
  "Target probability MCSE: ",
  CFG$target_mcse_prob,
  "\n\n",
  sep = ""
)

print(table3)
print(table4)
print(table5)

print(
  modelP_convergence_check
)

print(
  modelP_convergence_sensitivity
)

print(
  modelP_sensitivity_summary
)

print(
  mcse_check
)

message(
  "Completed: tables, diagnostics, and figures saved in ",
  CFG$out_dir
)
