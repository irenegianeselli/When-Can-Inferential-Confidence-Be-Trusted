# MANUSCRIPT AND CODE METADATA

# Manuscript title: When Can Inferential Confidence Be Trusted? Identifiability
#                   and Observational Equivalence in Latent-Procedure Models
# Journal: Behavior Research Methods
# Code updated: 2026-10-20
# Author: Irene Gianeselli
# ORCID: https://orcid.org/0000-0002-8689-3035


# QUICK TARGETED AUDIT — SLOW EM CONVERGENCE AT T = 5
audit_seed <- 20260925
audit_R <- 50L
audit_T <- 5
audit_N <- c(50, 200)

fit_model_P_custom <- function(K, T, max_iter,
                               tol = CFG$em_tol) {
  
  grid_fits <- lapply(
    CFG$eps_grid,
    function(eps) {
      fit_pi_given_eps(
        K = K,
        T = T,
        eps = eps,
        tol = tol,
        max_iter = max_iter
      )
    }
  )
  
  grid_ll <- vapply(
    grid_fits,
    `[[`,
    numeric(1),
    "loglik"
  )
  
  best_i <- which.max(grid_ll)
  
  left_i  <- max(1, best_i - 1)
  right_i <- min(length(CFG$eps_grid), best_i + 1)
  
  lower <- CFG$eps_grid[left_i]
  upper <- CFG$eps_grid[right_i]
  
  if (lower == upper) {
    
    final_fit <- grid_fits[[best_i]]
    
  } else {
    
    objective <- function(eps) {
      -fit_pi_given_eps(
        K = K,
        T = T,
        eps = eps,
        tol = tol,
        max_iter = max_iter
      )$loglik
    }
    
    opt <- optimize(
      objective,
      interval = c(lower, upper),
      tol = 1e-8
    )
    
    candidates <- list(
      grid_fits[[best_i]],
      fit_pi_given_eps(
        K = K,
        T = T,
        eps = opt$minimum,
        tol = tol,
        max_iter = max_iter
      )
    )
    
    candidate_ll <- vapply(
      candidates,
      `[[`,
      numeric(1),
      "loglik"
    )
    
    final_fit <- candidates[[which.max(candidate_ll)]]
  }
  
  final_fit$grid_all_converged <-
    all(vapply(
      grid_fits,
      `[[`,
      logical(1),
      "converged"
    ))
  
  final_fit
}


summarise_audit_fit <- function(fit) {
  
  gamma <- fit$gamma
  
  data.frame(
    converged = fit$converged,
    
    grid_all_converged =
      fit$grid_all_converged,
    
    iterations =
      fit$iterations,
    
    eps_hat =
      fit$eps,
    
    loglik =
      fit$loglik,
    
    max_membership =
      mean(apply(gamma, 1, max)),
    
    entropy =
      mean(
        -rowSums(
          gamma *
            log(pmax(gamma, 1e-15))
        )
      ),
    
    SW_membership =
      mean(gamma[, "SW"]),
    
    min_pi =
      min(fit$pi),
    
    max_pi =
      max(fit$pi)
  )
}


set.seed(audit_seed)

total_audit <- length(audit_N) * audit_R

pb_audit <- progress::progress_bar$new(
  format = paste0(
    "Audit [:bar] :percent | ",
    ":current/:total | ",
    "N=:N rep=:rep | ",
    "elapsed: :elapsed | eta: :eta"
  ),
  total = total_audit,
  clear = FALSE,
  width = 100
)

boundary_audit <- vector(
  "list",
  total_audit
)

idx <- 1L

for (N_now in audit_N) {
  
  for (r in seq_len(audit_R)) {
    
    dat <- simulate_QSW(
      N = N_now,
      T = audit_T
    )
    
    fit_1000 <- fit_model_P_custom(
      K = dat$K,
      T = audit_T,
      max_iter = 1000L
    )
    
    fit_10000 <- fit_model_P_custom(
      K = dat$K,
      T = audit_T,
      max_iter = 10000L
    )
    
    s1 <- summarise_audit_fit(fit_1000)
    s2 <- summarise_audit_fit(fit_10000)
    
    boundary_audit[[idx]] <-
      data.frame(
        N = N_now,
        T = audit_T,
        rep = r,
        
        converged_1000 =
          s1$converged,
        
        converged_10000 =
          s2$converged,
        
        grid_convergence_1000 =
          s1$grid_all_converged,
        
        grid_convergence_10000 =
          s2$grid_all_converged,
        
        iterations_1000 =
          s1$iterations,
        
        iterations_10000 =
          s2$iterations,
        
        eps_1000 =
          s1$eps_hat,
        
        eps_10000 =
          s2$eps_hat,
        
        delta_eps =
          s2$eps_hat -
          s1$eps_hat,
        
        delta_loglik =
          s2$loglik -
          s1$loglik,
        
        delta_max_membership =
          s2$max_membership -
          s1$max_membership,
        
        delta_entropy =
          s2$entropy -
          s1$entropy,
        
        delta_SW_membership =
          s2$SW_membership -
          s1$SW_membership,
        
        min_pi_1000 =
          s1$min_pi,
        
        min_pi_10000 =
          s2$min_pi,
        
        max_pi_1000 =
          s1$max_pi,
        
        max_pi_10000 =
          s2$max_pi
      )
    
    pb_audit$tick(
      tokens = list(
        N = N_now,
        rep = r
      )
    )
    
    idx <- idx + 1L
  }
}

boundary_audit <-
  dplyr::bind_rows(boundary_audit)


boundary_audit_summary <-
  boundary_audit |>
  dplyr::group_by(N, T) |>
  dplyr::summarise(
    R = dplyr::n(),
    
    convergence_1000 =
      mean(converged_1000),
    
    convergence_10000 =
      mean(converged_10000),
    
    grid_convergence_1000 =
      mean(grid_convergence_1000),
    
    grid_convergence_10000 =
      mean(grid_convergence_10000),
    
    resolved_by_10000 =
      mean(
        !converged_1000 &
          converged_10000
      ),
    
    hit_1000_cap =
      mean(
        iterations_1000 >= 1000
      ),
    
    hit_10000_cap =
      mean(
        iterations_10000 >= 10000
      ),
    
    mean_delta_loglik =
      mean(delta_loglik),
    
    max_delta_loglik =
      max(delta_loglik),
    
    median_abs_delta_eps =
      median(abs(delta_eps)),
    
    max_abs_delta_eps =
      max(abs(delta_eps)),
    
    median_abs_delta_entropy =
      median(abs(delta_entropy)),
    
    max_abs_delta_entropy =
      max(abs(delta_entropy)),
    
    max_abs_delta_max_membership =
      max(abs(delta_max_membership)),
    
    max_abs_delta_SW_membership =
      max(abs(delta_SW_membership)),
    
    boundary_rate_1000 =
      mean(
        min_pi_1000 < 1e-6 |
          max_pi_1000 > 1 - 1e-6
      ),
    
    boundary_rate_10000 =
      mean(
        min_pi_10000 < 1e-6 |
          max_pi_10000 > 1 - 1e-6
      ),
    
    .groups = "drop"
  )


write.csv(
  boundary_audit,
  file.path(
    CFG$out_dir,
    "ModelP_quick_boundary_audit.csv"
  ),
  row.names = FALSE
)

write.csv(
  boundary_audit_summary,
  file.path(
    CFG$out_dir,
    "ModelP_quick_boundary_audit_summary.csv"
  ),
  row.names = FALSE
)

cat("\nQUICK BOUNDARY-CONVERGENCE AUDIT\n")
print(boundary_audit_summary)