rm(list=ls())

############################################################
## Appendix: null-boundary Type I error and cluster bootstrap
## Based on simulation_power_demonstration.R.
## Standalone; base R only. No source() of the original needed.
##
## Original generator and uncorrected sandwich formulas retained.
## Main-table cluster counts are reused, NOT recalculated under H0.
## Null calibration changes sensitivity only; thresholds stay fixed.
## All three methods use the same datasets and one-sided normal cutoff.
## Naive SE ignores between-observation dependence but retains model pairing.
## Bootstrap comparison: ordinary cluster-bootstrap SE + Wald test,
##
## Run: source("simulation_type1_cluster_bootstrap.R")
## Default: null only, 5000 simulations/design, 1000 bootstraps/sample.
## Outputs: CSV diagnostics, a LaTeX table, and settings/session info.
############################################################



############################################################
##    Simulation code for finite performance evaluation   ##
############################################################
##                                                        ##    
## Goal: Clustered binary classification simulation for   ##
##       superiority / noninferiority power and sample    ## 
##       size validation                                  ##
## Metric: F1 score (sufficient for demonstration)        ##  
############################################################


## ---------------------------------------------------------
## 0. Utility function
## Cell order throughout: (TN, FP, FN, TP) 
## ---------------------------------------------------------

## Logistic inverse link used to generate cluster-specific event rates
expit <- function(x) 1 / (1 + exp(-x))

confusion_counts <- function(y, yhat) {
  c(
    sum(y == 0 & yhat == 0),  # TN
    sum(y == 0 & yhat == 1),  # FP
    sum(y == 1 & yhat == 0),  # FN
    sum(y == 1 & yhat == 1)   # TP
  )
}

## Compute the F1 score from the vector of cell probabilities
## p = (TN, FP, FN, TP) / N
f1_from_p <- function(p) {
  denom <- 2 * p[4] + p[2] + p[3]
  if (denom <= 0) return(NA_real_)
  2 * p[4] / denom
}

## Gradient in cell order (TN, FP, FN, TP)
grad_f1 <- function(p) {
  D <- 2 * p[4] + p[2] + p[3]
  if (D <= 0) return(rep(NA_real_, 4))
  c(
    0,
    -2 * p[4] / D^2,
    -2 * p[4] / D^2,
    2 * (p[2] + p[3]) / D^2
  )
}

## ---------------------------------------------------------
## 1. Cluster-robust covariance estimators
## ---------------------------------------------------------
sandwich_single <- function(cluster_counts, cluster_sizes) {
  N <- sum(cluster_sizes)
  p_hat <- colSums(cluster_counts) / N
  
  ## Plug-in centered cluster contributions:
  Uhat <- cluster_counts - cluster_sizes * matrix(
    p_hat,
    nrow = nrow(cluster_counts),
    ncol = 4,
    byrow = TRUE
  )
  
  ## Sandwich covariance estimator
  Omega_hat <- crossprod(Uhat) / N
  
  list(p_hat = p_hat, Omega_hat = Omega_hat)
}

## Cluster-robust covariance estimator for two paired models
sandwich_paired <- function(cluster_counts_c, cluster_counts_r, cluster_sizes) {
  N <- sum(cluster_sizes)
  
  p_hat_c <- colSums(cluster_counts_c) / N
  p_hat_r <- colSums(cluster_counts_r) / N
  
  Uhat_c <- cluster_counts_c - cluster_sizes * matrix(
    p_hat_c,
    nrow = nrow(cluster_counts_c),
    ncol = 4,
    byrow = TRUE
  )
  Uhat_r <- cluster_counts_r - cluster_sizes * matrix(
    p_hat_r,
    nrow = nrow(cluster_counts_r),
    ncol = 4,
    byrow = TRUE
  )
  
  Omega_c  <- crossprod(Uhat_c) / N
  Omega_r  <- crossprod(Uhat_r) / N
  Omega_cr <- crossprod(Uhat_c, Uhat_r) / N
  
  list(
    p_hat_c = p_hat_c,
    p_hat_r = p_hat_r,
    Omega_c = Omega_c,
    Omega_r = Omega_r,
    Omega_cr = Omega_cr
  )
}

## ---------------------------------------------------------
## 2. Data generation
## ---------------------------------------------------------
## Simulate clustered binary outcomes and paired model predictions.
##
## Data-generating mechanism:
##   - Each cluster has size m (simply fixed for demonstration purpose).
##   - A random effect b_i induces within-cluster dependence in the true label.
##   - Conditional on Y, each model predicts according to its sensitivity
##     and specificity parameters.
##
## Reference model (sensitivity, specificity): (se_ref, sp_ref)
## Candidate model (sensitivity, specificity): (se_cand, sp_cand)
simulate_clustered_binary <- function(
    n_clusters,
    m,
    gamma0 = -0.2,
    sigma_b = 0.8,
    se_ref = 0.82,
    sp_ref = 0.85,
    se_cand = 0.84,
    sp_cand = 0.84
) {
  ## Fixed cluster sizes throughout the simulation
  cluster_sizes <- rep(m, n_clusters)
  
  ## Each row stores the 4 confusion counts for one cluster
  cluster_counts_ref <- matrix(0, nrow = n_clusters, ncol = 4)
  cluster_counts_cand <- matrix(0, nrow = n_clusters, ncol = 4)
  # Joint cell counts for the two models on the SAME observation.
  # Rows: candidate cell; columns: reference cell; order TN, FP, FN, TP.
  # Needed to retain pairing in the naive i.i.d. comparison.
  joint_counts_cr <- matrix(0, nrow = 4, ncol = 4)
  
  for (i in seq_len(n_clusters)) {
    ## Cluster-specific random effect for the true label prevalence
    b_i <- rnorm(1, mean = 0, sd = sigma_b)
    pi_i <- expit(gamma0 + b_i)
    
    ## True labels in cluster i
    y <- rbinom(m, size = 1, prob = pi_i)  # correlated
    
    ## Reference model predictions:
    ## if Y=1, predict 1 with probability se_ref
    ## if Y=0, predict 1 with probability 1-sp_ref
    p_ref <- ifelse(y == 1, se_ref, 1 - sp_ref)
    yhat_ref <- rbinom(m, size = 1, prob = p_ref)
    
    ## Candidate model predictions:
    ## if Y=1, predict 1 with probability se_cand
    ## if Y=0, predict 1 with probability 1-sp_cand
    p_cand <- ifelse(y == 1, se_cand, 1 - sp_cand)
    yhat_cand <- rbinom(m, size = 1, prob = p_cand)
    
    ## Store cluster-level confusion counts for both models
    cluster_counts_ref[i, ] <- confusion_counts(y, yhat_ref)
    cluster_counts_cand[i, ] <- confusion_counts(y, yhat_cand)
    cell_ref <- 1 + 2 * y + yhat_ref
    cell_cand <- 1 + 2 * y + yhat_cand
    joint_counts_cr <- joint_counts_cr + matrix(
      tabulate(cell_cand + 4 * (cell_ref - 1), nbins = 16), nrow = 4
    )
  }
  
  list(
    cluster_sizes = cluster_sizes,
    counts_ref = cluster_counts_ref,
    counts_cand = cluster_counts_cand,
    joint_counts_cr = joint_counts_cr
  )
}

## ---------------------------------------------------------
## 3. Inference functions
## ---------------------------------------------------------
## Superiority test
superiority_test <- function(cluster_counts, cluster_sizes, theta0) {
  fit <- sandwich_single(cluster_counts, cluster_sizes)
  
  p_hat <- fit$p_hat
  Omega_hat <- fit$Omega_hat
  
  ## Estimated F1 score and its delta-method variance
  theta_hat <- f1_from_p(p_hat)
  grad_hat <- grad_f1(p_hat)
  V_hat <- as.numeric(t(grad_hat) %*% Omega_hat %*% grad_hat)
  
  ## Wald-type superiority statistic
  N <- sum(cluster_sizes)
  z_stat <- sqrt(N) * (theta_hat - theta0) / sqrt(V_hat)
  pval <- 1 - pnorm(z_stat)
  
  list(theta_hat = theta_hat, V_hat = V_hat, z = z_stat, pval = pval)
}

## Noninferiority test for paired candidate/reference models
noninferiority_test <- function(cluster_counts_c, cluster_counts_r, cluster_sizes, Delta) {
  fit <- sandwich_paired(cluster_counts_c, cluster_counts_r, cluster_sizes)
  
  p_hat_c <- fit$p_hat_c
  p_hat_r <- fit$p_hat_r
  
  ## Estimated model-specific F1 scores and their difference
  theta_hat_c <- f1_from_p(p_hat_c)
  theta_hat_r <- f1_from_p(p_hat_r)
  d_hat <- theta_hat_c - theta_hat_r
  
  ## Gradients for candidate and reference F1 scores
  g_c <- grad_f1(p_hat_c)
  g_r <- grad_f1(p_hat_r)
  
  ## Delta-method variance for the paired difference in F1 scores
  Vd_hat <- as.numeric(
    t(g_c) %*% fit$Omega_c %*% g_c +
      t(g_r) %*% fit$Omega_r %*% g_r -
      2 * t(g_c) %*% fit$Omega_cr %*% g_r
  )
  
  ## Wald-type noninferiority statistic
  N <- sum(cluster_sizes)
  z_stat <- sqrt(N) * (d_hat + Delta) / sqrt(Vd_hat)
  pval <- 1 - pnorm(z_stat)
  
  list(
    theta_hat_c = theta_hat_c,
    theta_hat_r = theta_hat_r,
    d_hat = d_hat,
    Vd_hat = Vd_hat,
    z = z_stat,
    pval = pval
  )
}

## ---------------------------------------------------------

## Naive i.i.d. SE: each lower-level observation is an independent unit.
naive_iid_se <- function(dat, test) {
  N <- sum(dat$cluster_sizes)
  p_r <- colSums(dat$counts_ref) / N
  g_r <- grad_f1(p_r)
  Sigma_r <- diag(p_r) - tcrossprod(p_r)
  if (test == "Superiority") {
    V <- as.numeric(t(g_r) %*% Sigma_r %*% g_r)
  } else {
    p_c <- colSums(dat$counts_cand) / N
    g_c <- grad_f1(p_c)
    Sigma_c <- diag(p_c) - tcrossprod(p_c)
    Sigma_cr <- dat$joint_counts_cr / N - tcrossprod(p_c, p_r)
    V <- as.numeric(
      t(g_c) %*% Sigma_c %*% g_c +
        t(g_r) %*% Sigma_r %*% g_r -
        2 * t(g_c) %*% Sigma_cr %*% g_r
    )
  }
  sqrt(V / N)
}

## 4. Ordinary nonparametric cluster-bootstrap SE
## Resample n whole subjects WITH REPLACEMENT, not a smaller subset.
## The same sampled subject IDs are used for both models in NI.
cluster_bootstrap_se <- function(dat, test, B = 1000) {
  n <- length(dat$cluster_sizes)
  estimates <- numeric(B)
  for (b in seq_len(B)) {
    ids <- sample.int(n, size = n, replace = TRUE)
    N_b <- sum(dat$cluster_sizes[ids])
    p_ref_b <- colSums(dat$counts_ref[ids, , drop = FALSE]) / N_b
    if (test == "Superiority") {
      estimates[b] <- f1_from_p(p_ref_b)
    } else {
      p_cand_b <- colSums(dat$counts_cand[ids, , drop = FALSE]) / N_b
      estimates[b] <- f1_from_p(p_cand_b) - f1_from_p(p_ref_b)
    }
  }
  # Do not silently discard undefined bootstrap estimates.
  if (any(!is.finite(estimates))) {
    stop("An F1 bootstrap estimate is undefined; inspect the replicate.")
  }
  sd(estimates)
}

## 5. Configuration
alpha <- 0.05
nsim <- 5000
B_boot <- 1000
m <- 100
gamma0 <- -0.2
sigma_b <- 0.8
theta0 <- 0.80
Delta <- 0.01
se_ref <- 0.82
sp_ref <- 0.85
se_cand_alt <- 0.84
sp_cand <- 0.84

# This script only adds the requested Type I error study.
output_dir <- "type1_bootstrap_results"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Only design multiplier 1: exact required cluster counts from the main table.
design_grid <- data.frame(
  test = rep(c("Superiority", "Noninferiority"), each = 2),
  design_target_power = rep(c(0.80, 0.90), 2),
  design_multiplier = rep(1, 4),
  n_clusters = c(71, 98, 72, 100)
)
design_grid$total_N <- design_grid$n_clusters * m

## 6. Calibrate the true POPULATION F1 to each null boundary
## q = E[plogis(gamma0 + b)], b ~ N(0, sigma_b^2).
q_marginal <- integrate(
  function(z) plogis(gamma0 + sigma_b * z) * dnorm(z),
  lower = -Inf, upper = Inf, rel.tol = 1e-12, abs.tol = 1e-12
)$value

population_f1 <- function(se, sp, q) {
  2 * q * se / (q * (1 + se) + (1 - q) * (1 - sp))
}

# Solve F1 = target at fixed specificity and marginal prevalence:
# se = target * {q + (1-q)(1-sp)} / {q(2-target)}.
sensitivity_for_f1 <- function(target, sp, q) {
  se <- target * (q + (1 - q) * (1 - sp)) / (q * (2 - target))
  if (!is.finite(se) || se <= 0 || se >= 1) {
    stop("Target F1 is not feasible with the chosen specificity/prevalence.")
  }
  se
}

# Superiority: retain theta0=0.80 and sp=0.85; set true F1=theta0.
se_sup_null <- sensitivity_for_f1(theta0, sp_ref, q_marginal)

# NI: keep reference=(0.82,0.85), candidate sp=0.84, Delta=0.01;
# set candidate sensitivity so true F1_c - F1_ref = -Delta.
f1_ref_true <- population_f1(se_ref, sp_ref, q_marginal)
se_cand_null <- sensitivity_for_f1(f1_ref_true - Delta, sp_cand, q_marginal)

stopifnot(
  abs(population_f1(se_sup_null, sp_ref, q_marginal) - theta0) < 1e-10,
  abs(population_f1(se_cand_null, sp_cand, q_marginal) -
        f1_ref_true + Delta) < 1e-10,
  nsim >= 2, B_boot >= 2
)

null_parameters <- data.frame(
  test = c("Superiority", "Noninferiority"),
  marginal_prevalence = q_marginal,
  se_reference = c(se_sup_null, se_ref),
  sp_reference = sp_ref,
  se_candidate = c(se_sup_null, se_cand_null),
  sp_candidate = c(sp_ref, sp_cand),
  true_estimand = c(theta0, -Delta),
  null_boundary = c(theta0, -Delta)
)
print(null_parameters, digits = 8)
write.csv(null_parameters, file.path(output_dir, "null_parameters.csv"), row.names = FALSE)

## Joint prediction mechanism (identical to original code)
## 7. Empirical rejection rates for the three SE methods
run_one_design <- function(design, scenario = "Null") {
  test <- as.character(design$test)
  nc <- design$n_clusters
  is_null <- scenario == "Null"
  boundary <- if (test == "Superiority") theta0 else -Delta

  if (test == "Superiority") {
    se_r <- if (is_null) se_sup_null else se_ref
    se_c <- se_r
    sp_c <- sp_ref
    truth <- population_f1(se_r, sp_ref, q_marginal)
  } else {
    se_r <- se_ref
    se_c <- if (is_null) se_cand_null else se_cand_alt
    sp_c <- sp_cand
    truth <- population_f1(se_c, sp_c, q_marginal) - f1_ref_true
  }

  estimates <- se_rob <- se_boot <- se_naive <- numeric(nsim)
  reject_rob <- reject_boot <- reject_naive <- logical(nsim)
  cutoff <- qnorm(1 - alpha)

  # Separate per-replicate seeds ensure changing B_boot does not change
  # the generated datasets or sandwich results. 
  seed_base <- 123 + 1000 * nc +
    ifelse(test == "Superiority", 0, 1000000) +
    ifelse(is_null, 0, 10000000)

  for (s in seq_len(nsim)) {
    set.seed(seed_base + s)
    dat <- simulate_clustered_binary(
      n_clusters = nc, m = m, gamma0 = gamma0, sigma_b = sigma_b,
      se_ref = se_r, sp_ref = sp_ref, se_cand = se_c, sp_cand = sp_c
    )
    if (test == "Superiority") {
      fit <- superiority_test(dat$counts_ref, dat$cluster_sizes, theta0)
      estimates[s] <- fit$theta_hat
      se_rob[s] <- sqrt(fit$V_hat / sum(dat$cluster_sizes))
    } else {
      fit <- noninferiority_test(dat$counts_cand, dat$counts_ref,
                                dat$cluster_sizes, Delta)
      estimates[s] <- fit$d_hat
      se_rob[s] <- sqrt(fit$Vd_hat / sum(dat$cluster_sizes))
    }
    se_naive[s] <- naive_iid_se(dat, test)
    set.seed(seed_base + 100000000 + s)
    se_boot[s] <- cluster_bootstrap_se(dat, test, B = B_boot)
    if (!is.finite(estimates[s]) || !is.finite(se_rob[s]) ||
        !is.finite(se_boot[s]) || !is.finite(se_naive[s]) ||
        se_rob[s] <= 0 || se_boot[s] <= 0 || se_naive[s] <= 0) {
      stop(sprintf("Invalid estimate/SE: %s, %s, n=%d, replicate=%d",
                   scenario, test, nc, s))
    }
    reject_rob[s] <- (estimates[s] - boundary) / se_rob[s] > cutoff
    reject_boot[s] <- (estimates[s] - boundary) / se_boot[s] > cutoff
    reject_naive[s] <- (estimates[s] - boundary) / se_naive[s] > cutoff
    if (s %% 100 == 0) {
      cat(sprintf("%s | %s | n=%d | %d/%d\n", scenario, test, nc, s, nsim))
    }
  }

  rate_rob <- mean(reject_rob)
  rate_boot <- mean(reject_boot)
  rate_naive <- mean(reject_naive)
  data.frame(
    scenario = scenario, design, alpha = alpha,
    nsim = nsim, B_boot = B_boot, true_estimand = truth,
    null_boundary = boundary,
    robust_rejection_rate = rate_rob,
    bootstrap_rejection_rate = rate_boot,
    naive_rejection_rate = rate_naive,
    mean_estimate = mean(estimates), bias = mean(estimates) - truth,
    empirical_SE = sd(estimates),
    mean_robust_SE = mean(se_rob), mean_bootstrap_SE = mean(se_boot),
    mean_naive_SE = mean(se_naive)
  )
}

## 8. Run, checkpoint, and export
scenarios <- "Null"
results <- NULL
settings <- list(
  alpha = alpha, nsim = nsim, B_boot = B_boot, m = m,
  gamma0 = gamma0, sigma_b = sigma_b, theta0 = theta0, Delta = Delta,
  se_ref = se_ref, sp_ref = sp_ref, se_cand_alt = se_cand_alt,
  sp_cand = sp_cand, se_sup_null = se_sup_null, se_cand_null = se_cand_null,
  q_marginal = q_marginal, design_grid = design_grid, scenarios = scenarios
)
saveRDS(settings, file.path(output_dir, "settings.rds"))

for (scenario in scenarios) {
  for (j in seq_len(nrow(design_grid))) {
    row <- run_one_design(design_grid[j, , drop = FALSE], scenario)
    results <- rbind(results, row)
    # Save after each completed design so a long run retains partial results.
    write.csv(results, file.path(output_dir, "rejection_rates_diagnostics.csv"), row.names = FALSE)
  }
}
rownames(results) <- NULL

null_results <- results[results$scenario == "Null", ]
type1_table <- data.frame(
  Test = null_results$test,
  Original_target_power_pct = 100 * null_results$design_target_power,
  Design_multiplier = null_results$design_multiplier,
  Total_N = null_results$total_N,
  Clusters = null_results$n_clusters,
  Robust_type1_pct = round(100 * null_results$robust_rejection_rate, 2),
  Bootstrap_type1_pct = round(100 * null_results$bootstrap_rejection_rate, 2),
  Naive_type1_pct = round(100 * null_results$naive_rejection_rate, 2)
)
write.csv(type1_table, file.path(output_dir, "type1_table.csv"), row.names = FALSE)
print(type1_table, row.names = FALSE)

# Standalone table fragment; requires booktabs in the manuscript preamble.
tex <- c(
  "\\begin{table}[tbp]\\footnotesize",
  "\\centering",
  paste0("\\caption{Empirical Type I error (\\%) at the null boundaries for F$_1$ ",
         "superiority and noninferiority tests. Cluster counts match the main-text ",
         "power designs; the target-power labels refer to those original designs. ",
         "All three methods use a one-sided normal critical value at $\\alpha=0.05$. ",
         "Bootstrap SEs use whole-subject resampling with replacement. ",
         "Naive SEs ignore within-subject dependence between observations ",
         "but retain within-observation pairing of the two models. ",
         "$m=", m, "$ observations per subject, ", nsim,
         " simulation replicates, and ", B_boot, " bootstrap replicates are used.}"),
  "\\label{tab:type1_bootstrap}",
  "\\begin{tabular}{rrrrrrr}",
  "\\toprule",
  "Design & Original power (\\%) & Total $N$ & Clusters & Robust (\\%) & Bootstrap (\\%) & Naive (\\%) \\\\",
  "\\midrule"
)
for (test in unique(null_results$test)) {
  tex <- c(tex, paste0("\\multicolumn{7}{l}{\\textbf{", test, "}}\\\\"))
  rows <- null_results[null_results$test == test, ]
  for (k in seq_len(nrow(rows))) {
    r <- rows[k, ]
    tex <- c(tex, paste0(sprintf("%.1f & %.0f & %d & %d & %.2f & %.2f & %.2f",
      r$design_multiplier, 100 * r$design_target_power, r$total_N,
      r$n_clusters, 100 * r$robust_rejection_rate,
      100 * r$bootstrap_rejection_rate, 100 * r$naive_rejection_rate), " \\\\"))
  }
  tex <- c(tex, "\\midrule")
}
tex <- c(head(tex, -1), "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(tex, file.path(output_dir, "type1_table.tex"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "session_info.txt"))
cat("\nSaved outputs in:", normalizePath(output_dir), "\n")
