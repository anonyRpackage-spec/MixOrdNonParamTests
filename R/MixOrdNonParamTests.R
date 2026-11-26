#' Order-restricted estimator: control (first element) not above the others
#' @noRd
R_MLE <- function(X, n) {
  X1 <- X[-1]
  n1 <- n[-1]
  sorted_indices <- order(X1)
  X1_sorted <- X1[sorted_indices]
  n1_sorted <- n1[sorted_indices]
  if (length(X)==2){
    if (all(X1 < X[1])){
      new_X <- c((X[1]*n[1]+X[2]*n[2])/sum(n),(X[1]*n[1]+X[2]*n[2])/sum(n))
    }
    else{
      new_X <- X
    }
    return(new_X)
  }
  else {
    A <- numeric(length(X1_sorted))
    for (j in 2:length(X)) {
      A[j-1] <- (n[1] * X[1] + sum(n1_sorted[1:(j - 1)] * X1_sorted[1:(j - 1)])) /
        (n[1] + sum(n1_sorted[1:(j - 1)]))
    }
    if (all(X1 >= X[1])) {
      new_X <- X
    } else if (A[length(X)-2] >= X1_sorted[length(X)-1]) {
      X <- rep(A[length(X)-1], length(X))
      new_X <- X
    } else {
      comparisons <- logical(length(X1_sorted) - 1)
      comparisons1 <- logical(length(X1_sorted) - 1)
      stored_values <- numeric(0)
      for (k in 1:(length(X1_sorted) - 1)) {
        comparisons[k] <- A[k] < X1_sorted[k + 1]
        if(comparisons1[k] <- A[k] < X1_sorted[k + 1]) {
          for (s in 1:k) {
            stored_values[s] <- X1_sorted[s]
          }
          break
        }
      }
      selected_A_values <- A[comparisons]
      X[1] <- selected_A_values[1]
      for (l in 2:length(X)) {
        if (X[l] %in% stored_values) {
          X[l] <- selected_A_values[1]
        }
      }
      new_X <- X
    }
    return(new_X)
  }
}
#' Order-restricted estimator for the direction-mixed case
#' @noRd
R_MLE_Mix <- function(X, w, l){
  part1 <- X[1:(l+1)]
  part2 <- X[(l+2):(length(X))]
  wt_part1 <- w[1:(l+1)]
  wt_part2 <- w[(l+2):(length(X))]
  new_part1 <- R_MLE(part1, wt_part1)
  new_part2 <- part2
  Main_MLE <- c(new_part1, new_part2)
  if (l==0){
    return(X)
  } else if (l==(length(X)-1)){
    return(R_MLE(X, w))
  } else {
    return(Main_MLE)
  }
}

#' Rank-based Test for Direction-Mixed Alternatives
#'
#' Performs a rank-based permutation test for the equality of location parameters
#' against direction-mixed (partial tree order) alternatives in the one-way
#' location-shift model. The first group is the control, the next \code{l} groups
#' are one-sided treatments, and the remaining groups are two-sided treatments.
#'
#' @param xlist A list of numeric vectors, where the first element is the
#' control group, the next \code{l} elements are the one-sided treatment groups
#' (P1), and the remaining elements are the two-sided treatment groups (P2).
#' @param l An integer specifying the number of one-sided treatment groups.
#' @param alpha A numeric value between 0 and 1 specifying the significance level
#' of the test (default is \code{0.05}).
#' @param n_permutations Number of random permutations used to estimate the
#' critical value and p-value (default is \code{100000}).
#'
#' @return A list with components \code{observed_statistic},
#' \code{critical_value}, \code{p_value}, and \code{reject_H0}.
#'
#' @details Set a seed with \code{set.seed()} for reproducible results.
#' The data are assumed to follow F_i(x) = F(x - theta_i), where F is a
#' common unknown continuous distribution function. The test evaluates
#' H_0: all theta_i are equal versus H_1: theta_0 <= theta_p for p in P1,
#' theta_q unrestricted for q in P2, with H_0 not true. The statistic is based on
#' the order-restricted group mean ranks with weights n_i / N. The critical value
#' and p-value are estimated by random permutation of the pooled sample.
#'
#' @importFrom stats quantile
#' @export
#'
#' @author Anonymous Anonymous
#'
#' @examples
#' set.seed(456)
#' control <- rnorm(20, mean = 5)
#' treatment1 <- rnorm(20, mean = 6)
#' treatment2 <- rnorm(20, mean = 7)
#' treatment3 <- rnorm(20, mean = 4)
#' data_list <- list(control, treatment1, treatment2, treatment3)
#'
#' GMLR_Test(data_list, l = 2, n_permutations = 1000)
#'
#' # Recommended: use the default of 100000 permutations (slow)
#' \dontrun{
#' GMLR_Test(data_list, l = 2)
#' }
GMLR_Test <- function(xlist, l, alpha = 0.05, n_permutations = 100000) {
  stopifnot(l >= 1, l <= length(xlist) - 2)
  xlist <- lapply(xlist, function(x) x[!is.na(x)])
  k <- length(xlist)
  nvec <- sapply(xlist, length)
  N <- sum(nvec)
  wvec <- nvec/N
  pooled_data <- unlist(xlist)
  compute_chibar_stat <- function(data_vec, l0) {
    global_ranks <- rank(data_vec, ties.method = "average")
    grand_mean_rank <- mean(global_ranks)
    group_indices <- rep(1:k, times = nvec)
    ranks_list <- split(global_ranks, group_indices)
    R_bar <- sapply(ranks_list, mean)
    R_hat <- R_MLE_Mix(R_bar, w = wvec, l0)
    TESTSTAT <- sqrt(12/(N+1))*sqrt((sum(nvec * (R_hat - grand_mean_rank)^2))/N)
    return(TESTSTAT)
  }
  obs_stat <- compute_chibar_stat(pooled_data, l)
  null_stats <- numeric(n_permutations)
  for (i in 1:n_permutations) {
    shuffled_data <- sample(pooled_data)
    null_stats[i] <- compute_chibar_stat(shuffled_data, l)
  }

  # 4. Results
  p_value <- mean(null_stats >= obs_stat)
  critical_val <- quantile(null_stats, 1 - alpha)

  list(
    observed_statistic = obs_stat,
    critical_value = as.numeric(critical_val),
    p_value = p_value,
    reject_H0 = (critical_val < obs_stat)
  )
}


#' CDF_ChiSq_Test for Direction-Mixed Alternatives
#'
#' Performs a permutation test based on empirical distribution functions for the
#' equality of location parameters against direction-mixed (partial tree order)
#' alternatives in the one-way location-shift model.
#'
#' @param xlist A list of numeric vectors, where the first element is the
#' control group, the next \code{l} elements are the one-sided treatment groups
#' (P1), and the remaining elements are the two-sided treatment groups (P2).
#' @param l An integer specifying the number of one-sided treatment groups.
#' @param alpha A numeric value between 0 and 1 specifying the significance level
#' of the test (default is \code{0.05}).
#' @param n_permutations Number of random permutations used to estimate the
#' critical value and p-value (default is \code{100000}).
#'
#' @return A list with components \code{observed_statistic},
#' \code{critical_value}, \code{p_value}, and \code{reject_H0}.
#'
#' @details Set a seed with \code{set.seed()} for reproducible results.
#' The data are assumed to follow F_i(x) = F(x - theta_i), where F is a
#' common unknown continuous distribution function. The test evaluates
#' H_0: all theta_i are equal versus H_1: theta_0 <= theta_p for p in P1,
#' theta_q unrestricted for q in P2, with H_0 not true. Locations are estimated by
#' the Hodges-Lehmann estimator under the order restriction, and the baseline
#' distribution is estimated from the pooled residuals. The critical value and
#' p-value are estimated by random permutation of the pooled sample.
#'
#' @importFrom stats median quantile
#' @export
#'
#' @author Anonymous Anonymous
#'
#' @examples
#' set.seed(456)
#' control <- rnorm(20, mean = 5)
#' treatment1 <- rnorm(20, mean = 6)
#' treatment2 <- rnorm(20, mean = 7)
#' treatment3 <- rnorm(20, mean = 4)
#' data_list <- list(control, treatment1, treatment2, treatment3)
#'
#' CDF_ChiSq_Test(data_list, l = 2, n_permutations = 1000)
#'
#' # Recommended: use the default of 100000 permutations (slow)
#' \dontrun{
#' CDF_ChiSq_Test(data_list, l = 2)
#' }
CDF_ChiSq_Test <- function(xlist, l, alpha = 0.05, n_permutations = 100000) {
  stopifnot(l >= 1, l <= length(xlist) - 2)
  xlist <- lapply(xlist, function(x) x[!is.na(x)])
  k <- length(xlist)
  nvec <- sapply(xlist, length)
  N <- sum(nvec)
  wvec <- nvec / N
  pooled_data <- unlist(xlist)

  hl_estimator <- function(x) {
    if (length(x) == 1) return(x)
    pw_sums <- outer(x, x, "+")
    pw_means <- pw_sums[lower.tri(pw_sums, diag = TRUE)] / 2
    return(median(pw_means))
  }

  # OPTIMIZED STATISTIC FUNCTION
  compute_QI2_Loc_stat_fast <- function(data_vec) {
    group_indices <- rep(1:k, times = nvec)
    groups <- split(data_vec, group_indices)

    # 2. Estimate & Isotonize LOCATION PARAMETERS
    theta_hat <- sapply(groups, hl_estimator)

    theta_hat_mixed1 <- theta_hat[1:(l+1)]
    theta_hat_mixed2 <- theta_hat[(l+2):k]
    W_mix1 <- wvec[1:(l+1)]

    # Isotonic projection
    theta_tilde_Rmle <- R_MLE(theta_hat_mixed1, W_mix1)
    theta_tilde <- c(theta_tilde_Rmle, theta_hat_mixed2)

    # 3. Create Shared Baseline Distribution (Residuals)
    residuals <- unlist(mapply(function(g, t) g - t, groups, theta_tilde, SIMPLIFY = FALSE))
    sorted_res <- sort(residuals)
    n_res <- length(residuals)

    # 4. Evaluate the Integral (VECTORIZED - No For Loops)
    uniq_x <- sort(unique(data_vec))
    freq_x <- as.numeric(table(data_vec)) / N

    # Pooled empirical cdf at x (cumulative sum of frequencies is faster than mean(data <= x))
    F_hat_pool <- cumsum(freq_x)

    # Empirical cdf matrix for each individual group
    F_hat_j_mat <- sapply(groups, function(g) {
      findInterval(uniq_x, sort(g)) / length(g)
    })

    # Shifted baseline CDF matrix: F_tilde_j(x) = F_baseline(x - theta_tilde_j)
    F_tilde_j_mat <- sapply(theta_tilde, function(t) {
      findInterval(uniq_x - t, sorted_res) / n_res
    })

    # Compute the Pearson chi-squared components using Matrix operations
    denom <- F_hat_pool * (1 - F_hat_pool)
    valid_idx <- (F_hat_pool > 0) & (F_hat_pool < 1) # Ignore where denom is 0

    lambda_n_vals <- numeric(length(uniq_x))

    if (any(valid_idx)) {
      # Calculate term 1 (sweep is used to multiply columns by nvec efficiently)
      diff1 <- F_hat_j_mat[valid_idx, , drop=FALSE] - F_hat_pool[valid_idx]
      term1 <- rowSums(sweep(diff1^2, 2, nvec, "*")) / denom[valid_idx]

      # Calculate term 2
      diff2 <- F_hat_j_mat[valid_idx, , drop=FALSE] - F_tilde_j_mat[valid_idx, , drop=FALSE]
      term2 <- rowSums(sweep(diff2^2, 2, nvec, "*")) / denom[valid_idx]

      lambda_n_vals[valid_idx] <- term1 - term2
    }

    # The integral is the sum of (Lambda_n(x) * probability mass at x)
    TESTSTAT <- sum(lambda_n_vals * freq_x)
    return(TESTSTAT)
  }

  # 1. Calculate the observed statistic
  obs_stat <- compute_QI2_Loc_stat_fast(pooled_data)

  # 2. Permutation procedure
  null_stats <- numeric(n_permutations)
  for (i in 1:n_permutations) {
    # sample() is much faster if we don't name the arguments
    shuffled_data <- sample(pooled_data)
    null_stats[i] <- compute_QI2_Loc_stat_fast(shuffled_data)
  }

  # 3. Results
  p_value <- mean(null_stats >= obs_stat)
  critical_val <- quantile(null_stats, 1 - alpha)

  list(
    observed_statistic = obs_stat,
    critical_value = as.numeric(critical_val),
    p_value = p_value,
    reject_H0 = (obs_stat > critical_val)
  )
}










