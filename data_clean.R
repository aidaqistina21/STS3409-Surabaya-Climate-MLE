#data cleaning 

library(dplyr)
library(lubridate)

load_climate_data <- function(filepath = "Surabaya_GLDAS_Daily_1955_2014.csv") {
  if (!file.exists(filepath)) {
    stop("Dataset not found at: ", filepath)
  }
  
  df <- read.csv(filepath, stringsAsFactors = FALSE)
  
  expected_cols <- c("Date", "Surface_Skin_Temperature_C", "Solar_Radiation_W_m2", "Wind_Speed_m_s")
  if (!all(expected_cols %in% names(df))) {
    stop("CSV columns do not match the required project schema.")
  }
  
  df <- df %>%
    dplyr::mutate(
      Date      = as.Date(Date),
      Year      = lubridate::year(Date),
      Month     = lubridate::month(Date, label = TRUE, abbr = TRUE),
      Month_Num = lubridate::month(Date),
      YearMonth = as.Date(sprintf("%04d-%02d-01", Year, Month_Num)),
      # Surabaya Tropical Savanna / Monsoon Climate (Koppen Aw):
      # Wet Monsoon (Northwest): Nov - Apr | Dry Monsoon (Southeast): May - Oct
      Season    = ifelse(Month_Num %in% c(11, 12, 1, 2, 3, 4),
                         "Wet Monsoon (Nov-Apr)", "Dry Monsoon (May-Oct)"),
      Season    = factor(Season, levels = c("Wet Monsoon (Nov-Apr)", "Dry Monsoon (May-Oct)"))
    ) %>%
    dplyr::arrange(Date)
  
  return(df)
}

get_subset_vector <- function(df, var_name, subset_type = "All Daily") {
  if (subset_type == "All Daily") {
    return(as.numeric(df[[var_name]]))
  } else if (subset_type == "Wet Monsoon (Nov-Apr)") {
    return(as.numeric(df[[var_name]][df$Season == "Wet Monsoon (Nov-Apr)"]))
  } else if (subset_type == "Dry Monsoon (May-Oct)") {
    return(as.numeric(df[[var_name]][df$Season == "Dry Monsoon (May-Oct)"]))
  } else if (subset_type == "Annual Maxima") {
    res <- df %>%
      dplyr::group_by(Year) %>%
      dplyr::summarise(val = max(.data[[var_name]], na.rm = TRUE), .groups = "drop")
    return(as.numeric(res$val))
  } else if (subset_type == "Annual Minima") {
    res <- df %>%
      dplyr::group_by(Year) %>%
      dplyr::summarise(val = min(.data[[var_name]], na.rm = TRUE), .groups = "drop")
    return(as.numeric(res$val))
  }
  return(as.numeric(df[[var_name]]))
}

get_var_label <- function(var_name) {
  switch(var_name,
         "Surface_Skin_Temperature_C" = "Surface Skin Temperature (°C)",
         "Solar_Radiation_W_m2"       = "Solar Radiation (W/m²)",
         "Wind_Speed_m_s"             = "Wind Speed (m/s)",
         var_name
  )
}

get_climatological_justification <- function(var_name) {
  switch(var_name,
         "Surface_Skin_Temperature_C" = list(
           candidate = "Normal Distribution (Baseline) vs. Skewed Gamma Alternatives",
           text = paste(
             "In statistical climatology, daily temperature anomalies are traditionally benchmarked with the symmetric Normal",
             "distribution via the Central Limit Theorem acting on continuous atmospheric heat exchange (Wilks, 2011).",
             "In Surabaya's tropical monsoon regime (Köppen Aw), however, late dry-season heatwaves (Aug–Nov) introduce",
             "positive skewness (+0.76), motivating direct comparison against the right-skewed Gamma family and block",
             "Annual Maxima subsets to remove strong daily thermal persistence (Coles, 2001)."
           )
         ),
         "Solar_Radiation_W_m2" = list(
           candidate = "Gamma Distribution",
           text = paste(
             "Downward surface shortwave solar radiation is a strictly positive energy flux bounded below by zero.",
             "Cloud-radiative attenuation during Surabaya's Northwest Wet Monsoon (Nov–Apr) versus clear-sky dry months",
             "(May–Oct) produces skewed, strictly positive distributions well-modeled by the 2-parameter Gamma family,",
             "consistent with climatological flux modeling literature (Thom, 1958; Wilks, 2011)."
           )
         ),
         "Wind_Speed_m_s" = list(
           candidate = "Weibull & Gamma Distributions",
           text = paste(
             "In atmospheric physics and wind-energy climatology, the 2-parameter Weibull distribution is the established",
             "benchmark for near-surface wind speeds due to its flexible shape (k) and scale (λ) representation of",
             "monsoon-driven boundary-layer flow (Justus et al., 1978; Carta et al., 2009). Comparing Weibull against",
             "Gamma via AIC evaluates whether Surabaya's Java Sea monsoon tail decays faster or slower than classical theory."
           )
         )
  )
}


#mle 

# --- 1. Negative Log-Likelihood (NLL) using Vectorized log = TRUE ---
nll_fn <- function(par, data, dist) {
  if (dist == "Normal") {
    mu <- par[1]; sigma <- par[2]
    if (!is.finite(mu) || !is.finite(sigma) || sigma <= 0) return(1e12)
    return(-sum(dnorm(data, mean = mu, sd = sigma, log = TRUE)))
  } else if (dist == "Gamma") {
    shape <- par[1]; rate <- par[2]
    if (!is.finite(shape) || !is.finite(rate) || shape <= 0 || rate <= 0) return(1e12)
    return(-sum(dgamma(data, shape = shape, rate = rate, log = TRUE)))
  } else if (dist == "Weibull") {
    shape <- par[1]; scale <- par[2]
    if (!is.finite(shape) || !is.finite(scale) || shape <= 0 || scale <= 0) return(1e12)
    return(-sum(dweibull(data, shape = shape, scale = scale, log = TRUE)))
  }
}

loglik_fn <- function(par, data, dist) {
  -nll_fn(par, data, dist)
}

# --- 2. Analytical Score Functions U(theta) = d l(theta) / d theta ---
score_fn <- function(par, data, dist) {
  n <- length(data)
  if (dist == "Normal") {
    mu <- par[1]; sigma <- par[2]
    u1 <- sum(data - mu) / (sigma^2)
    u2 <- -n / sigma + sum((data - mu)^2) / (sigma^3)
    return(c(u1, u2))
  } else if (dist == "Gamma") {
    alpha <- par[1]; beta <- par[2]
    u1 <- n * log(beta) - n * digamma(alpha) + sum(log(data))
    u2 <- (n * alpha) / beta - sum(data)
    return(c(u1, u2))
  } else if (dist == "Weibull") {
    k <- par[1]; lambda <- par[2]
    z <- data / lambda
    u1 <- (n / k) - n * log(lambda) + sum(log(data)) - sum((z^k) * log(z))
    u2 <- -(n * k) / lambda + (k / lambda) * sum(z^k)
    return(c(u1, u2))
  }
}

# --- 3. Profile Log-Likelihood Evaluator l_p(theta) = max_nuisance l(theta) ---
eval_profile_ll <- function(val, data, dist, param_idx, other_est) {
  x_bar <- mean(data)
  
  if (dist == "Normal") {
    if (param_idx == 1) {
      sig_hat <- sqrt(mean((data - val)^2))
      return(loglik_fn(c(val, sig_hat), data, "Normal"))
    } else {
      return(loglik_fn(c(x_bar, val), data, "Normal"))
    }
  } else if (dist == "Gamma") {
    if (param_idx == 1) {
      beta_hat <- val / x_bar
      return(loglik_fn(c(val, beta_hat), data, "Gamma"))
    } else {
      center <- val * x_bar
      opt <- optimize(
        function(a) loglik_fn(c(a, val), data, "Gamma"),
        interval = c(max(1e-5, center * 0.4), center * 1.6),
        maximum = TRUE
      )
      return(opt$objective)
    }
  } else if (dist == "Weibull") {
    if (param_idx == 1) {
      lam_hat <- (mean(data^val))^(1 / val)
      return(loglik_fn(c(val, lam_hat), data, "Weibull"))
    } else {
      opt <- optimize(
        function(k) loglik_fn(c(k, val), data, "Weibull"),
        interval = c(max(1e-4, other_est * 0.2), other_est * 3.0),
        maximum = TRUE
      )
      return(opt$objective)
    }
  }
}

# --- 4. Profile Likelihood 95% CI (Wilks' Theorem: l_p >= l_max - 0.5*chisq) ---
compute_profile_ci <- function(data, dist, mle_par, max_ll, se, param_idx, conf_level = 0.95) {
  cutoff <- max_ll - 0.5 * qchisq(conf_level, df = 1)
  est <- mle_par[param_idx]
  other_est <- mle_par[3 - param_idx]
  
  prof_diff <- function(val) {
    eval_profile_ll(val, data, dist, param_idx, other_est) - cutoff
  }
  
  find_bound <- function(direction) {
    step <- se[param_idx]
    is_pos <- !(dist == "Normal" && param_idx == 1)
    for (mult in c(2.5, 4, 7, 12, 20)) {
      bound <- est + direction * mult * step
      if (is_pos && bound <= 0) bound <- max(1e-5, est * (0.5 / mult))
      f_val <- tryCatch(prof_diff(bound), error = function(e) NA)
      if (!is.na(f_val) && is.finite(f_val) && f_val < 0) {
        interval <- if (direction < 0) c(bound, est) else c(est, bound)
        res <- tryCatch(uniroot(prof_diff, interval = interval, tol = 1e-6)$root, error = function(e) NA)
        return(res)
      }
    }
    return(NA)
  }
  
  c(lower = find_bound(-1), upper = find_bound(1))
}

# --- 5. Profile Log-Likelihood Curve Grid ---
compute_profile_curve <- function(data, fit, param_idx = 1, n_pts = 50) {
  est <- fit$estimates[param_idx]
  se_val <- fit$se[param_idx]
  other_est <- fit$estimates[3 - param_idx]
  
  is_pos <- !(fit$dist == "Normal" && param_idx == 1)
  low <- est - 3.2 * se_val
  if (is_pos) low <- max(est * 0.2, low)
  high <- est + 3.2 * se_val
  
  grid <- seq(low, high, length.out = n_pts)
  ll_vals <- sapply(grid, function(v) eval_profile_ll(v, data, fit$dist, param_idx, other_est))
  
  data.frame(
    Param_Val  = grid,
    Profile_LL = ll_vals,
    Rel_LL     = ll_vals - fit$loglik
  )
}

# --- 6. Master MLE Fitting Function ---
fit_mle_model <- function(data, dist) {
  x <- as.numeric(na.omit(data))
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 5) stop("Insufficient valid observations for MLE.")
  if (dist != "Normal" && any(x <= 0)) stop(paste(dist, "distribution requires strictly positive values."))
  
  m <- mean(x); v <- var(x); s <- sd(x)
  if (dist == "Normal") {
    init <- c(m, s)
    lower <- c(-Inf, 1e-6)
    p_names <- c("Mean (μ)", "Standard Deviation (σ)")
  } else if (dist == "Gamma") {
    init <- c((m^2) / v, m / v)
    lower <- c(1e-6, 1e-6)
    p_names <- c("Shape (α)", "Rate (β)")
  } else if (dist == "Weibull") {
    k_init <- max(0.5, (s / m)^(-1.086))
    lambda_init <- m / gamma(1 + 1 / k_init)
    init <- c(k_init, lambda_init)
    lower <- c(1e-6, 1e-6)
    p_names <- c("Shape (k)", "Scale (λ)")
  }
  
  # Tightened tolerance (factr = 1e1, pgtol = 1e-10) so Score roots converge cleanly to ~0
  opt <- tryCatch(
    optim(
      par = init,
      fn = nll_fn,
      data = x,
      dist = dist,
      method = "L-BFGS-B",
      lower = lower,
      hessian = TRUE,
      control = list(parscale = pmax(abs(init), 1e-2), factr = 1e1, pgtol = 1e-10, maxit = 500)
    ),
    error = function(e) {
      optim(
        par = init,
        fn = nll_fn,
        data = x,
        dist = dist,
        method = "BFGS",
        hessian = TRUE,
        control = list(parscale = pmax(abs(init), 1e-2), reltol = 1e-12, maxit = 500)
      )
    }
  )
  
  mle_est <- opt$par
  max_ll  <- -opt$value
  scores  <- score_fn(mle_est, x, dist)
  
  fisher_mat <- opt$hessian
  rownames(fisher_mat) <- colnames(fisher_mat) <- p_names
  
  cov_mat <- tryCatch(
    solve(fisher_mat),
    error = function(e) stop("Observed Fisher Information matrix is singular and cannot be inverted.")
  )
  rownames(cov_mat) <- colnames(cov_mat) <- p_names
  se <- sqrt(pmax(diag(cov_mat), 1e-16))
  
  z_crit <- qnorm(0.975)
  wald_lower <- mle_est - z_crit * se
  wald_upper <- mle_est + z_crit * se
  
  prof_1 <- compute_profile_ci(x, dist, mle_est, max_ll, se, 1)
  prof_2 <- compute_profile_ci(x, dist, mle_est, max_ll, se, 2)
  prof_lo <- c(prof_1["lower"], prof_2["lower"])
  prof_hi <- c(prof_1["upper"], prof_2["upper"])
  
  aic_val <- 4 - 2 * max_ll
  bic_val <- 2 * log(n) - 2 * max_ll
  
  ks_res <- switch(dist,
                   "Normal"  = suppressWarnings(ks.test(x, "pnorm", mean = mle_est[1], sd = mle_est[2])),
                   "Gamma"   = suppressWarnings(ks.test(x, "pgamma", shape = mle_est[1], rate = mle_est[2])),
                   "Weibull" = suppressWarnings(ks.test(x, "pweibull", shape = mle_est[1], scale = mle_est[2]))
  )
  
  summary_df <- data.frame(
    Parameter     = p_names,
    MLE_Estimate  = mle_est,
    Std_Error     = se,
    Score_Root    = as.numeric(scores),
    Wald_Lower    = wald_lower,
    Wald_Upper    = wald_upper,
    Profile_Lower = prof_lo,
    Profile_Upper = prof_hi,
    row.names = NULL
  )
  
  display_df <- data.frame(
    `Parameter`                 = p_names,
    `MLE Estimate`              = sprintf("%.5f", mle_est),
    `Standard Error`            = sprintf("%.5f", se),
    `Score Root U(θ̂)`          = formatC(as.numeric(scores), format = "e", digits = 2),
    `Wald 95% CI (Symmetric)`   = sprintf("[%.4f, %.4f]", wald_lower, wald_upper),
    `Profile Likelihood 95% CI` = ifelse(is.na(prof_lo) | is.na(prof_hi), "N/A",
                                         sprintf("[%.4f, %.4f]", prof_lo, prof_hi)),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  list(
    dist = dist,
    n = n,
    convergence = opt$convergence,
    estimates = mle_est,
    param_names = p_names,
    loglik = max_ll,
    scores = scores,
    fisher_info = fisher_mat,
    cov_matrix = cov_mat,
    se = se,
    aic = aic_val,
    bic = bic_val,
    ks_stat = as.numeric(ks_res$statistic),
    summary_table = summary_df,
    display_table = display_df
  )
}

# --- 7. Compare Candidate Distributions (Normal vs. Gamma vs. Weibull) ---
compare_all_models <- function(data) {
  dists <- c("Normal", "Gamma", "Weibull")
  res_list <- lapply(dists, function(d) {
    f <- fit_mle_model(data, d)
    data.frame(
      Distribution     = d,
      `Parameter 1`    = sprintf("%s = %.4f", f$param_names[1], f$estimates[1]),
      `Parameter 2`    = sprintf("%s = %.4f", f$param_names[2], f$estimates[2]),
      `Log-Likelihood` = round(f$loglik, 2),
      `AIC`            = round(f$aic, 2),
      `BIC`            = round(f$bic, 2),
      `K-S Distance`   = round(f$ks_stat, 4),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  })
  comp_df <- do.call(rbind, res_list)
  comp_df <- comp_df[order(comp_df$AIC), ]
  comp_df$`Delta AIC` <- round(comp_df$AIC - min(comp_df$AIC), 2)
  comp_df$`Ranking` <- ifelse(comp_df$`Delta AIC` == 0, "Best Fit (Lowest AIC)", "Alternative")
  rownames(comp_df) <- NULL
  comp_df
}