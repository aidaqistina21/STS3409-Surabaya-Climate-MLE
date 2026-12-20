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


# plot 

library(plotly)
library(dplyr)

PAL_NAVY  <- "#0F2942"
PAL_TEAL  <- "#1F9D8B"
PAL_AMBER <- "#E9A825"
PAL_CORAL <- "#E05A47"
PAL_SLATE <- "#52657A"
BASE_FONT <- list(family = "Inter, -apple-system, BlinkMacSystemFont, sans-serif", size = 13, color = "#1E293B")

# --- 1. Interactive 60-Year Time-Series with LOESS Trend & Zoom Controls ---
plot_timeseries_interactive <- function(climate_df, var_name, var_label) {
  df_m <- climate_df %>%
    dplyr::group_by(YearMonth) %>%
    dplyr::summarise(Val = mean(.data[[var_name]], na.rm = TRUE), .groups = "drop") %>%
    dplyr::arrange(YearMonth)
  
  t_num <- as.numeric(df_m$YearMonth)
  loess_fit <- stats::loess(Val ~ t_num, data = df_m, span = 0.22)
  df_m$Trend <- as.numeric(stats::predict(loess_fit))
  
  plot_ly(df_m, x = ~YearMonth) %>%
    add_lines(
      y = ~Val, name = "Monthly Average",
      line = list(color = "rgba(15, 41, 66, 0.50)", width = 1.4),
      hovertemplate = paste("<b>%{x|%b %Y}</b><br>", var_label, ": %{y:.2f}<extra></extra>")
    ) %>%
    add_lines(
      y = ~Trend, name = "LOESS Trend",
      line = list(color = PAL_CORAL, width = 3.0),
      hovertemplate = "<b>%{x|%b %Y}</b><br>Trend: %{y:.2f}<extra></extra>"
    ) %>%
    plotly::layout(
      font = BASE_FONT,
      xaxis = list(
        title = "",
        rangeselector = list(
          bgcolor = "#F1F5F9",
          activecolor = "#BAE6FD",
          bordercolor = "#CBD5E1",
          borderwidth = 1,
          font = list(size = 12, color = "#0F2942"),
          buttons = list(
            list(count = 5,  label = "5Y",  step = "year", stepmode = "backward"),
            list(count = 10, label = "10Y", step = "year", stepmode = "backward"),
            list(count = 30, label = "30Y", step = "year", stepmode = "backward"),
            list(step = "all", label = "All (60Y)")
          )
        ),
        rangeslider = list(visible = TRUE, thickness = 0.08, bgcolor = "#F8FAFC")
      ),
      yaxis = list(title = var_label, gridcolor = "#E2E8F0"),
      legend = list(orientation = "h", x = 0.5, xanchor = "center", y = 1.15),
      margin = list(t = 55, b = 25, l = 70, r = 25),
      plot_bgcolor = "#FFFFFF", paper_bgcolor = "#FFFFFF"
    )
}

# --- 2. Interactive Empirical Histogram ---
plot_hist_interactive <- function(x, var_label) {
  m_val <- mean(x); med_val <- median(x)
  
  plot_ly(x = x, type = "histogram", nbinsx = 36,
          marker = list(color = PAL_TEAL, opacity = 0.80, line = list(color = "#FFFFFF", width = 0.8)),
          name = "Observations") %>%
    plotly::layout(
      font = BASE_FONT,
      xaxis = list(title = var_label, gridcolor = "#E2E8F0"),
      yaxis = list(title = "Frequency", gridcolor = "#E2E8F0"),
      shapes = list(
        list(type = "line", x0 = m_val, x1 = m_val, y0 = 0, y1 = 1, yref = "paper",
             line = list(color = PAL_CORAL, width = 2.5, dash = "dash")),
        list(type = "line", x0 = med_val, x1 = med_val, y0 = 0, y1 = 1, yref = "paper",
             line = list(color = PAL_NAVY, width = 2.5, dash = "dot"))
      ),
      annotations = list(
        list(x = m_val, y = 0.98, yref = "paper", text = sprintf("  Mean: %.2f", m_val),
             showarrow = FALSE, xanchor = "left", font = list(color = PAL_CORAL, size = 12)),
        list(x = med_val, y = 0.87, yref = "paper", text = sprintf("Median: %.2f  ", med_val),
             showarrow = FALSE, xanchor = "right", font = list(color = PAL_NAVY, size = 12))
      ),
      margin = list(t = 25, b = 55, l = 65, r = 25),
      plot_bgcolor = "#FFFFFF", paper_bgcolor = "#FFFFFF",
      showlegend = FALSE
    )
}

# --- 3. Interactive Seasonal Monsoon Boxplots ---
plot_seasonal_interactive <- function(climate_df, var_name, var_label) {
  plot_ly(
    data = climate_df,
    x = ~Month, y = ~.data[[var_name]], color = ~Season,
    colors = c("Wet Monsoon (Nov-Apr)" = PAL_TEAL, "Dry Monsoon (May-Oct)" = PAL_AMBER),
    type = "box", boxpoints = FALSE
  ) %>%
    plotly::layout(
      font = BASE_FONT,
      xaxis = list(title = "Calendar Month"),
      yaxis = list(title = var_label, gridcolor = "#E2E8F0"),
      legend = list(orientation = "h", x = 0.5, xanchor = "center", y = -0.20),
      margin = list(t = 20, b = 75, l = 65, r = 20),
      plot_bgcolor = "#FFFFFF", paper_bgcolor = "#FFFFFF"
    )
}

# --- 4. Interactive Autocorrelation Function (ACF) ---
plot_acf_interactive <- function(x, subset_label) {
  max_l <- min(35, length(x) - 2)
  ac_obj <- stats::acf(x, lag.max = max_l, plot = FALSE)
  df_ac <- data.frame(Lag = as.numeric(ac_obj$lag)[-1], ACF = as.numeric(ac_obj$acf)[-1])
  ci_bound <- 1.96 / sqrt(length(x))
  df_ac$Color <- ifelse(abs(df_ac$ACF) > ci_bound, PAL_CORAL, PAL_TEAL)
  
  plot_ly(df_ac, x = ~Lag, y = ~ACF, type = "bar",
          marker = list(color = ~Color),
          hovertemplate = "<b>Lag %{x}</b><br>Autocorrelation: %{y:.4f}<extra></extra>") %>%
    plotly::layout(
      font = BASE_FONT,
      xaxis = list(title = paste("Lag (", subset_label, ")"), gridcolor = "#E2E8F0"),
      yaxis = list(title = "Autocorrelation (ACF)",
                   range = c(min(-0.25, min(df_ac$ACF) - 0.1), 1.08), gridcolor = "#E2E8F0"),
      shapes = list(
        list(type = "line", x0 = 0, x1 = max_l + 1, y0 = ci_bound, y1 = ci_bound,
             line = list(color = PAL_NAVY, dash = "dash", width = 1.6)),
        list(type = "line", x0 = 0, x1 = max_l + 1, y0 = -ci_bound, y1 = -ci_bound,
             line = list(color = PAL_NAVY, dash = "dash", width = 1.6))
      ),
      annotations = list(
        list(x = 0.98, y = 0.97, xref = "paper", yref = "paper", xanchor = "right",
             text = "Dashed bounds = 95% white-noise threshold",
             showarrow = FALSE, font = list(size = 11.5, color = PAL_SLATE))
      ),
      margin = list(t = 25, b = 55, l = 65, r = 20),
      plot_bgcolor = "#FFFFFF", paper_bgcolor = "#FFFFFF",
      showlegend = FALSE
    )
}

# --- 5. Fast Cached Log-Likelihood Surface Grid (Computed Once for Both 2D & 3D) ---
build_likelihood_surface <- function(x, fit, grid_size = 40) {
  p1_est <- fit$estimates[1]; se1 <- fit$se[1]
  p2_est <- fit$estimates[2]; se2 <- fit$se[2]
  
  low1 <- if (fit$dist == "Normal") p1_est - 3.5 * se1 else max(p1_est * 0.25, p1_est - 3.5 * se1)
  low2 <- max(p2_est * 0.25, p2_est - 3.5 * se2)
  
  p1_seq <- seq(low1, p1_est + 3.5 * se1, length.out = grid_size)
  p2_seq <- seq(low2, p2_est + 3.5 * se2, length.out = grid_size)
  
  n <- length(x)
  if (fit$dist == "Normal") {
    s1 <- sum(x); s2 <- sum(x^2)
    z_mat <- outer(p1_seq, p2_seq, function(mu, sig) {
      -n * log(sig * sqrt(2 * pi)) - (s2 - 2 * mu * s1 + n * mu^2) / (2 * sig^2)
    })
  } else if (fit$dist == "Gamma") {
    sx <- sum(x); slogx <- sum(log(x))
    z_mat <- outer(p1_seq, p2_seq, function(a, b) {
      n * a * log(b) - n * lgamma(a) + (a - 1) * slogx - b * sx
    })
  } else {
    slogx <- sum(log(x))
    sum_xk <- sapply(p1_seq, function(k) sum(x^k))
    z_mat <- outer(seq_along(p1_seq), seq_along(p2_seq), function(i, j) {
      k <- p1_seq[i]; lam <- p2_seq[j]
      n * log(k) - n * k * log(lam) + (k - 1) * slogx - sum_xk[i] / (lam^k)
    })
  }
  
  list(p1 = p1_seq, p2 = p2_seq, z = z_mat)
}

plot_likelihood_2d <- function(surf, fit) {
  plot_ly(
    x = surf$p1, y = surf$p2, z = t(surf$z),
    type = "contour", colorscale = "YlGnBu", reversescale = TRUE,
    contours = list(showlabels = TRUE, labelfont = list(size = 11, color = "white"))
  ) %>%
    add_markers(
      x = fit$estimates[1], y = fit$estimates[2],
      marker = list(color = PAL_CORAL, size = 14, symbol = "cross", line = list(color = "white", width = 1.8)),
      name = "MLE Peak",
      hovertemplate = paste0("<b>MLE Peak</b><br>", fit$param_names[1], ": %{x:.4f}<br>",
                             fit$param_names[2], ": %{y:.4f}<extra></extra>")
    ) %>%
    plotly::layout(
      font = BASE_FONT,
      xaxis = list(title = fit$param_names[1]),
      yaxis = list(title = fit$param_names[2]),
      margin = list(t = 25, b = 60, l = 75, r = 25)
    )
}

plot_likelihood_3d <- function(surf, fit) {
  plot_ly(
    x = surf$p1, y = surf$p2, z = t(surf$z),
    type = "surface", colorscale = "YlGnBu", reversescale = TRUE,
    showscale = FALSE
  ) %>%
    add_markers(
      x = fit$estimates[1], y = fit$estimates[2], z = fit$loglik,
      marker = list(color = PAL_CORAL, size = 7),
      name = "MLE Maximum"
    ) %>%
    plotly::layout(
      font = BASE_FONT,
      scene = list(
        xaxis = list(title = fit$param_names[1]),
        yaxis = list(title = fit$param_names[2]),
        zaxis = list(title = "Log-Likelihood l(θ)")
      ),
      margin = list(t = 15, b = 15, l = 15, r = 15)
    )
}

# --- 6. Profile Log-Likelihood Curve (Wilks' Theorem Cutoff = -1.92) ---
plot_profile_curve_interactive <- function(x, fit, param_idx = 1) {
  df_c <- compute_profile_curve(x, fit, param_idx = param_idx)
  cutoff_rel <- -0.5 * qchisq(0.95, df = 1)
  
  row_s <- fit$summary_table[param_idx, ]
  est   <- row_s$MLE_Estimate
  w_lo  <- row_s$Wald_Lower;    w_hi <- row_s$Wald_Upper
  p_lo  <- row_s$Profile_Lower; p_hi <- row_s$Profile_Upper
  y_min <- min(df_c$Rel_LL, cutoff_rel - 1.5, na.rm = TRUE)
  
  p <- plot_ly(df_c, x = ~Param_Val, y = ~Rel_LL, type = "scatter", mode = "lines",
               line = list(color = PAL_NAVY, width = 3.2), name = "Profile Log-Likelihood",
               hovertemplate = paste0(fit$param_names[param_idx], ": %{x:.4f}<br>lₚ(θ) - l(θ̂): %{y:.3f}<extra></extra>")) %>%
    add_segments(x = min(df_c$Param_Val), xend = max(df_c$Param_Val), y = cutoff_rel, yend = cutoff_rel,
                 line = list(color = PAL_CORAL, dash = "dash", width = 2), name = "95% Wilks Cutoff (-1.92)") %>%
    add_segments(x = w_lo, xend = w_lo, y = y_min, yend = 0,
                 line = list(color = PAL_TEAL, dash = "dashdot", width = 1.8), name = "Wald 95% CI") %>%
    add_segments(x = w_hi, xend = w_hi, y = y_min, yend = 0,
                 line = list(color = PAL_TEAL, dash = "dashdot", width = 1.8), showlegend = FALSE) %>%
    add_markers(x = est, y = 0, marker = list(color = PAL_AMBER, size = 11, line = list(color = PAL_NAVY, width = 1.5)),
                name = "MLE Estimate")
  
  if (!is.na(p_lo) && !is.na(p_hi)) {
    p <- p %>%
      add_segments(x = p_lo, xend = p_lo, y = y_min, yend = cutoff_rel,
                   line = list(color = PAL_CORAL, dash = "dot", width = 2.2), name = "Profile 95% CI") %>%
      add_segments(x = p_hi, xend = p_hi, y = y_min, yend = cutoff_rel,
                   line = list(color = PAL_CORAL, dash = "dot", width = 2.2), showlegend = FALSE)
  }
  
  p %>%
    plotly::layout(
      font = BASE_FONT,
      xaxis = list(title = fit$param_names[param_idx], gridcolor = "#E2E8F0"),
      yaxis = list(title = "Relative Profile Log-Likelihood lₚ(θ) - l(θ̂)", gridcolor = "#E2E8F0"),
      legend = list(orientation = "h", x = 0.5, xanchor = "center", y = -0.25),
      margin = list(t = 20, b = 95, l = 70, r = 20),
      plot_bgcolor = "#FFFFFF", paper_bgcolor = "#FFFFFF"
    )
}

# --- 7. Goodness-of-Fit Diagnostics (Density, Q-Q, ECDF, Quantile Residuals) ---
plot_density_interactive <- function(x, fit, var_label) {
  x_grid <- seq(min(x), max(x), length.out = 300)
  y_dens <- switch(fit$dist,
                   "Normal"  = dnorm(x_grid, mean = fit$estimates[1], sd = fit$estimates[2]),
                   "Gamma"   = dgamma(x_grid, shape = fit$estimates[1], rate = fit$estimates[2]),
                   "Weibull" = dweibull(x_grid, shape = fit$estimates[1], scale = fit$estimates[2])
  )
  
  plot_ly() %>%
    add_histogram(x = x, histnorm = "probability density", nbinsx = 36,
                  marker = list(color = PAL_TEAL, opacity = 0.55, line = list(color = "#FFFFFF", width = 0.7)),
                  name = "Empirical Histogram") %>%
    add_lines(x = x_grid, y = y_dens, line = list(color = PAL_CORAL, width = 3.2),
              name = paste("Fitted", fit$dist, "Density")) %>%
    plotly::layout(
      font = BASE_FONT,
      xaxis = list(title = var_label, gridcolor = "#E2E8F0"),
      yaxis = list(title = "Probability Density", gridcolor = "#E2E8F0"),
      legend = list(orientation = "h", x = 0.5, xanchor = "center", y = -0.22),
      margin = list(t = 20, b = 80, l = 65, r = 20),
      plot_bgcolor = "#FFFFFF", paper_bgcolor = "#FFFFFF"
    )
}

plot_qq_interactive <- function(x, fit) {
  n_pts <- min(length(x), 1000)
  probs <- ppoints(n_pts)
  emp_q <- as.numeric(quantile(x, probs = probs))
  theo_q <- switch(fit$dist,
                   "Normal"  = qnorm(probs, mean = fit$estimates[1], sd = fit$estimates[2]),
                   "Gamma"   = qgamma(probs, shape = fit$estimates[1], rate = fit$estimates[2]),
                   "Weibull" = qweibull(probs, shape = fit$estimates[1], scale = fit$estimates[2])
  )
  
  rng <- range(c(theo_q, emp_q))
  plot_ly() %>%
    add_markers(x = theo_q, y = emp_q, marker = list(color = PAL_NAVY, opacity = 0.6, size = 5.5),
                name = "Sample Quantiles",
                hovertemplate = "Theoretical: %{x:.3f}<br>Empirical: %{y:.3f}<extra></extra>") %>%
    add_lines(x = rng, y = rng, line = list(color = PAL_CORAL, dash = "dash", width = 2.6),
              name = "y = x Reference Line") %>%
    plotly::layout(
      font = BASE_FONT,
      xaxis = list(title = paste("Theoretical", fit$dist, "Quantiles"), gridcolor = "#E2E8F0"),
      yaxis = list(title = "Empirical Quantiles", gridcolor = "#E2E8F0"),
      legend = list(orientation = "h", x = 0.5, xanchor = "center", y = -0.22),
      margin = list(t = 20, b = 80, l = 65, r = 20),
      plot_bgcolor = "#FFFFFF", paper_bgcolor = "#FFFFFF"
    )
}

plot_cdf_interactive <- function(x, fit, var_label) {
  n_pts <- min(length(x), 800)
  x_grid <- seq(min(x), max(x), length.out = n_pts)
  emp_cdf <- stats::ecdf(x)(x_grid)
  theo_cdf <- switch(fit$dist,
                     "Normal"  = pnorm(x_grid, mean = fit$estimates[1], sd = fit$estimates[2]),
                     "Gamma"   = pgamma(x_grid, shape = fit$estimates[1], rate = fit$estimates[2]),
                     "Weibull" = pweibull(x_grid, shape = fit$estimates[1], scale = fit$estimates[2])
  )
  
  plot_ly(x = x_grid) %>%
    add_lines(y = emp_cdf, line = list(color = PAL_NAVY, width = 2.8), name = "Empirical CDF (ECDF)") %>%
    add_lines(y = theo_cdf, line = list(color = PAL_CORAL, dash = "dash", width = 2.8),
              name = paste("Theoretical", fit$dist, "CDF")) %>%
    plotly::layout(
      font = BASE_FONT,
      xaxis = list(title = var_label, gridcolor = "#E2E8F0"),
      yaxis = list(title = "Cumulative Probability F(x)", gridcolor = "#E2E8F0"),
      legend = list(orientation = "h", x = 0.5, xanchor = "center", y = -0.22),
      margin = list(t = 20, b = 80, l = 65, r = 20),
      plot_bgcolor = "#FFFFFF", paper_bgcolor = "#FFFFFF"
    )
}

plot_residuals_interactive <- function(x, fit) {
  idx <- if (length(x) > 1200) round(seq(1, length(x), length.out = 1200)) else seq_along(x)
  x_sub <- x[idx]
  u <- switch(fit$dist,
              "Normal"  = pnorm(x_sub, mean = fit$estimates[1], sd = fit$estimates[2]),
              "Gamma"   = pgamma(x_sub, shape = fit$estimates[1], rate = fit$estimates[2]),
              "Weibull" = pweibull(x_sub, shape = fit$estimates[1], scale = fit$estimates[2])
  )
  u <- pmin(pmax(u, 1e-6), 1 - 1e-6)
  q_res <- qnorm(u)
  
  plot_ly(x = idx, y = q_res, type = "scatter", mode = "markers",
          marker = list(color = PAL_TEAL, opacity = 0.55, size = 5), name = "Quantile Residuals",
          hovertemplate = "Obs #%{x}<br>Residual: %{y:.3f}<extra></extra>") %>%
    plotly::layout(
      font = BASE_FONT,
      xaxis = list(title = "Observation Index", gridcolor = "#E2E8F0"),
      yaxis = list(title = "Normalized Quantile Residual ~ N(0, 1)", gridcolor = "#E2E8F0"),
      shapes = list(
        list(type = "line", x0 = min(idx), x1 = max(idx), y0 = 0, y1 = 0, line = list(color = PAL_NAVY, width = 1.8)),
        list(type = "line", x0 = min(idx), x1 = max(idx), y0 = 2, y1 = 2, line = list(color = PAL_CORAL, dash = "dash", width = 1.6)),
        list(type = "line", x0 = min(idx), x1 = max(idx), y0 = -2, y1 = -2, line = list(color = PAL_CORAL, dash = "dash", width = 1.6))
      ),
      annotations = list(
        list(x = 0.98, y = 0.97, xref = "paper", yref = "paper", xanchor = "right",
             text = "Dashed lines = ±2 SD bounds",
             showarrow = FALSE, font = list(size = 11.5, color = PAL_SLATE))
      ),
      margin = list(t = 20, b = 60, l = 65, r = 20),
      plot_bgcolor = "#FFFFFF", paper_bgcolor = "#FFFFFF",
      showlegend = FALSE
    )
}

#shinny r

library(shiny)
library(bslib)
library(dplyr)
library(lubridate)
library(plotly)
library(DT)
library(moments)

# Source modular scripts (same folder as app.R)
source("mle.R")
source("diagnostic.R")
source("data_clean.R")

# Load dataset once at startup
climate_df <- load_climate_data("Surabaya_GLDAS_Daily_1955_2014.csv")

# Tinted Executive KPI Card helper
kpi_card <- function(title, value_id, subtitle_id = NULL, icon_name = "chart-bar",
                     accent = "#2563EB", tint_start = "#EFF6FF", tint_end = "#DBEAFE",
                     emoji = NULL) {
  title_text <- if (!is.null(emoji)) paste(emoji, title) else title
  div(
    class = "kpi-card",
    style = paste0(
      "border-top: 5px solid ", accent, "; ",
      "background: linear-gradient(145deg, ", tint_start, " 0%, ", tint_end, " 100%);"
    ),
    div(
      class = "kpi-body",
      div(
        class = "kpi-text",
        div(class = "kpi-title", title_text),
        div(class = "kpi-value", style = paste0("color: ", accent, ";"), textOutput(value_id, inline = TRUE)),
        if (!is.null(subtitle_id)) div(class = "kpi-sub", uiOutput(subtitle_id, inline = TRUE))
      ),
      div(
        class = "kpi-icon",
        style = paste0("background-color: ", accent, "1A; color: ", accent, ";"),
        icon(icon_name)
      )
    )
  )
}

# Helper for vibrant card header with colored icon badge
styled_header <- function(text, icon_name, color = "#0F2942", emoji = NULL) {
  label_text <- if (!is.null(emoji)) paste(emoji, text) else text
  div(
    style = "display:flex; align-items:center; gap:10px;",
    span(
      style = paste0(
        "width:30px; height:30px; border-radius:8px; display:inline-flex; ",
        "align-items:center; justify-content:center; font-size:0.92rem; ",
        "background-color:", color, "1A; color:", color, ";"
      ),
      icon(icon_name)
    ),
    span(label_text)
  )
}

custom_css <- "
  body {
    background-color: #E7EDF4;
    font-family: 'Inter', -apple-system, BlinkMacSystemFont, sans-serif;
    color: #1E293B;
  }
  .navbar {
    background: linear-gradient(90deg, #091B2E 0%, #123A5C 55%, #165B6D 100%) !important;
    box-shadow: 0 4px 16px rgba(9, 27, 46, 0.25);
    padding-top: 0.75rem;
    padding-bottom: 0.75rem;
  }
  .navbar-brand { font-weight: 700; font-size: 1.2rem; letter-spacing: 0.2px; }
  .nav-link { font-weight: 600; font-size: 0.95rem; padding: 0.5rem 1rem !important; }
  .bslib-sidebar-layout > .sidebar {
    background: linear-gradient(180deg, #0B2239 0%, #123A5C 55%, #165B6D 100%) !important;
    color: #F8FAFC !important;
    border-right: none !important;
    box-shadow: 4px 0 18px rgba(9, 27, 46, 0.18);
  }
  .bslib-sidebar-layout > .sidebar .sidebar-title {
    color: #FFFFFF !important;
    font-weight: 700;
  }
  .bslib-sidebar-layout > .sidebar label,
  .bslib-sidebar-layout > .sidebar .control-label {
    color: #E2E8F0 !important;
    font-weight: 600;
  }
  .bslib-sidebar-layout > .sidebar .selectize-input,
  .bslib-sidebar-layout > .sidebar select {
    background-color: #FFFFFF !important;
    color: #0F2942 !important;
    border-radius: 10px !important;
    font-weight: 600;
  }
  .bslib-sidebar-layout > .sidebar hr {
    border-color: rgba(255, 255, 255, 0.22) !important;
  }
  .nav-link.active {
    background-color: rgba(255, 255, 255, 0.14) !important;
    border-radius: 8px;
  }
  /* Fix DT white space gap inside bslib cards */
  .datatables.html-widget {
    height: auto !important;
    min-height: 0 !important;
  }
  .kpi-grid {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(230px, 1fr));
    gap: 18px;
    margin-bottom: 22px;
  }
  .kpi-card {
    border-radius: 14px;
    padding: 20px 22px;
    box-shadow: 0 4px 14px rgba(15, 41, 66, 0.08);
    min-height: 120px;
    display: flex;
    flex-direction: column;
    justify-content: center;
  }
  .kpi-body { display: flex; justify-content: space-between; align-items: center; gap: 14px; }
  .kpi-title {
    font-size: 0.8rem; font-weight: 700; text-transform: uppercase;
    letter-spacing: 0.65px; color: #52657A; margin-bottom: 6px;
  }
  .kpi-value { font-size: 1.9rem; font-weight: 800; line-height: 1.15; }
  .kpi-sub { margin-top: 6px; font-size: 0.81rem; color: #475569; font-weight: 500; }
  .kpi-icon {
    width: 52px; height: 52px; border-radius: 14px;
    display: flex; align-items: center; justify-content: center;
    font-size: 1.45rem; flex-shrink: 0;
  }
  .card {
    border: 1px solid #DCE4EE;
    border-radius: 14px;
    box-shadow: 0 4px 16px rgba(15, 41, 66, 0.06);
    margin-bottom: 22px;
    background: #FFFFFF;
  }
  .card-header {
    background: linear-gradient(90deg, #F8FAFC 0%, #FFFFFF 100%);
    border-bottom: 1px solid #E2E8F0;
    font-weight: 700; color: #0F2942; font-size: 1.02rem;
    padding: 0.9rem 1.3rem;
    border-radius: 14px 14px 0 0 !important;
  }
  .card-body { padding: 1.15rem 1.3rem; }
  .card-footer {
    background-color: #F8FAFC;
    border-top: 1px solid #E2E8F0;
    font-size: 0.86rem;
    color: #475569;
    padding: 0.7rem 1.3rem;
    border-radius: 0 0 14px 14px !important;
  }
  .callout-box {
    background: linear-gradient(90deg, #E6F4F1 0%, #F2F8FC 60%, #FFFFFF 100%);
    border-left: 5px solid #1F9D8B;
    border-top: 1px solid #CDE7E2;
    border-right: 1px solid #DCE4EE;
    border-bottom: 1px solid #DCE4EE;
    padding: 16px 20px; border-radius: 12px;
    font-size: 0.94rem; line-height: 1.58; color: #1E293B;
    margin-bottom: 20px; box-shadow: 0 3px 10px rgba(15, 41, 66, 0.05);
  }
  .sidebar-badge {
    background: rgba(255, 255, 255, 0.14);
    backdrop-filter: blur(6px);
    color: #F8FAFC;
    padding: 14px 16px; border-radius: 12px;
    font-size: 0.85rem; line-height: 1.65;
    border-left: 4px solid #38BDF8;
    border: 1px solid rgba(255, 255, 255, 0.22);
  }
  .status-pill-warn {
    display: inline-block; background: #FEE2E2; color: #991B1B;
    font-weight: 700; font-size: 0.75rem; padding: 3px 9px; border-radius: 999px;
  }
  .status-pill-ok {
    display: inline-block; background: #DCFCE7; color: #166534;
    font-weight: 700; font-size: 0.75rem; padding: 3px 9px; border-radius: 999px;
  }
  table.dataTable thead th {
    background-color: #0F2942 !important;
    color: #FFFFFF !important;
    font-weight: 600 !important;
    border-bottom: none !important;
  }
  table.table th {
    background-color: #0F2942;
    color: #FFFFFF;
    font-weight: 600;
  }
"

# ==============================================================================
# UI
# ==============================================================================
ui <- page_navbar(
  title = tags$span(icon("globe-asia"), " ASEAN Climate MLE Dashboard (Surabaya)"),
  fillable = FALSE,
  theme = bs_theme(
    version = 5,
    bootswatch = "flatly",
    primary = "#0F2942",
    secondary = "#1F9D8B",
    base_font = "Arial"
  ),
  header = tags$head(tags$style(HTML(custom_css))),
  
  sidebar = sidebar(
    width = 300,
    title = tags$span(style = "color:#FFFFFF; font-weight:700; font-size:1.05rem;", "🎛️ Analysis Controls"),
    selectInput(
      "variable", "1. Climate Indicator:",
      choices = c(
        "🌡️ Surface Skin Temperature (°C)" = "Surface_Skin_Temperature_C",
        "☀️ Solar Radiation (W/m²)"        = "Solar_Radiation_W_m2",
        "💨 Wind Speed (m/s)"              = "Wind_Speed_m_s"
      ),
      selected = "Wind_Speed_m_s"
    ),
    selectInput(
      "subset_type", "2. Temporal Subset (Seasonality & i.i.d.):",
      choices = c(
        "All Daily",
        "Wet Monsoon (Nov-Apr)",
        "Dry Monsoon (May-Oct)",
        "Annual Maxima",
        "Annual Minima"
      ),
      selected = "All Daily"
    ),
    selectInput(
      "distribution", "3. Parametric Distribution (MLE):",
      choices = c("Normal", "Gamma", "Weibull"),
      selected = "Weibull"
    ),
    hr(),
    div(
      class = "sidebar-badge",
      tags$strong("📦 Dataset Summary"), tags$br(),
      "🇮🇩 Country: Indonesia (Surabaya)", tags$br(),
      "🛰️ Source: NASA Earthdata (GLDAS)", tags$br(),
      "📅 Period: 1955–2014 (60 Years)", tags$br(),
      "✅ Daily Records: 21,914 (0 NAs)"
    )
  ),
  
  # --- TAB 1: DATA EXPLORER ---
  nav_panel(
    title = "1. Data Explorer", icon = icon("chart-line"),
    div(
      class = "kpi-grid",
      kpi_card("Sample Size (n)", "vb_n", "vb_n_sub", "database", "#2563EB", "#EFF6FF", "#DBEAFE", "🔢"),
      kpi_card("Sample Mean", "vb_mean", "vb_mean_sub", "calculator", "#059669", "#ECFDF5", "#D1FAE5", "📏"),
      kpi_card("Standard Deviation", "vb_sd", "vb_sd_sub", "arrows-alt-h", "#D97706", "#FFFBEB", "#FEF3C7", "📉"),
      kpi_card("Lag-1 Autocorrelation", "vb_acf1", "vb_acf_badge", "wave-square", "#DC2626", "#FEF2F2", "#FEE2E2", "🌊")
    ),
    card(
      full_screen = TRUE,
      card_header(styled_header("60-Year Time-Series Trend & LOESS Smooth (1955–2014)", "chart-area", "#1D6F8A")),
      plotlyOutput("plot_ts", height = "430px")
    ),
    layout_columns(
      col_widths = c(6, 6),
      card(
        full_screen = TRUE,
        card_header(styled_header("Empirical Histogram", "chart-bar", "#1F9D8B")),
        plotlyOutput("plot_hist", height = "410px")
      ),
      card(
        full_screen = TRUE,
        card_header(styled_header("Seasonal Monsoon Trends (Monthly Boxplots)", "cloud-sun-rain", "#D9822B")),
        plotlyOutput("plot_seasonal", height = "410px")
      )
    ),
    layout_columns(
      col_widths = c(7, 5),
      card(
        full_screen = TRUE,
        card_header(styled_header("Temporal Dependence Check (Autocorrelation Function)", "project-diagram", "#D9534F")),
        plotlyOutput("plot_acf", height = "400px")
      ),
      card(
        card_header(styled_header("Descriptive Statistics", "table", "#0F2942")),
        DTOutput("tbl_desc", fill = FALSE)
      )
    )
  ),
  
  # --- TAB 2: MLE ENGINE ---
  nav_panel(
    title = "2. MLE Engine", icon = icon("cogs"),
    uiOutput("ui_justification"),
    div(
      class = "kpi-grid",
      kpi_card("Maximized Log-Likelihood l(θ̂)", "vb_ll", NULL, "mountain", "#4F46E5", "#EEF2FF", "#E0E7FF", "⛰️"),
      kpi_card("optim() Convergence", "vb_conv", "vb_conv_sub", "check-circle", "#059669", "#ECFDF5", "#D1FAE5", "🎯"),
      kpi_card("AIC", "vb_aic", NULL, "trophy", "#0284C7", "#F0F9FF", "#E0F2FE", "🏆"),
      kpi_card("BIC", "vb_bic", NULL, "balance-scale", "#D97706", "#FFFBEB", "#FEF3C7", "⚖️")
    ),
    card(
      card_header(styled_header("MLE Parameter Estimates, Score Function Roots & 95% Confidence Intervals", "bullseye", "#1F9D8B")),
      DTOutput("tbl_mle", fill = FALSE),
      card_footer("Score roots U(θ̂) near zero verify convergence to the maximum. Profile Likelihood 95% CIs capture asymmetry via Wilks' Theorem.")
    ),
    card(
      card_header(styled_header("Candidate Distribution Comparison (Normal vs. Gamma vs. Weibull)", "medal", "#1D6F8A")),
      DTOutput("tbl_compare", fill = FALSE)
    )
  ),
  
  # --- TAB 3: LIKELIHOOD SURFACES ---
  nav_panel(
    title = "3. Likelihood Surfaces", icon = icon("cubes"),
    layout_columns(
      col_widths = c(6, 6),
      card(
        full_screen = TRUE,
        card_header(styled_header("2D Log-Likelihood Contour Plot", "bullseye", "#1D6F8A")),
        plotlyOutput("plot_surf_2d", height = "540px")
      ),
      card(
        full_screen = TRUE,
        card_header(styled_header("Interactive 3D Log-Likelihood Surface", "cube", "#1F9D8B")),
        plotlyOutput("plot_surf_3d", height = "540px")
      )
    )
  ),
  
  # --- TAB 4: INFERENCE & DIAGNOSTICS ---
  nav_panel(
    title = "4. Inference & Diagnostics", icon = icon("stethoscope"),
    layout_columns(
      col_widths = c(5, 7),
      card(
        card_header(styled_header("Observed Fisher Information & Variance-Covariance", "th", "#0F2942")),
        tags$h6("Observed Fisher Information Matrix  J(θ̂)", style = "font-weight:700; color:#0F2942; margin-bottom:10px;"),
        tableOutput("tbl_fisher"),
        hr(),
        tags$h6("Variance-Covariance Matrix  [J(θ̂)]⁻¹", style = "font-weight:700; color:#1D6F8A; margin-bottom:10px;"),
        tableOutput("tbl_cov")
      ),
      card(
        full_screen = TRUE,
        card_header(
          div(
            style = "display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:10px;",
            styled_header("Profile Log-Likelihood Curve (Wald vs. Profile 95% CI)", "chart-line", "#D9534F"),
            radioButtons("prof_param", NULL, choices = c("Parameter 1" = "1", "Parameter 2" = "2"), inline = TRUE)
          )
        ),
        plotlyOutput("plot_prof_curve", height = "410px")
      )
    ),
    layout_columns(
      col_widths = c(6, 6),
      card(
        full_screen = TRUE,
        card_header(styled_header("Fitted Density Overlay on Empirical Histogram", "chart-area", "#1F9D8B")),
        plotlyOutput("plot_diag_dens", height = "420px")
      ),
      card(
        full_screen = TRUE,
        card_header(styled_header("Quantile-Quantile (Q-Q) Goodness-of-Fit Plot", "braille", "#1D6F8A")),
        plotlyOutput("plot_diag_qq", height = "420px")
      )
    ),
    layout_columns(
      col_widths = c(6, 6),
      card(
        full_screen = TRUE,
        card_header(styled_header("Empirical CDF (ECDF) vs. Theoretical CDF", "wave-square", "#0F2942")),
        plotlyOutput("plot_diag_cdf", height = "420px")
      ),
      card(
        full_screen = TRUE,
        card_header(styled_header("Normalized Quantile Residuals", "check-double", "#D9822B")),
        plotlyOutput("plot_diag_res", height = "420px")
      )
    )
  )
)

# ==============================================================================
# SERVER
# ==============================================================================
server <- function(input, output, session) {
  
  active_vec <- reactive({
    req(input$variable, input$subset_type)
    vec <- get_subset_vector(climate_df, input$variable, input$subset_type)
    validate(need(length(na.omit(vec)) >= 5, "Insufficient observations in the selected subset."))
    vec
  })
  
  var_label <- reactive({ get_var_label(input$variable) })
  
  mle_fit <- reactive({
    x <- active_vec()
    tryCatch(
      fit_mle_model(x, input$distribution),
      error = function(e) {
        validate(need(FALSE, paste("MLE estimation error:", e$message)))
      }
    )
  })
  
  comp_table <- reactive({ compare_all_models(active_vec()) })
  surf_grid  <- reactive({ build_likelihood_surface(active_vec(), mle_fit()) })
  
  observeEvent(mle_fit()$param_names, {
    p_names <- mle_fit()$param_names
    cur_sel <- isolate(input$prof_param)
    if (is.null(cur_sel) || !(cur_sel %in% c("1", "2"))) cur_sel <- "1"
    updateRadioButtons(
      session, "prof_param",
      choices = setNames(c("1", "2"), p_names),
      selected = cur_sel,
      inline = TRUE
    )
  })
  
  # --- TAB 1 OUTPUTS ---
  output$vb_n        <- renderText({ format(length(active_vec()), big.mark = ",") })
  output$vb_n_sub    <- renderUI({ tags$span(input$subset_type) })
  output$vb_mean     <- renderText({ sprintf("%.3f", mean(active_vec())) })
  output$vb_mean_sub <- renderUI({ tags$span(paste("Median:", sprintf("%.3f", median(active_vec())))) })
  output$vb_sd       <- renderText({ sprintf("%.3f", sd(active_vec())) })
  output$vb_sd_sub   <- renderUI({ tags$span(paste("Skewness:", sprintf("%.3f", moments::skewness(active_vec())))) })
  
  lag1_val <- reactive({ stats::acf(active_vec(), lag.max = 1, plot = FALSE)$acf[2] })
  output$vb_acf1 <- renderText({ sprintf("%.4f", lag1_val()) })
  output$vb_acf_badge <- renderUI({
    r1 <- abs(lag1_val())
    ci_b <- 1.96 / sqrt(length(active_vec()))
    if (r1 > ci_b) {
      tags$span(class = "status-pill-warn", "Significant Dependence (Non-i.i.d.)")
    } else {
      tags$span(class = "status-pill-ok", "Near-Independent (i.i.d. Valid)")
    }
  })
  
  output$plot_ts       <- renderPlotly({ plot_timeseries_interactive(climate_df, input$variable, var_label()) })
  output$plot_hist     <- renderPlotly({ plot_hist_interactive(active_vec(), var_label()) })
  output$plot_seasonal <- renderPlotly({ plot_seasonal_interactive(climate_df, input$variable, var_label()) })
  output$plot_acf      <- renderPlotly({ plot_acf_interactive(active_vec(), input$subset_type) })
  
  output$tbl_desc <- renderDT({
    x <- active_vec()
    df_stat <- data.frame(
      Statistic = c("Minimum", "1st Quartile (25%)", "Median (50%)", "Sample Mean",
                    "3rd Quartile (75%)", "Maximum", "Standard Deviation", "Skewness", "Excess Kurtosis"),
      Value     = sprintf("%.4f", c(min(x), quantile(x, 0.25), median(x), mean(x),
                                    quantile(x, 0.75), max(x), sd(x),
                                    moments::skewness(x), moments::kurtosis(x) - 3))
    )
    datatable(df_stat, options = list(dom = "t", pageLength = 10, ordering = FALSE), rownames = FALSE) %>%
      formatStyle("Statistic", fontWeight = "600", color = "#0F2942") %>%
      formatStyle("Value", fontWeight = "700", color = "#1D6F8A")
  })
  
  # --- TAB 2 OUTPUTS ---
  output$ui_justification <- renderUI({
    info <- get_climatological_justification(input$variable)
    div(
      class = "callout-box",
      tags$strong(icon("book-open"), " Climatological Justification — ", info$candidate), tags$br(),
      info$text
    )
  })
  
  output$vb_ll <- renderText({ format(round(mle_fit()$loglik, 2), big.mark = ",") })
  output$vb_conv <- renderText({ ifelse(mle_fit()$convergence == 0, "0 (Success)", paste("Code", mle_fit()$convergence)) })
  output$vb_conv_sub <- renderUI({
    if (mle_fit()$convergence == 0) {
      tags$span(class = "status-pill-ok", "Global Optimum Reached")
    } else {
      tags$span(class = "status-pill-warn", "Check Convergence")
    }
  })
  output$vb_aic <- renderText({ format(round(mle_fit()$aic, 2), big.mark = ",") })
  output$vb_bic <- renderText({ format(round(mle_fit()$bic, 2), big.mark = ",") })
  
  output$tbl_mle <- renderDT({
    datatable(mle_fit()$display_table, options = list(dom = "t", scrollX = TRUE, ordering = FALSE), rownames = FALSE) %>%
      formatStyle("Parameter", fontWeight = "700", color = "#0F2942", backgroundColor = "#F1F5F9") %>%
      formatStyle("MLE Estimate", fontWeight = "700", color = "#1D6F8A") %>%
      formatStyle("Wald 95% CI (Symmetric)", backgroundColor = "#EFF6FF", color = "#1E40AF", fontWeight = "600") %>%
      formatStyle("Profile Likelihood 95% CI", backgroundColor = "#ECFDF5", color = "#065F46", fontWeight = "700")
  })
  
  output$tbl_compare <- renderDT({
    datatable(comp_table(), options = list(dom = "t", scrollX = TRUE, ordering = FALSE), rownames = FALSE) %>%
      formatStyle("Distribution", fontWeight = "700", color = "#0F2942") %>%
      formatStyle(
        "Ranking",
        backgroundColor = styleEqual("Best Fit (Lowest AIC)", "#10B981"),
        color = styleEqual("Best Fit (Lowest AIC)", "#FFFFFF"),
        fontWeight = styleEqual("Best Fit (Lowest AIC)", "bold")
      )
  })
  
  # --- TAB 3 OUTPUTS ---
  output$plot_surf_2d <- renderPlotly({ plot_likelihood_2d(surf_grid(), mle_fit()) })
  output$plot_surf_3d <- renderPlotly({ plot_likelihood_3d(surf_grid(), mle_fit()) })
  
  # --- TAB 4 OUTPUTS ---
  output$tbl_fisher <- renderTable({
    formatC(mle_fit()$fisher_info, format = "f", digits = 2, big.mark = ",")
  }, rownames = TRUE, bordered = TRUE, hover = TRUE, width = "100%")
  
  output$tbl_cov <- renderTable({
    formatC(mle_fit()$cov_matrix, format = "e", digits = 3)
  }, rownames = TRUE, bordered = TRUE, hover = TRUE, width = "100%")
  
  output$plot_prof_curve <- renderPlotly({
    idx <- suppressWarnings(as.numeric(input$prof_param))
    if (is.na(idx) || !(idx %in% c("1", "2"))) idx <- 1
    plot_profile_curve_interactive(active_vec(), mle_fit(), param_idx = idx)
  })
  
  output$plot_diag_dens <- renderPlotly({ plot_density_interactive(active_vec(), mle_fit(), var_label()) })
  output$plot_diag_qq   <- renderPlotly({ plot_qq_interactive(active_vec(), mle_fit()) })
  output$plot_diag_cdf  <- renderPlotly({ plot_cdf_interactive(active_vec(), mle_fit(), var_label()) })
  output$plot_diag_res  <- renderPlotly({ plot_residuals_interactive(active_vec(), mle_fit()) })
}

shinyApp(ui = ui, server = server)
