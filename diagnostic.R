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
