# ==============================================================================
# STS3409: Computational Statistics — Group Assignment 1
# Member 3: Tab 4 — Inference & Goodness-of-Fit Diagnostics
#
# Features covered (aligned with GA1 Rubric & High Distinction Criteria):
#   1. Exact MLE via optim() + Observed Fisher Information Matrix (natural scale)
#   2. Asymptotic Variance-Covariance Matrix & Standard Errors
#   3. Symmetric Wald CIs vs. Asymmetric Profile Likelihood CIs (+ Profile Plots)
#   4. Temporal Dependence Handling (Monsoon Season filter & Annual Block Maxima)
#   5. Goodness-of-Fit Diagnostics:
#        - Fitted Density overlaid on Empirical Histogram + KDE
#        - Empirical CDF (ECDF) vs. Fitted Theoretical CDF + KS Test, AIC, BIC
#        - Q-Q Plot with 95% Pointwise Confidence Envelope
#        - Residual Analysis (Normalized Quantile Residuals over Time + P-P Plot)
# ==============================================================================

library(shiny)
library(ggplot2)
library(dplyr)

# ==============================================================================
# 1. STATISTICAL HELPER FUNCTIONS (Self-Contained MLE, Fisher Info & Profile CI)
# ==============================================================================

fit_mle_tab4 <- function(x, dist) {
  x <- x[is.finite(x)]
  if (dist %in% c("Gamma", "Weibull")) {
    x <- x[x > 0]
  }
  n <- length(x)
  if (n < 5 || length(unique(x)) < 2) {
    stop("Insufficient valid observations (need at least 5 distinct values).")
  }
  
  if (dist == "Gamma") {
    m <- mean(x)
    v <- var(x)
    init_shape <- max(m^2 / v, 1e-2)
    init_rate  <- max(m / v, 1e-4)
    
    nll_log <- function(par) {
      shape <- exp(par[1])
      rate  <- exp(par[2])
      if (!all(is.finite(c(shape, rate))) || shape <= 0 || rate <= 0) return(1e100)
      ld <- dgamma(x, shape = shape, rate = rate, log = TRUE)
      if (any(!is.finite(ld))) return(1e100)
      -sum(ld)
    }
    
    opt <- optim(
      par = log(c(init_shape, init_rate)),
      fn = nll_log,
      method = "BFGS",
      control = list(reltol = 1e-12, maxit = 1000)
    )
    
    theta_hat <- exp(opt$par)
    par_names <- c("Shape (alpha)", "Rate (beta)")
    positive_only <- c(TRUE, TRUE)
    
    nll_nat <- function(par) {
      if (any(!is.finite(par)) || any(par <= 0)) return(1e100)
      -sum(dgamma(x, shape = par[1], rate = par[2], log = TRUE))
    }
    
  } else if (dist == "Weibull") {
    lx <- log(x)
    init_k   <- max(pi / (sqrt(6) * sd(lx)), 0.1)
    init_lam <- exp(mean(lx) + 0.5772156649 / init_k)
    
    nll_log <- function(par) {
      k   <- exp(par[1])
      lam <- exp(par[2])
      if (!all(is.finite(c(k, lam))) || k <= 0 || lam <= 0) return(1e100)
      u  <- lx - log(lam)
      ku <- k * u
      if (any(ku > 700)) return(1e100)
      ld <- log(k) - log(lam) + (k - 1) * u - exp(ku)
      if (any(!is.finite(ld))) return(1e100)
      -sum(ld)
    }
    
    opt <- optim(
      par = log(c(init_k, init_lam)),
      fn = nll_log,
      method = "BFGS",
      control = list(reltol = 1e-12, maxit = 1000)
    )
    
    theta_hat <- exp(opt$par)
    par_names <- c("Shape (k)", "Scale (lambda)")
    positive_only <- c(TRUE, TRUE)
    
    nll_nat <- function(par) {
      k <- par[1]; lam <- par[2]
      if (!all(is.finite(par)) || k <= 0 || lam <= 0) return(1e100)
      u  <- lx - log(lam)
      ku <- k * u
      if (any(ku > 700)) return(1e100)
      -sum(log(k) - log(lam) + (k - 1) * u - exp(ku))
    }
    
  } else if (dist == "Normal") {
    init_mu <- mean(x)
    init_sd <- max(sd(x), 1e-4)
    
    nll_log <- function(par) {
      mu <- par[1]
      s  <- exp(par[2])
      if (!all(is.finite(c(mu, s))) || s <= 0) return(1e100)
      -sum(dnorm(x, mean = mu, sd = s, log = TRUE))
    }
    
    opt <- optim(
      par = c(init_mu, log(init_sd)),
      fn = nll_log,
      method = "BFGS",
      control = list(reltol = 1e-12, maxit = 1000)
    )
    
    theta_hat <- c(opt$par[1], exp(opt$par[2]))
    par_names <- c("Mean (mu)", "SD (sigma)")
    positive_only <- c(FALSE, TRUE)
    
    nll_nat <- function(par) {
      if (!all(is.finite(par)) || par[2] <= 0) return(1e100)
      -sum(dnorm(x, mean = par[1], sd = par[2], log = TRUE))
    }
    
  } else {
    stop("Unsupported distribution selected.")
  }
  
  names(theta_hat) <- par_names
  max_ll <- -opt$value
  
  # Observed Fisher Information Matrix on the NATURAL parameter scale
  step_sizes <- pmax(abs(theta_hat) * 1e-5, 1e-7)
  fisher_mat <- optimHess(
    par = theta_hat,
    fn = nll_nat,
    control = list(ndeps = step_sizes)
  )
  fisher_mat <- 0.5 * (fisher_mat + t(fisher_mat))
  rownames(fisher_mat) <- par_names
  colnames(fisher_mat) <- par_names
  
  vcov_mat <- tryCatch(
    solve(fisher_mat),
    error = function(e) matrix(NA_real_, nrow = 2, ncol = 2)
  )
  rownames(vcov_mat) <- par_names
  colnames(vcov_mat) <- par_names
  
  se <- sqrt(pmax(diag(vcov_mat), 0))
  names(se) <- par_names
  
  # Information Criteria (k = 2 parameters)
  aic <- 2 * 2 - 2 * max_ll
  bic <- 2 * log(n) - 2 * max_ll
  
  # Distribution functions (PDF, CDF, Quantile)
  if (dist == "Gamma") {
    dfun <- function(q) dgamma(q, shape = theta_hat[1], rate = theta_hat[2])
    pfun <- function(q) pgamma(q, shape = theta_hat[1], rate = theta_hat[2])
    qfun <- function(p) qgamma(p, shape = theta_hat[1], rate = theta_hat[2])
  } else if (dist == "Weibull") {
    dfun <- function(q) dweibull(q, shape = theta_hat[1], scale = theta_hat[2])
    pfun <- function(q) pweibull(q, shape = theta_hat[1], scale = theta_hat[2])
    qfun <- function(p) qweibull(p, shape = theta_hat[1], scale = theta_hat[2])
  } else {
    dfun <- function(q) dnorm(q, mean = theta_hat[1], sd = theta_hat[2])
    pfun <- function(q) pnorm(q, mean = theta_hat[1], sd = theta_hat[2])
    qfun <- function(p) qnorm(p, mean = theta_hat[1], sd = theta_hat[2])
  }
  
  # Kolmogorov-Smirnov goodness-of-fit test (suppress harmless tie warning)
  ks <- suppressWarnings(ks.test(x, pfun))
  
  list(
    dist          = dist,
    n             = n,
    par           = theta_hat,
    par_names     = par_names,
    positive_only = positive_only,
    loglik        = max_ll,
    fisher        = fisher_mat,
    vcov          = vcov_mat,
    se            = se,
    aic           = aic,
    bic           = bic,
    ks_stat       = unname(ks$statistic),
    ks_pval       = unname(ks$p.value),
    convergence   = opt$convergence,
    dfun          = dfun,
    pfun          = pfun,
    qfun          = qfun
  )
}

# Build fast, exact Profile Log-Likelihood function l_p(theta_j)
make_profile_fn <- function(x, fit, param_idx) {
  n <- length(x)
  dist <- fit$dist
  
  if (dist == "Normal") {
    xbar <- mean(x)
    S <- sum((x - xbar)^2)
    
    if (param_idx == 1) {
      # Profile over mu (exact closed-form sigma_hat(mu))
      function(mu) {
        -0.5 * n * log(2 * pi) - 0.5 * n * log((S + n * (mu - xbar)^2) / n) - 0.5 * n
      }
    } else {
      # Profile over sigma (exact closed-form mu_hat(sigma) = xbar)
      function(s) {
        if (!is.finite(s) || s <= 0) return(-Inf)
        -0.5 * n * log(2 * pi) - n * log(s) - S / (2 * s^2)
      }
    }
    
  } else if (dist == "Gamma") {
    T1 <- sum(x)
    xbar <- T1 / n
    T2 <- sum(log(x))
    alpha_hat <- unname(fit$par[1])
    
    if (param_idx == 1) {
      # Profile over shape alpha (exact closed-form rate_hat(alpha) = alpha / xbar)
      function(a) {
        if (!is.finite(a) || a <= 0) return(-Inf)
        b_hat <- a / xbar
        n * a * log(b_hat) - n * lgamma(a) + (a - 1) * T2 - b_hat * T1
      }
    } else {
      # Profile over rate beta (maximize strictly concave O(1) sufficient-stat LL over alpha)
      function(b) {
        if (!is.finite(b) || b <= 0) return(-Inf)
        target_digamma <- log(b) + T2 / n
        lo <- max(1e-6, alpha_hat * 0.05)
        hi <- max(alpha_hat * 20, 50)
        while (digamma(lo) > target_digamma && lo > 1e-10) lo <- lo * 0.1
        while (digamma(hi) < target_digamma && hi < 1e8)   hi <- hi * 5
        ll_alpha <- function(a) {
          n * a * log(b) - n * lgamma(a) + (a - 1) * T2 - b * T1
        }
        optimize(ll_alpha, interval = c(lo, hi), maximum = TRUE, tol = 1e-9)$objective
      }
    }
    
  } else if (dist == "Weibull") {
    lx <- log(x)
    sum_lx <- sum(lx)
    k_hat <- unname(fit$par[1])
    
    if (param_idx == 1) {
      # Profile over shape k (exact closed-form scale_hat(k) using log-sum-exp)
      function(k) {
        if (!is.finite(k) || k <= 0) return(-Inf)
        klx <- k * lx
        m <- max(klx)
        log_lam_hat <- (m + log(mean(exp(klx - m)))) / k
        n * log(k) - n * k * log_lam_hat + (k - 1) * sum_lx - n
      }
    } else {
      # Profile over scale lambda (maximize strictly concave LL over k > 0)
      function(lam) {
        if (!is.finite(lam) || lam <= 0) return(-Inf)
        u <- lx - log(lam)
        sum_u <- sum(u)
        max_u <- max(u)
        hi <- if (max_u > 0) min(k_hat * 5, 650 / max_u) else k_hat * 5
        lo <- min(max(1e-5, k_hat * 0.05), hi * 0.1)
        if (lo >= hi || hi <= 0) return(-Inf)
        
        ll_k <- function(k) {
          ku <- k * u
          if (any(ku > 700)) return(-1e100)
          n * log(k) - n * log(lam) + (k - 1) * sum_u - sum(exp(ku))
        }
        optimize(ll_k, interval = c(lo, hi), maximum = TRUE, tol = 1e-8)$objective
      }
    }
  }
}

# Compute Wald CI, Profile Likelihood CI, and Curve Grid for parameter j
compute_profile_analysis <- function(x, fit, param_idx, conf_level = 0.95) {
  est <- unname(fit$par[param_idx])
  se  <- unname(fit$se[param_idx])
  pos <- fit$positive_only[param_idx]
  
  alpha  <- 1 - conf_level
  z      <- qnorm(1 - alpha / 2)
  cutoff <- qchisq(conf_level, df = 1) / 2
  
  wald_lo <- est - z * se
  wald_hi <- est + z * se
  
  prof_fn <- make_profile_fn(x, fit, param_idx)
  g <- function(val) prof_fn(val) - (fit$loglik - cutoff)
  
  # --- Find lower Profile CI root ---
  step <- max(z * se, abs(est) * 0.02, 1e-5)
  lo <- if (pos) max(est - step, est * 0.5) else (est - step)
  iter <- 0
  while (is.finite(g(lo)) && g(lo) > 0 && iter < 30) {
    iter <- iter + 1
    if (pos) {
      cand <- lo - step
      if (cand > 0) {
        lo <- cand
        step <- step * 1.5
      } else {
        lo <- lo * 0.5
      }
    } else {
      step <- step * 1.6
      lo <- est - step
    }
  }
  prof_lo <- tryCatch(
    uniroot(g, interval = c(lo, est), tol = 1e-7)$root,
    error = function(e) NA_real_
  )
  
  # --- Find upper Profile CI root ---
  step <- max(z * se, abs(est) * 0.02, 1e-5)
  hi <- est + step
  iter <- 0
  while (is.finite(g(hi)) && g(hi) > 0 && iter < 30) {
    iter <- iter + 1
    step <- step * 1.6
    hi <- est + step
  }
  prof_hi <- tryCatch(
    uniroot(g, interval = c(est, hi), tol = 1e-7)$root,
    error = function(e) NA_real_
  )
  
  # --- Build smooth curve grid including exact MLE & CI roots ---
  ref_lo <- min(c(prof_lo, if (pos) max(wald_lo, est * 0.1) else wald_lo), na.rm = TRUE)
  ref_hi <- max(c(prof_hi, wald_hi), na.rm = TRUE)
  span   <- max(ref_hi - ref_lo, 2 * se)
  
  grid_min <- ref_lo - 0.25 * span
  if (pos) grid_min <- max(grid_min, ref_lo * 0.5, 1e-6)
  grid_max <- ref_hi + 0.25 * span
  
  grid_x <- sort(unique(c(
    seq(grid_min, grid_max, length.out = 45),
    est, prof_lo, prof_hi
  )))
  grid_x <- grid_x[is.finite(grid_x)]
  if (pos) grid_x <- grid_x[grid_x > 0]
  
  rel_ll <- vapply(grid_x, function(v) prof_fn(v) - fit$loglik, numeric(1))
  
  asym_ratio <- if (is.finite(prof_lo) && is.finite(prof_hi) && (est - prof_lo) > 0) {
    (prof_hi - est) / (est - prof_lo)
  } else {
    NA_real_
  }
  
  list(
    param_name = fit$par_names[param_idx],
    est        = est,
    se         = se,
    wald_lo    = wald_lo,
    wald_hi    = wald_hi,
    prof_lo    = prof_lo,
    prof_hi    = prof_hi,
    asym_ratio = asym_ratio,
    cutoff     = cutoff,
    conf_level = conf_level,
    curve_df   = data.frame(x = grid_x, rel_ll = rel_ll)
  )
}


# ==============================================================================
# 2. UI MODULE FOR TAB 4 (INFERENCE & DIAGNOSTICS)
# ==============================================================================

tab4_ui <- function(id) {
  ns <- NS(id)
  
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Inference & Diagnostics Controls"),
      
      selectInput(
        ns("var"), "Select Climate Variable:",
        choices = c(
          "Precipitation (mm/day)" = "Precipitation",
          "Max Temperature (°C)"   = "Max_Temp",
          "Wind Speed (m/s)"       = "Wind_Speed"
        ),
        selected = "Precipitation"
      ),
      
      selectInput(
        ns("dist"), "Select Distribution:",
        choices = c("Gamma", "Weibull", "Normal"),
        selected = "Gamma"
      ),
      
      selectInput(
        ns("season"), "Filter by Monsoon Season:",
        choices = c(
          "All Seasons",
          "Northeast Monsoon (Wet)",
          "Southwest Monsoon (Dry)",
          "Inter-Monsoon"
        ),
        selected = "Northeast Monsoon (Wet)"
      ),
      
      radioButtons(
        ns("agg_mode"), "Temporal Structure (i.i.d. Handling):",
        choices = c(
          "Daily Observations"             = "daily",
          "Annual Block Maxima (n = 50)"   = "annual_max"
        ),
        selected = "daily"
      ),
      
      conditionalPanel(
        condition = sprintf("input['%s'] == 'Precipitation' && input['%s'] == 'daily'", ns("var"), ns("agg_mode")),
        checkboxInput(ns("wet_only"), "Filter Wet Days Only (> 1 mm)", value = TRUE)
      ),
      
      selectInput(
        ns("conf_level"), "Confidence Level:",
        choices = c("90%" = "0.90", "95%" = "0.95", "99%" = "0.99"),
        selected = "0.95"
      ),
      
      hr(),
      helpText("Tip: Switch to 'Annual Block Maxima' to reduce temporal autocorrelation and inspect asymmetric Profile Likelihood CIs on climate extremes."),
      uiOutput(ns("data_note"))
    ),
    
    mainPanel(
      width = 9,
      tabsetPanel(
        id = ns("diag_tabs"),
        
        # --- Sub-tab 1: Fisher Info, SEs & CI Table ---
        tabPanel(
          "Fisher Info & CIs",
          br(),
          h4("MLE Estimates, Standard Errors & Confidence Interval Comparison"),
          helpText("Asymmetry Ratio = (Profile Upper - MLE) / (MLE - Profile Lower). A value of 1.000 indicates symmetry (Wald assumption); deviations indicate skewed likelihood surfaces."),
          tableOutput(ns("ci_table")),
          
          hr(),
          fluidRow(
            column(
              6,
              h4("Observed Fisher Information Matrix I(θ̂)"),
              tableOutput(ns("fisher_table"))
            ),
            column(
              6,
              h4("Asymptotic Variance–Covariance Matrix I(θ̂)⁻¹"),
              tableOutput(ns("vcov_table"))
            )
          ),
          
          hr(),
          h4("Goodness-of-Fit & Model Selection Metrics"),
          tableOutput(ns("gof_table"))
        ),
        
        # --- Sub-tab 2: Profile Likelihood Curves ---
        tabPanel(
          "Profile Likelihood",
          br(),
          h4("Relative Profile Log-Likelihood Curves: Wald vs. Profile CIs"),
          helpText("Horizontal red line marks the chi-square likelihood-ratio cutoff (-½ χ²₁,₁₋α). Blue shaded region shows the Profile Likelihood CI; orange dashed lines show the symmetric Wald CI."),
          fluidRow(
            column(6, plotOutput(ns("prof_plot_1"), height = "380px")),
            column(6, plotOutput(ns("prof_plot_2"), height = "380px"))
          )
        ),
        
        # --- Sub-tab 3: Density & CDF Overlays ---
        tabPanel(
          "Density & CDF Fit",
          br(),
          fluidRow(
            column(6, plotOutput(ns("dens_plot"), height = "380px")),
            column(6, plotOutput(ns("cdf_plot"),  height = "380px"))
          )
        ),
        
        # --- Sub-tab 4: Q-Q Plot & Residual Analysis ---
        tabPanel(
          "Q-Q & Residuals",
          br(),
          plotOutput(ns("qq_plot"), height = "360px"),
          hr(),
          fluidRow(
            column(7, plotOutput(ns("resid_plot"), height = "320px")),
            column(5, plotOutput(ns("pp_plot"),    height = "320px"))
          )
        )
      )
    )
  )
}


# ==============================================================================
# 3. SERVER MODULE FOR TAB 4 (INFERENCE & DIAGNOSTICS)
# ==============================================================================

tab4_server <- function(id, data) {
  moduleServer(id, function(input, output, session) {
    
    # Auto-suggest climatologically appropriate distribution when variable changes
    observeEvent(input$var, {
      default_dist <- switch(
        input$var,
        "Precipitation" = "Gamma",
        "Max_Temp"      = "Normal",
        "Wind_Speed"    = "Weibull"
      )
      updateSelectInput(session, "dist", selected = default_dist)
    }, ignoreInit = TRUE)
    
    # Prepare filtered / aggregated dataset
    prepared_data <- reactive({
      req(input$var, input$dist, input$season, input$agg_mode)
      
      df <- data
      if (input$season != "All Seasons") {
        df <- df %>% filter(Season == input$season)
      }
      
      var_col <- input$var
      df <- df %>% filter(is.finite(.data[[var_col]]))
      
      n_dropped_nonpos <- 0L
      
      if (input$agg_mode == "annual_max") {
        df <- df %>%
          group_by(Year) %>%
          slice_max(order_by = .data[[var_col]], n = 1, with_ties = FALSE) %>%
          ungroup() %>%
          arrange(Date)
      } else {
        if (var_col == "Precipitation" && isTRUE(input$wet_only)) {
          df <- df %>% filter(Precipitation > 1.0)
        }
      }
      
      if (input$dist %in% c("Gamma", "Weibull")) {
        n_before <- nrow(df)
        df <- df %>% filter(.data[[var_col]] > 0)
        n_dropped_nonpos <- n_before - nrow(df)
      }
      
      validate(
        need(nrow(df) >= 5, "Not enough valid observations in this subset (need at least 5)."),
        need(length(unique(df[[var_col]])) >= 2, "Selected data subset has zero variance.")
      )
      
      list(
        df               = df,
        x                = df[[var_col]],
        dates            = df$Date,
        n_dropped_nonpos = n_dropped_nonpos
      )
    })
    
    # Fit MLE, Fisher Info, and Profile Likelihood CIs reactively
    analysis_res <- reactive({
      prep <- prepared_data()
      x    <- prep$x
      conf <- as.numeric(input$conf_level)
      
      fit <- fit_mle_tab4(x, input$dist)
      prof1 <- compute_profile_analysis(x, fit, param_idx = 1, conf_level = conf)
      prof2 <- compute_profile_analysis(x, fit, param_idx = 2, conf_level = conf)
      
      list(
        prep  = prep,
        fit   = fit,
        prof1 = prof1,
        prof2 = prof2
      )
    })
    
    # Informative sidebar note about sample size / support filtering
    output$data_note <- renderUI({
      prep <- prepared_data()
      note_txt <- paste0("Active sample size: n = ", format(length(prep$x), big.mark = ","))
      if (prep$n_dropped_nonpos > 0) {
        note_txt <- paste0(
          note_txt, " (", format(prep$n_dropped_nonpos, big.mark = ","),
          " zero/non-positive values excluded for strictly positive ", input$dist, " support)."
        )
      }
      tags$small(style = "color: #555;", note_txt)
    })
    
    # --- TABLE 1: Parameter Estimates, SEs & Wald vs Profile CI ---
    output$ci_table <- renderTable({
      res <- analysis_res()
      p1  <- res$prof1
      p2  <- res$prof2
      lvl <- paste0(round(as.numeric(input$conf_level) * 100), "%")
      
      df_ci <- data.frame(
        Parameter         = c(p1$param_name, p2$param_name),
        MLE_Estimate      = c(p1$est, p2$est),
        Std_Error         = c(p1$se, p2$se),
        Wald_Lower        = c(p1$wald_lo, p2$wald_lo),
        Wald_Upper        = c(p1$wald_hi, p2$wald_hi),
        Profile_Lower     = c(p1$prof_lo, p2$prof_lo),
        Profile_Upper     = c(p1$prof_hi, p2$prof_hi),
        Asymmetry_Ratio   = c(p1$asym_ratio, p2$asym_ratio),
        check.names       = FALSE
      )
      
      colnames(df_ci) <- c(
        "Parameter", "MLE", "Std. Error",
        paste("Wald Lower", lvl), paste("Wald Upper", lvl),
        paste("Profile Lower", lvl), paste("Profile Upper", lvl),
        "Asymmetry Ratio"
      )
      df_ci
    }, digits = 4, striped = TRUE, hover = TRUE)
    
    # --- TABLE 2: Observed Fisher Information Matrix ---
    output$fisher_table <- renderTable({
      res <- analysis_res()
      as.data.frame(res$fit$fisher)
    }, rownames = TRUE, digits = 3, striped = TRUE)
    
    # --- TABLE 3: Asymptotic Variance-Covariance Matrix ---
    output$vcov_table <- renderTable({
      res <- analysis_res()
      mat <- res$fit$vcov
      out <- as.data.frame(apply(mat, 2, function(col) formatC(col, format = "g", digits = 4)))
      rownames(out) <- rownames(mat)
      out
    }, rownames = TRUE, striped = TRUE)
    
    # --- TABLE 4: Goodness-of-Fit Metrics ---
    output$gof_table <- renderTable({
      fit <- analysis_res()$fit
      data.frame(
        Distribution = fit$dist,
        Sample_Size  = fit$n,
        Log_Lik      = round(fit$loglik, 2),
        AIC          = round(fit$aic, 2),
        BIC          = round(fit$bic, 2),
        KS_Statistic = round(fit$ks_stat, 4),
        KS_p_value   = formatC(fit$ks_pval, format = "g", digits = 4),
        Optim_Status = ifelse(fit$convergence == 0, "Converged (0)", paste("Code", fit$convergence)),
        check.names  = FALSE
      )
    }, striped = TRUE)
    
    # --- Helper for Profile Likelihood Curve Plots ---
    render_profile_plot <- function(prof_obj) {
      df_curve <- prof_obj$curve_df
      cutoff   <- prof_obj$cutoff
      est      <- prof_obj$est
      lvl_txt  <- paste0(round(prof_obj$conf_level * 100), "%")
      
      # Clip y-axis smoothly so the cutoff region is clearly visible
      y_min <- max(min(df_curve$rel_ll, na.rm = TRUE), -cutoff * 3.0)
      df_curve$rel_ll_plot <- pmax(df_curve$rel_ll, y_min)
      
      df_shade <- df_curve %>%
        filter(x >= prof_obj$prof_lo & x <= prof_obj$prof_hi)
      
      sub_txt <- sprintf(
        "MLE = %.4f | %s Profile: [%.4f, %.4f] | Wald: [%.4f, %.4f]",
        est, lvl_txt, prof_obj$prof_lo, prof_obj$prof_hi, prof_obj$wald_lo, prof_obj$wald_hi
      )
      
      ggplot(df_curve, aes(x = x, y = rel_ll_plot)) +
        geom_ribbon(
          data = df_shade,
          aes(x = x, ymin = y_min, ymax = rel_ll_plot),
          fill = "#2b5c8f", alpha = 0.18
        ) +
        geom_line(color = "#1d3557", linewidth = 1.1) +
        geom_hline(yintercept = -cutoff, color = "#d62828", linetype = "dashed", linewidth = 0.8) +
        geom_vline(xintercept = est, color = "black", linetype = "dotted", linewidth = 0.7) +
        geom_vline(
          xintercept = c(prof_obj$prof_lo, prof_obj$prof_hi),
          color = "#2b5c8f", linetype = "solid", linewidth = 0.85
        ) +
        geom_vline(
          xintercept = c(prof_obj$wald_lo, prof_obj$wald_hi),
          color = "#f77f00", linetype = "dashed", linewidth = 0.85
        ) +
        annotate(
          "point", x = est, y = 0, color = "#d62828", size = 3
        ) +
        labs(
          title    = paste("Profile Log-Likelihood:", prof_obj$param_name),
          subtitle = sub_txt,
          x        = prof_obj$param_name,
          y        = "Relative Profile Log-Likelihood  [ ℓp(θ) - ℓ(θ̂) ]"
        ) +
        coord_cartesian(ylim = c(y_min, 0.15)) +
        theme_minimal(base_size = 12) +
        theme(plot.subtitle = element_text(size = 9.5, color = "#444444"))
    }
    
    output$prof_plot_1 <- renderPlot({
      render_profile_plot(analysis_res()$prof1)
    })
    
    output$prof_plot_2 <- renderPlot({
      render_profile_plot(analysis_res()$prof2)
    })
    
    # --- PLOT 3: Fitted Density overlaid on Empirical Histogram ---
    output$dens_plot <- renderPlot({
      res <- analysis_res()
      x   <- res$prep$x
      fit <- res$fit
      
      df_emp  <- data.frame(val = x)
      x_grid  <- seq(min(x), max(x), length.out = 400)
      y_dens  <- fit$dfun(x_grid)
      df_theo <- data.frame(x = x_grid, y = y_dens) %>% filter(is.finite(y))
      
      n_bins <- if (length(x) <= 80) 15 else 40
      
      ggplot(df_emp, aes(x = val)) +
        geom_histogram(
          aes(y = after_stat(density)),
          bins = n_bins, fill = "#a8dadc", color = "white", alpha = 0.85
        ) +
        geom_density(
          aes(color = "Empirical KDE"),
          linetype = "dashed", linewidth = 0.9
        ) +
        geom_line(
          data = df_theo,
          aes(x = x, y = y, color = "Fitted MLE Density"),
          linewidth = 1.2
        ) +
        scale_color_manual(
          name = "",
          values = c("Empirical KDE" = "#1d3557", "Fitted MLE Density" = "#e63946")
        ) +
        labs(
          title    = paste0("Histogram & Fitted ", fit$dist, " Density"),
          subtitle = paste0(input$var, " | ", input$season, " (n = ", format(fit$n, big.mark = ","), ")"),
          x        = input$var,
          y        = "Density"
        ) +
        theme_minimal(base_size = 12) +
        theme(legend.position = "bottom")
    })
    
    # --- PLOT 4: Empirical CDF vs. Theoretical Fitted CDF ---
    output$cdf_plot <- renderPlot({
      res <- analysis_res()
      x   <- res$prep$x
      fit <- res$fit
      
      df_emp  <- data.frame(val = x)
      x_grid  <- seq(min(x), max(x), length.out = 400)
      df_theo <- data.frame(x = x_grid, y = fit$pfun(x_grid))
      
      ggplot() +
        stat_ecdf(
          data = df_emp,
          aes(x = val, color = "Empirical CDF (ECDF)"),
          geom = "step", linewidth = 0.95
        ) +
        geom_line(
          data = df_theo,
          aes(x = x, y = y, color = "Fitted Theoretical CDF"),
          linewidth = 1.15, linetype = "solid"
        ) +
        scale_color_manual(
          name = "",
          values = c("Empirical CDF (ECDF)" = "#1d3557", "Fitted Theoretical CDF" = "#e63946")
        ) +
        labs(
          title    = paste0("Empirical vs. Theoretical ", fit$dist, " CDF"),
          subtitle = sprintf("Kolmogorov-Smirnov D = %.4f (p = %s)",
                             fit$ks_stat, formatC(fit$ks_pval, format = "g", digits = 3)),
          x        = input$var,
          y        = "Cumulative Probability F(x)"
        ) +
        theme_minimal(base_size = 12) +
        theme(legend.position = "bottom")
    })
    
    # --- PLOT 5: Q-Q Plot with Exact 95% Pointwise Order-Statistic Envelope ---
    output$qq_plot <- renderPlot({
      res <- analysis_res()
      x   <- sort(res$prep$x)
      fit <- res$fit
      n   <- length(x)
      idx <- seq_len(n)
      
      p_pos  <- (idx - 0.5) / n
      p_lo   <- pmax(qbeta(0.025, idx, n - idx + 1), 1e-9)
      p_hi   <- pmin(qbeta(0.975, idx, n - idx + 1), 1 - 1e-9)
      
      df_qq <- data.frame(
        theo      = fit$qfun(p_pos),
        emp       = x,
        band_low  = fit$qfun(p_lo),
        band_high = fit$qfun(p_hi)
      ) %>% filter(is.finite(theo), is.finite(band_low), is.finite(band_high))
      
      ggplot(df_qq, aes(x = theo, y = emp)) +
        geom_ribbon(aes(ymin = band_low, ymax = band_high), fill = "#457b9d", alpha = 0.2) +
        geom_abline(slope = 1, intercept = 0, color = "#e63946", linetype = "dashed", linewidth = 1) +
        geom_point(color = "#1d3557", alpha = 0.5, size = 1.4) +
        labs(
          title    = paste0("Goodness-of-Fit Q-Q Plot (", fit$dist, " MLE)"),
          subtitle = "Shaded band represents exact 95% pointwise order-statistic confidence envelope",
          x        = paste("Theoretical", fit$dist, "Quantiles"),
          y        = paste("Empirical Quantiles (", input$var, ")")
        ) +
        theme_minimal(base_size = 12)
    })
    
    # --- PLOT 6: Normalized Quantile Residuals over Time ---
    output$resid_plot <- renderPlot({
      res   <- analysis_res()
      x     <- res$prep$x
      dates <- res$prep$dates
      fit   <- res$fit
      
      u <- pmin(pmax(fit$pfun(x), 1e-12), 1 - 1e-12)
      q_resid <- qnorm(u)
      pct_in  <- mean(abs(q_resid) <= 1.96) * 100
      
      df_res <- data.frame(Date = dates, Residual = q_resid)
      
      ggplot(df_res, aes(x = Date, y = Residual)) +
        geom_hline(yintercept = 0, color = "#1d3557", linewidth = 0.7) +
        geom_hline(yintercept = c(-1.96, 1.96), color = "#e63946", linetype = "dashed", linewidth = 0.75) +
        geom_point(color = "#457b9d", alpha = 0.45, size = 1.1) +
        geom_smooth(method = "lm", color = "#f77f00", se = FALSE, linewidth = 0.9) +
        labs(
          title    = "Normalized Quantile Residuals Over Time",
          subtitle = sprintf("%.1f%% within ±1.96 bands (expected 95.0%% under ideal fit)", pct_in),
          x        = "Date",
          y        = "Quantile Residual  Φ⁻¹(F(x; θ̂))"
        ) +
        theme_minimal(base_size = 12)
    })
    
    # --- PLOT 7: P-P Plot ---
    output$pp_plot <- renderPlot({
      res <- analysis_res()
      x   <- res$prep$x
      fit <- res$fit
      n   <- length(x)
      
      df_pp <- data.frame(
        theo_p = sort(fit$pfun(x)),
        emp_p  = (seq_len(n) - 0.5) / n
      )
      
      ggplot(df_pp, aes(x = theo_p, y = emp_p)) +
        geom_abline(slope = 1, intercept = 0, color = "#e63946", linetype = "dashed", linewidth = 1) +
        geom_line(color = "#1d3557", linewidth = 1.1) +
        coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
        labs(
          title    = "Probability–Probability (P-P) Plot",
          subtitle = "Checks goodness-of-fit in the distribution body",
          x        = "Theoretical CDF F(x; θ̂)",
          y        = "Empirical Probability"
        ) +
        theme_minimal(base_size = 12)
    })
  })
}


# ==============================================================================
# 4. STANDALONE TEST RUNNER (Uncomment lines below to preview Tab 4 locally)
# ==============================================================================
# climate_df <- readRDS("malaysia_climate_50yr.rds")
# shinyApp(
#   ui = fluidPage(
#     titlePanel("Member 3: Tab 4 — Inference & Diagnostics (Selangor, Malaysia)"),
#     tab4_ui("tab4")
#   ),
#   server = function(input, output, session) {
#     tab4_server("tab4", climate_df)
#   }
# )