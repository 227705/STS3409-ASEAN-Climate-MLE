climate_df <- readRDS("malaysia_climate_50yr.rds")

# --------------------------------------------------------

# gamma nll
nll_gamma <- function(par, data) {
  
  shape <- par[1]
  rate  <- par[2]
  
  if (shape <= 0 || rate <= 0) {
    return(Inf)
  }
  
  -sum(dgamma(data,
              shape = shape,
              rate = rate,
              log = TRUE))
}


# gamma mle
gamma_mle <- function(data) {
  
  data <- data[is.finite(data) & data > 0]
  
  if (length(data) < 2) {
    stop("At least two positive observations are required.")
  }
  
  result <- optim(
    par = c(2, 1),
    fn = nll_gamma,
    data = data,
    method = "BFGS",
    hessian = TRUE
  )
  
  shape_hat <- result$par[1]
  rate_hat  <- result$par[2]
  
  max_loglik <- -result$value
  
  
  hessian_matrix <- result$hessian
  
  var_cov_matrix <- solve(hessian_matrix)
  
  standard_errors <- sqrt(diag(var_cov_matrix))
  
  return(list(
    Distribution = "Gamma",
    Sample_Size = length(data),
    Shape = shape_hat,
    Rate = rate_hat,
    Log_Likelihood = max_loglik,
    Hessian = hessian_matrix,
    Fisher_Information = hessian_matrix,
    Variance_Covariance = var_cov_matrix,
    Standard_Errors = standard_errors,
    Convergence = result$convergence
  ))
}

# --------------------------------------------------------



# --------------------------------------------------------

# weibull nll
nll_weibull <- function(par, data) {
  
  shape <- exp(par[1])
  scale <- exp(par[2])
  
  if (!all(is.finite(c(shape, scale)))) {
    return(1e100)
  }
  
  log_density <- dweibull(
    data,
    shape = shape,
    scale = scale,
    log = TRUE
  )
  
  if (any(!is.finite(log_density))) {
    return(1e100)
  }
  
  -sum(log_density)
}


# weibull mle
weibull_mle <- function(data) {
  
  data <- data[is.finite(data) & data > 0]
  
  if (length(data) < 2) {
    stop("At least two positive observations are required.")
  }
  
  lower <- c(log(0.05), log(min(data) / 100))
  upper <- c(log(100), log(max(data) * 100))
  
  result <- optim(
    par = c(log(2), log(mean(data))),
    fn = nll_weibull,
    data = data,
    method = "L-BFGS-B",
    lower = lower,
    upper = upper,
    hessian = TRUE
  )
  
  shape_hat <- exp(result$par[1])
  scale_hat <- exp(result$par[2])
  
  hessian_matrix <- result$hessian
  var_cov_log <- solve(hessian_matrix)
  J <- diag(c(shape_hat, scale_hat))
  var_cov_matrix <- J %*% var_cov_log %*% J
  standard_errors <- sqrt(diag(var_cov_matrix))
  
  return(list(
    Distribution = "Weibull",
    Sample_Size = length(data),
    Shape = shape_hat,
    Scale = scale_hat,
    Log_Likelihood = -result$value,
    Hessian = hessian_matrix,
    Fisher_Information = hessian_matrix,
    Variance_Covariance = var_cov_matrix,
    Standard_Errors = standard_errors,
    Convergence = result$convergence
  ))
}

# ----------------------------------------------------------


# ----------------------------------------------------------

# normal nll
nll_normal <- function(par, data) {
  
  mean <- par[1]
  sd <- par[2]
  
  if (sd <= 0) {
    return(Inf)
  }
  
  -sum(dnorm(data,
             mean = mean,
             sd = sd,
             log = TRUE))
}


# normal mle
normal_mle <- function(data) {
  
  data <- data[is.finite(data)]
  
  if (length(data) < 2) {
    stop("At least two observations are required.")
  }
  
  result <- optim(
    par = c(mean(data), sd(data)),
    fn = nll_normal,
    data = data,
    method = "BFGS",
    hessian = TRUE
  )
  
  mean_hat <- result$par[1]
  sd_hat <- result$par[2]
  
  max_loglik <- -result$value
  
  hessian_matrix <- result$hessian
  
  var_cov_matrix <- solve(hessian_matrix)
  
  standard_errors <- sqrt(diag(var_cov_matrix))
  
  return(list(
    Distribution = "Normal",
    Sample_Size = length(data),
    Mean = mean_hat,
    Standard_Deviation = sd_hat,
    Log_Likelihood = max_loglik,
    Hessian = hessian_matrix,
    Fisher_Information = hessian_matrix,
    Variance_Covariance = var_cov_matrix,
    Standard_Errors = standard_errors,
    Convergence = result$convergence
  ))
}

# -------------------------------------------------------------


# Precipitation (wet days only)
precip <- climate_df$Precipitation[
  climate_df$Season == "Northeast Monsoon (Wet)" &
    is.finite(climate_df$Precipitation) &
    climate_df$Precipitation > 1
]
# Maximum Temperature
max_temp <- climate_df$Max_Temp
max_temp <- max_temp[is.finite(max_temp)]

# Wind Speed
wind_speed <- climate_df$Wind_Speed[
  climate_df$Season == "Northeast Monsoon (Wet)" &
    is.finite(climate_df$Wind_Speed) &
    climate_df$Wind_Speed > 0
]



# Precipitation
gamma_precip <- gamma_mle(precip)
weibull_precip <- weibull_mle(precip)

# Maximum Temperature
normal_temp <- normal_mle(max_temp)
weibull_temp <- weibull_mle(max_temp)

# Wind Speed
gamma_wind <- gamma_mle(wind_speed)
weibull_wind <- weibull_mle(wind_speed)


gamma_precip
weibull_precip
normal_temp
weibull_temp
gamma_wind
weibull_wind



# ----------------------------------------------------------------------

# mle summary
mle_summary <- data.frame(
  
  Climate_Variable = c(
    "Precipitation",
    "Precipitation",
    "Maximum Temperature",
    "Maximum Temperature",
    "Wind Speed",
    "Wind Speed"
  ),
  
  Distribution = c(
    gamma_precip$Distribution,
    weibull_precip$Distribution,
    normal_temp$Distribution,
    weibull_temp$Distribution,
    gamma_wind$Distribution,
    weibull_wind$Distribution
  ),
  
  Sample_Size = c(
    gamma_precip$Sample_Size,
    weibull_precip$Sample_Size,
    normal_temp$Sample_Size,
    weibull_temp$Sample_Size,
    gamma_wind$Sample_Size,
    weibull_wind$Sample_Size
  ),
  
  Parameter_1 = c(
    paste0("Shape = ", round(gamma_precip$Shape, 4)),
    paste0("Shape = ", round(weibull_precip$Shape, 4)),
    paste0("Mean = ", round(normal_temp$Mean, 4)),
    paste0("Shape = ", round(weibull_temp$Shape, 4)),
    paste0("Shape = ", round(gamma_wind$Shape, 4)),
    paste0("Shape = ", round(weibull_wind$Shape, 4))
  ),
  
  Parameter_2 = c(
    paste0("Rate = ", round(gamma_precip$Rate, 4)),
    paste0("Scale = ", round(weibull_precip$Scale, 4)),
    paste0("SD = ", round(normal_temp$Standard_Deviation, 4)),
    paste0("Scale = ", round(weibull_temp$Scale, 4)),
    paste0("Rate = ", round(gamma_wind$Rate, 4)),
    paste0("Scale = ", round(weibull_wind$Scale, 4))
  ),
  
  Log_Likelihood = c(
    gamma_precip$Log_Likelihood,
    weibull_precip$Log_Likelihood,
    normal_temp$Log_Likelihood,
    weibull_temp$Log_Likelihood,
    gamma_wind$Log_Likelihood,
    weibull_wind$Log_Likelihood
  ),
  
  SE_Parameter_1 = c(
    gamma_precip$Standard_Errors[1],
    weibull_precip$Standard_Errors[1],
    normal_temp$Standard_Errors[1],
    weibull_temp$Standard_Errors[1],
    gamma_wind$Standard_Errors[1],
    weibull_wind$Standard_Errors[1]
  ),
  
  SE_Parameter_2 = c(
    gamma_precip$Standard_Errors[2],
    weibull_precip$Standard_Errors[2],
    normal_temp$Standard_Errors[2],
    weibull_temp$Standard_Errors[2],
    gamma_wind$Standard_Errors[2],
    weibull_wind$Standard_Errors[2]
  ),
  
  Convergence = c(
    gamma_precip$Convergence,
    weibull_precip$Convergence,
    normal_temp$Convergence,
    weibull_temp$Convergence,
    gamma_wind$Convergence,
    weibull_wind$Convergence
  )
)

mle_summary


#--------------------------------------------------------------------

#score function
score_function <- function(par, nll_function, data) {
  
  score <- numeric(length(par))
  
  for (i in seq_along(par)) {
    
    h <- 1e-5 * (abs(par[i]) + 1)
    
    par_upper <- par
    par_lower <- par
    
    par_upper[i] <- par[i] + h
    par_lower[i] <- par[i] - h
    
    # Central difference of Log-Likelihood
    score[i] <- (
      -nll_function(par_upper, data) -
        (-nll_function(par_lower, data))
    ) / (2 * h)
  }
  
  return(score)
}



# Gamma - Precipitation
score_gamma_precip <- score_function(
  par = c(gamma_precip$Shape, gamma_precip$Rate),
  nll_function = nll_gamma,
  data = precip
)

# Weibull - Precipitation
score_weibull_precip <- score_function(
  par = log(c(weibull_precip$Shape,
              weibull_precip$Scale)),
  nll_function = nll_weibull,
  data = precip
)

# Normal - Maximum Temperature
score_normal_temp <- score_function(
  par = c(normal_temp$Mean,
          normal_temp$Standard_Deviation),
  nll_function = nll_normal,
  data = max_temp
)

# Weibull - Maximum Temperature
score_weibull_temp <- score_function(
  par = log(c(weibull_temp$Shape,
              weibull_temp$Scale)),
  nll_function = nll_weibull,
  data = max_temp
)

# Gamma - Wind Speed
score_gamma_wind <- score_function(
  par = c(gamma_wind$Shape, gamma_wind$Rate),
  nll_function = nll_gamma,
  data = wind_speed
)

# Weibull - Wind Speed
score_weibull_wind <- score_function(
  par = log(c(weibull_wind$Shape,
              weibull_wind$Scale)),
  nll_function = nll_weibull,
  data = wind_speed
)



#score summary
score_summary <- data.frame(
  
  Climate_Variable = c(
    "Precipitation",
    "Precipitation",
    "Maximum Temperature",
    "Maximum Temperature",
    "Wind Speed",
    "Wind Speed"
  ),
  
  Distribution = c(
    "Gamma",
    "Weibull",
    "Normal",
    "Weibull",
    "Gamma",
    "Weibull"
  ),
  
  Score_Parameter_1 = c(
    score_gamma_precip[1],
    score_weibull_precip[1],
    score_normal_temp[1],
    score_weibull_temp[1],
    score_gamma_wind[1],
    score_weibull_wind[1]
  ),
  
  Score_Parameter_2 = c(
    score_gamma_precip[2],
    score_weibull_precip[2],
    score_normal_temp[2],
    score_weibull_temp[2],
    score_gamma_wind[2],
    score_weibull_wind[2]
  )
  
)

print(score_summary)


#------------------------------------------------------------

#score root
score_root <- function(par, nll_function, data,
                       tolerance = 1e-5,
                       max_iter = 100) {
  
  for (i in 1:max_iter) {
    
    score <- score_function(par, nll_function, data)
    
    if (max(abs(score)) < tolerance) {
      return(list(
        Root = par,
        Score = score,
        Converged = TRUE,
        Iterations = i
      ))
    }
    
    p <- length(par)
    jacobian <- matrix(0, nrow = p, ncol = p)
    
    for (j in 1:p) {
      
      h <- 1e-5 * (abs(par[j]) + 1)
      
      par_upper <- par
      par_lower <- par
      
      par_upper[j] <- par[j] + h
      par_lower[j] <- par[j] - h
      
      jacobian[, j] <- (
        score_function(par_upper, nll_function, data) -
          score_function(par_lower, nll_function, data)
      ) / (2 * h)
    }
    
    adjustment <- tryCatch(
      solve(jacobian, score),
      error = function(e) NULL
    )
    
    if (is.null(adjustment)) {
      return(list(
        Root = par,
        Score = score,
        Converged = FALSE,
        Iterations = i
      ))
    }
    
    par <- par - adjustment
  }
  
  final_score <- score_function(par, nll_function, data)
  
  converged <- max(abs(final_score)) < tolerance
  
  return(list(
    Root = par,
    Score = final_score,
    Converged = converged,
    Iterations = max_iter
  ))
}


#test score root
root_gamma_precip <- score_root(
  par = c(gamma_precip$Shape,
          gamma_precip$Rate),
  nll_function = nll_gamma,
  data = precip,
  tolerance = 1e-5
)

root_gamma_precip


root_weibull_precip <- score_root(
  par = log(c(weibull_precip$Shape,
              weibull_precip$Scale)),
  nll_function = nll_weibull,
  data = precip,
  tolerance = 1e-5
)

root_weibull_precip
exp(root_weibull_precip$Root)

root_normal_temp <- score_root(
  par = c(normal_temp$Mean,
          normal_temp$Standard_Deviation),
  nll_function = nll_normal,
  data = max_temp,
  tolerance = 1e-5
)

root_normal_temp


root_weibull_temp <- score_root(
  par = log(c(weibull_temp$Shape,
              weibull_temp$Scale)),
  nll_function = nll_weibull,
  data = max_temp,
  tolerance = 1e-5
)

root_weibull_temp
exp(root_weibull_temp$Root)

root_gamma_wind <- score_root(
  par = c(gamma_wind$Shape,
          gamma_wind$Rate),
  nll_function = nll_gamma,
  data = wind_speed,
  tolerance = 1e-5
)

root_gamma_wind


root_weibull_wind <- score_root(
  par = log(c(weibull_wind$Shape,
              weibull_wind$Scale)),
  nll_function = nll_weibull,
  data = wind_speed,
  tolerance = 1e-5
)

root_weibull_wind
exp(root_weibull_wind$Root)


score_root_summary <- data.frame(
  Model = c(
    "Gamma - Precipitation",
    "Weibull - Precipitation",
    "Normal - Maximum Temperature",
    "Weibull - Maximum Temperature",
    "Gamma - Wind Speed",
    "Weibull - Wind Speed"
  ),
  Score_1 = c(
    root_gamma_precip$Score[1],
    root_weibull_precip$Score[1],
    root_normal_temp$Score[1],
    root_weibull_temp$Score[1],
    root_gamma_wind$Score[1],
    root_weibull_wind$Score[1]
  ),
  Score_2 = c(
    root_gamma_precip$Score[2],
    root_weibull_precip$Score[2],
    root_normal_temp$Score[2],
    root_weibull_temp$Score[2],
    root_gamma_wind$Score[2],
    root_weibull_wind$Score[2]
  ),
  Converged = c(
    root_gamma_precip$Converged,
    root_weibull_precip$Converged,
    root_normal_temp$Converged,
    root_weibull_temp$Converged,
    root_gamma_wind$Converged,
    root_weibull_wind$Converged
  )
)

score_root_summary


#############################################################################
#############################################################################

library(shiny)

tab2_ui <- tabPanel(
  
  "MLE Engine",
  
  titlePanel("Maximum Likelihood Estimation (MLE)"),
  
  sidebarLayout(
    
    sidebarPanel(
      
      h3("Model Selection"),
      
      selectInput(
        inputId = "variable",
        label = "Select Climate Variable:",
        choices = c(
          "Precipitation",
          "Maximum Temperature",
          "Wind Speed"
        )
      ),
      
      selectInput(
        inputId = "distribution",
        label = "Select Distribution:",
        choices = c("Gamma", "Weibull", "Normal")
      ),
      
      actionButton("run_mle", "Run MLE")
    ),
    
    mainPanel(
      h3("MLE Results"),
      
      h4("Model Information"),
      tableOutput("model_info"),
      
      h4("Parameter Estimates"),
      tableOutput("parameter_table"),
      
      h4("Log-Likelihood"),
      verbatimTextOutput("loglik_result"),
      
      h4("Score Function"),
      tableOutput("score_table"),
      
      h4("Fisher Information Matrix"),
      tableOutput("fisher_table"),
      
      h4("Convergence"),
      verbatimTextOutput("convergence_result")
    )
  )
)


tab2_server <- function(input, output, session) {
  
  # Run MLE when button is clicked
  mle_result <- eventReactive(input$run_mle, {
    
    #dist
    if (input$variable == "Precipitation") {
      
      data <- precip
      
      if (input$distribution == "Gamma") {
        fit <- gamma_mle(data)
        
      } else if (input$distribution == "Weibull") {
        fit <- weibull_mle(data)
        
      } else {
        return(list(Error = "Precipitation supports Gamma and Weibull only."))
      }
      
    } else if (input$variable == "Maximum Temperature") {
      
      data <- max_temp
      
      if (input$distribution == "Normal") {
        fit <- normal_mle(data)
        
      } else if (input$distribution == "Weibull") {
        fit <- weibull_mle(data)
        
      } else {
        return(list(Error = "Maximum Temperature supports Normal and Weibull only."))
      }
      
    } else if (input$variable == "Wind Speed") {
      
      data <- wind_speed
      
      if (input$distribution == "Gamma") {
        fit <- gamma_mle(data)
        
      } else if (input$distribution == "Weibull") {
        fit <- weibull_mle(data)
        
      } else {
        return(list(Error = "Wind Speed supports Gamma and Weibull only."))
      }
    }
    

    
    if (input$distribution == "Gamma") {
      
      parameters <- list(
        Shape = fit$Shape,
        Rate = fit$Rate
      )
      
    } else if (input$distribution == "Weibull") {
      
      parameters <- list(
        Shape = fit$Shape,
        Scale = fit$Scale
      )
      
    } else if (input$distribution == "Normal") {
      
      parameters <- list(
        Mean = fit$Mean,
        Standard_Deviation = fit$Standard_Deviation
      )
    }
    

    #root function
    if (input$distribution == "Gamma") {
      
      score_result <- score_root(
        par = c(fit$Shape, fit$Rate),
        nll_function = nll_gamma,
        data = data,
        tolerance = 1e-5
      )
      
      names(score_result$Root) <- c("Shape", "Rate")
      names(score_result$Score) <- c("Shape", "Rate")
      
    } else if (input$distribution == "Weibull") {
      
      score_result <- score_root(
        par = log(c(fit$Shape, fit$Scale)),
        nll_function = nll_weibull,
        data = data,
        tolerance = 1e-5
      )
      
      names(score_result$Root) <- c("Log_Shape", "Log_Scale")
      names(score_result$Score) <- c("Log_Shape", "Log_Scale")
      
    } else if (input$distribution == "Normal") {
      
      score_result <- score_root(
        par = c(fit$Mean, fit$Standard_Deviation),
        nll_function = nll_normal,
        data = data,
        tolerance = 1e-5
      )
      
      names(score_result$Root) <- c("Mean", "Standard_Deviation")
      names(score_result$Score) <- c("Mean", "Standard_Deviation")
    }
    
    #standard erros
    standard_errors <- fit$Standard_Errors
    
    if (is.null(standard_errors)) {
      standard_errors <- "Not available"
    }
    

    #fisher
    fisher_information <- fit$Fisher_Information
    
    if (is.null(fisher_information)) {
      fisher_information <- "Not available"
    }
    

    #convergence
    convergence <- fit$convergence
    
    if (is.null(convergence)) {
      convergence <- fit$Convergence
    }
    
    if (is.null(convergence)) {
      convergence <- "Not available"
    }
    
    
    
    list(
      Variable = input$variable,
      Distribution = input$distribution,
      Sample_Size = length(data),
      Parameter_Estimates = parameters,
      Log_Likelihood = fit$Log_Likelihood,
      Score_Function_Roots = score_result$Root,
      Score_At_Root = score_result$Score,
      Score_Converged = score_result$Converged,
      Score_Iterations = score_result$Iterations,
      Standard_Errors = standard_errors,
      Fisher_Information = fisher_information,
      Convergence = convergence
    )
    
  })
  


  output$model_info <- renderTable({
    result <- mle_result()
    req(result)
    
    data.frame(
      Variable = result$Variable,
      Distribution = result$Distribution,
      Sample_Size = result$Sample_Size
    )
  })
  

  output$parameter_table <- renderTable({
    result <- mle_result()
    req(result)
    
    data.frame(
      Parameter = names(result$Parameter_Estimates),
      Estimate = as.numeric(result$Parameter_Estimates),
      Standard_Error = as.numeric(result$Standard_Errors)
    )
  }, digits = 6)
  
  
  output$loglik_result <- renderPrint({
    result <- mle_result()
    req(result)
    
    cat("Maximum Log-Likelihood:", result$Log_Likelihood)
  })
  
  
  output$score_table <- renderTable({
    result <- mle_result()
    req(result)
    
    data.frame(
      Parameter = names(result$Score_Function_Roots),
      Score_Root = unlist(result$Score_Function_Roots),
      Score_at_Root = unlist(result$Score_At_Root)
    )
  }, digits = 6)
  
  
  output$fisher_table <- renderTable({
    result <- mle_result()
    req(result)
    
    fisher <- result$Fisher_Information
    
    fisher <- as.data.frame(fisher)
    
    colnames(fisher) <- names(result$Parameter_Estimates)
    rownames(fisher) <- names(result$Parameter_Estimates)
    
    fisher
  }, digits = 2, rownames = TRUE)
  
  
  output$convergence_result <- renderPrint({
    result <- mle_result()
    req(result)
    
    cat("Score Converged:", result$Score_Converged, "\n")
    cat("Score Iterations:", result$Score_Iterations, "\n")
    cat("Optim Convergence:", result$Convergence, "\n")
  })
  
}

