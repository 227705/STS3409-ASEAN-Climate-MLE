library(shiny)
library(plotly)

nll_gamma_surface <- function(par, x) {
  
  shape <- exp(par[1])
  rate  <- exp(par[2])
  
  if (!all(is.finite(c(shape, rate))) ||
      shape <= 0 || rate <= 0) {
    return(1e100)
  }
  
  log_density <- dgamma(
    x,
    shape = shape,
    rate = rate,
    log = TRUE
  )
  
  if (any(!is.finite(log_density))) {
    return(1e100)
  }
  
  -sum(log_density)
}

nll_weibull_surface <- function(par, x) {
  
  shape <- exp(par[1])
  scale <- exp(par[2])
  
  if (!all(is.finite(c(shape, scale))) ||
      shape <= 0 || scale <= 0) {
    return(1e100)
  }
  
  log_ratio <- log(x) - log(scale)
  exponent <- shape * log_ratio
  
  # Avoid numerical overflow
  if (any(exponent > log(.Machine$double.xmax))) {
    return(1e100)
  }
  
  log_density <- log(shape) - log(scale) +
    (shape - 1) * log_ratio -
    exp(exponent)
  
  if (any(!is.finite(log_density))) {
    return(1e100)
  }
  
  -sum(log_density)
}

nll_normal_surface <- function(par, x) {
  mu <- par[1]
  sigma <- exp(par[2])
  -sum(dnorm(x, mean = mu, sd = sigma, log = TRUE))
}



fit_surface_model <- function(x, dist) {
  
  x <- x[is.finite(x)]
  
  if (dist %in% c("Gamma", "Weibull")) {
    x <- x[x > 0]
  }
  
  if (length(x) < 2) {
    stop("Not enough valid observations.")
  }
  
  if (length(unique(x)) < 2) {
    stop("Data must contain at least two distinct values.")
  }
  
  if (dist == "Gamma") {
    
    result <- optim(
      par = log(c(2, 1 / mean(x))),
      fn = nll_gamma_surface,
      x = x,
      method = "L-BFGS-B",
      lower = log(c(0.001, 0.000001)),
      upper = log(c(1000, 1000))
    )
    
    estimates <- exp(result$par)
    names(estimates) <- c("Shape", "Rate")
    
  } else if (dist == "Weibull") {
    
    result <- optim(
      par = log(c(2, mean(x))),
      fn = nll_weibull_surface,
      x = x,
      method = "L-BFGS-B",
      lower = log(c(0.001, 0.000001)),
      upper = log(c(1000, max(x) * 10))
    )
    
    estimates <- exp(result$par)
    names(estimates) <- c("Shape", "Scale")
    
  } else if (dist == "Normal") {
    
    result <- optim(
      par = c(mean(x), log(sd(x))),
      fn = nll_normal_surface,
      x = x,
      method = "BFGS"
    )
    
    estimates <- c(
      Mean = result$par[1],
      SD = exp(result$par[2])
    )
    
  } else {
    stop("Unsupported distribution.")
  }
  
  if (result$convergence != 0) {
    warning("The optimization did not converge.")
  }
  
  list(
    estimates = estimates,
    logLik = -result$value,
    convergence = result$convergence
  )
}




make_likelihood_grid <- function(x, dist,
                                 grid_size = 60) {
  
  x <- x[is.finite(x)]
  
  if (dist %in% c("Gamma", "Weibull")) {
    x <- x[x > 0]
  }
  
  fit <- fit_surface_model(x, dist)
  est <- fit$estimates
  
  if (dist == "Normal") {
    
    mu_grid <- seq(
      est[1] - 2 * est[2],
      est[1] + 2 * est[2],
      length.out = grid_size
    )
    
    sd_grid <- seq(
      est[2] * 0.5,
      est[2] * 2,
      length.out = grid_size
    )
    
    p1 <- mu_grid
    p2 <- sd_grid
    
    loglik <- function(a, b) {
      sum(dnorm(x, mean = a, sd = b, log = TRUE))
    }
    
  } else {
    
    p1 <- exp(seq(
      log(est[1] * 0.3),
      log(est[1] * 3),
      length.out = grid_size
    ))
    
    p2 <- exp(seq(
      log(est[2] * 0.3),
      log(est[2] * 3),
      length.out = grid_size
    ))
    
    if (dist == "Gamma") {
      
      loglik <- function(a, b) {
        sum(dgamma(
          x, shape = a, rate = b, log = TRUE
        ))
      }
      
    } else {
      
      loglik <- function(a, b) {
        sum(dweibull(
          x, shape = a, scale = b, log = TRUE
        ))
      }
    }
  }
  
  z <- outer(p1, p2, Vectorize(loglik))
  
  list(
    p1 = p1,
    p2 = p2,
    z = z,
    fit = fit
  )
}



#########################################################################
#########################################################################

tab3_ui <- tabPanel(
  "Likelihood Surface",
  
  titlePanel("Likelihood Surface Analysis"),
  
  sidebarLayout(
    
    sidebarPanel(
      
      h4("Select Parameters"),
      
      selectInput(
        inputId = "surface_variable",
        label = "Select Climate Variable:",
        choices = c(
          "Precipitation",
          "Maximum Temperature",
          "Wind Speed"
        ),
        selected = "Precipitation"
      ),
      
      selectInput(
        inputId = "surface_dist",
        label = "Select Distribution:",
        choices = c("Gamma", "Weibull"),
        selected = "Gamma"
      ),
      
      helpText(
        "Select a climate variable and probability distribution
        to explore its likelihood surface."
      ),
      
      hr(),
      
      actionButton(
        inputId = "run_surface",
        label = "Run Likelihood Surface",
        icon = icon("play"),
        class = "btn-primary",
        width = "100%"
      )
    ),
    
    mainPanel(
      
      h3("2D Log-Likelihood Contour"),
      plotly::plotlyOutput("likelihood_2d", height = "450px"),
      
      hr(),
      
      h3("3D Log-Likelihood Surface"),
      plotly::plotlyOutput("likelihood_3d", height = "450px"),
      
      hr(),
      
      h3("Maximum Likelihood Estimates"),
      tableOutput("surface_estimates")
    )
  )
)



tab3_server <- function(input, output, session) {
  
  surface_data <- reactive({
    
    req(input$surface_variable)
    
    if (input$surface_variable == "Precipitation") {
      precip
    } else if (input$surface_variable == "Maximum Temperature") {
      max_temp
    } else {
      wind_speed
    }
    
  })
  
  observeEvent(input$surface_variable, {
    
    if (input$surface_variable == "Precipitation") {
      choices <- c("Gamma", "Weibull")
    } else if (input$surface_variable == "Maximum Temperature") {
      choices <- c("Normal", "Weibull")
    } else {
      choices <- c("Gamma", "Weibull")
    }
    
    updateSelectInput(
      session,
      "surface_dist",
      choices = choices,
      selected = choices[1]
    )
    
  })
  
  surface_results <- eventReactive(input$run_surface, {
    
    x <- surface_data()
    
    make_likelihood_grid(
      x = x,
      dist = input$surface_dist,
      grid_size = 60
    )
    
  })
  
  #2D
  output$likelihood_2d <- plotly::renderPlotly({
    
    res <- surface_results()
    
    p1_name <- names(res$fit$estimates)[1]
    p2_name <- names(res$fit$estimates)[2]
    
    plotly::plot_ly(
      x = res$p1,
      y = res$p2,
      z = res$z,
      type = "contour",
      colorscale = "Viridis"
    ) %>%
      plotly::layout(
        title = "2D Log-Likelihood Contour",
        xaxis = list(title = p1_name),
        yaxis = list(title = p2_name)
      )
    
  })
  
  # 3D
  output$likelihood_3d <- plotly::renderPlotly({
    
    res <- surface_results()
    
    p1_name <- names(res$fit$estimates)[1]
    p2_name <- names(res$fit$estimates)[2]
    
    plotly::plot_ly(
      x = res$p1,
      y = res$p2,
      z = res$z,
      type = "surface",
      colorscale = "Viridis"
    ) %>%
      plotly::layout(
        title = "3D Log-Likelihood Surface",
        scene = list(
          xaxis = list(title = p1_name),
          yaxis = list(title = p2_name),
          zaxis = list(title = "Log-Likelihood")
        )
      )
    
  })
  
  # MLE
  output$surface_estimates <- renderTable({
    
    res <- surface_results()
    
    data.frame(
      Parameter = names(res$fit$estimates),
      MLE_Estimate = round(
        as.numeric(res$fit$estimates), 4
      )
    )
    
  })
  
}
