library(shiny)
library(tidyverse)
library(ggplot2)

# --- Funções do modelo ---
solow_step <- function(k_t, alpha, s, delta, n, g) {
  ((1 - delta) * k_t + s * (k_t^alpha)) / ((1 + n) * (1 + g))
}

k_ss_discrete <- function(alpha, s, delta, n, g) {
  f <- function(k) solow_step(k, alpha, s, delta, n, g) - k
  root <- uniroot(f, c(1e-6, 1e6))$root
  list(kstar = root, ystar = root^alpha)
}

run_solow <- function(alpha, s, delta, n, g, T, use_real_data, Y0, k_to_y, A0, L0, start_year = 2024) {
  if (use_real_data) {
    K0 <- k_to_y * Y0
    k0 <- K0 / (A0 * L0)
    escala <- Y0 / (k0^alpha * A0 * L0)
  } else {
    k0 <- 1.0
    escala <- 1.0
  }
  
  k <- numeric(T + 1)
  y_eff <- numeric(T + 1)
  A <- numeric(T + 1)
  L <- numeric(T + 1)
  Y_level <- numeric(T + 1)
  
  k[1] <- k0
  A[1] <- A0
  L[1] <- L0
  y_eff[1] <- k[1]^alpha
  Y_level[1] <- y_eff[1] * A[1] * L[1] * escala
  
  for (t in 1:T) {
    A[t+1] <- A[t] * (1 + g)
    L[t+1] <- L[t] * (1 + n)
    k[t+1] <- solow_step(k[t], alpha, s, delta, n, g)
    y_eff[t+1] <- k[t+1]^alpha
    Y_level[t+1] <- y_eff[t+1] * A[t+1] * L[t+1] * escala
  }
  
  # Crescimento anual (%), mesmo tamanho que Y_level
  growth <- c(NA, diff(Y_level) / Y_level[-length(Y_level)] * 100)
  
  tibble(
    year = start_year + 0:T,
    period = 0:T,
    k = k,
    y_eff = y_eff,
    A = A,
    L = L,
    Y = Y_level,
    growth_Y = growth
  )
}

# --- Interface ---
ui <- fluidPage(
  titlePanel("Modelo de Solow - Painel Interativo"),
  
  sidebarLayout(
    sidebarPanel(
      sliderInput("alpha", "Share do capital (α)", min = 0.1, max = 0.8, value = 0.44, step = 0.01),
      sliderInput("s", "Taxa de poupança (s)", min = 0.05, max = 0.6, value = 0.3, step = 0.01),
      sliderInput("delta", "Depreciação (δ)", min = 0.01, max = 0.15, value = 0.05, step = 0.01),
      sliderInput("n", "Crescimento populacional (n)", min = -0.02, max = 0.05, value = 0.00, step = 0.005),
      sliderInput("g", "Crescimento tecnológico (g)", min = 0.0, max = 0.05, value = 0.02, step = 0.005),
      numericInput("T", "Horizonte (anos)", value = 25, min = 5, max = 100),
      checkboxInput("use_real_data", "Usar dados reais", value = TRUE),
      numericInput("Y0", "PIB inicial (Y0)", value = 1, min = 0.1),
      numericInput("k_to_y", "Razão K/Y inicial", value = 4.0, min = 0.1),
      numericInput("A0", "TFP inicial (A0)", value = 1.0, min = 0.1),
      numericInput("L0", "Trabalhadores iniciais (L0)", value = 1.0, min = 0.1),
      actionButton("run", "Rodar Modelo")
    ),
    
    mainPanel(
      tabsetPanel(
        tabPanel("Gráficos",
                 plotOutput("plot_Y"),
                 plotOutput("plot_k"),
                 plotOutput("plot_growth")),
        tabPanel("Tabela de Resultados",
                 tableOutput("table_results"))
      )
    )
  )
)

# --- Servidor ---
server <- function(input, output) {
  dados <- eventReactive(input$run, {
    run_solow(input$alpha, input$s, input$delta, input$n, input$g,
              input$T, input$use_real_data, input$Y0, input$k_to_y,
              input$A0, input$L0, start_year = 2024)
  })
  
  output$plot_Y <- renderPlot({
    df <- dados()
    ggplot(df, aes(x = year, y = Y)) +
      geom_line(size = 1, color = "#1b9e77") +
      labs(title = "Trajetória do PIB potencial",
           x = "Ano", y = "PIB") +
      theme_minimal()
  })
  
  output$plot_k <- renderPlot({
    df <- dados()
    ss_disc <- k_ss_discrete(input$alpha, input$s, input$delta, input$n, input$g)
    ggplot(df, aes(x = year, y = k)) +
      geom_line(size = 1, color = "#d95f02") +
      geom_hline(yintercept = ss_disc$kstar, linetype = "dashed", color = "gray40") +
      labs(title = "Capital por trabalhador efetivo (k)",
           x = "Ano", y = "k") +
      theme_minimal()
  })
  
  output$plot_growth <- renderPlot({
    df <- dados()
    ggplot(df, aes(x = year, y = growth_Y)) +
      geom_bar(stat = "identity", fill = "#7570b3") +
      labs(title = "Crescimento anual do PIB (%)",
           x = "Ano", y = "%") +
      theme_minimal()
  })
  
  output$table_results <- renderTable({
    dados()
  })
}

# --- Executar ---
shinyApp(ui = ui, server = server)