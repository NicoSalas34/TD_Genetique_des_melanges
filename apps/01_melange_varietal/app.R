# authors Jacques David, Nicolas Salas, Timothée Flutre & Jemay Salomon
# date : July 10th 2024
# edited : March 3rd 2025
# Why : ELLS Summer school Darwinian Agriculture & Mobidiv diversity selection workshop

library(shiny)

# Load the necessary packages
if(!requireNamespace("tidyverse", quietly = TRUE)){ install.packages("tidyverse")}
if(!requireNamespace("MASS", quietly = TRUE)){ install.packages("MASS")}
if(!requireNamespace("ggplot2", quietly = TRUE)){ install.packages("ggplot2")}
if(!requireNamespace("sommer", quietly = TRUE)){ install.packages("sommer")}
if(!requireNamespace("data.table", quietly = TRUE)){ install.packages("data.table")}
if(!requireNamespace("shinycssloaders", quietly = TRUE)){ install.packages("shinycssloaders")}
if(!requireNamespace("corrplot", quietly = TRUE)){ install.packages("corrplot")}
if(!requireNamespace("ggpubr", quietly = TRUE)){ install.packages("ggpubr")}
if(!requireNamespace("patchwork", quietly = TRUE)){ install.packages("patchwork")}


library(MASS) # For mvrnorm
library(ggplot2) # For plots
library(sommer)
library(data.table)
library(tidyverse)
library(shinycssloaders)
library(corrplot)
library(ggpubr)
library(patchwork)




# UI
ui <- fluidPage(
  tags$style(HTML("
            .table-container {
                display: flex;
                justify-content: center;
            }
            table {
                margin: auto;
            }
        ")),
  titlePanel("Simulation de sélection au sein d'un mélange de variétés / d'une variété-population"),
  sidebarLayout(
    sidebarPanel(
      h2("Diversité génétique :"),
      p("Pour des raisons computationnelles, faites en sorte que N x rep soit inférieur ou égal à 1000"),
      sliderInput("N", "Nombre de génotypes", min = 10, max = 200, value = 50),
      sliderInput("rep", "Nombre de plantes par génotype", min = 1, max = 50, value = 5),
      tags$hr(),
      h2("Variances :"),
      numericInput("varG11", "Variance génétique directe (var des DGE)", value = 1),
      numericInput("varG22", "Variance génétique indirecte (var des IGE)", value = 0.125),
      sliderInput("r", "Valeur de corrélation génétique entre la DGE et l'IGE", min = -1, max = 1, value = -0.8, step = 0.1),
      numericInput("varE11", "Variance environnementale (E)", value = 1),
      div(style = "text-align: center;font-weight: bold; color: blue;",
          actionButton("goButton", label = div(style = "color: red; font-weight: bold;", "Etape 1. Générer la population initiale"))
      ),
      tags$hr(),
      h2("Sélection :"),
      sliderInput("p", "Pression de sélection", min = 0.01, max = 1, value = 0.1, step = 0.1),          
      sliderInput("b_DGE", "Indice de sélection (poids relatif de la DGE par rapport à l'IGE : w_IGE = 1 - w_DGE)", min = 0, max = 1, value = 0.5, step = 0.025),
      div(style = "text-align: center;",
          actionButton("SelButton",
                       label = div(style = "color: blue; font-weight: bold;", "Etape 2. Sélection !"))
      ),
      textInput("PNGfilename",label = "PNG filename",value = "output_plot"),
      textInput("CSVfilename",label = "CSV filename",value = "output_data"),
    ),
    mainPanel(
      
      tabsetPanel(type = "tabs",
                  tabPanel("Schéma des interactions", 
                           tags$hr(),
                           p("Représentation schématique de la configuration de la parcelle"),
                           plotOutput("plotSchema_field"),
                           tags$hr(),
                           p("Formules générales"),
                           uiOutput("formules")
                           
                  ),
                  
                  tabPanel("Inférence statistique", 
                           tags$hr(),
                           p("Qualité d'estimation des prédictions des effets génétiques directs"),
                           plotOutput("plotTRUE_DGE_PRED_DGE"),
                           tags$hr(),
                           p("Qualité d'estimation des prédictions des effets génétiques indirects"),
                           plotOutput("plotTRUE_IGE_PRED_IGE"),
                           tags$hr(),
                           p("Comparaison des relations entre les vrais effets génétiques directs et les vrais effets génétiques indirects et entre les prédictions associées"),
                           plotOutput("plotTRUE_DGE_IGE")
                  ),
                  
                  tabPanel("Sélection", 
                           tags$hr(),
                           p("Sélection massale sur les valeurs phénotypiques individuelles"),
                           plotOutput("plotMass_differential"),
                           tags$hr(),
                           p("Gain génétique sur les valeurs phénotypiques après sélection massale"),
                           plotOutput("plotMass_Selection"),
                           tags$hr(),
                           p("Gain génétique sur les valeurs phénotypiques après sélection sur l'indice de sélection sur les DGE et IGE "),
                           plotOutput("plotIndex_Selection"),
                           downloadButton("makePNG",label = "Export plot")
                  ),
                  tabPanel("Résumé",
                           div(style = "text-align: center;",
                               h2("Avant sélection"),
                               h4("Vrais paramètres de moyennes et de variances"),
                               br(),
                               h4("Table des variances"),
                               div(class = "table-container",
                                   tableOutput("table_TrueOutput")
                               ),
                               br(),
                               h4("Valeurs de corrélation"),
                               plotOutput("corrplot"),
                               br(),
                               h2("Après sélection"),
                               br(),
                               h3("Sélection massale"),
                               div(class = "table-container",
                                   tableOutput("table_True_selOutput")
                               ),
                               br(),
                               h3("Sélection sur indice"),
                               div(class = "table-container",
                                   tableOutput("table_True_sel_IOutput")
                               ),
                               br(),
                               h3("Gain phénotypique"),
                               div(class = "table-container",
                                   tableOutput("TABLE_gain")
                               ),
                               downloadButton("exportData",label = "Export data"),
                           ),
                           
                  ),
                  tabPanel("Crédits",  
                           h3("Crédits"),  
                           p("Cette application a été développée par Jacques David & Nicolas SALAS (Institut Agro Montpellier, UMR AGAP) dans le cadre initial d'un atelier pour l'école d'été du projet ELLS intitulé Dawinian Agriculture en collaboration avec M. Peter Bourke de l'université de Wageningen aux Pays-Bas."),
                           p("Elle a ensuite été adapté pour la formation Mobidiv avec l'aide de Timothée Flutre & Jemay Salomon (INRAE, GQE Le Moulon).")
                  )
      )
    )
  )
)

# Server
server <- function(input, output) {
  
  voisin_fct_sans_recollage <- function(DATA, mat_grid) {
    nrows <- nrow(mat_grid)
    ncols <- ncol(mat_grid)
    
    for (i in 1:nrows) {
      for (j in 1:ncols) {
        voisins <- list(
          c(i-1, j-1), c(i-1, j), c(i-1, j+1),
          c(i, j-1),             c(i, j+1),
          c(i+1, j-1), c(i+1, j), c(i+1, j+1)
        )
        
        for (v in voisins) {
          vi <- v[1]
          vj <- v[2]
          
          if (vi >= 1 && vi <= nrows && vj >= 1 && vj <= ncols) {
            focal <- DATA[which(DATA$Row == i & DATA$Column == j), "Focal"]
            DATA[which(DATA$Row == i & DATA$Column == j), mat_grid[vi, vj]] <- 
              DATA[which(DATA$Row == i & DATA$Column == j), mat_grid[vi, vj]] + 1
          }
        }
      }
    }
    return(DATA)
  }
  assign("voisin_fct_sans_recollage",voisin_fct_sans_recollage,globalenv())
  
  # Création des données : grille 3x3 avec des génotypes numérotés
  df <- expand.grid(x = 1:3, y = 1:3)
  df$genotype <- paste0("G", 1:9)
  
  # --- Première grille ---
  df1 <- expand.grid(x = 1:3, y = 1:3)
  df1$genotype <- paste0("G", 1:9)
  
  p1 <- ggplot(df1, aes(x = x, y = y)) +
    geom_tile(color = "black", fill = "lightgreen", alpha = 0.5, width = 0.9, height = 0.9) +
    geom_text(aes(label = genotype), size = 5, fontface = "bold") +
    scale_y_reverse() +
    coord_fixed() +
    theme_minimal() +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank()
    ) 
  
  # --- Seconde grille avec flèche circulaire ---
  df2 <- expand.grid(x = 1:3, y = 1:3)
  df2$label <- ifelse(df2$x == 2 & df2$y == 2, "G5", paste0("G", 1:9))
  
  p2 <- ggplot(df2, aes(x = x, y = y)) +
    geom_tile(color = "black", fill = "lightgreen", alpha = 0.5, width = 0.9, height = 0.9) +
    geom_text(aes(label = label), size = 5, fontface = "bold") +
    annotate(
      "curve",
      x = 1.7, y = 1.7, xend = 2.3, yend = 2.3,
      curvature = -1, arrow = arrow(type = "closed", length = unit(0.15, "inches")),
      color = "blue", size = 1,alpha=0.3
    ) +
    annotate(
      "text",
      x = 2, y = 2.2,
      label = "DGE_5",
      color = "blue", size = 4, fontface = "italic"
    ) +
    scale_y_reverse() +
    coord_fixed() +
    theme_minimal() +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank()
      )
  
  # --- Troisième grille avec flèches rouges vers périphérie ---
  df3 <- df1
  df3$label <- paste0("G", 1:9)
  
  # Coordonnées des cases périphériques
  peripherique <- expand.grid(x = 1:3, y = 1:3) |> 
    subset(!(x == 2 & y == 2))
  
  p3 <- ggplot(df3, aes(x = x, y = y)) +
    geom_tile(color = "black", fill = "lightgreen", alpha = 0.5, width = 0.9, height = 0.9) +
    geom_text(aes(label = label), size = 5, fontface = "bold") +
    # Flèches rouges du centre vers chaque case périphérique
    geom_curve(
      data = peripherique,
      aes(x = 2, y = 2, xend = x, yend = y),
      arrow = arrow(type = "closed", length = unit(0.15, "inches")),
      curvature = 0,
      color = "red", size = 1,alpha=0.3
    ) +
    annotate(
      "text",
      x = 2.2, y = 2.2,
      label = "IGE_5",
      color = "red", size = 4, fontface = "italic"
    ) +
    scale_y_reverse() +
    coord_fixed() +
    theme_minimal() +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank()
      )
  output$plotSchema_field=renderPlot({p1+p2+p3})
  
  output$formules <- renderUI({
    withMathJax(
      div(
        p("$$\\text{Formules pour les valeurs phénotypiques}$$"),
        p("$$P = G + E$$"),
        p("$$P_5 = DGE_5 + \\sum IGE_{voisins} + E$$"),
        p("$$V(P_5) = V(DGE_5) +  V(\\sum IGE_{voisins}) +\\text{cov}(DGE_5, \\sum IGE_{voisins}) + V(E)$$"),
        p("$$$$"),
        p("$$\\text{Formules pour les valeurs génétiques totales}$$"),
        p("$$TBV_i= DGE_i + Nvoisin*IGE_i$$"),
        p("$$V(TBV_i) = V(DGE_i + {Nvoisin}*IGE_i)$$"),
        p("$$\\text{Pour Nvoisin = 8, on a : }$$"),
        p("$$V(TBV_i) = V(DGE_i) + 64*V(IGE_i)+16*\\text{cov}(DGE_i, IGE_i)$$"),
        p("$$$$"),
        p("$$\\text{Formule de l'indice de sélection}$$"),
        p("$$I_i = w_{DGE}*DGE_{BLUP}+(1-w_{DGE})*IGE_{BLUP}$$")
      )
    )
  })
  
  
  
  
  observeEvent(input$goButton, {
    
    output$plotTRUE_DGE_IGE<-renderPlot(ggplot())
    output$plotTRUEvsPRED_DGE<-renderPlot(ggplot())
    output$plotTRUEvsPRED_IGE<-renderPlot(ggplot())
    output$plotPred_DGE_IGE<-renderPlot(ggplot())
    output$plotMass_differential<-renderPlot(ggplot())
    output$plotMass_Selection<-renderPlot(ggplot())
    output$plotIndex_Selection<-renderPlot(ggplot())
    
    
    V_env_DGE=input$varE11
    V_env_IGE=0
    V_geno=input$varG11
    V_voisin=input$varG22
    cor_geno_voisin=input$r
    cov_geno_voisin=cor_geno_voisin*sqrt(V_geno*V_voisin)
    N_geno=input$N
    N_rep=input$rep
    N_sim=1
    N_row=N_col=0
    
    # V_env_DGE=1
    # V_env_IGE=0
    # V_geno=1
    # V_voisin=0.125
    # cor_geno_voisin=-0.6
    # cov_geno_voisin=cor_geno_voisin*sqrt(V_geno*V_voisin)
    # N_geno=100
    # N_rep=5
    # N_sim=1
    # N_row=N_col=0
    
    if((V_voisin==0)&(V_env_IGE==0)){
      V_env_IGE=10^-6
    }
    
    if((V_geno==0)&(V_env_DGE==0)){
      V_env_DGE=10^-6
    }
    
    
    c=0
    if (ceiling(sqrt(N_geno*N_rep))!=sqrt(N_geno*N_rep)){
      N_row=N_col=ceiling(sqrt(N_geno*N_rep))
    }else {
      N_row=N_col=sqrt(N_geno*N_rep)
    }
    
    assign("N_geno",N_geno,envir = globalenv())
    assign("N_rep",N_rep,envir = globalenv())
    assign("N_row",N_row,envir = globalenv())
    assign("N_col",N_col,envir = globalenv())
    
    SIM <- c()
    calc_SIM <- c()
    SIM_DGE=c()
    SIM_IGE=c()
    SIM_cov=c()
    SIM_ENV_DGE=c()
    SIM_ENV_IGE=c()
    
    SIM_mean <- c()
    SIM_mean_DGE=c()
    SIM_mean_IGE=c()
    SIM_mean_ENV_DGE=c()
    SIM_mean_ENV_IGE=c()
    
    # Pré-allocation
    mu <- c(0, 0)
    G <- matrix(c(V_geno, cov_geno_voisin, cov_geno_voisin, V_voisin), ncol=2, nrow=2)
    assign("mu",mu,envir = globalenv())
    assign("G",G,envir=globalenv())
    assign("V_env_DGE",V_env_DGE,envir=globalenv())
    
    Focal <- sprintf("G%03d", 1:N_geno)
    rep <- sprintf("%03d", 1:N_rep)
    grid <- expand.grid(Row = 1:N_row, Column = 1:N_col)
    
    for (i in 1:N_sim) {
      print(i)
      
      df <- mvrnorm(n = N_geno, mu, G)
      colnames(df) <- c("DGE", "IGE")
      
      df_E <- rnorm(n = (N_geno * N_rep), 0, V_env_DGE)
      assign("df_E",df_E,globalenv())
      
      DGE <- df[, 1]
      assign("DGE",DGE,globalenv())
      IGE <- df[, 2]
      assign("IGE",IGE,globalenv())
      
      DATA=expand_grid("Focal"=as.character(paste0("G",sprintf("%03d", 1:N_geno))),"rep"=as.character(sprintf("%03d", 1:N_rep)))
      
      grid=expand_grid("Row"=factor(1:N_row),"Column"=factor(1:N_col))
      grid=grid[sample(1:(N_row*N_col),(N_geno*N_rep)),]
      
      mat_grid=matrix("vide",nrow=N_row,ncol=N_col)
      DATA=cbind(DATA,grid)
      
      for (i in 1:(nrow(mat_grid))){
        for (j in 1:(ncol(mat_grid))){
          if (!is_empty(DATA[(which(DATA$Row==i&DATA$Column==j)),"Focal"])){
            mat_grid[i,j]=DATA[(which(DATA$Row==i&DATA$Column==j)),"Focal"]
          }
        }
      }
      mat_grid[grep(mat_grid,pattern="vide")]=sample(DATA$Focal,length(mat_grid[grep(mat_grid,pattern="vide")]))
      
      matrice_voisin=matrix(0,nrow = N_geno*N_rep,ncol=N_geno,dimnames = list(1:(N_geno*N_rep),unique(DATA$Focal)))
      DATA=cbind(matrice_voisin,DATA,data.frame("vide"=NA))
      
      DATA=voisin_fct_sans_recollage(DATA,mat_grid)
      
      Zg <- model.matrix(~Focal - 1, DATA)
      dimnames(Zg)[[2]] <- paste0("G", sprintf("%03d", 1:N_geno))
      
      Zv <- as.matrix(DATA[, 1:N_geno])
      
      
      Pheno <- Zg %*% DGE + Zv %*% IGE + df_E
      
      SIM <- c(SIM,var(Pheno))
      calc_SIM <- c(calc_SIM,round(var(DGE) + 8 * var(IGE) + 8 * mean(tcrossprod(IGE + DGE)) * (2 * cov(DGE, IGE) + 7 * var(IGE)) / (N_col * N_row), 3))
      SIM_cov=c(SIM_cov,cov(DGE,IGE))
      SIM_DGE=c(SIM_DGE,var(DGE))
      SIM_IGE=c(SIM_IGE,var(IGE))
      SIM_ENV_DGE=c(SIM_ENV_DGE,var(df_E))
      
      SIM_mean <- c(SIM_mean,mean(Pheno))
      SIM_mean_DGE=c(SIM_mean_DGE,mean(DGE))
      SIM_mean_IGE=c(SIM_mean_IGE,mean(IGE))
      SIM_mean_ENV_DGE=c(SIM_mean_ENV_DGE,mean(df_E))
      
    }
    
    TABLE_TRUE <- data.frame(
      "Effet" = c("DGE", "IGE","Cov_DGE_IGE","Env_DGE", "Pheno"),
      "Variance" = c(mean(SIM_DGE), mean(SIM_IGE), mean(SIM_cov),mean(SIM_ENV_DGE),mean(SIM)),
      "Moyenne"=c(mean(SIM_mean_DGE),mean(SIM_mean_IGE),NA,mean(SIM_mean_ENV_DGE),mean(SIM_mean))
    )
    
    output$table_TrueOutput <- renderTable({
      TABLE_TRUE
    })
    
    out_data_pheno=pivot_wider(TABLE_TRUE,values_from = c(2:3),names_from = 1)
    rownames(out_data_pheno)="Before selection"
    
    # mass phenotypic selection
    DATA$Pheno <- as.vector(Pheno)
    DATA$Focal <- as.factor(DATA$Focal)
    
    # # Estimation of BLUP 
    # Mod <- try(mmes(fixed = Pheno ~ 1,
    #                 random = ~covm(vsm(ism(Focal)),vsm(ism(Zv))),
    #                 rcov = ~units,
    #                 data = DATA,
    #                 nIters = 4))
    
    Mod <- try(mmes(fixed = Pheno ~ 1,
                    random = ~covm(vsm(ism(Focal)),vsm(ism(Zv))),
                    rcov = ~units,
                    data = DATA, nIters = 4))
    
    if (length(Mod) < 3) {
      Mod <- NA
      pred <- NA
    } else {
      DGE_pred <- data.frame("Focal" = rownames(randef(Mod))[1:N_geno], "DGE_pred" = as.numeric(randef(Mod)[1:N_geno]))
      IGE_pred <- data.frame("Focal" =  rownames(randef(Mod))[(N_geno+1):(2*N_geno)], "IGE_pred" = as.numeric(randef(Mod)[(N_geno+1):(2*N_geno)]))
      pred <- merge(DGE_pred, IGE_pred, by = "Focal")
      
      # DGE_pred <- data.frame("Focal" = names(randef(Mod)[1:N_geno,]), "DGE_pred" = as.numeric(randef(Mod)[1:N_geno,]))
      # IGE_pred <- data.frame("Focal" = names(randef(Mod)[(1+N_geno):(2*N_geno),]), "IGE_pred" = as.numeric(randef(Mod)[(1+N_geno):(2*N_geno),]))
      # pred <- merge(DGE_pred, IGE_pred, by = "Focal")
    }
    
    p5=ggplot(df,aes(DGE,IGE))+
      geom_point()+
      labs(x="Vrai DGE",y="Vrai IGE")+
      theme_minimal()
    
    p6=ggplot(pred,aes(x=IGE_pred,y=DGE_pred))+
      geom_point()+
      labs(x="Pred IGE",y="Pred DGE")+
      theme_minimal()
    
    
    output$plotTRUE_DGE_IGE=renderPlot({p5+p6})
    
    p7=ggplot(df,aes(y=DGE,x=pred$DGE_pred))+
      geom_point()+
      labs(y="Vrai DGE",x="Pred DGE")+
      theme_minimal()
    
    
    output$plotTRUE_DGE_PRED_DGE=renderPlot({p7})
    
    p8=ggplot(df,aes(y=IGE,x=pred$IGE_pred))+
      geom_point()+
      labs(y="Vrai IGE",x="Pred IGE")+
      theme_minimal()
    
    output$plotTRUE_IGE_PRED_IGE=renderPlot({p8})
    
    assign("pred",pred,globalenv())
    assign("DATA", DATA, envir = globalenv())
    assign("N_geno", N_geno, envir = globalenv())
    assign("Pheno", Pheno, envir = globalenv())
    assign("Zg",Zg,globalenv())
    assign("Zv", Zv, envir = globalenv())
    assign("out_data_pheno",out_data_pheno,globalenv())
    
    output$corrplot=renderPlot({
      corrplot::corrplot(cor(data.frame("Vrai_DGE"=DGE,"Vrai_IGE"=IGE,"Pred_DGE"=pred$DGE_pred,"Pred_IGE"=pred$IGE_pred)),type = "lower",addCoef.col = "black")
    })
  })
  
  observeEvent(input$SelButton,{
    b_DGE=input$b_DGE
    p<-input$p
    
    #####Index selection
    
    pred$I <- b_DGE*pred$DGE_pred+(1-b_DGE)*pred$IGE_pred
    
    # list of selected genotypes (numbers will be different from mass phenotype selection)
    sel = which(pred$I>quantile(pred$I,1-p))
    length(sel)
    
    R_I<-c(mean(DGE[sel]),mean(IGE[sel]))
    
    mus=c(mu[1]+R_I[1],mu[2]+R_I[2])
    
    Focal_sel_I <- sprintf("G%03d", 1:N_geno)
    rep_sel_I <- sprintf("%03d", 1:N_rep)
    grid <- expand.grid(Row = 1:N_row, Column = 1:N_col)
    
    
    df_sel_I=mvrnorm(N_geno,mus,G)
    colnames(df_sel_I)=c("DGE","IGE")
    df_E_sel_I <- rnorm(n = (N_geno * N_rep), 0, V_env_DGE)
    
    DGE_sel_I <- df_sel_I[, 1]
    IGE_sel_I <- df_sel_I[, 2]
    
    DATA_sel_I=expand_grid("Focal"=as.character(paste0("G",sprintf("%03d", 1:N_geno))),"rep"=as.character(sprintf("%03d", 1:N_rep)))
    
    grid=expand_grid("Row"=factor(1:N_row),"Column"=factor(1:N_col))
    grid=grid[sample(1:(N_row*N_col),(N_geno*N_rep)),]
    
    mat_grid=matrix("vide",nrow=N_row,ncol=N_col)
    DATA_sel_I=cbind(DATA_sel_I,grid)
    
    for (i in 1:(nrow(mat_grid))){
      for (j in 1:(ncol(mat_grid))){
        if (!is_empty(DATA_sel_I[(which(DATA_sel_I$Row==i&DATA_sel_I$Column==j)),"Focal"])){
          mat_grid[i,j]=DATA_sel_I[(which(DATA_sel_I$Row==i&DATA_sel_I$Column==j)),"Focal"]
        }
      }
    }
    mat_grid[grep(mat_grid,pattern="vide")]=sample(DATA_sel_I$Focal,length(mat_grid[grep(mat_grid,pattern="vide")]))
    
    matrice_voisin=matrix(0,nrow = N_geno*N_rep,ncol=N_geno,dimnames = list(1:(N_geno*N_rep),unique(DATA_sel_I$Focal)))
    DATA_sel_I=cbind(matrice_voisin,DATA_sel_I,data.frame("vide"=NA))
    
    DATA_sel_I=voisin_fct_sans_recollage(DATA_sel_I,mat_grid)
    
    Zg_sel_I <- model.matrix(~Focal - 1, DATA_sel_I)
    dimnames(Zg_sel_I)[[2]] <- paste0("G", sprintf("%03d", 1:N_geno))
    
    
    Zv_sel_I <- as.matrix(DATA_sel_I[, 1:N_geno])
    
    Pheno_sel_I <- Zg_sel_I %*% DGE_sel_I + Zv_sel_I %*% IGE_sel_I + df_E_sel_I
    
    # Combine the two vectors into a dataframe
    combinedData_I <- rbind(data.frame(Value = Pheno, Phase = "Avant sélection"),
                            data.frame(Value = Pheno_sel_I, Phase = "Après sélection"))
    
    mean_before_sel_I=round(mean(combinedData_I[combinedData_I$Phase=="Avant sélection","Value"]),2)
    mean_after_sel_I=round(mean(combinedData_I[combinedData_I$Phase=="Après sélection","Value"]),2)
    
    plotIndex_Selection=ggplot(combinedData_I, aes(x = Value, fill = Phase)) +
      geom_density(alpha = 0.8, adjust = 1.5) +
      geom_vline(aes(xintercept=mean_before_sel_I),color="red",size=1)+
      geom_vline(aes(xintercept=mean_after_sel_I),color="blue",size=1)+# Adjustment for smoothing, 'adjust' controls the smoothing
      scale_fill_manual(values = c("Avant sélection" = "red", "Après sélection" = "blue")) +
      labs(x = "Valeurs phénotypiques", y = "Densité") +
      theme_minimal() +
      theme(legend.title = element_blank())+
      xlim(-5*var(Pheno),+5*var(Pheno))+
      annotate("text",x=mean_after_sel_I+1.5,y=0.3,label=paste0('Gain pheno = ', mean_after_sel_I - mean_before_sel_I))# Remove the legend title
    
    output$plotIndex_Selection <- renderPlot({
      plotIndex_Selection
    })
    
    ###Mass selection
    
    # Selected individuals
    N_sel <- round(nrow(DATA) * p)
    list_sel <- order(DATA$Pheno, decreasing = TRUE)[1:N_sel]
    
    # Définir le seuil
    threshold <- min(DATA$Pheno[list_sel])
    
    # graphDATA
    graphDATA<-c()
    graphDATA$Pheno <-DATA$Pheno
    threshold <- min(graphDATA$Pheno[list_sel])
    graphDATA$color <- ifelse(graphDATA$Pheno < threshold, "Non sélectionnées", "Sélectionnées")
    
    # histogram appearing with S the selection differential
    output$plotMass_differential <- renderPlot({
      ggplot(as.data.frame(graphDATA), aes(x = Pheno, fill = color)) +
        geom_histogram(binwidth = 0.2, color = "black", boundary = threshold) +
        scale_fill_manual(values = c("Non sélectionnées" = "red", "Sélectionnées" = "blue")) +
        geom_vline(xintercept = threshold, linetype = "dashed", color = "black", size = 1) +
        labs(title = "Sélection massale sur les valeurs phénotypiques",
             x = "Valeurs phénotypiques",
             y = "Fréquence") +
        theme_minimal()
    })
    
    S<-c()
    S[1] <- mean((Zg%*%DGE )[list_sel])
    S[2] <- mean((Zg%*%IGE )[list_sel])
    
    # Genetic gain
    # R=G%*%S
    mus=c(mu[1]+S[1],mu[2]+S[2])
    
    Focal_sel <- sprintf("G%03d", 1:N_geno)
    rep_sel <- sprintf("%03d", 1:N_rep)
    grid <- expand.grid(Row = 1:N_row, Column = 1:N_col)
    
    
    df_sel=mvrnorm(N_geno,mus,G)
    colnames(df_sel)=c("DGE","IGE")
    df_E_sel <- rnorm(n = (N_geno * N_rep), 0, V_env_DGE)
    
    DGE_sel <- df_sel[, 1]
    IGE_sel <- df_sel[, 2]
    
    DATA_sel=expand_grid("Focal"=as.character(paste0("G",sprintf("%03d", 1:N_geno))),"rep"=as.character(sprintf("%03d", 1:N_rep)))
    
    grid=expand_grid("Row"=factor(1:N_row),"Column"=factor(1:N_col))
    grid=grid[sample(1:(N_row*N_col),(N_geno*N_rep)),]
    
    mat_grid=matrix("vide",nrow=N_row,ncol=N_col)
    DATA_sel=cbind(DATA_sel,grid)
    
    for (i in 1:(nrow(mat_grid))){
      for (j in 1:(ncol(mat_grid))){
        if (!is_empty(DATA_sel[(which(DATA_sel$Row==i&DATA_sel$Column==j)),"Focal"])){
          mat_grid[i,j]=DATA_sel[(which(DATA_sel$Row==i&DATA_sel$Column==j)),"Focal"]
        }
      }
    }
    mat_grid[grep(mat_grid,pattern="vide")]=sample(DATA_sel$Focal,length(mat_grid[grep(mat_grid,pattern="vide")]))
    
    matrice_voisin=matrix(0,nrow = N_geno*N_rep,ncol=N_geno,dimnames = list(1:(N_geno*N_rep),unique(DATA_sel$Focal)))
    DATA_sel=cbind(matrice_voisin,DATA_sel,data.frame("vide"=NA))
    
    DATA_sel=voisin_fct_sans_recollage(DATA_sel,mat_grid)
    
    Zg_sel <- model.matrix(~Focal - 1, DATA_sel)
    dimnames(Zg_sel)[[2]] <- paste0("G", sprintf("%03d", 1:N_geno))
    
    Zv_sel <- as.matrix(DATA_sel[, 1:N_geno])
    
    
    Pheno_sel <- Zg_sel %*% DGE_sel + Zv_sel %*% IGE_sel + df_E_sel
    
    
    # Combine the two vectors into a dataframe
    combinedData <- rbind(data.frame(Value = Pheno, Phase = "Avant sélection"),
                          data.frame(Value = Pheno_sel, Phase = "Après sélection"))
    
    mean_before_sel=round(mean(combinedData[combinedData$Phase=="Avant sélection","Value"]),2)
    mean_after_sel=round(mean(combinedData[combinedData$Phase=="Après sélection","Value"]),2)
    
    plotMass_Selection= ggplot(combinedData, aes(x = Value, fill = Phase)) +
      geom_density(alpha = 0.8, adjust = 1.5) +
      geom_vline(aes(xintercept=mean_before_sel),color="red",size=1)+
      geom_vline(aes(xintercept=mean_after_sel),color="blue",size=1)+# Adjustment for smoothing, 'adjust' controls the smoothing
      scale_fill_manual(values = c("Avant sélection" = "red", "Après sélection" = "blue")) +
      labs(x = "Valeurs phénotypiques", y = "Densité") +
      theme_minimal() +
      xlim(-5*var(Pheno),+5*var(Pheno))+
      theme(legend.title = element_blank())+# Remove the legend title
      annotate("text",x=mean_after_sel+1.5,y=0.3,label=paste0('Gain pheno = ', mean_after_sel - mean_before_sel))# Remove the legend title
    
    
    output$plotMass_Selection <- renderPlot({
      plotMass_Selection
    })
    
    
    TABLE_TRUE_sel_I <- data.frame(
      "Effet" = c("DGE", "IGE","Cov_DGE_IGE", "Env_DGE","Pheno"),
      "Variance" = c(var(DGE_sel_I), var(IGE_sel_I), cov(DGE_sel_I,IGE_sel_I),var(df_E_sel_I),var(Pheno_sel_I)),
      "Moyenne"=c(mean(DGE_sel_I),mean(IGE_sel_I),NA,mean(df_E_sel_I),mean(Pheno_sel_I))
    )
    
    output$table_True_sel_IOutput <- renderTable({
      TABLE_TRUE_sel_I
    })
    
    out_data_sel_I<-pivot_wider(TABLE_TRUE_sel_I,values_from = c(2:3),names_from = 1)
    rownames(out_data_sel_I)="After index selection"
    
    
    TABLE_TRUE_sel <- data.frame(
      "Effet" = c("DGE", "IGE","Cov_DGE_IGE", "Env_DGE","Pheno"),
      "Variance" = c(var(DGE_sel), var(IGE_sel), cov(DGE_sel,IGE_sel),var(df_E_sel),var(Pheno_sel)),
      "Moyenne"=c(mean(DGE_sel),mean(IGE_sel),NA,mean(df_E_sel),mean(Pheno_sel))
    )
    
    output$table_True_selOutput <- renderTable({
      TABLE_TRUE_sel
    })
    
    out_data_sel<-pivot_wider(TABLE_TRUE_sel,values_from = c(2:3),names_from = 1)
    rownames(out_data_sel)="After mass selection"
    
    TABLE_gain=data.frame(
      "Selection_type"=c("Mass selection","Index selection"),
      "Gain"=c((mean(Pheno_sel)-mean(Pheno)),(mean(Pheno_sel_I)-mean(Pheno)))
    )
    
    output$TABLE_gain <- renderTable({
      TABLE_gain
    })
    
    outdata=rbind(out_data_pheno,out_data_sel,out_data_sel_I)
    
    output$exportData <- downloadHandler(filename = paste0(input$CSVfilename,".csv"),
                                         content = function(file){
                                           write.csv(x = outdata, file = file)
                                         },
                                         contentType = "text/csv") 
    
    plot_combined=ggarrange(plotMass_Selection,plotIndex_Selection,ncol = 1,nrow = 2)
    output$makePNG <- downloadHandler(filename = paste0(input$PNGfilename,".png"),
                                      content = function(file){
                                        png(filename = file, width = 3500, height = 3500, res = 400)
                                        print(plot_combined)
                                        dev.off()
                                      },
                                      contentType = "image/png")
  })
  
}

# Run the Shiny application
shinyApp(ui = ui, server = server)
