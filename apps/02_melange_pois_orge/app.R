##############################################################################################################
## Edits (e.g., translations): Nicolas Salas, February 2025.
## Peter Bourke, Wageningen University & Research, July 2024.
## Initial version: Luis Reig Qulis (MSc student with P. Bourke)
##############################################################################################################
if(!requireNamespace("shiny", quietly = TRUE)){ install.packages("shiny")}
if(!requireNamespace("AlphaSimR", quietly = TRUE)){ install.packages("AlphaSimR")}
if(!requireNamespace("sommer", quietly = TRUE)){ install.packages("sommer")}
if(!requireNamespace("patchwork", quietly = TRUE)){ install.packages("sommer")}
if(!requireNamespace("ggplot2", quietly = TRUE)){ install.packages("sommer")}
if(!requireNamespace("dplyr", quietly = TRUE)){ install.packages("sommer")}

library(shiny)
library(AlphaSimR)
library(patchwork)
library(sommer)
library(ggplot2)
library(dplyr)

# UI
ui <- fluidPage(
  titlePanel("Sélection pour les mélanges entre le pois et l'orge"),
  sidebarLayout(
    sidebarPanel(
      actionButton("goButton", "Démarrer la simulation"),
      tags$hr(),
      p("Paramètres génétiques du pois :"),
      numericInput("varD_p", "Variance génétique directe du pois (DGE)", value = 0.75),
      numericInput("varI_p", "Variance génétique indirecte du pois (IGE)", value = 0.07),
      sliderInput("h2_Dp", "Héritabilité de l'effet génétique direct du pois", min = 0.01, max = 1, value = 0.7, step = 0.01),
      sliderInput("h2_Ip", "Héritabilité de l'effet génétique indirect du pois", min = 0.01, max = 1, value = 0.3, step = 0.01),
      sliderInput("rho_DI_p", "Corrélation DGE : IGE du pois", min = -1, max = 1, value = -0.5, step = 0.1),
      numericInput("w_p", "Poids économique (€/kg) du pois", value = 1),
      tags$hr(),
      p("Paramètres génétiques de l'orge :"),
      numericInput("varD_b", "Variance génétique directe de l'orge (DGE)", value = 0.75),
      numericInput("varI_b", "Variance génétique indirecte de l'orge (IGE)", value = 0.07),
      sliderInput("h2_Db", "Héritabilité de l'effet génétique direct de l'orge", min = 0.01, max = 1, value = 0.7, step = 0.01),
      sliderInput("h2_Ib", "Héritabilité de l'effet génétique indirect de l'orge", min = 0.01, max = 1, value = 0.3, step = 0.01),
      sliderInput("rho_DI_b", "Corrélation DGE : IGE de l'orge", min = -1, max = 1, value = -0.5, step = 0.1),
      numericInput("w_b", "Poids économique (€/kg) de l'orge", value = 1),
      tags$hr(),
      p("Paramètres sur la stratégie de sélection :"),
      sliderInput("nrep", "Nombre de mélanges dans lesquels un génotype est observé", min = 1, max = 10, value = 5, step = 1),
      sliderInput("p", "Pression de sélection", min = 0.01, max = 1, value = 0.2, step = 0.01),         
      sliderInput("nCrosses", "Nombre de croisements (aléatoires) réalisés par espèce", min = 1, max = 20, value = 12, step = 1),
      sliderInput("nProgeny", "Nombre de descendants par croisement", min = 1, max = 20, value = 5, step = 1),
      sliderInput("SSDgen", "Nombre de cycles de SSD", min = 1, max = 10, value = 5, step = 1),
      sliderInput("nrounds", "Nombre de cycles de sélection récurrente", min = 2, max = 10, value = 3, step = 1),
      tags$hr(),
      p("Options globales :"),
      checkboxInput("setSeed", "Fixer une graine pour la reproductibilité ?", value = FALSE),
      numericInput("seedValue", "Valeur de la graine", value = 2024),
      textInput("PNGfilename", label = "Nom du fichier PNG", value = "output_plot"),
      textInput("CSVfilename", label = "Nom du fichier CSV", value = "output_data"),
      checkboxInput("addStamp", "Ajouter un horodatage au nom du fichier ?", value = TRUE)
    ),
    mainPanel(
      tabsetPanel(type = "tabs",
                  tabPanel("Échantillonnage réduit (Sparse testing)",
                           plotOutput("SparseTesting", width = "100%", height = "2500px")
                  ),
                  tabPanel("Graphiques d'évolution de la variance et de la moyenne des valeurs génétiques", 
                           plotOutput("plotPea"), 
                           plotOutput("plotBarley"),
                           downloadButton("makePNG", label = "Exporter en PNG")),
                  tabPanel("Tableau résumé", 
                           tags$hr(),
                           p("Valeurs génétiques moyennes"),
                           tableOutput("meansTab"),
                           tags$hr(),
                           p("Variances génétiques"),
                           tableOutput("varsTab"),
                           tags$hr(),
                           p("Ressources nécessaires"),
                           tableOutput("resourcesTab"),
                           downloadButton("exportData", label = "Exporter les données")
                  ),
                  tabPanel("Crédits",  
                           h3("Crédits"),  
                           p("Cette application a été développée par Peter Bourke & Luis Reig Qulis de l'université de Wageningen aux Pays-Bas
                             dans le cadre initial de l'école d'été ELLS Dawinian Agriculture."),
                           p("Elle a ensuite été adapté pour la formation Mobidiv par Timothée Flutre & Jemay Salomon (INRAE, GQE Le Moulon) 
                             ainsi que Jacques David & Nicolas SALAS (Institut Agro Montpellier, UMR AGAP).")
                  )
                  
      )
    )
  )
)

# Server
server <- function(input, output) {
  observeEvent(input$goButton, {
    if(input$setSeed) {
      set.seed(input$seedValue)
    }
    
    ## Founder haplotypes for pea
    PeaPop = AlphaSimR::runMacs2(
      # nInd = input$Npea, #founder individuals
      nInd = input$nCrosses*input$nProgeny,
      nChr = 7,
      segSites = 300,
      Ne = 100, #effective population size
      bp = 6.357e+08, #Assumes chromosomes equal length; = 4.45Gb/7
      genLen = 1, #default
      mutRate = 2.5e-08, #default
      histNe = c(1000, 6000, 12000, 32000),
      histGen = c(100, 1000, 10000, 100000),
      inbred = TRUE,
      split = NULL, #default
      ploidy = 2L,
      returnCommand = FALSE, 
      nThreads = NULL
    )
    
    ## Founder haplotypes for barley
    BarleyPop = AlphaSimR::runMacs2(
      # nInd = input$Nbarley, #founder individuals
      nInd = input$nCrosses*input$nProgeny,
      nChr = 7,
      segSites = 300,
      Ne = 100, #effective population size
      bp = 7.571e+08, #Assumes chromosomes equal length; = 5.3Gb/7
      genLen = 1, #default
      mutRate = 2.5e-08, #default
      histNe = c(1000, 6000, 12000, 32000),
      histGen = c(100, 1000, 10000, 100000),
      inbred = TRUE,
      split = NULL, #default
      ploidy = 2L,
      returnCommand = FALSE, 
      nThreads = NULL
    )
    
    ## Create correlation matrix for DGE and IGE, pea
    G_pea <- matrix(c(1,input$rho_DI_p,
                      input$rho_DI_p,1),ncol=2)
    
    ## Define simulation parameters, pea
    SPpea = AlphaSimR::SimParam$new(PeaPop)
    SPpea$restrSegSites(minSnpPerChr = 100, minQtlPerChr = 200, overlap = TRUE) #these could be added as parameters to change also for the shiny
    SPpea$addTraitA(nQtlPerChr = 200, 
                    mean = c(0,0), 
                    var = c(input$varD_p, input$varI_p), # vector of desired genetic variances for one or more traits
                    corA = G_pea, #matrix of correlations between additive effects
                    name = c("D_pea","I_pea"))
    SPpea$setVarE(h2 = c(input$h2_Dp,input$h2_Ip)) #I will add a plot error myself afterwards.. bit of a workaround
    Fpop_pea <- AlphaSimR::newPop(PeaPop, simParam=SPpea)
    
    ## Create correlation matrix for DGE and IGE, barley
    G_barley <- matrix(c(1,input$rho_DI_b,
                         input$rho_DI_b,1),ncol=2)
    
    ## Define simulation parameters, barley
    SPbarley = AlphaSimR::SimParam$new(BarleyPop)
    SPbarley$restrSegSites(minSnpPerChr = 100, minQtlPerChr = 200, overlap = TRUE) #these could be added as parameters to change also for the shiny
    SPbarley$addTraitA(nQtlPerChr = 200, 
                       mean = c(0,0), 
                       var = c(input$varD_b, input$varI_b), # vector of desired genetic variances for one or more traits
                       corA = G_barley, #matrix of correlations between additive effects
                       name = c("D_barley","I_barley"))
    SPbarley$setVarE(h2 = c(input$h2_Db,input$h2_Ib)) #I will add a correlated plot error myself afterwards.. bit of a workaround
    Fpop_barley <- AlphaSimR::newPop(BarleyPop, simParam=SPbarley)
    
    ## Create a data frame to store the mean genetic value of the population for each round:
    meanGs <- data.frame(D_pea = rep(NA,input$nrounds + 1),
                         I_pea = NA,
                         D_barley = NA,
                         I_barley = NA)
    
    ## Add the mean genetic value of the founder population:
    meanGs[1,c("D_pea","I_pea")] <- meanG(Fpop_pea)
    meanGs[1,c("D_barley","I_barley")] <- meanG(Fpop_barley)
    
    ## Create a data frame to store the genetic variance of the population for each round
    varGs <- data.frame(D_pea = rep(NA,input$nrounds + 1),
                        I_pea = NA,
                        D_barley = NA,
                        I_barley = NA)
    
    ## Add the mean genetic value of the founder population:
    varGs[1,c("D_pea","I_pea")] <- diag(varG(Fpop_pea))
    varGs[1,c("D_barley","I_barley")] <- diag(varG(Fpop_barley))
    
    ## Create a data frame to store the resources needed (plots + number of generations per recurrent selection round)
    resources <- data.frame(plots = c(0,rep(NA,input$nrounds)),
                            years = c(0,rep(input$SSDgen/5,input$nrounds)), #assume 5 gens per tear are possible per crop
                            SSD_pots = c(0,rep(input$nCrosses*input$nProgeny*input$SSDgen,input$nrounds))) 
    
    rownames(resources) <- rownames(varGs) <- rownames(meanGs) <- 0:input$nrounds
    
    ## Run first round of testing and selection:
    mu_p = 100 #this is the mean plot yield pea (hard code for now)
    mu_b = 100 #this is the mean plot yield barley (hard code for now)
    fielddata <- generate_fielddata(peapop = Fpop_pea,
                                    barleypop = Fpop_barley,
                                    nrep = input$nrep,
                                    mu_p = mu_p,
                                    mu_b = mu_b)
    assign("fielddata",fielddata,globalenv())
    
    blups <- estimate_BLUPs(peapop = Fpop_pea,
                            barleypop = Fpop_barley,
                            fielddata = fielddata[[1]])
    
    newpops <- select_and_cross(BLUPs = blups,
                                peapop = Fpop_pea,
                                barleypop = Fpop_barley,
                                w_p = input$w_p,
                                w_b = input$w_b,
                                SPpea = SPpea,
                                SPbarley = SPbarley,
                                intensity = input$p, #selection intensity can also be varied
                                nCrosses = input$nCrosses,
                                nProgeny = input$nProgeny,
                                SSDgen = input$SSDgen)
    
    
    ## Add the mean genetic value of the new population:
    meanGs[2,c("D_pea","I_pea")] <- meanG(newpops$pea)
    meanGs[2,c("D_barley","I_barley")] <- meanG(newpops$barley)
    
    ## Add the genetic variance of the new population:
    varGs[2,c("D_pea","I_pea")] <- diag(varG(newpops$pea))
    varGs[2,c("D_barley","I_barley")] <- diag(varG(newpops$barley))
    
    ## Add the resources needed:
    resources[2,"plots"] <- input$nrep*(Fpop_pea@nInd) #for now, only allow a symmetrical scheme
    
    ## Repeat the process for the remaining nrounds - 1:
    
    list_plot_rounds=list(fielddata[[2]])
    
    for(round in 2:input$nrounds){
      fielddata <- generate_fielddata(peapop = newpops$pea,
                                      barleypop = newpops$barley,
                                      nrep = input$nrep,
                                      mu_p = mu_p, #I am not updating this
                                      mu_b = mu_b, #I am not updating this
                                      visualise = TRUE) 
      
      list_plot_rounds[[round]]=fielddata[[2]]
      assign("list_plot_rounds",list_plot_rounds,globalenv())
      ## Record the resources needed:
      resources[round + 1,"plots"] <- input$nrep*(newpops$pea@nInd) 
      
      blups <- estimate_BLUPs(peapop = newpops$pea,
                              barleypop = newpops$barley,
                              fielddata = fielddata[[1]])
      
      newpops <- select_and_cross(BLUPs = blups,
                                  peapop = newpops$pea,
                                  barleypop = newpops$barley,
                                  w_p = input$w_p,
                                  w_b = input$w_b,
                                  SPpea = SPpea,
                                  SPbarley = SPbarley,
                                  intensity = input$p, 
                                  nCrosses = input$nCrosses,
                                  nProgeny = input$nProgeny,
                                  SSDgen = input$SSDgen)
      
      ## Add the mean genetic value of the founder population:
      meanGs[round + 1,c("D_pea","I_pea")] <- meanG(newpops$pea)
      meanGs[round + 1,c("D_barley","I_barley")] <- meanG(newpops$barley)
      
      varGs[round + 1,c("D_pea","I_pea")] <- diag(varG(newpops$pea))
      varGs[round + 1,c("D_barley","I_barley")] <- diag(varG(newpops$barley))
    }
    
    ## Means plots pea
    p1 <- function(){
      plot(NULL, xlim = c(0,input$nrounds), 
           ylim = range(meanGs[,c("D_pea","I_pea")]),
           main = "Valeurs génétiques moyennes du pois",
           xlab = "Cycles de sélections recurrentes",
           ylab = "Gains génétiques",axes=FALSE)
      abline(h = 0,col = "grey42",lty=2)
      axis(1,at = 0:input$nrounds,
           labels = 0:input$nrounds); axis(2);box()
      points(0:input$nrounds, meanGs[,"D_pea"],
             col = "darkgreen",pch = 19)
      lines(0:input$nrounds, meanGs[,"D_pea"],
            col = "darkgreen",pch = 19)
      points(0:input$nrounds, meanGs[,"I_pea"],
             col = "limegreen",pch = 19)
      lines(0:input$nrounds, meanGs[,"I_pea"],
            col = "limegreen",pch = 19)
      legend("topleft",col = c("darkgreen","limegreen"),
             pch = 19, lty = 1, legend = c("DGE","IGE"),bty="n")
    }
    
    ## Variances plot pea
    p2 <- function(){
      plot(NULL, xlim = c(0,input$nrounds), 
           ylim = range(varGs[,c("D_pea","I_pea")]),
           main = "Variances génétiques du pois",
           xlab = "Cycles de sélections recurrentes",
           ylab = "Variances génétiques",axes=FALSE)
      axis(1,at = 0:input$nrounds,
           labels = 0:input$nrounds); axis(2);box()
      points(0:input$nrounds, varGs[,"D_pea"],
             col = "darkgreen",pch = 19)
      lines(0:input$nrounds, varGs[,"D_pea"],
            col = "darkgreen",pch = 19)
      points(0:input$nrounds, varGs[,"I_pea"],
             col = "limegreen",pch = 19)
      lines(0:input$nrounds, varGs[,"I_pea"],
            col = "limegreen",pch = 19)
      legend("topright",col = c("darkgreen","limegreen"),
             pch = 19, lty = 1, legend = c("Direct","Indirect"),
             title = expression(sigma[G]^2),bty="n")
    }
    
    ## Means plot barley
    p3 <- function(){
      plot(NULL, xlim = c(0,input$nrounds), 
           ylim = range(meanGs[,c("D_barley","I_barley")]),
           main = "Valeurs génétiques moyennes de l'orge",
           xlab = "Cycles de sélections recurrentes",
           ylab = "Gains génétiques",axes=FALSE)
      abline(h = 0,col = "grey42",lty = 2)
      axis(1,at = 0:input$nrounds,
           labels = 0:input$nrounds); axis(2);box()
      points(0:input$nrounds, meanGs[,"D_barley"],
             col = "darkblue",pch = 19)
      lines(0:input$nrounds, meanGs[,"D_barley"],
            col = "darkblue",pch = 19)
      points(0:input$nrounds, meanGs[,"I_barley"],
             col = "skyblue",pch = 19)
      lines(0:input$nrounds, meanGs[,"I_barley"],
            col = "skyblue",pch = 19)
      legend("topleft",col = c("darkblue","skyblue"),
             pch = 19, lty = 1, legend = c("DGE","IGE"),bty="n")
    }
    
    ## Variances plot barley
    p4 <- function(){
      plot(NULL, xlim = c(0,input$nrounds), 
           ylim = range(varGs[,c("D_barley","I_barley")]),
           main = "Variances génétiques de l'orge",
           xlab = "Cycles de sélections recurrentes",
           ylab = "Variances génétiques",
           axes=FALSE)
      axis(1,at = 0:input$nrounds,
           labels = 0:input$nrounds); axis(2);box()
      points(0:input$nrounds, varGs[,"D_barley"],
             col = "darkblue",pch = 19)
      lines(0:input$nrounds, varGs[,"D_barley"],
            col = "darkblue",pch = 19)
      points(0:input$nrounds, varGs[,"I_barley"],
             col = "skyblue",pch = 19)
      lines(0:input$nrounds, varGs[,"I_barley"],
            col = "skyblue",pch = 19)
      legend("topright",col = c("darkblue","skyblue"),
             pch = 19, lty = 1, legend = c("Direct","Indirect"),
             title = expression(sigma[G]^2),bty="n")
    }
    
    output$SparseTesting<-renderPlot({
      combined_plot <- wrap_plots(list_plot_rounds,nrow=length(list_plot_rounds),ncol=1)+plot_annotation("Représentation de l'échantillonnage réduit à travers tous les cycles de SSD")
      print(combined_plot)
    })
    
    output$plotPea <- renderPlot({
      par(mfrow = c(1,2),
          mar = c(4,4,2.5,0.5))
      p1(); p3()
    })
    
    output$plotBarley <- renderPlot({
      par(mfrow = c(1,2),
          mar = c(4,4,2.5,0.5))
      p2(); p4()
    })
    
    combine_plots <- function(){
      par(mfrow = c(2,2),
          mar = c(4,4,2.5,0.5))
      p1();p3();p2();p4()
    }
    
    
    
    tme <- ifelse(input$addStamp,format(Sys.time(), "_%b%e_%H:%M:%S_%Y"),"")
    
    output$makePNG <- downloadHandler(filename = paste0(input$PNGfilename, tme,".png"),
                                      content = function(file){
                                        png(filename = file, width = 3500, height = 3500, res = 400)
                                        combine_plots()
                                        dev.off()
                                      },
                                      contentType = "image/png")
    
    # Tabular output
    output$meansTab <- renderTable({
      meanGs
    },rownames = TRUE)
    
    output$varsTab <- renderTable({
      varGs
    },rownames = TRUE)
    
    ## Collect the data for export if required
    outmean <- meanGs
    colnames(outmean) <- paste0("M_",colnames(outmean))
    outvar <- varGs
    colnames(outvar) <- paste0("V_",colnames(outvar))
    outdata <- cbind(outmean,outvar,resources)
    
    ## Sum the resources needed for shiny output:
    resources <- rbind(resources,colSums(resources))
    rownames(resources)[nrow(resources)] <- "Total"
    
    output$resourcesTab <- renderTable({
      resources
    },rownames = TRUE,digits = 0)
    
    output$exportData <- downloadHandler(filename = paste0(input$CSVfilename, tme,".csv"),
                                         content = function(file){
                                           write.csv(x = outdata, file = file)
                                         },
                                         contentType = "text/csv")
    
  })
}

##############################################################################################################
## Some functions needed to run the AlphaSimR simulation for pea and barley mixtures. 
##############################################################################################################
generate_fielddata <- function(peapop,
                               barleypop,
                               nrep,
                               var_e = 1,
                               mu_p,
                               mu_b,
                               visualise = TRUE,
                               seed = NULL){
  
  if(!is.null(seed)) set.seed(seed)
  
  npea = peapop@nInd
  nbarley = barleypop@nInd
  
  combis <- matrix(0, nrow = npea, ncol = nbarley)
  
  if(npea >= nbarley){
    for(i in 1:npea){
      tmp <- i:(i+nrep - 1) %% nbarley
      tmp[tmp == 0] <- nbarley #hackish workaround 
      combis[i,tmp] <- 1
    }
  } else{
    for(i in 1:nbarley){
      tmp <- i:(i+nrep - 1) %% npea
      tmp[tmp == 0] <- npea #hackish workaround 
      combis[tmp,i] <- 1
    }
  }
  # print("combis:")
  # print(paste("nrow", nrow(combis)))
  # print(paste("col", ncol(combis)))
  # print(paste("nrow x ncol", nrow(combis) * ncol(combis)))
  # print(sum(c(combis)))
  
  ## Randomise (twice)
  combis <- combis[sample(1:npea),sample(1:nbarley)]
  combis <- combis[sample(1:npea),sample(1:nbarley)]
  
  rownames(combis) <- peapop@id
  colnames(combis) <- barleypop@id
  # 
  # 
  # if(visualise){
  #   ## Visualise the testing scheme:
  #   plot(NULL, xlim = c(1,nbarley),ylim = c(1,npea+1),
  #        xlab = "Barley", ylab = "Pea")
  # 
  #   for(i in 1:nrow(combis)){
  #     hits <- which(combis[i,] == 1)
  #     rect(xleft = hits,ybottom = i,xright = hits+1,ytop = i+1,col = "navyblue")
  #   }
  #   abline(v=1:(nbarley+1), col = "grey42")
  #   abline(h=1:(npea+1), col = "grey42")
  # }

  # plot=recordPlot()
  df <- expand.grid(Pea = 1:npea, Barley = 1:nbarley) %>%
    dplyr::mutate(Hit = as.vector(combis))
  
  # Créer le graphique
  # plot=ggplot(df, aes(x = Barley, y = Pea)) +
  #   geom_tile(aes(fill = factor(Hit)), color = "grey42") +  # Remplit les cases si Hit = 1
  #   scale_fill_manual(values = c("white", "navyblue")) +  # 0 = blanc, 1 = bleu
  #   labs(x = "Barley", y = "Pea", fill = "Hit") +
  #   theme_minimal() +
  #   theme(panel.grid = element_blank())  # Supprime la grille ggplot par défaut
  plot=ggplot(df, aes(x = Barley, y = Pea)) +
    geom_tile(aes(fill = factor(Hit)), color = "grey42") +  # Remplit les cases si Hit = 1
    scale_fill_manual(values = c("white", "navyblue"), guide = "none") +  # Suppression de la légende
    scale_x_continuous(breaks = 1:nbarley) +  # Afficher tous les ticks X
    scale_y_continuous(breaks = 1:npea) +  # Afficher tous les ticks Y
    labs(x = "Barley", y = "Pea") +
    theme_minimal() +
    theme(panel.grid = element_blank(),
          axis.text.x = element_text(angle = 45))  # Supprime la grille ggplot par défaut
  ## Convert to longform
  combi.lf <- do.call(rbind,lapply(rownames(combis), function(x){
    hits <- colnames(combis)[combis[x,] == 1]
    data.frame(peaID = rep(x, length(hits)),
               barleyID = hits)
  }))
  
  ## Create a data for the field trial:
  fielddata <- data.frame(plot = 1:sum(combis),
                          plot_error = rnorm(nrep*max(npea,nbarley),
                                             mean = 0, sd = sqrt(var_e)),
                          combi.lf)
  
  ## DGE barley
  D_barley <- setNames(barleypop@pheno[,"D_barley"],barleypop@id)
  fielddata$DGE_b <- D_barley[fielddata$barleyID]
  
  ## DGE pea
  D_pea <- setNames(peapop@pheno[,"D_pea"],peapop@id)
  fielddata$DGE_p <- D_pea[fielddata$peaID]
  
  ## IGE barley
  I_barley <- setNames(barleypop@pheno[,"I_barley"],barleypop@id)
  fielddata$IGE_b <- I_barley[fielddata$barleyID]
  
  ## IGE pea
  I_pea <- setNames(peapop@pheno[,"I_pea"],peapop@id)
  fielddata$IGE_p <- I_pea[fielddata$peaID]
  
  ## Generate yields for both pea and barley. pea yield = mu_p + DGE_p + IGE_b + plot_error etc
  fielddata$yield_p <- mu_p + fielddata$plot_error + fielddata$DGE_p + fielddata$IGE_b
  fielddata$yield_b <- mu_b + fielddata$plot_error + fielddata$DGE_b + fielddata$IGE_p
  
  return(list(fielddata,
              plot))
  
}

estimate_BLUPs <- function(peapop,
                           barleypop,
                           fielddata){
  
  ## Run LMM using sommer to estimate the DGE and IGE for both crops:
  LMMresP <- sommer::mmer(fixed = yield_p ~ 1,
                          random= ~ vsr(peaID)+vsr(barleyID),
                          tolParInv = 1, 
                          rcov= ~ units, 
                          data = fielddata,
                          dateWarning = FALSE)
  LMMresB <- sommer::mmer(fixed = yield_b ~ 1,
                          random= ~ vsr(peaID)+vsr(barleyID),
                          tolParInv = 1, 
                          rcov= ~ units, 
                          data = fielddata,
                          dateWarning = FALSE)
  
  ## Extract the BLUPs
  pea_BLUP <- data.frame(id = names(LMMresP$U$`u:peaID`$yield_p),
                         DGE = LMMresP$U$`u:peaID`$yield_p,
                         IGE = LMMresB$U$`u:peaID`$yield_b)
  
  barley_BLUP <- data.frame(id = names(LMMresB$U$`u:barleyID`$yield_b),
                            DGE = LMMresB$U$`u:barleyID`$yield_b,
                            IGE = LMMresP$U$`u:barleyID`$yield_p)
  
  
  ## Reorder to match order in AlphaSim:
  pea_BLUP <- pea_BLUP[match(peapop@id,pea_BLUP$id),]
  barley_BLUP <- barley_BLUP[match(barleypop@id,barley_BLUP$id),]
  
  return(list(pea = pea_BLUP,
              barley = barley_BLUP))
}

select_and_cross <- function(BLUPs,
                             peapop,
                             barleypop,
                             w_p,
                             w_b,
                             SPpea,
                             SPbarley,
                             intensity = 0.2, #selection intensity can also be varied; 0.2 means top 20% selected
                             nCrosses = 25,
                             nProgeny = 20,
                             SSDgen = 6){
  
  if(intensity <= 0 | intensity > 1) stop("Selection intensity must be between 0 and 1!")
  if(SSDgen < 1) stop("Cannot have SSD for less than 1 generation!")
  if(SSDgen <= 4) warning("Suggest to increase the number of generations to at least 5 for SSD!")

  # print("start of select_and_cross:")  
  # print(peapop@nInd)
  # print(peapop@nInd)
  
  ## Calculate selection indices using the BLUPs and weights:
  pea_SI <- w_p*BLUPs$pea$DGE + w_b*BLUPs$pea$IGE
  barley_SI <- w_b*BLUPs$barley$DGE + w_p*BLUPs$barley$IGE
  
  ## perform selection in pea and barley:
  pea.sel <- BLUPs$pea$id[order(pea_SI,decreasing = TRUE)[1:(round(intensity*peapop@nInd))]]
  barley.sel <-BLUPs$barley$id[order(barley_SI,decreasing = TRUE)[1:(round(intensity*barleypop@nInd))]]
  # print(length(pea.sel))
  # print(length(barley.sel))
  
  ## Make a new pop with only these individuals:
  selected_pea <- selectInd(pop = peapop,
                            nInd = round(intensity*peapop@nInd),
                            candidates = pea.sel,
                            simParam = SPpea)
  
  selected_barley <- selectInd(pop = barleypop,
                               nInd = round(intensity*barleypop@nInd),
                               candidates = barley.sel,
                               simParam = SPbarley)
  
  ## Crossing in pea - nCrosses crosses, nProgeny progeny per cross. Then use SSD for SSDgen gens to develop new lines
  newpop_pea <- randCross(pop = selected_pea,
                          nCrosses = nCrosses,
                          nProgeny = nProgeny,
                          simParam = SPpea)
  
  newpop_barley <- randCross(pop = selected_barley,
                             nCrosses = nCrosses,
                             nProgeny = nProgeny,
                             simParam = SPbarley)
  
  ## Use SSD for SSDgen generations:
  ssd_pea <- self(newpop_pea,
                  nProgeny = 1,
                  simParam = SPpea)
  
  ssd_barley <- self(newpop_barley,
                     nProgeny = 1,
                     simParam = SPbarley)
  
  if(SSDgen > 1){
    for(gen in 1:(SSDgen - 1)){
      ssd_pea <- self(ssd_pea, 
                      nProgeny = 1,
                      simParam = SPpea)
      ssd_barley <- self(newpop_barley,
                         nProgeny = 1,
                         simParam = SPbarley)
    }
  }
  
  # print("start of select_and_cross:")  
  # print(ssd_pea@nInd)
  # print(ssd_barley@nInd)
  
  return(list(pea = ssd_pea,
              barley = ssd_barley))
  
}

# Run the Shiny application
shinyApp(ui = ui, server = server)
