#install.packages("devtools")
library(devtools)
#install_github("nbedelman/quiblR")
library(quiblR)
#install.packages("ggplot2")
#install.packages("ape")
#install.packages("hash")
#install.packages("ggtree")
#install.packages("ggpubr")
#install.packages("dplyr")
library("quiblR")    
library("ggplot2")   
library("ape")       
library("hash")      
library("ggtree")    
library("ggpubr")    
library("dplyr")    

largeSpeciesTree <- read_speciesTree("D:/workspace/QuIBL/alltree.nwk")

largeQuiblOutput <- read_csv_quibl("D:/workspace/QuIBL/dsf3973_results_qulbl.csv")

largeOriginalTrees <- read.tree("D:/workspace/QuIBL/3973_singcopy_gene.tree")

totalTrees <- sum(largeQuiblOutput$count)/length(unique(largeQuiblOutput$triplet))

totalTrees <- sum(largeQuiblOutput$count)/length(unique(largeQuiblOutput$triplet))

largeQuiblOutput <- mutate(largeQuiblOutput,
                           isDiscordant = as.integer(! apply(largeQuiblOutput, 1, isSpeciesTree, sTree=largeSpeciesTree)),
                           isSignificant = as.integer(apply(largeQuiblOutput, 1, testSignificance, threshold=10)),
                           totalIntrogressionFraction=(mixprop2*count*isDiscordant)/totalTrees)
head(largeQuiblOutput)
introgressionSummary <- getIntrogressionSummary(largeQuiblOutput, largeSpeciesTree)
head(introgressionSummary)
summaryMatrix <- ggplot(data = introgressionSummary, aes(tax1, tax2, fill = value))+
  geom_tile(color = "white")+  
  scale_fill_gradient2(low = "white",        
                       high = "#88ADA6",     
                       mid = "#D6ECF0",      
                       na.value = "grey50",  
                       midpoint = max(introgressionSummary$value)/2, 
                       limit = c(0,max(introgressionSummary$value)),  
                       name="Average introgression fraction") + 
  geom_abline(slope = 1, intercept=0)+  
  geom_vline(xintercept=seq(1.5,nrow(introgressionSummary)+0.5,1), alpha=0.6)+  
  geom_hline(yintercept=seq(1.5,nrow(introgressionSummary)+0.5,1), alpha=0.6)+ 
  labs(x="", y="")+  
  theme(panel.grid = element_blank(), 
        legend.position = "none")      
speciesTreeSubset <- ggtree(extractTripletTree(largeSpeciesTree, unique(introgressionSummary$tax1)))
speciesTreeSubset_down <- ggtree(extractTripletTree(largeSpeciesTree,
                                                    unique(introgressionSummary$tax1)))+ coord_flip()
ggarrange(  
  speciesTreeSubset,        
  summaryMatrix,            
  NULL,                     
  speciesTreeSubset_down,   
  ncol = 2,               
  nrow = 2,                
  heights = c(2,1),         
  widths = c(1,2),          
  align = "hv",             
  common.legend = TRUE      
)

project_dir <- "D:/workspace/QuIBL/result"
dir.create(project_dir, showWarnings = FALSE)

#install.packages("svglite")
library(svglite)
ggsave("heatmap.pdf", summaryMatrix, width = 10, height = 8)


