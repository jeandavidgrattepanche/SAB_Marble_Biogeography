#!/usr/bin/env Rscript

library(tidyverse)
library(vegan)

#==============================
# USER PARAMETERS
#==============================
CITY <-  "FHNY"  # "ALL", "FHNY", "LMDC", "MEPA"
PARA <- "site"  # Variable used for point colors

#==============================
# Read metadata
#==============================
meta <- read.delim("/Volumes/JayDiii2SSD/01_Bioinfo_2025/Amplicon/00_PSC/forR/data/SAB_2325baccor_metadata_ME.txt",
                   header = TRUE,
                   sep = "\t",
                   stringsAsFactors = FALSE)
#==============================
# Filter by city
#==============================
if (CITY != "ALL") {
  meta <- meta %>%
    filter(city == CITY)
}
cat("Cities included:", paste(unique(meta$city), collapse = ", "), "\n")
cat("Number of samples:", nrow(meta), "\n")

#==============================
# Convert sampling time to decimal hours
#==============================
meta$Time <- as.POSIXct(meta$time, format="%H:%M", tz="UTC")

meta$Hour <- as.numeric(format(meta$Time, "%H")) +
             as.numeric(format(meta$Time, "%M"))/60

#==============================
# Variables for PCA
#==============================
env <- meta %>%
  select(Hour, AirT, stoneT, RH)

# Remove incomplete rows
keep <- complete.cases(env)
env <- env[keep, ]
meta <- meta[keep, ]

#==============================
# PCA
#==============================
pca <- prcomp(env,
              center = TRUE,
              scale. = TRUE)

#==============================
# Variance explained
#==============================
var.exp <- summary(pca)$importance[2,] * 100
print(round(var.exp,2))

#==============================
# Loadings
#==============================
print(round(pca$rotation,3))

#==============================
# Scores
#==============================
scores <- as.data.frame(pca$x)

## Change "city" below if your column has another name
scores[[PARA]] <- meta[[PARA]]
scores$city <- factor(meta$city)

#==============================
# PCA plot
#==============================
pca_plot <- ggplot(scores,
       aes(PC1, PC2, colour=.data[[PARA]], shape=city)) +
  geom_point(size=3) +
  stat_ellipse(level=0.95) +
  theme_classic(base_size=14) +
  labs(
    x=paste0("PC1 (", round(var.exp[1],1),"%)"),
    y=paste0("PC2 (", round(var.exp[2],1),"%)"))
    
plot(pca_plot)    
#==============================
# fit
#==============================
fit <- envfit(pca$x[,1:2],
              env,
              permutations = 999)

fit
plot(fit)
  