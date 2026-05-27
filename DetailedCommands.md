# I. PCA
## 1. Codes for different PCs

```
# Read data
rm(list = ls())
pop <- read.table("C:/Users/smadionn/Documents/labelsEur10ExtraEur_neu.txt", header = FALSE, sep = ",", strip.white = TRUE, stringsAsFactors = FALSE)
cov_file <- "C:/Users/smadionn/Documents/outputEur10Eurlow.cov"
C <- as.matrix(read.table(cov_file))
e <- eigen(C)
```

 
```
# Calculate PC variance
variance <- e$values / sum(e$values) * 100
```
```
# Extract the part between first and last underscore from file for title

file_key <- gsub("output|\\.cov", "", basename(cov_file))
```
```
# each extracted file_key from covariance Matrix gets a vector of population names

file_group_map <- list(
  "EURlow"  = c("Europe_low_coverage"),
  "ALL30" = c("Europe 55x", "Europe 7x", "Intermedius 22x"),
  "30bamf" = c("Europe 55x", "Europe 7x", "Intermedius 22x"),
  "Eur10"    = c("Europe_high_coverage"),
  "Eur10Intermeed" = c("Europe 55x","Intermedius 22x"),
  "Intermeed" = c("Intermedius"),
  "EURlowIntermed" = c("Europe 7x","Intermedius 22x"),
  "Eur10Eurlow" = c("Europe 55x", "Europe 7x"),
  "EU10_10_ALL" = c("Europe 5.5x", "Europe 7x", "Intermedius 22x"),
  "EU10_1_ALL" = c("Europe 0.5x", "Europe 7x", "Intermedius 22x"),
  "EU10_50_ALL" = c("Europe 27x", "Europe 7x", "Intermedius 22x"),
  "ExtraEur_10_ALL" = c("Europe 55x", "Europe 0.7x", "Intermedius 22x"),
  "ExtraEur_1_ALL" = c("Europe 55x", "Europe 0.07x", "Intermedius 22x"),
  "ExtraEur_50_ALL" = c("Europe 55x", "Europe 3.5x", "Intermedius 22x"),
  "Intermedius_10_ALL" = c("Europe 55x", "Europe 7x", "Intermedius 2x"),
  "Intermedius_50_ALL" = c("Europe 55x", "Europe 7x", "Intermedius 15x"),
  "Intermedius_1_ALL" = c("Europe 55x", "Europe 7x", "Intermedius 0.2x"),
  "Intermedius_7_ALL" = c("Europe 55x", "Europe 7x", "Intermedius 1.5x"),
  "Intermedius_EU10"  = c("Europe 55x", "Intermedius 22x"),
  "Intermedius_Eurlow"  = c("Europe 7x", "Intermedius 22x"),
  "Intermedius_1x_EU10"  = c("Europe 55x", "Intermedius 0.2x"),
  "Intermedius_10x_EU10"  = c("Europe 55x", "Intermedius 2x"),
  "Intermedius_50x_EU10"  = c("Europe 55x", "Intermedius 15x"),
  "EU10_10x_Intermedius" = c("Europe 5.5x","Intermedius 22x"),
  "EU10_1x_Intermedius" = c("Europe 0.5x","Intermedius 22x"),
  "EU10_50x_Intermedius" = c("Europe 27x","Intermedius 22x"),
  "Eurlow_10x_Intermedius" = c("Europe 0.7x","Intermedius 22x"),
  "Eurlow_50x_Intermedius" = c("Europe 3.5x","Intermedius 22x"),
  "Eurlow_1x_Intermedius" = c("Europe 0.07x","Intermedius 22x"),
  "Intermedius_10x_Eurlow" = c("Europe 7x","Intermedius 2x"),
  "Intermedius_50x_Eurlow" = c("Europe 7x","Intermedius 15x"),
  "Intermedius_1x_Eurlow" = c("Europe 7x","Intermedius 0.2x"),
  "Intermedius_5_ALL" = c("Europe 55x", "Europe 7x", "Intermedius 1.5x"),
  "Intermedius_down4_ALL" = c("Europe_high_coverage", "Europe_low_coverage", "Intermedius_4%_coverage"),
  "Intermedius_4x_EU10"  = c("Europe_high_coverage", "Intermedius_4%_coverage"),
  "Intermedius_4x_Eurlow" = c("Europe_low_coverage","Intermedius_4%_coverage"),
  "Intermedius_5x_EU10"  = c("Europe_high_coverage", "Intermedius_5%_coverage"),
  "Intermedius_3x_EU10"  = c("Europe_high_coverage", "Intermedius_3%_coverage"),
  "Intermedius_down1_ALL_snp4"  = c("Europe_high_coverage", "Europe_low_coverage", "Intermedius_coverage_1%_snp4"),
  "Intermedius_down1_ALL_snp8"  = c("Europe_high_coverage", "Europe_low_coverage", "Intermedius_coverage_1%_snp8"),
  "combined30_ref" = c("Europe_high_coverage", "Europe_low_coverage", "Intermedius"),
  "Intermedius_down1_ALL_filter" = c("Europe_high_coverage", "Europe_low_coverage", "Intermedius_1%_coverage"),
  "Intermedius_25x_EU10_10x" = c("Europe 5x", "Intermedius 5x"),
  "Intermedius_3x_EU10_1x" = c("Europe 0.5x", "Intermedius 0.6x"),
  "genolikeALL30_same_5x" = c("Europe 5x","Europe 7x","Intermedius 5x" )
)
#pop[, pop_col] <- trimws(as.character(pop[, pop_col]))

```
```

# Search from list above which match to file_key and save in variable

groups_to_keep <- file_group_map[[file_key]]

```
```
#  Keep only the rows in pop which column 3 matches groups_to_keep


pop <- pop[pop[,3] %in% groups_to_keep, ]

#pop <- pop[pop[, pop_col] %in% groups_to_keep, ]
```
```
# Ensure covariance matrix has matching rownames


if (is.null(rownames(C))) {
  rownames(C) <- pop[1:nrow(C), 1]
}

group_vector <- pop[,3]
unique_groups <- unique(group_vector)
number_groups <- length(unique_groups)
```
```
# Define colors

all_colours <- c("#0072B2","#E69F00","#009E73")
group_colours <- setNames(all_colours[1:number_groups], unique_groups)
col_vector <- group_colours[group_vector]

```
```
# Optional: print pdf

#pdf_name <- paste0("PCA_24",file_key, ".pdf")
result_pdf <- paste0("C:/Users/smadionn/Documents/PCA_plot_", file_key,".pdf" )
pdf(result_pdf, width = 10, height = 7)


#pdf("C:/Users/smadionn/Documents/PCA_24_Eur10I.pdf", width = 10, height = 7)
par(mar = c(6, 4, 4, 14), xpd = TRUE, family = "serif")

xlim_wide <- range(e$vectors[,1]) + c(-0.02, 0.02)

#PCs <- 2:6

#for (i in PCs) {
  #plot(e$vectors[, c(1, i)],
       #col = col_vector,
       #pch = 16,
       #xlab = paste0("PC1 (", round(variance[1], 2), "%)"),
       #ylab = paste0("PC", i, " (", round(variance[i], 2), "%)"),
      # cex = 1,
       #xlim = xlim_wide)
png(paste0("C:/Users/smadionn/Documents/PC1_PC2_4.03_", file_key, ".png"), width = 8, height = 5, units = "in", res = 300)

par(mar = c(6, 4, 4, 14), xpd = TRUE, family = "serif")
xlim_wide <- range(e$vectors[,1]) + c(-0.02, 0.02)

plot(e$vectors[, c(1,2)],
     col = col_vector,
     pch = 16,
     xlab = paste0("PC1 (", round(variance[1], 2), "%)"),
     ylab = paste0("PC2 (", round(variance[2], 2), "%)"),
     cex = 1.2,
     xlim = xlim_wide)


% Optional: add text to data points

#text(e$vectors[, 1], # X-coordinates (PC1)
   #  e$vectors[, 2], # Y-coordinates (PC2)
    # labels = pop[,1], # Individual IDs from the first column of the filtered pop data
    # pos = 4, # Place text to the right of the point
    # cex = 0.5, # Small text size to minimize overlap
    # col = col_vector) # Optionally color the text the same as the point

 
  #=============
  # Legend
  #=============
  legend(x = par("usr")[2]+ 0.02, y = par("usr")[4],
         legend = names(group_colours),
         col = group_colours,
         pch = 16,
         title = "Population",
         cex = 1.2)
  
dev.off()
```
```
# Save in png format
#=============
png(paste0("C:/Users/smadionn/Documents/PC3_PC4_4.03_", file_key, ".png"), width = 8, height = 5, units = "in", res = 300)

par(mar = c(6, 4, 4, 14), xpd = TRUE, family = "serif")
xlim_wide <- range(e$vectors[,1]) + c(-0.02, 0.02)

plot(e$vectors[, c(3,4)],
     col = col_vector,
     pch = 16,
     xlab = paste0("PC3 (", round(variance[3], 2), "%)"),
     ylab = paste0("PC4 (", round(variance[4], 2), "%)"),
       cex = 1.2,
xlim = range(e$vectors[,3]) + c(-0.02, 0.02),
ylim = range(e$vectors[,4]) + c(-0.02, 0.02))

#text(e$vectors[, 3], # X-coordinates (PC1)
    # e$vectors[, 4], # Y-coordinates (PC2)
    # labels = pop[,1], # Individual IDs from the first column of the filtered pop data
     #pos = 4, # Place text to the right of the point
     #cex = 0.5, # Small text size to minimize overlap
    # col = col_vector) # Optionally color the text the same as the point


legend(x = par("usr")[2]+ 0.02, y = par("usr")[4],
       legend = names(group_colours),
       col = group_colours,
       pch = 16,
       title = "Population",
       cex = 1.2)       

dev.off()

png(paste0("C:/Users/smadionn/Documents/PC5_PC6_4.03_", file_key, ".png"), width = 8, height = 5, units = "in", res = 300)

par(mar = c(6, 4, 4, 14), xpd = TRUE, family = "serif")
xlim_wide <- range(e$vectors[,1]) + c(-0.02, 0.02)

plot(e$vectors[, c(5, 6)],
     col = col_vector,
     pch = 16,
     xlab = paste0("PC5 (", round(variance[5], 2), "%)"),
     ylab = paste0("PC6 (", round(variance[6], 2), "%)"),
     cex = 1,
     xlim = range(e$vectors[,5]) + c(-0.02, 0.02),
     ylim = range(e$vectors[,6]) + c(-0.02, 0.02))

#text(e$vectors[, 5], # X-coordinates (PC1)
    # e$vectors[, 6], # Y-coordinates (PC2)
     #labels = pop[,1], # Individual IDs from the first column of the filtered pop data
     #pos = 4, # Place text to the right of the point
    # cex = 0.5, # Small text size to minimize overlap
    # col = col_vector) # Optionally color the text the same as the point


legend(x = par("usr")[2]+ 0.02, y = par("usr")[4],
       legend = names(group_colours),
       col = group_colours,
       pch = 16,
       title = "Population",
       cex = 1.2)
dev.off()   
dev.off()
```
## 2. PCmaps for PC1 to PC6
```
# Load data

cov_file <- "C:/Users/smadionn/Documents/output30bamf.cov"
C <- as.matrix(read.table(cov_file))
eig <- eigen(C)
geo_pos <- 1:nrow(C)
```
```

# Load labels for population names

pop_path <- "C:/Users/smadionn/Documents/labels_ALL30_neu.txt"
pop_labels <- read.table(pop_path, header = FALSE, stringsAsFactors = FALSE)$V1
full_names <- read.table(pop_path, header = FALSE, stringsAsFactors = FALSE)$V2
```
```
# Extract filename

file_raw <- basename(cov_file)

filekey <- gsub("\\.cov$", "", file_raw)
leg_names <- switch(filekey,
                    "output30bamf"        = c("Europe 55x", "Europe 7x", "Intermedius 22x"),
                    "outputIntermedius_10_ALL"    = c("Europe 55x", "Europe 7x", "Intermedius 2x"),
                    "outputIntermedius_50_ALL" = c("Europe 55x", "Europe 7x", "Intermedius 15x"),
                    "outputIntermedius_1_ALL" = c("Europe 55x", "Europe 7x", "Intermedius 0.2x"),
                    "outputEur10EurLow"  = c("Europe 55x", "Europe 7x"),
                    "outputIntermedius_EU10" = c("Europe 55x", "Intermedius 22x"),
                    "outputIntermedius_Eurlow" = c("Europe 7x", "Intermedius 22x"),
                    "outputIntermedius_1x_EU10" = c("Europe 55x", "Intermedius 0.2x"),
                    "outputIntermedius_10x_EU10" = c("Europe 55x", "Intermedius 2x"),
                    "outputIntermedius_50x_EU10" = c("Europe 55x", "Intermedius 15x"),
                    "outputIntermedius_1x_Eurlow" = c("Europe 7x", "Intermedius 0.2x"),
                    "outputIntermedius_10x_Eurlow" = c("Europe 7x", "Intermedius 2x"),
                    "outputIntermedius_50x_Eurlow" = c("Europe 7x", "Intermedius 15x"),
                    "outputEU10_10x_Intermedius" = c("Europe 5.5x", "Intermedius 22x"),
                    "outputEU10_50x_Intermedius" = c("Europe 27x", "Intermedius 22x"),
                    "outputEU10_1x_Intermedius" = c("Europe 0.5x", "Intermedius 22x"),
                    "outputEurlow_10x_Intermedius" = c("Europe 0.7x", "Intermedius 22x"),
                    "outputEurlow_1x_Intermedius" = c("Europe 0.07x", "Intermedius 22x"),
                    "outputEurlow_50x_Intermedius" = c("Europe 3.5x", "Intermedius 22x"),
                    "outputEU10_10_ALL" = c("Europe 5.5x","Europe 7x", "Intermedius 22x"),
                    "outputEU10_50_ALL" = c("Europe 27x", "Europe 7x","Intermedius 22x"),
                    "outputEU10_1_ALL" = c("Europe 0.5x","Europe 7x", "Intermedius 22x"),
                    
                   
                    c("Unbekannt A", "Unbekannt B", "Unbekannt C")
                  
)
```
```
# Assign colors

pop_cols <- rep("grey50", length(full_names)) 


pop_cols[grepl("EU", full_names)]  <- "#0072B2"


pop_cols[grepl("Eu", full_names)]  <- "#E69F00"


pop_cols[grepl("int", full_names)] <- "#009E73"

```
```

# Calculate variation and assign to PCs

PCs <- eig$vectors
var_explained <- eig$values / sum(eig$values)
```
```

# Create plot

n_pc <- 6
png(paste0("PCmapsColours_6.03", filekey, ".png"), width = 1500, height = 580, res = 150)
par(mfrow = c(1, n_pc), mar = c(4, 4, 3, 1), oma = c(6, 0, 0, 0), family = "serif") 

for (i in 1:n_pc) {
  plot(geo_pos, PCs[, i], type = "l", lwd = 1, col = "grey85",
       xlab = "Individual", ylab = paste("PC", i),
       main = paste0("PC", i, "\n(", round(100 * var_explained[i], 1), "%)"), cex.main = 1.3,    
       cex.lab = 1.2,      # Achsenbeschriftung etwas größer
       cex.axis = 1.1)
  
  points(geo_pos, PCs[, i], pch = 16, col = pop_cols, cex = 1.2)
  abline(h = 0, lty = 2, col = "grey60")
}

legend(
  x = grconvertX(0.5, from = "ndc"), 
  y = grconvertY(0.12, from = "ndc"), 
  xjust = 0.5,                       
  legend = leg_names,                
  col = c("#0072B2", "#E69F00", "#009E73"), 
  pch = 16, 
  horiz = TRUE,                      
  cex = 1.4,                         
  bty = "n",                         
  xpd = NA                           
) 

dev.off()
```
## 3. PCmaps PC1/PC2 for 2 populations
```
# Load data

cov_file <- "C:/Users/smadionn/Documents/outputIntermedius_7_ALL.cov"
C <- as.matrix(read.table(cov_file))
eig <- eigen(C)
geo_pos <- 1:nrow(C)
```
```

# Load labels for population names

pop_path <- "C:/Users/smadionn/Documents/labels_Inter_5%_neu.txt"
pop_labels <- read.table(pop_path, header = FALSE, stringsAsFactors = FALSE)$V1
full_names <- read.table(pop_path, header = FALSE, stringsAsFactors = FALSE)$V2
```
```
# Extract filename

file_raw <- basename(cov_file)
filekey <- gsub("\\.cov$", "", file_raw)
leg_names <- switch(filekey,
                    "output30bamf"        = c("Europe 55x", "Europe 7x", "Intermedius 22x"),
                    "outputIntermedius_10_ALL"    = c("Europe 55x", "Europe 7x", "Intermedius 2x"),
                    "outputIntermedius_50_ALL" = c("Europe 55x", "Europe 7x", "Intermedius 15x"),
                    "outputIntermedius_1_ALL" = c("Europe 55x", "Europe 7x", "Intermedius 0.2x"),
                    "outputEur10EurLow"  = c("Europe 55x", "Europe 7x"),
                    "outputIntermedius_EU10" = c("Europe 55x", "Intermedius 22x"),
                    "outputIntermedius_Eurlow" = c("Europe 7x", "Intermedius 22x"),
                    "outputIntermedius_1x_EU10" = c("Europe 55x", "Intermedius 0.2x"),
                    "outputIntermedius_10x_EU10" = c("Europe 55x", "Intermedius 2x"),
                    "outputIntermedius_50x_EU10" = c("Europe 55x", "Intermedius 15x"),
                    "outputIntermedius_1x_Eurlow" = c("Europe 7x", "Intermedius 0.2x"),
                    "outputIntermedius_10x_Eurlow" = c("Europe 7x", "Intermedius 2x"),
                    "outputIntermedius_50x_Eurlow" = c("Europe 7x", "Intermedius 15x"),
                    "outputEU10_10x_Intermedius" = c("Europe 5.5x", "Intermedius 22x"),
                    "outputEU10_50x_Intermedius" = c("Europe 27x", "Intermedius 22x"),
                    "outputEU10_1x_Intermedius" = c("Europe 0.5x", "Intermedius 22x"),
                    "outputEurlow_10x_Intermedius" = c("Europe 0.7x", "Intermedius 22x"),
                    "outputEurlow_1x_Intermedius" = c("Europe 0.07x", "Intermedius 22x"),
                    "outputEurlow_50x_Intermedius" = c("Europe 3.5x", "Intermedius 22x"),
                    "outputEU10_10_ALL" = c("Europe 5.5x","Europe 7x", "Intermedius 22x"),
                    "outputEU10_50_ALL" = c("Europe 27x", "Europe 7x","Intermedius 22x"),
                    "outputEU10_1_ALL" = c("Europe 0.5x","Europe 7x", "Intermedius 22x"),
                    "outputIntermedius_7_ALL" = c("Europe 55x", "Europe 7x", "Intermedius 1.5x"),
                    "Intermedius_25x_EU10_10x" = c("Europe 5x", "Intermedius 5x"),
                    "Intermedius_3x_EU10_1x" = c("Europe 0.5x", "Intermedius 0.6x"),
      
                    c("Unbekannt A", "Unbekannt B", "Unbekannt C")
                  
)

```
```

# Assign colors


pop_cols <- rep("grey50", length(full_names)) 


has_EU <- any(grepl("EU", full_names))
if(has_EU) pop_cols[grepl("EU", full_names)] <- "#0072B2"


has_Eu_small <- any(grepl("Eu", full_names))
if(has_Eu_small) pop_cols[grepl("Eu", full_names)] <- "#E69F00"


has_int <- any(grepl("int", full_names))
if(has_int) pop_cols[grepl("int", full_names)] <- "#009E73"

#=============
# Create list for legends
#=============
leg_names <- c()
leg_colors <- c()

if(has_EU) {
  leg_names <- c(leg_names, "Europe low-coverage")
  leg_colors <- c(leg_colors, "#0072B2")
}
if(has_Eu_small) {
  leg_names <- c(leg_names, "Europe high-coverage")
  leg_colors <- c(leg_colors, "#E69F00")
}
if(has_int) {
  leg_names <- c(leg_names, "Intermedius")
  leg_colors <- c(leg_colors, "#009E73")
}
```
```

# Calculate variation and assign to PCs

PCs <- eig$vectors
var_explained <- eig$values / sum(eig$values)
```
```
# Create plot

n_pc <- 6

png(paste0("PCmapsColours_Pc1_PC2_6.03", filekey, ".png"), width = 800, height = 650, res = 150)
par(
  mfrow = c(1, 2),
  mar = c(4.5, 4, 3, 1),
  oma = c(3.5, 0, 0, 0),
  family = "serif"
)
```
```
# Choose PC number (e.g. here PC1 and PC2)

for (i in 1:2) {
  plot(geo_pos, PCs[, i], type = "l", lwd = 1, col = "grey85",
       xlab = "Individual", ylab = paste("PC", i),
       main = paste0("PC", i, "\n(", round(100 * var_explained[i], 1), "%)"),
       cex.main = 1.1,     # Größe des Titels
       cex.lab = 1.1)
  
  points(geo_pos, PCs[, i], pch = 16, col = pop_cols, cex = 1.2)
  abline(h = 0, lty = 2, col = "grey60")
}

legend(
  x = grconvertX(0.5, "ndc"),
  y = grconvertY(0.08, "ndc"),
  xjust = 0.5,
  legend = leg_names,      
  col = leg_colors,        
  pch = 16,
  horiz = TRUE,
  cex = 0.9,
  bty = "n",
  xpd = NA  
)

dev.off()
```
## 4. PCmaps PC1/PC2 for 3 populations
```
# Load data

cov_file <- "C:/Users/smadionn/Documents/outputIntermedius_7_ALL.cov"
C <- as.matrix(read.table(cov_file))
eig <- eigen(C)
geo_pos <- 1:nrow(C)
```
```
# Load labels for population names

pop_path <- "C:/Users/smadionn/Documents/labels_Inter_5%_neu.txt"
pop_labels <- read.table(pop_path, header = FALSE, stringsAsFactors = FALSE)$V1
full_names <- read.table(pop_path, header = FALSE, stringsAsFactors = FALSE)$V2
```
```
# Extract filename

file_raw <- basename(cov_file)
filekey <- gsub("\\.cov$", "", file_raw)
leg_names <- switch(filekey,
                    "output30bamf"        = c("Europe 55x", "Europe 7x", "Intermedius 22x"),
                    "outputIntermedius_10_ALL"    = c("Europe 55x", "Europe 7x", "Intermedius 2x"),
                    "outputIntermedius_50_ALL" = c("Europe 55x", "Europe 7x", "Intermedius 15x"),
                    "outputIntermedius_1_ALL" = c("Europe 55x", "Europe 7x", "Intermedius 0.2x"),
                    "outputEur10EurLow"  = c("Europe 55x", "Europe 7x"),
                    "outputIntermedius_EU10" = c("Europe 55x", "Intermedius 22x"),
                    "outputIntermedius_Eurlow" = c("Europe 7x", "Intermedius 22x"),
                    "outputIntermedius_1x_EU10" = c("Europe 55x", "Intermedius 0.2x"),
                    "outputIntermedius_10x_EU10" = c("Europe 55x", "Intermedius 2x"),
                    "outputIntermedius_50x_EU10" = c("Europe 55x", "Intermedius 15x"),
                    "outputIntermedius_1x_Eurlow" = c("Europe 7x", "Intermedius 0.2x"),
                    "outputIntermedius_10x_Eurlow" = c("Europe 7x", "Intermedius 2x"),
                    "outputIntermedius_50x_Eurlow" = c("Europe 7x", "Intermedius 15x"),
                    "outputEU10_10x_Intermedius" = c("Europe 5.5x", "Intermedius 22x"),
                    "outputEU10_50x_Intermedius" = c("Europe 27x", "Intermedius 22x"),
                    "outputEU10_1x_Intermedius" = c("Europe 0.5x", "Intermedius 22x"),
                    "outputEurlow_10x_Intermedius" = c("Europe 0.7x", "Intermedius 22x"),
                    "outputEurlow_1x_Intermedius" = c("Europe 0.07x", "Intermedius 22x"),
                    "outputEurlow_50x_Intermedius" = c("Europe 3.5x", "Intermedius 22x"),
                    "outputEU10_10_ALL" = c("Europe 5.5x","Europe 7x", "Intermedius 22x"),
                    "outputEU10_50_ALL" = c("Europe 27x", "Europe 7x","Intermedius 22x"),
                    "outputEU10_1_ALL" = c("Europe 0.5x","Europe 7x", "Intermedius 22x"),
                    "outputIntermedius_7_ALL" = c("Europe 55x", "Europe 7x", "Intermedius 1.5x"),
                    "Intermedius_25x_EU10_10x" = c("Europe 5x", "Intermedius 5x"),
                    "Intermedius_3x_EU10_1x" = c("Europe 0.5x", "Intermedius 0.6x"),
      
                    c("Unbekannt A", "Unbekannt B", "Unbekannt C")
                  
)

```
```
# Assign colors


pop_cols <- rep("grey50", length(full_names)) 


has_EU <- any(grepl("EU", full_names))
if(has_EU) pop_cols[grepl("EU", full_names)] <- "#0072B2"


has_Eu_small <- any(grepl("Eu", full_names))
if(has_Eu_small) pop_cols[grepl("Eu", full_names)] <- "#E69F00"


has_int <- any(grepl("int", full_names))
if(has_int) pop_cols[grepl("int", full_names)] <- "#009E73"
```
```
# Create list for legends

leg_names <- c()
leg_colors <- c()

if(has_EU) {
  leg_names <- c(leg_names, "Europe low-coverage")
  leg_colors <- c(leg_colors, "#0072B2")
}
if(has_Eu_small) {
  leg_names <- c(leg_names, "Europe high-coverage")
  leg_colors <- c(leg_colors, "#E69F00")
}
if(has_int) {
  leg_names <- c(leg_names, "Intermedius")
  leg_colors <- c(leg_colors, "#009E73")
}
```
```
# Calculate variation and assign to PCs

PCs <- eig$vectors
var_explained <- eig$values / sum(eig$values)
```
```
# Create plot

n_pc <- 6

png(paste0("PCmapsColours_Pc1_PC2_6.03", filekey, ".png"), width = 800, height = 650, res = 150)
par(
  mfrow = c(1, 2),
  mar = c(4.5, 4, 3, 1),
  oma = c(3.5, 0, 0, 0),
  family = "serif"
)
```
```
# Choose PC number (e.g. here PC1 and PC2)

for (i in 1:2) {
  plot(geo_pos, PCs[, i], type = "l", lwd = 1, col = "grey85",
       xlab = "Individual", ylab = paste("PC", i),
       main = paste0("PC", i, "\n(", round(100 * var_explained[i], 1), "%)"),
       cex.main = 1.1,     # Größe des Titels
       cex.lab = 1.1)
  
  points(geo_pos, PCs[, i], pch = 16, col = pop_cols, cex = 1.2)
  abline(h = 0, lty = 2, col = "grey60")
}

legend(
  x = grconvertX(0.5, "ndc"),
  y = grconvertY(0.08, "ndc"),
  xjust = 0.5,
  legend = leg_names,      
  col = leg_colors,        
  pch = 16,
  horiz = TRUE,
  cex = 0.9,
  bty = "n",
  xpd = NA  
)

dev.off()
```
# II. Admixture

## 1. NGSadmix plot
```
# Load data
rm(list = ls())

library(ggplot2)
library(tidyr)
library(dplyr)

pop <- read.table("labels1.txt", as.is = TRUE, fill = TRUE, header = FALSE)
q   <- read.table("K_3_run_10_inter10.qopt")

admix_data <- as.data.frame(q) %>%
  mutate(
    #=============
    # First column for individual names
    #=============
      Ind = pop[,1], 
    #=============
    # Second column for populations
    #=============
      Pop = pop[,2]   
    ) %>%

```
```
# Identify population

  mutate(Pop = case_when(
    grepl("Eu", Pop) ~ "Europe 55x coverage",   
    grepl("EU", Pop) ~ "Europe 7x coverage",
    grepl("int", Pop) ~ "Intermedius", 
    TRUE              ~ as.character(Pop) 
  )) %>%
 
  pivot_longer(
    cols = starts_with("V"), 
    names_to = "Cluster", 
    values_to = "Admixture"
  )
```
```
# Create plot

p <- ggplot(admix_data, aes(x = Ind, y = Admixture, fill = Cluster)) +
```
```
# Choose automatic colors pallete

  scale_fill_brewer(palette = "Pastel1") +


  geom_bar(stat = "identity", width = 1, color = "black", linewidth = 0.1) +
  facet_grid(~Pop, scales = "free_x", space = "free_x") +
  ```
```
# Optional: chose colors optionally
  #scale_fill_manual(values = c("V1"="#009E73", "V2"="#E69F00", "V3"="#0072B2")) +
  
  labs(y = "Admixture Proportions", x = NULL) +
  scale_x_discrete(expand = c(0, 0)) + 
  scale_y_continuous(expand = c(0, 0)) +
  
  theme_minimal(base_size = 20, base_family = "serif") +
  
  theme(
    axis.text.x = element_text(
      angle = 90, 
      hjust = 1, 
      vjust = 0.5, 
      size = 12, 
      color = "black",
      margin = margin(t = -5) 
    ),
    
    
    plot.margin = unit(c(1, 1, 1, 1), "cm"),
    axis.ticks.x = element_line(linewidth = 0.2),
    # -------------------------------------------
    
    strip.background = element_rect(fill = "gray80", color = "black"),
    strip.text = element_text(face = "bold", size = 17),
    legend.position = "none",
    panel.spacing = unit(0, "lines"),
    panel.grid = element_blank()
  )
```
```
# Save plot

ggsave("NGSadmix_plot_K3_inter10_6.03.png", plot = p, width = 12, height = 6, dpi = 300)
```
## 2. Evanno method: calculate L, Lprime, Ldouble, deltaK
```
library(ggplot2)
library(dplyr)
library(tidyr)


# Define list of files corresponding to coverage

file_list <- list(
  "1.5x" = "C:/Users/smadionn/Documents/likelihood_results_inter5.txt",
  "2x"   = "C:/Users/smadionn/Documents/likelihood_results_inter10.txt",
  "0.2x"   = "C:/Users/smadionn/Documents/likelihood_results_inter1.txt",
  "22x" = "C:/Users/smadionn/Documents/likelihood_results_ALL30.txt"
)


all_l_prime_data <- data.frame()


# Loop for processinf data from files

for (label in names(file_list)) {
  
  # Read data
  
  current_data <- read.table(file_list[[label]], header = FALSE, sep = ",", dec = ".")
 
  # Extract K-values und Likelihood-Matrix
 
  K_values <- as.numeric(current_data$V1)
  L_matrix <- as.matrix(sapply(current_data[, -1], as.numeric)) 
  
 
  # Calculate Mean L(K) 
  
  mean_LK <- rowMeans(L_matrix)
  
  
  # Calculate L'(K)
  
  L_prime_values <- diff(mean_LK)
  
  
  # Calculate SD for L'(K)
  
  Lprime_matrix <- L_matrix[-1, ] - L_matrix[-nrow(L_matrix), ]
  sd_Lprime <- apply(Lprime_matrix, 1, sd)

  
  # Save in dataframe
  
  temp_df <- data.frame(
    K = K_values[-1], # Startet bei K=2
    L_prime = L_prime_values,
    SD_L_prime = sd_Lprime,
    Dataset = label # Spalte zur Unterscheidung im Plot
  )
  
  all_l_prime_data <- rbind(all_l_prime_data, temp_df)
}


# Define order for legend

desired_order <- c("22x", "2x", "1.5x", "0.2x")
all_l_prime_data$Dataset <- factor(all_l_prime_data$Dataset, 
                                   levels = desired_order)

=
# Prepare plot

style_multi_plot <- function(p) {
  p + 
    geom_line(linewidth = 0.8) + 
    geom_point(size = 3) +
   # geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") + 
    scale_x_continuous(breaks = seq(min(all_l_prime_data$K), max(all_l_prime_data$K), by = 1)) +
    labs(x = "K", y = "L'(K) ± SD", color = "Coverage") +
    theme_minimal() +
    theme(
      axis.line = element_line(color = "black", linewidth = 0.8),
      axis.text = element_text(size = 12, color = "black"),
      axis.title = element_text(size = 14, face = "bold"),
      panel.grid.major = element_blank(), 
      panel.grid.minor = element_blank(),
      legend.position = "top" 
    )
}


# Create plot

p_combined <- ggplot(all_l_prime_data, aes(x = K, y = L_prime, color = Dataset, group = Dataset)) +
  geom_errorbar(aes(ymin = L_prime - SD_L_prime, ymax = L_prime + SD_L_prime), 
                width = 0.2, alpha = 0.6)

p_combined <- style_multi_plot(p_combined)


print(p_combined)


# Save plot

 ggsave("C:/Users/smadionn/Documents/Combined_Lprime_Plot.png", plot = p_combined, width = 8, height = 6, dpi = 300)
```
# III. SFS
## 1. folded spectra
```
rm(list = ls())
library(ggplot2)
library(dplyr)


# Load data

sfs_raw <- scan("C:/Users/smadionn/Documents/out_EurExtra_fold.sfs")
sfs_raw2 <- scan("C:/Users/smadionn/Documents/out_Eur10_fold.sfs")


# Define SFS bins

n_bins <- length(sfs_raw)
n_bins2 <- length(sfs_raw2)

sfs_values <- sfs_raw[2:11] 
sfs_values2 <- sfs_raw2[2:11]


# Save in dataframe

df_sfs <- data.frame(
  Allele_Frequency_Bin = 1:length(sfs_values),
  Count = sfs_values
)

df_sfs2 <- data.frame(
  Allele_Frequency_Bin = 1:length(sfs_values2),
  Count = sfs_values2
)



# Calculate proportion

df_sfs$Proportion <- df_sfs$Count / sum(df_sfs$Count)
df_sfs2$Proportion <- df_sfs2$Count / sum(df_sfs2$Count)



#combined_df <- rbind(df_sfs, df_sfs2)

df_all <- bind_rows(
  df_sfs %>% mutate(Pop = "Europe 7x coverage"),
  df_sfs2 %>% mutate(Pop = "Europe 55x coverage"), 
  
)


# Create plot

p <- ggplot(df_all, aes(x = factor(Allele_Frequency_Bin), y = Proportion, fill = Pop)) +
  
  geom_col(position = position_dodge(preserve = "single"), width = 0.7) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.05)) +
  
# Define colors

  scale_fill_manual(values = c(
    'Europe 7x coverage' = 'lightblue', 
    'Europe 55x coverage' = 'blue' 
  )) +
  
  
  theme_minimal(base_size = 14) +
  theme(
    axis.line = element_line(color = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_text(color = "black", family = "serif"), # Sicherstellung für Achsen
    text = element_text(family = "serif"),
  ) +
  labs(x = "Allele Frequency", y = "Proportion", fill = 'Population')

print(p)


# Save plot

ggsave("SFS_Plot_2pop_EU_4.03.png", plot = p, width = 8, height = 5, dpi = 300)
```
## 2. Folded spectra: 3 general populations
```
 rm(list = ls())
library(ggplot2)
library(dplyr)


# Load data

sfs_raw2 <- scan("C:/Users/smadionn/Documents/out_Eur10_fold.sfs")
sfs_raw <- scan("C:/Users/smadionn/Documents/out_EU10_10x_fold.sfs")
sfs_raw3 <- scan("C:/Users/smadionn/Documents/out_EU10_1x_fold.sfs")


# Define SFS bins

n_bins <- length(sfs_raw)
n_bins2 <- length(sfs_raw2)
n_bins3 <- length(sfs_raw3)

sfs_values <- sfs_raw[2:11] 
sfs_values2 <- sfs_raw2[2:11]
sfs_values3 <- sfs_raw3[2:11]


# Save in dataframe

df_sfs <- data.frame(
  Allele_Frequency_Bin = 1:length(sfs_values),
  Count = sfs_values
)

df_sfs2 <- data.frame(
  Allele_Frequency_Bin = 1:length(sfs_values2),
  Count = sfs_values2
)

df_sfs3 <- data.frame(
  Allele_Frequency_Bin = 1:length(sfs_values3),
  Count = sfs_values3
)



# Calculate proportion

df_sfs$Proportion <- df_sfs$Count / sum(df_sfs$Count)
df_sfs2$Proportion <- df_sfs2$Count / sum(df_sfs2$Count)
df_sfs3$Proportion <- df_sfs3$Count / sum(df_sfs3$Count)



#combined_df <- rbind(df_sfs, df_sfs2)

df_all <- bind_rows(
  df_sfs %>% mutate(Pop = "Europe 55x coverage"),
  df_sfs2 %>% mutate(Pop = "Europe 5x coverage"),
  df_sfs3 %>% mutate(Pop = "Europe 0.5x coverage")
  
)


# Create plot

p <- ggplot(df_all, aes(x = factor(Allele_Frequency_Bin), y = Proportion, fill = Pop)) +

  geom_col(position = position_dodge(preserve = "single"), width = 0.7) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.05)) +

  
  # Define colors
  
  scale_fill_manual(values = c(
    'Europe 55x coverage' = 'blue', 
    'Europe 5x coverage' = 'lightblue',
    'Europe 0.5x coverage' = 'pink'
    
  )) +
 
  theme_minimal(base_size = 14) +
  theme(
    axis.line = element_line(color = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_text(color = "black", family = "serif"), 
    text = element_text(family = "serif")
  ) +
  labs(x = "Allele Frequency", y = "Proportion", fill = 'Population')

print(p)


#print(sfs_plot)


# Save in png format

ggsave("SFS_Plot_EUR10_downsampled_4.03.png", plot = p, width = 8, height = 5, dpi = 300)
```
## 3. Folded spectra: 3 European populations 
```
rm(list = ls())
library(ggplot2)
library(dplyr)


# Load data

sfs_raw2 <- scan("C:/Users/smadionn/Documents/out_Eur10_fold.sfs")
sfs_raw <- scan("C:/Users/smadionn/Documents/out_EU10_10x_fold.sfs")
sfs_raw3 <- scan("C:/Users/smadionn/Documents/out_EU10_1x_fold.sfs")


# Define SFS bins

n_bins <- length(sfs_raw)
n_bins2 <- length(sfs_raw2)
n_bins3 <- length(sfs_raw3)

sfs_values <- sfs_raw[2:11] 
sfs_values2 <- sfs_raw2[2:11]
sfs_values3 <- sfs_raw3[2:11]


# Save in dataframe

df_sfs <- data.frame(
  Allele_Frequency_Bin = 1:length(sfs_values),
  Count = sfs_values
)

df_sfs2 <- data.frame(
  Allele_Frequency_Bin = 1:length(sfs_values2),
  Count = sfs_values2
)

df_sfs3 <- data.frame(
  Allele_Frequency_Bin = 1:length(sfs_values3),
  Count = sfs_values3
)



# Calculate proportion

df_sfs$Proportion <- df_sfs$Count / sum(df_sfs$Count)
df_sfs2$Proportion <- df_sfs2$Count / sum(df_sfs2$Count)
df_sfs3$Proportion <- df_sfs3$Count / sum(df_sfs3$Count)



#combined_df <- rbind(df_sfs, df_sfs2)

df_all <- bind_rows(
  df_sfs %>% mutate(Pop = "Europe 55x coverage"),
  df_sfs2 %>% mutate(Pop = "Europe 5x coverage"),
  df_sfs3 %>% mutate(Pop = "Europe 0.5x coverage")
  
)


# Create plot

p <- ggplot(df_all, aes(x = factor(Allele_Frequency_Bin), y = Proportion, fill = Pop)) +

  geom_col(position = position_dodge(preserve = "single"), width = 0.7) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.05)) +

  
  # Define colors
 
  scale_fill_manual(values = c(
    'Europe 55x coverage' = 'blue', 
    'Europe 5x coverage' = 'lightblue',
    'Europe 0.5x coverage' = 'pink'
    
  )) +
 
  theme_minimal(base_size = 14) +
  theme(
    axis.line = element_line(color = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_text(color = "black", family = "serif"), 
    text = element_text(family = "serif")
  ) +
  labs(x = "Allele Frequency", y = "Proportion", fill = 'Population')

print(p)


#print(sfs_plot)


# Save in png format

ggsave("SFS_Plot_EUR10_downsampled_4.03.png", plot = p, width = 8, height = 5, dpi = 300)
```
## 4. Folded spectra: Intermedius population
```
rm(list = ls())
library(ggplot2)
library(dplyr)


# Load data

sfs_raw2 <- scan("C:/Users/smadionn/Documents/out_Eur10_fold.sfs")
sfs_raw <- scan("C:/Users/smadionn/Documents/out_EU10_10x_fold.sfs")
sfs_raw3 <- scan("C:/Users/smadionn/Documents/out_EU10_1x_fold.sfs")


# Define SFS bins

n_bins <- length(sfs_raw)
n_bins2 <- length(sfs_raw2)
n_bins3 <- length(sfs_raw3)

sfs_values <- sfs_raw[2:11] 
sfs_values2 <- sfs_raw2[2:11]
sfs_values3 <- sfs_raw3[2:11]


# Save in dataframe

df_sfs <- data.frame(
  Allele_Frequency_Bin = 1:length(sfs_values),
  Count = sfs_values
)

df_sfs2 <- data.frame(
  Allele_Frequency_Bin = 1:length(sfs_values2),
  Count = sfs_values2
)

df_sfs3 <- data.frame(
  Allele_Frequency_Bin = 1:length(sfs_values3),
  Count = sfs_values3
)



# Calculate proportion

df_sfs$Proportion <- df_sfs$Count / sum(df_sfs$Count)
df_sfs2$Proportion <- df_sfs2$Count / sum(df_sfs2$Count)
df_sfs3$Proportion <- df_sfs3$Count / sum(df_sfs3$Count)



#combined_df <- rbind(df_sfs, df_sfs2)

df_all <- bind_rows(
  df_sfs %>% mutate(Pop = "Europe 55x coverage"),
  df_sfs2 %>% mutate(Pop = "Europe 5x coverage"),
  df_sfs3 %>% mutate(Pop = "Europe 0.5x coverage")
  
)


# Create plot

p <- ggplot(df_all, aes(x = factor(Allele_Frequency_Bin), y = Proportion, fill = Pop)) +

  geom_col(position = position_dodge(preserve = "single"), width = 0.7) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.05)) +

  
  # Define colors
 
  scale_fill_manual(values = c(
    'Europe 55x coverage' = 'blue', 
    'Europe 5x coverage' = 'lightblue',
    'Europe 0.5x coverage' = 'pink'
    
  )) +
 
  theme_minimal(base_size = 14) +
  theme(
    axis.line = element_line(color = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_text(color = "black", family = "serif"), 
    text = element_text(family = "serif")
  ) +
  labs(x = "Allele Frequency", y = "Proportion", fill = 'Population')

print(p)


#print(sfs_plot)


# Save in png format

ggsave("SFS_Plot_EUR10_downsampled_4.03.png", plot = p, width = 8, height = 5, dpi = 300)
```
# IV. FST
## 1. FST Bar plots
```
library(ggplot2)


# Create list of files with corresponding coverage

file_map <- list(
  "22x" = "output_EurExtra_Intermedius.txt", 
  "2x"   = "output_EurExtra_Intermedius_10x.txt",
  "1.5x"   = "output_EurExtra_Intermedius_5x.txt",
  "0.2x"  = "output_EurExtra_Intermedius_1x.txt"
)


# Loop through list to obtain Fst value

all_data_list <- list()

for (cov_label in names(file_map)) {
  file_path <- file_map[[cov_label]]
  temp_data <- read.table(file_path, header = TRUE)
  df_summary <- data.frame(
    coverage = cov_label,
    fst_value = temp_data$Nsites
  )
  
  all_data_list[[cov_label]] <- df_summary
}


# Combine extracted data about Fst value and coverage

master_df <- do.call(rbind, all_data_list)


# Save to txt file

write.table(master_df, "Manual_Master_Fst.txt", sep="\t", row.names=FALSE, quote=FALSE)


# Define x.axis

master_df$coverage <- factor(master_df$coverage, levels = c("22x", "2x", "1.5x", "0.2x"))


# Create the boxplot

p <- ggplot(master_df, aes(x = coverage, y = fst_value, fill = coverage)) +
  geom_boxplot(outlier.shape = 1, width = 0.5, alpha = 0.7) +

# Line for true Fst value

  geom_hline(yintercept = mean(master_df$fst_value[master_df$coverage == "22x"], na.rm=TRUE), 
             color = "red", linetype = "dashed", size = 0.8) +
  scale_fill_manual(values = c("darkolivegreen2", "darkolivegreen3", "darkolivegreen4", "darkolivegreen")) +
  theme_bw() +
  labs(
    x = "Coverage",
    y = expression(F[ST])
  ) +
  theme_classic(base_size = 16, base_family = "serif") +
  theme(
    legend.position = "none",               # Keine Legende
    axis.text = element_text(color = "black"), 
    axis.line = element_line(color = "black"),               
    axis.title = element_text(family = "serif")                
  )
   

# Save plot to png format


ggsave(filename = "Fst_coverage_comparison_4.03_Eur10.png", 
       plot = p, 
       width = 7,      # Width in inches
       height = 5,     # Height in inches
       dpi = 300)      # High resolution for printing
```
## 2. FST 99,9 quantile
```
library(dplyr) 
library(ggplot2)

# Extract files

data_file <- "C:/Users/smadionn/Documents/output_Eur10_Intermedius.txt" 

# Read data


# Extract the part between first and last underscore from file for title

file_key <- sub("^[^_]*_(.*)\\.[^.]+$", "\\1", file_base)

if (file_key == "EurExtra_Intermedius_5x") {
  # Spezieller Titel für den Fall, dass file_key "5x" ist
  plot_title <- "Europe low coverage vs. Intermedius 1.5x coverage (winSize = 500kb)"
} else if (file_key == "EurExtra_Intermedius_1x") {
  plot_title <- "Europe low coverage vs. Intermedius 0.3x coverage (winSize = 500kb)"
} else if (file_key == "EurExtra_Intermedius_10x") {
  plot_title <- "Europe low coverage vs. Intermedius 3x coverage (winSize = 500kb)"
} else if (file_key == "Eur10_Intermedius_1x") {
  plot_title <- "Europe high coverage vs. Intermedius 0.3x coverage (winSize = 500kb)"
} else if (file_key == "Eur10_Intermedius_10x") {
  plot_title <- "Europe high coverage vs. Intermedius 3x coverage (winSize = 500kb)"
}  else if (file_key == "Eur10_Intermedius_5x") {
  # Spezieller Titel für den Fall, dass file_key "5x" ist
  plot_title <- "Europe high coverage vs. Intermedius 1.5x coverage (winSize = 500kb)"
} else if (file_key == "EurExtra_Intermedius") {
  plot_title <- "Europe low coverage vs. Intermedius (winSize = 500kb)"
} else if (file_key == "Eur10_Intermedius_25x") {
  plot_title <- "Europe high-coverage 5x vs. Intermedius 5x coverage (winSize = 500kb)"
} else if (file_key == "Eur10_Intermedius_normal_feb") {
  plot_title <- "Europe high-coverage 55x vs. Intermedius 22x coverage(feb) (winSize = 500kb)"
} else if (file_key == "Eur10_Intermedius_normal_3x_800kb") {
  plot_title <- "Europe high-coverage 0.5x vs. Intermedius 0.6x coverage(feb) (winSize = 800kb)"
} else if (file_key == "Eur10_Intermedius_normal_3x_1mb") {
  plot_title <- "Europe high-coverage 0.5x vs. Intermedius 0.6x coverage(feb) (winSize = 1Mb)"
} else if (file_key == "Eur10_Intermedius_chr10") {
  plot_title <- "Europe 55x vs. Intermedius 22x coverage on chr10 (winSize = 500kb)" 
} else {
  # Standardtitel für alle anderen Fälle
  plot_title <- "Europe high coverage vs. Intermedius (winSize = 500kb)"
 
}

# Change name

input_data <- input_data %>%


  # Change name of the columns

  rename(chr = 1, start = 2, midPos = 3, wFST = 4) %>%
  mutate(
    
    # Erase blank space and chromosome names in characters
    
    chr = trimws(as.character(chr)),
    wFST = ifelse(is.infinite(wFST), NA, wFST)
  ) %>%

 
  # Erase all Fst values with NA
 
  filter(!is.na(wFST))

print("HEAD der bereinigten Eingabedaten (Input Data):")
print(head(input_data))


FST_COL <- "wFST" 


# Extract Fst values

fst_values_clean <- input_data[[FST_COL]]


# Calculate 99th percentile 

fst_threshold_99 <- quantile(fst_values_clean, 0.99)
fst_mean <- mean(fst_values_clean, na.rm = TRUE) 

print(paste("--- Analyse-Zusammenfassung ---"))
print(paste("Gesamtzahl der Windows (bereinigt):", length(fst_values_clean)))
print(paste("Der Schwellenwert für das Top 1% Fst (P99) ist:", round(fst_threshold_99, 6)))
print(paste("---------------------------------"))


# Filter the top 1% data, which achieved or exceeded the value

top_1_percent_windows <- input_data %>%
  filter(wFST >= fst_threshold_99)

print(paste("Anzahl der Windows im Top 1% (Outlier):", nrow(top_1_percent_windows)))

print("HEAD der Top 1% Outlier-Windows (Selektionskandidaten):")
print(head(top_1_percent_windows))

# Save in table
# write.table(top_1_percent_windows, 
   #         "top_1_percent_wFST_outliers.txt", 
   #         sep="\t", 
    #        quote=FALSE, 
     #       row.names=FALSE)


# Plot data

manhattan_plot <- ggplot(input_data, aes(x = start, y = wFST, color = as.factor(chr))) +
  geom_point(size = 1.5, alpha = 0.8) +
  scale_color_manual(values = rep(c("grey50", "grey70"), length(unique(input_data$chr)))) +

  
  # Mean value line
 

  geom_hline(yintercept = fst_mean, linetype = "solid", color = "blue", linewidth = 0.8) +

  
  # 99th percentile line
 
  geom_hline(yintercept = fst_threshold_99, linetype = "dashed", color = "darkred", linewidth = 0.8) +


  # Highlight TOP 1%
  
  geom_point(data = top_1_percent_windows, 
             aes(x = start, y = wFST), 
             color = "red", 
             size = 2) +

  scale_y_continuous(
    limits = c(0, 0.4), # Beispiel: Fester Bereich von 0 bis 0.5
    expand = c(0, 0)
  ) + 
  labs(
    x = "Genomic Position",
    y = expression(F[ST]) # Letzte Tilde entfernt
  ) +

 
  # Theme of plot
 
  theme_minimal(base_size = 20, base_family = "serif") + 
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1),
  )

print(manhattan_plot) 


# Save table
 
write.table(top_1_percent_windows, 
             paste("top_1_percent_wFST_outliers", "_", file_key, ".txt"), 
             sep="\t", 
             quote=FALSE, 
             row.names=FALSE)


# Save plot in png format

output_filename <- paste0("plot_FST_99,9quantile_9.03_", "_", file_key, ".png")
ggsave(output_filename, plot = manhattan_plot, width = 12, height = 7, units = "in")
```
# V. Coverage
## 1. Circo plot
```
rm(list = ls())
 library(circlize)


# Load data

   df <- read.table("C:/Users/smadionn/Documents/mean_depth_Europe1055_genomewide_normal.txt", col.names = c("Chr", "Start", "End", "MeanDepth"))
  
     
     # Calculate log10 in dataset
     
     df$LogDepth <- log10(df$MeanDepth + 1)
     
       # Chromosome lengths
       chr_len <- aggregate(End ~ Chr, df, max)
       
         # 1. Prepare Colors
         n_chr <- nrow(chr_len)
         my_colors <- rainbow(n_chr, s = 0.8, v = 0.8) 
         names(my_colors) <- chr_len$Chr
         
           # 2. Open the Image File
           png("circos_coverage_EU10_normal.png", width = 2400, height = 2400, res = 300)
         
           # 3. Set Parameters
           circos.clear()
         circos.par(
           start.degree = 90,
            gap.degree = 2,
         track.margin = c(0.01, 0.01),
             cell.padding = c(0, 0, 0, 0),
             # INCREASE these slightly to give the labels room to breathe
               canvas.xlim = c(-1.3, 1.3),  
             canvas.ylim = c(-1.3, 1.3)
           )
         
           # 4. Initialize
           circos.initialize(
               factors = chr_len$Chr,
               xlim = cbind(rep(0, nrow(chr_len)), chr_len$End)
             )
         
           
        circos.track(
             ylim = c(0, 1),
             track.height = 0.08,
             bg.border = NA,
             panel.fun = function(x, y) {
                 circos.text(
                     CELL_META$xcenter, 
                     1.5, 
                     CELL_META$sector.index, 
                     facing = "clockwise", 
                     niceFacing = TRUE, 
                     cex = 0.7,
                     col = my_colors[CELL_META$sector.index]
                   )
               }
           )
         
        circos.track(
             ylim = c(0, 1),
             track.height = 0.03,
             bg.border = "black",
             panel.fun = function(x, y) {
                 circos.rect(CELL_META$xlim[1], 0, CELL_META$xlim[2], 1, 
                                               col = my_colors[CELL_META$sector.index])
               }
           )
         
           
         circos.track(
             ylim = range(df$LogDepth), 
             track.height = 0.4,
             bg.border = "grey90",
             panel.fun = function(x, y) {
                 chr = CELL_META$sector.index
                 d = df[df$Chr == chr, ]
                 current_color <- my_colors[chr]
                 
                   circos.lines(d$Start, d$LogDepth, col = current_color, area = TRUE)
               
                  # --- IMPROVED Y-AXIS ---
                   #if(CELL_META$sector.numeric.index == 1) {
                     #circos.yaxis(
                      # side = "left", 
                      # at = c(0, 1, 2, 3), 
                      # labels = c("0", "10", "100", "1000"), 
                      # labels.cex = 0.4,      # Smaller text helps avoid collisions
                       #labels.niceFacing = FALSE, 
                       #tick.length = convert_x(0.5, "mm") # Shorten ticks so labels move left
                     #)
                   #}
                 }
           )
         # 5. Finalize and Save
           dev.off()
           circos.clear()
```
# Neutrality Statistics
## 1. Theta pi and W for Europe
```
rm(list = ls())
library(ggplot2)
library(tidyr)
library(dplyr)

# Data Processing
file_map <- list(
  "55x"   = "theta_Eur10_folded.thetasWindow.gz.pestPG",
  "5x"  = "theta_EU10_10x_folded.thetasWindow.gz.pestPG",
  "0.5x"  = "theta_EU10_1x_folded.thetasWindow.gz.pestPG",
  "7x"    = "theta_EurExtra_folded.thetasWindow.gz.pestPG",
  "0.7x"  = "theta_EurExtra_10x_folded.thetasWindow.gz.pestPG",
  "0.07x"  = "theta_EurExtra_1x_folded.thetasWindow.gz.pestPG"
)


all_data_list <- list()

for (cov_label in names(file_map)) {
  file_path <- file_map[[cov_label]]
  temp_data <- read.table(file_path, header = TRUE, sep = "\t", quote = "", 
                          comment.char = "", check.names = FALSE, stringsAsFactors = FALSE)
  
  if(all(c("tP", "tW") %in% colnames(temp_data))) {
    pop_label <- if(cov_label %in% c("55x", "5x", "0.5x")) "Europe high coverage" else "Europe low coverage"
    
    df_cov <- temp_data %>%
      select(tP, tW) %>%
      mutate(coverage = cov_label,
             population = pop_label) %>%
      pivot_longer(cols = c(tP, tW), names_to = "metric", values_to = "value") %>%
      # Create a unique group for coloring: e.g., "Europe_tP"
      mutate(fill_group = paste(population, metric, sep = "_"))
    
    all_data_list[[cov_label]] <- df_cov
  }
}

master_thetas <- bind_rows(all_data_list)
master_thetas$coverage <- factor(master_thetas$coverage, levels = c("55x", "5x", "0.5x", "7x", "0.7x", "0.07x"))

# Plotting with specific Green and Yellow shades
p_thetas <- ggplot(master_thetas, aes(x = coverage, y = value, fill = fill_group)) +
  geom_boxplot(outlier.shape = 1, width = 0.7, position = position_dodge(0.8)) +
  
  # Manual color mapping
  scale_fill_manual(
    values = c(
      "Europe high coverage_tP"       = "darkolivegreen3", # Dark Green
      "Europe high coverage_tW"       = "darkolivegreen4", # Light Green
      "Europe low coverage_tP" = "lightgoldenrod2",      # Dark Yellow/Gold
      "Europe low coverage_tW" = "goldenrod3"  # Light Yellow
    ),
    # Cleaning up the labels for the legend
    labels = c(
      "Europe high coverage_tP"       = expression(paste("Europe high-coverage (", hat(theta)[pi], ")")), 
      "Europe high coverage_tW"       = expression(paste("Europe high-coverage (", hat(theta)[W], ")")),
      "Europe low coverage_tP" = expression(paste("Europe low-coverage (", hat(theta)[pi], ")")), 
      "Europe low coverage_tW" = expression(paste("Europe low-coverage (", hat(theta)[W], ")"))
    )
  ) +
  
  theme_classic(base_size = 16, base_family = "serif") +
  theme(
    axis.line = element_line(color = "black"),
    legend.position = "right",
    legend.title = element_blank()
  ) +
  labs(
       x = "Coverage", 
       y = "Value")

print(p_thetas)

ggsave(
  filename = "pi_watterson_Comparison_Plot_europe_17.04.png", 
  plot = p_thetas, 
  width = 10, 
  height = 6, 
  dpi = 300
)
```
## 2. Pi, watterson Intermedius
```
library(ggplot2)
library(tidyr)
library(dplyr)


file_map <- list(
  "22x"   = "theta_Intermedius_folded.thetasWindow.gz.pestPG",
  "5x"    = "theta_Intermedius_20_folded.thetasWindow.gz.pestPG",
  "2x"    = "theta_Intermedius_10x_folded.thetasWindow.gz.pestPG",
  "1.5x"  = "theta_Intermedius_5x_folded.thetasWindow.gz.pestPG",
  "0.2x"  = "theta_Intermedius_1x_folded.thetasWindow.gz.pestPG"
)

all_metrics_list <- list()

for (cov_label in names(file_map)) {
  file_path <- file_map[[cov_label]]
  temp_data <- read.table(file_path, header = TRUE,
                          sep = "\t",          # or sep = "" if whitespace-separated
                          quote = "",          # do not interpret quotes
                          comment.char = "",   # do not drop comment lines
                          check.names = FALSE, # do not change column names
                          stringsAsFactors = FALSE
  )
  colnames(temp_data)
  # Identify columns for Pi and Watterson's Theta
  # Adjust these names if your file uses "tP" for pi or "tW" for theta
  pi_col <- grep("tP", names(temp_data), value = TRUE)[1]
  theta_col <- grep("tW", names(temp_data), value = TRUE)[1]
  
  
  print(cov_label)
  print(names(temp_data))
  # Create a clean data frame for this coverage level
  df_cov <- data.frame(
    coverage = rep(cov_label, nrow(temp_data)),
    tP = as.numeric(temp_data$tP),
    tW = as.numeric(temp_data$tW)
  )
  
  all_metrics_list[[cov_label]] <- df_cov
}


master_diversity <- do.call(rbind, all_metrics_list) %>%
  pivot_longer(cols = c(tP, tW), 
               names_to = "Metric", 
               values_to = "Value")


master_diversity$coverage <- factor(master_diversity$coverage, 
                                    levels = c("22x", "5x","2x", "1.5x", "0.2x"))
p_div <- ggplot(master_diversity, aes(x = coverage, y = Value, fill = Metric)) +
  geom_boxplot(outlier.shape = 1, width = 0.7, position = position_dodge(0.8)) +
  scale_fill_manual(
    values = c("tP" = "darkolivegreen2", "tW" = "darkolivegreen4"),
    labels = c("tP" = expression(hat(theta)[pi]), "tW" = expression(hat(theta)[W]))
  ) +
  theme_classic(base_size = 16, base_family = "serif") +
  theme(
    axis.line = element_line(color = "black"),
    legend.position = "top",
    legend.key.size = unit(0.8, "lines"),   # smaller box
    legend.spacing.x = unit(0.05, "lines")   # less space between box and label
  ) +
  labs(x = "Coverage", y = "Value")


print(p_div)

ggsave(filename = "Diversity_Comparison_Plot_17.04.png", 
       plot = p_div, 
       width = 8,      # Width in inches
       height = 6,     # Height in inches
       dpi = 300)      # High resolution for quality
    
```
## 3. Tajima's D Comparison
```
library(ggplot2)
library(tidyr)
library(dplyr)


# Define list of files corresponding to coverage

file_map <- list(
  "55x"   = "theta_Eur10_folded.thetasWindow.gz.pestPG",
  "5x"  = "theta_EU10_10x_folded.thetasWindow.gz.pestPG",
  "0.5x"  = "theta_EU10_1x_folded.thetasWindow.gz.pestPG",
  "7x"    = "theta_EurExtra_folded.thetasWindow.gz.pestPG",
  "0.7x"  = "theta_EurExtra_10x_folded.thetasWindow.gz.pestPG",
  "0.07x"  = "theta_EurExtra_1x_folded.thetasWindow.gz.pestPG"
)



all_tajima_list <- list()

for (cov_label in names(file_map)) {
  file_path <- file_map[[cov_label]]
  

# Read data  

  temp_data <- read.table(file_path, header = TRUE,
                          sep = "\t", 
                          quote = "", 
                          comment.char = "", 
                          check.names = FALSE, 
                          stringsAsFactors = FALSE)
  
  
  # Tajima column exists and is numeric
  
  if("Tajima" %in% colnames(temp_data)) {
    pop_label <- if(cov_label %in% c("55x", "5x", "0.5x")) "Europe 55x" else "Europe 7x"
    df_cov <- data.frame(
      coverage = cov_label,
      Tajima = as.numeric(temp_data$Tajima),
      population = pop_label
    )
    all_tajima_list[[cov_label]] <- df_cov
  }
}

master_tajima <- do.call(rbind, all_tajima_list)
master_tajima$coverage <- factor(master_tajima$coverage, levels = c("55x", "5x", "0.5x", "7x", "0.7x", "0.07x"))


# Create plot

p_tajima <- ggplot(master_tajima, aes(x = coverage, y = Tajima, fill = population)) +
  geom_boxplot(outlier.shape = 1, width = 0.5) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red", linewidth = 0.8) +
  

# Define colors

  scale_fill_manual(values = c("Europe 55x" = "darkolivegreen3", 
                               "Europe 7x" = "lightgoldenrod2")) +
  
  theme_classic(base_size = 16, base_family = "serif") +
  theme(
    axis.line = element_line(color = "black"),
    panel.border = element_blank(),
    legend.position = "right",           # Enable the legend
    legend.title = element_text(face="bold")
  ) +
  labs(
       x = "Coverage", 
       y = "Tajima's D",
       fill = "Population")        # Label for the legend

print(p_tajima)

# Save plot

ggsave(filename = "Tajima_D_Comparison_Europe_downsampled_4.03.png", 
       plot = p_tajima, 
       width = 7, height = 5, dpi = 300)
```
## 4. Tajima's D combined coverage highlights
  ```         
rm(list = ls())

library(ggplot2)
library(patchwork) 
library(dplyr)


# Read data

df_cov <- read.table("C:/Users/smadionn/Documents/mean_depth_inter_chr10_normal.txt", col.names = c("Chr", "Start", "End", "MeanDepth"))
df_cov$LogDepth <- log10(df_cov$MeanDepth + 1)


# Define spike according to you (e.g. adjust to 0.995 or 0.99)

flexible_threshold <- quantile(df_cov$LogDepth, 0.996, na.rm = TRUE)


# Reduce width of spikes

rect_width <- 5e5 

spikes <- df_cov %>%
  filter(LogDepth > flexible_threshold) %>%
  mutate(
    xmin = Start - rect_width / 2,
    xmax = Start + rect_width / 2
  ) %>%
  arrange(Start) %>%

  
  # Group overlapping or nearby highlight rectangles
  
  mutate(group = cumsum(c(1, diff(Start) > rect_width))) %>%
  group_by(group) %>%
  summarise(
    xmin = min(xmin),
    xmax = max(xmax),
    .groups = "drop"
  )


# Load Tajima data

filepath <- "theta_Intermedius_chr10_folded.thetasWindow.gz.pestPG"
my_theta_data <- read.delim(filepath, header = TRUE, sep = "\t")
x_limits <- range(df_cov$Start, na.rm = TRUE)
coord_cartesian(xlim = x_limits, expand = FALSE)


#  Plot: log-coverage

p1 <- ggplot() +
  geom_rect(
    data = spikes,
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
    fill = "salmon1",
    alpha = 0.3
  ) +
  geom_line(
    data = df_cov,
    aes(x = Start, y = LogDepth),
    color = "black",
    linewidth = 0.4
  ) +
  labs(y = "Log10 Coverage") +
 
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15)) 
  ) +
  coord_cartesian(
    xlim = x_limits,
    expand = FALSE
  ) +
  theme_minimal(base_family = "serif", base_size = 15) + 
  theme(
    axis.title.x = element_blank(),
    axis.text.x  = element_blank(),
    axis.text.y  = element_text(size = 10, color = "black", family = "serif"), 
    axis.title.y = element_text(family = "serif"),
    plot.margin  = margin(5, 5, 0, 5)
  )


# 2. Plot: Tajimas's D

mean_d <- mean(my_theta_data$Tajima, na.rm = TRUE)

p2 <- ggplot() +
  geom_rect(
    data = spikes,
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
    fill = "salmon1",
    alpha = 0.3
  ) +
  geom_line(
    data = my_theta_data,
    aes(x = WinCenter, y = Tajima),
    color = "steelblue"
  ) +
  geom_hline(
    yintercept = mean(my_theta_data$Tajima, na.rm = TRUE),
    linetype = "dashed",
    color = "blue"
  ) +
  scale_y_continuous(limits = c(-3, 3)) +
  coord_cartesian(xlim = x_limits, expand = FALSE) +
  labs(x = "Genomic position", y = "Tajima's D") +
  theme_minimal(base_family = "serif", base_size = 15) + 
  theme(
    axis.text = element_text(family = "serif"),
    axis.title = element_text(family = "serif"),
    plot.margin = margin(0, 5, 5, 5)
  )


# Combine plots

combined_output <- p1 / p2 +
  plot_layout(heights = c(1, 1)) &
  theme(panel.spacing = unit(0, "lines"))


# Save plot

ggsave("Tajimas_Coverage_highlight_Intermedius_normal_try_chr10_4.03.png", combined_output, width = 12, height = 10)
  ``` 
## 5. Tajima's D combined without highlights 
``` 
library(ggplot2)
library(patchwork) # If patchwork fails, use: library(gridExtra)
library(dplyr)


# Read data

df_cov <- read.table("C:/Users/smadionn/Documents/mean_depth_inter_chr10_normal.txt", col.names = c("Chr", "Start", "End", "MeanDepth"))
df_cov$LogDepth <- log10(df_cov$MeanDepth + 1)


# Define spike according to you (e.g. adjust to 0.995 or 0.99)

flexible_threshold <- quantile(df_cov$LogDepth, 0.996, na.rm = TRUE)


# Reduce width of spikes

rect_width <- 5e5 

spikes <- df_cov %>%
  filter(LogDepth > flexible_threshold) %>%
  mutate(
    xmin = Start - rect_width / 2,
    xmax = Start + rect_width / 2
  ) %>%
  arrange(Start) %>%
 
  mutate(group = cumsum(c(1, diff(Start) > rect_width))) %>%
  group_by(group) %>%
  summarise(
    xmin = min(xmin),
    xmax = max(xmax),
    .groups = "drop"
  )


# Load Tajima data

filepath <- "theta_Intermedius_20_folded.thetasWindow.gz.pestPG"
my_theta_data <- read.delim(filepath, header = TRUE, sep = "\t")
x_limits <- range(df_cov$Start, na.rm = TRUE)
coord_cartesian(xlim = x_limits, expand = FALSE)


# Load Tajima data

p1 <- ggplot() +
  geom_rect(
    data = spikes,
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
    fill = "salmon1",
    alpha = 0.3
  ) +
  geom_line(
    data = df_cov,
    aes(x = Start, y = LogDepth),
    color = "black",
    linewidth = 0.4
  ) +
  labs(y = "Log10 Coverage") +

  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15)) 
  ) +
  coord_cartesian(
    xlim = x_limits,
    expand = FALSE
  ) +
  theme_minimal(base_family = "serif", base_size = 20) +
  theme(
    axis.title.x = element_blank(),
    axis.text.x  = element_blank(),

    axis.text.y  = element_text(size = 15, color = "black"), 
    plot.margin  = margin(5, 5, 0, 5)
  )


# 2. Plot: Tajimas's D

mean_d <- mean(my_theta_data$Tajima, na.rm = TRUE)

p2 <- ggplot() +
  geom_rect(
    data = spikes,
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
    fill = "salmon1",
    alpha = 0.3
  ) +
  geom_line(
    data = my_theta_data,
    aes(x = WinCenter, y = Tajima),
    color = "steelblue"
  ) +
  geom_hline(
    yintercept = mean(my_theta_data$Tajima, na.rm = TRUE),
    linetype = "dashed",
    color = "blue"
  ) +
  scale_y_continuous(limits = c(-3, 3)) +
  coord_cartesian(xlim = x_limits, expand = FALSE) +
  labs(x = "Genomic position", y = "Tajima's D") +
  theme_minimal(base_family = "serif", base_size = 20) +
  theme(
    axis.text.y  = element_text(size = 15, color = "black"),
    axis.text.x = element_text(color = "black"),
    plot.margin = margin(0, 5, 5, 5)
  )


# Combine plots

combined_output <- p1 / p2 +
  plot_layout(heights = c(1, 1)) &
  theme(panel.spacing = unit(0, "lines"))


# Save plot

ggsave("Tajimas_Coverage_highlight_Intermedius_normal_try_chr10_4.03.png", combined_output, width = 12, height = 10)
``` 
## 6. Tajima's D density
```
rm(list = ls())
library(ggplot2)
library(dplyr)


# Read data

intermedius_data <- read.table("C:/Users/smadionn/Documents/theta_Intermedius_folded.thetasWindow.gz.pestPG", header = TRUE, check.names = FALSE)
colnames(intermedius_data) <- paste0("V", seq_along(intermedius_data))  
intermedius_data <- intermedius_data %>%
  rename(TajimaD = V9) %>%                 
  filter(is.finite(TajimaD))               

europe_data <- read.table("C:/Users/smadionn/Documents/theta_Eur10_folded.thetasWindow.gz.pestPG", header = TRUE, check.names = FALSE)
colnames(europe_data) <- paste0("V", seq_along(europe_data))
europe_data <- europe_data %>%
  rename(TajimaD = V9) %>%
  filter(is.finite(TajimaD))

europe_low_data <- read.table("C:/Users/smadionn/Documents/theta_EurExtra_folded.thetasWindow.gz.pestPG", header = TRUE, check.names = FALSE)
colnames(europe_low_data) <- paste0("V", seq_along(europe_low_data))
europe_low_data <- europe_low_data %>%
  rename(TajimaD = V9) %>%
  filter(is.finite(TajimaD))


# Create plot

p <- ggplot() +
  geom_density(data = intermedius_data, aes(x = TajimaD, fill = 'Intermedius 22x coverage'), alpha = 0.5, color = NA) +
  geom_density(data = europe_data, aes(x = TajimaD, fill = 'Europe 55x coverage'), alpha = 0.5, color = NA) +
  geom_density(data = europe_low_data, aes(x = TajimaD, fill = 'Europe 7x coverage'), alpha = 0.5, color = NA) +
  scale_fill_manual(values = c('Intermedius 22x coverage' = 'red', 'Europe 55x coverage' = '#0072B2', 'Europe 7x coverage' = '#E69F00')) +
  theme_minimal(base_size = 20, base_family = "serif") +
  labs(x = "Tajima's D", y = "Density") +
  guides(fill = guide_legend(title = "Population"))

print(p)


# Save plot

ggsave("tajimasD_density_comparison_Intermedius_22x_coverage_4.03.png", plot = p, width = 8, height = 6, dpi = 300)
```
## 6. Tajima's D combined density
```
rm(list = ls())
library(ggplot2)
library(dplyr)


# Read data

intermedius_data <- read.table("C:/Users/smadionn/Documents/theta_Eur10_folded.thetasWindow.gz.pestPG", header = TRUE, check.names = FALSE)
colnames(intermedius_data) <- paste0("V", seq_along(intermedius_data))  
intermedius_data <- intermedius_data %>%
  rename(TajimaD = V9) %>%                 
  filter(is.finite(TajimaD))               

europe_data <- read.table("C:/Users/smadionn/Documents/theta_Intermedius_10x_EU10_folded.thetasWindow.gz.pestPG", header = TRUE, check.names = FALSE)
colnames(europe_data) <- paste0("V", seq_along(europe_data))
europe_data <- europe_data %>%
  rename(TajimaD = V9) %>%
  filter(is.finite(TajimaD))

europe_low_data <- read.table("C:/Users/smadionn/Documents/theta_Intermedius_folded.thetasWindow.gz.pestPG", header = TRUE, check.names = FALSE)
colnames(europe_low_data) <- paste0("V", seq_along(europe_low_data))
europe_low_data <- europe_low_data %>%
  rename(TajimaD = V9) %>%
  filter(is.finite(TajimaD))


# Create plot

p <- ggplot() +
  geom_density(data = intermedius_data, aes(x = TajimaD, fill = 'Europe 55x coverage'), alpha = 0.5, color = NA) +
  geom_density(data = europe_data, aes(x = TajimaD, fill = 'Intermedius 2x coverage + Europe 55x coverage'), alpha = 0.5, color = NA) +
  geom_density(data = europe_low_data, aes(x = TajimaD, fill = 'Intermedius 22x coverage'), alpha = 0.5, color = NA) +
  scale_fill_manual(values = c('Europe 55x coverage' = '#0072B2', 'Intermedius 2x coverage + Europe 55x coverage' = 'red', 'Intermedius 22x coverage' = '#E69F00')) +
  theme_minimal(base_size = 15, base_family = "serif") +
  labs(x = "Tajima's D", y = "Density") +
  guides(fill = guide_legend(title = "Population"))

print(p)


# Save plot

ggsave("tajimasD_density_comparison_Intermedius_2x_EU10_coverage_4.03.png", plot = p, width = 8, height = 6, dpi = 300)
```




