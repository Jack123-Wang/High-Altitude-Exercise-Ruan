################################################################################
#                    Ligand-Receptor Communication Analysis                     #
#           Integration of Proteomics and Single-cell RNA-seq Data             #
################################################################################

# =============================================================================
# SECTION 0: ENVIRONMENT SETUP
# =============================================================================

# Load required libraries
library(readxl)
library(dplyr)
library(tidyr)
library(tibble)
library(purrr)
library(stringr)
library(ggplot2)
library(ggpubr)
library(igraph)
library(circlize)
library(ggsci)
library(cowplot)
library(reshape2)

# =============================================================================
# SECTION 1: DATA PREPARATION - Extract and Filter Interactions
# =============================================================================

# ---------- 1.1 Load CellChat Interaction Data ----------
#interaction <- cellChat.plateau_a@DB[["interaction"]]
#write.csv(interaction, "interaction.csv")
gc()


# ---------- 1.2 Filter Interactions by Protein Data ----------
# Load normalized protein data
pro <- as.data.frame(read_excel("NA_normalized_data.xlsx"))

# Extract protein symbols and join with interactions
pro.symbol <- as.data.frame(pro$SYMBOL)
colnames(pro.symbol) <- "ligand"

# Inner join to keep only interactions with detected proteins
interaction=read.csv("interaction.csv")
interaction.pro <- inner_join(interaction, pro.symbol)
unique(interaction.pro$ligand)


# =============================================================================
# SECTION 2: RECEPTOR EXPRESSION CALCULATION
# =============================================================================

# ---------- 2.1 Extract All Receptor Genes ----------
receptors <- interaction.pro$receptor

# Split multi-subunit receptors (e.g., "GENE1_GENE2")
split_list <- strsplit(receptors, "_")
all_genes <- unique(unlist(split_list))
all_genes <- sort(all_genes)

# ---------- 2.2 Load and Prepare Single-cell Data ----------
seurat_integrated <- readRDS("../Figure1/seurat_integrated250704_Neu_Platelet.rds")
table(seurat_integrated$origin)

# Remove plain conditions (keep only plateau)
seurat_integrated <- subset(seurat_integrated, origin != "plain_before")
seurat_integrated <- subset(seurat_integrated, origin != "plain_after")

table(seurat_integrated$predicted.celltype.l1)
head(all_genes)

# ---------- 2.3 Calculate EM Values for Receptors ----------
# EM = Effective Measure = 0.4*Q2 + 0.3*(Q1+Q3) + 0.3*(P10+P90)

seurat_integrated <- JoinLayers(seurat_integrated)

# Extract expression matrix
expr_mat <- GetAssayData(seurat_integrated, assay = "RNA", layer = 'data')
expr_mat <- as.matrix(expr_mat)
inter <- intersect(rownames(expr_mat), all_genes)
expr_mat <- expr_mat[inter, ]

# Convert to long format with cell metadata
df_long <- expr_mat %>%
  as.matrix() %>%                
  t() %>%                        
  as.data.frame() %>%            
  rownames_to_column("cell") %>% 
  pivot_longer(
    cols = -cell,
    names_to = "gene",
    values_to = "expr"
  ) %>%
  mutate(celltype = seurat_integrated$predicted.celltype.l1[cell]) %>%
  mutate(origin = seurat_integrated$origin[cell])

# Calculate EM by celltype, origin, and gene
em_by_celltype <- df_long %>%
  group_by(origin, celltype, gene) %>%
  summarise(
    P10 = quantile(expr, 0.10, na.rm = TRUE),
    Q1  = quantile(expr, 0.25, na.rm = TRUE),
    Q2  = quantile(expr, 0.50, na.rm = TRUE),
    Q3  = quantile(expr, 0.75, na.rm = TRUE),
    P90 = quantile(expr, 0.90, na.rm = TRUE),
    EM  = 0.4 * Q2 + 0.3 * (Q1 + Q3) + 0.3 * (P10 + P90),
    .groups = "drop"
  )

# ---------- 2.4 Filter Interactions by Receptor Expression ----------
# Only keep receptors with EM > 0
em_by_celltype_fil <- as.data.frame(filter(em_by_celltype, EM > 0))
head(interaction.pro)
head(em_by_celltype_fil)

# Extract valid genes
valid_genes <- unique(em_by_celltype_fil$gene)

# Filter interactions: all receptor subunits must be expressed
filtered_interactions <- interaction.pro %>%
  filter(map_lgl(
    strsplit(receptor, "_"),
    ~ all(.x %in% valid_genes)
  ))

head(filtered_interactions)


# =============================================================================
# SECTION 3: PROTEIN EM CALCULATION
# =============================================================================

# ---------- 3.1 Define Sample Groups ----------
head(pro)

# C group: before exercise (plateau_before)
C_cols <- grep("^C\\d+", names(pro), value = TRUE)
# T group: after exercise (plateau_after)
T_cols <- grep("^T\\d+", names(pro), value = TRUE)

# ---------- 3.2 Calculate EM for Proteins ----------
# Define EM calculation function
calc_EM <- function(x) {
  qs <- quantile(x, probs = c(0.1, 0.25, 0.5, 0.75, 0.9), na.rm = TRUE)
  0.4 * qs[3] + 0.3 * (qs[2] + qs[4]) + 0.3 * (qs[1] + qs[5])
}

# Calculate EM for both groups
pro$EM_C <- apply(pro[, C_cols], 1, calc_EM)
pro$EM_T <- apply(pro[, T_cols], 1, calc_EM)

# Extract EM values
pro.EM <- (pro[, c("SYMBOL", "EM_C", "EM_T")])

# Note: Log2 transformation is commented out
#pro.EM$EM_C <- log2(pro.EM$EM_C + 1)
#pro.EM$EM_T <- log2(pro.EM$EM_T + 1)

head(pro.EM)

# ---------- 3.3 Reformat Protein EM Data ----------
pro.EM.C <- pro.EM[, c("SYMBOL", "EM_C")]
pro.EM.T <- pro.EM[, c("SYMBOL", "EM_T")]

pro.EM.C$origin <- "plateau_before"
pro.EM.T$origin <- "plateau_after"

colnames(pro.EM.T)[2] <- "EM"
colnames(pro.EM.C)[2] <- "EM"

pro.EM <- rbind(pro.EM.C, pro.EM.T)
pro.EM <- pro.EM[, c(3, 1, 2)]


# =============================================================================
# SECTION 4: PREPARE RNA AND PROTEIN EM DATA
# =============================================================================

RNA.EM <- em_by_celltype
RNA.EM <- RNA.EM[c(1, 2, 3, 9)]

# Export for manual inspection if needed
#write.xlsx(pro.EM, "tmp1.Pro.EM.xlsx")
#write.xlsx(RNA.EM, "tmp2.RNA.EM.xlsx")


# =============================================================================
# SECTION 5: Z-SCORE NORMALIZATION
# =============================================================================

# Read back (or use existing data)
pro.EM <- read_excel("tmp1.Pro.EM.xlsx")
RNA.EM <- read_excel("tmp2.RNA.EM.xlsx")

# Z-score normalization (center=FALSE: only scale by SD)
pro.EM.Z <- pro.EM
pro.EM.Z$EM <- scale(pro.EM.Z$EM, center = F)

RNA.EM.Z <- RNA.EM
RNA.EM.Z$EM <- scale(RNA.EM.Z$EM, center = F)
RNA.EM.Z <- as.data.frame(RNA.EM.Z)

head(RNA.EM.Z)
head(pro.EM.Z)
colnames(pro.EM.Z)[2] <- "ligand"

# Prepare filtered interactions
filtered_interactions <- filtered_interactions[, c(2, 3, 4, 5, 12)]
tail(filtered_interactions)

# Separate single and double (heterodimer) receptors
filtered_interactions_single <- filter(filtered_interactions, !grepl("_", receptor))
filtered_interactions_double <- filter(filtered_interactions, grepl("_", receptor))


# =============================================================================
# SECTION 6: CALCULATE LIGAND-RECEPTOR SCORES
# =============================================================================

# ---------- 6.1 Single Receptor Scoring ----------
head(filtered_interactions_single)
head(RNA.EM.Z)
head(pro.EM.Z)

filtered_interactions_single$before_score <- NA
filtered_interactions_single$after_score <- NA

# Loop through each ligand-receptor pair
for(i in 1:nrow(filtered_interactions_single)){
  a <- filtered_interactions_single[i,]
  L <- a$ligand
  R <- a$receptor  
  
  # Get ligand EM
  L.EM <- filter(pro.EM.Z, ligand == a$ligand)
  # Get receptor EM
  R.EM <- filter(RNA.EM.Z, gene == a$receptor)
  
  colnames(L.EM)[3] <- "L.EM"
  colnames(R.EM)[4] <- "R.EM"
  
  # Join and calculate L-R score
  LR.EM <- inner_join(L.EM, R.EM)
  LR.EM$LR.score <- LR.EM$L.EM * LR.EM$R.EM
  
  # Average scores by condition
  filtered_interactions_single[i,6] <- mean(filter(LR.EM, origin == "plateau_before")$LR.score)
  filtered_interactions_single[i,7] <- mean(filter(LR.EM, origin == "plateau_after")$LR.score)
  print(i)
}

# Calculate difference scores
filtered_interactions_single$diff.score <- filtered_interactions_single$after_score - filtered_interactions_single$before_score
filtered_interactions_single$diff.score.percent <- filtered_interactions_single$diff.score / filtered_interactions_single$before_score

head(LR.EM)

# ---------- 6.2 Double Receptor (Heterodimer) Scoring ----------
head(filtered_interactions_double)
head(RNA.EM.Z)
head(pro.EM.Z)

filtered_interactions_double$before_score <- NA
filtered_interactions_double$after_score <- NA

for(i in 1:nrow(filtered_interactions_double)){
  a <- filtered_interactions_double[i,]
  L <- a$ligand
  R <- a$receptor
  
  # Get ligand EM
  L.EM <- filter(pro.EM.Z, ligand == a$ligand)
  
  # Get both receptor subunit EMs
  R1.EM <- filter(RNA.EM.Z, gene == word(a$receptor, 1, sep = "_"))
  R2.EM <- filter(RNA.EM.Z, gene == word(a$receptor, 2, sep = "_"))
  
  # Combine: geometric mean of two subunits
  R.EM <- R1.EM[, c(1, 2)]
  R.EM$gene <- a$receptor
  R.EM$EM <- (R1.EM$EM * R2.EM$EM)^0.5
  
  colnames(L.EM)[3] <- "L.EM"
  colnames(R.EM)[4] <- "R.EM"
  
  # Join and calculate L-R score
  LR.EM <- inner_join(L.EM, R.EM)
  LR.EM$LR.score <- LR.EM$L.EM * LR.EM$R.EM
  
  # Average scores by condition
  filtered_interactions_double[i,6] <- mean(filter(LR.EM, origin == "plateau_before")$LR.score)
  filtered_interactions_double[i,7] <- mean(filter(LR.EM, origin == "plateau_after")$LR.score)
  print(i)
}

# Calculate difference scores
filtered_interactions_double$diff.score <- filtered_interactions_double$after_score - filtered_interactions_double$before_score
filtered_interactions_double$diff.score.percent <- filtered_interactions_double$diff.score / filtered_interactions_double$before_score

# Combine single and double receptor results
total <- rbind(filtered_interactions_single, filtered_interactions_double)
total$diff.score.percent <- total$diff.score.percent * 100

total$before.Percent <- total$before_score / (total$before_score + total$after_score)
total$after.Percent <- total$after_score / (total$before_score + total$after_score)


# =============================================================================
# SECTION 7: PATHWAY-LEVEL ANALYSIS
# =============================================================================

# ---------- 7.1 Calculate Relative Percentages within Each Pathway ----------
total_signal <- NA
for(i in 1:length(unique(total$pathway_name))){
  a <- filter(total, pathway_name == unique(total$pathway_name)[i])
  
  # If single L-R pair in pathway
  if(nrow(a) == 1){
    a$Percent <- 100
  }
  # If multiple L-R pairs, calculate relative contribution
  if(nrow(a) > 1){
    a$Percent <- a$before_score + a$after_score
    a$Percent <- a$Percent / sum(a$Percent) * 100
  }
  total_signal <- rbind(total_signal, a)
}

total_signal <- na.omit(total_signal)

# ---------- 7.2 Calculate Pathway-Level Scores ----------
total_signal1 <- NA
for(i in 1:length(unique(total$pathway_name))){
  a <- filter(total_signal, pathway_name == unique(total_signal$pathway_name)[i])
  
  if(nrow(a) == 1){
    # Single pair: use scores directly
    a$before.signal.score <- a$before_score
    a$after.signal.score <- a$after_score
    a$diff.signal.score <- a$after.signal.score - a$before.signal.score
    a$diff.signal.score.percent <- a$diff.signal.score / a$before.signal.score
    a$before.signal.percent <- a$before.signal.score / (a$before.signal.score + a$after.signal.score)
    a$after.signal.percent <- a$after.signal.score / (a$before.signal.score + a$after.signal.score)
  }
  
  if(nrow(a) > 1){
    # Multiple pairs: weighted average
    a$before.signal.score <- sum(a$before_score * a$Percent) / 100
    a$after.signal.score <- sum(a$after_score * a$Percent) / 100
    a$diff.signal.score <- a$after.signal.score - a$before.signal.score
    a$diff.signal.score.percent <- a$diff.signal.score / a$before.signal.score
    a$before.signal.percent <- a$before.signal.score / (a$before.signal.score + a$after.signal.score)
    a$after.signal.percent <- a$after.signal.score / (a$before.signal.score + a$after.signal.score)
  }
  total_signal1 <- rbind(total_signal1, a)
}

total_signal1 <- na.omit(total_signal1)
total_signal1$diff.signal.score.percent <- total_signal1$diff.signal.score.percent * 100

# ---------- 7.3 Visualization: Differential Percent ----------
total_signal1 <- arrange(total_signal1, diff.signal.score.percent)

vis1 <- unique(total_signal1[c("pathway_name", "diff.signal.score.percent")])

p1 <- ggplot(vis1, aes(x = diff.signal.score.percent, 
                       y = reorder(pathway_name, diff.signal.score.percent))) +
  geom_col(aes(fill = diff.signal.score.percent > 0), width = 0.7) +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.5) +
  scale_fill_manual(values = c("TRUE" = "#B46055", "FALSE" = "#83A6D7")) +
  labs(x = "Differential Signal Score (%)", y = "Pathway", 
       title = "Differential Percent") +
  theme_classic() +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold"),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank()) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.05))) +
  theme(axis.text.x = element_text(size = 10, color = "black"),
        axis.title.x = element_text(size = 12, color = "black"),
        axis.text.y = element_text(size = 10, color = "black")) +
  geom_vline(xintercept = c(-15, 15), linetype = "dashed") +
  xlim(-30, 45)
p1

# ---------- 7.4 Visualization: Signal Scores (Before vs After) ----------
vis2 <- unique(total_signal1[c("pathway_name", "before.signal.score", "after.signal.score")])

# Reshape data from wide to long format
vis2_long <- pivot_longer(vis2, 
                          cols = c(before.signal.score, after.signal.score),
                          names_to = "time_point", 
                          values_to = "signal_score")

vis2_long$pathway_name <- factor(vis2_long$pathway_name, levels = vis2$pathway_name)
vis2_long$signal_score <- vis2_long$signal_score * 1000

# Create the plot
p2 <- ggplot(vis2_long, aes(x = signal_score, 
                            y = pathway_name,
                            fill = time_point)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  scale_fill_manual(values = c("before.signal.score" = "#83A6D7", 
                               "after.signal.score" = "#B46055"),
                    labels = c("After", "Before"),
                    name = "Time Point") +
  labs(x = "Signal Score", y = "Pathway", 
       title = "Signal Score") +
  theme_minimal() +
  theme(legend.position = "right",
        plot.title = element_text(hjust = 0.5, face = "bold"),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank()) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  theme(axis.text.x = element_text(size = 10, color = "black"),
        axis.title.x = element_text(size = 12, color = "black"),
        axis.text.y = element_text(size = 10, color = "black"))

p1 | p2

p1


# =============================================================================
# SECTION 8: SPECIFIC PATHWAY COMMUNICATION ANALYSIS
# =============================================================================

# ---------- 8.1 Select Pathways for Detailed Analysis ----------
filtered_interactions_single <- filter(filtered_interactions, !grepl("_", receptor))
filtered_interactions_double <- filter(filtered_interactions, grepl("_", receptor))

# Define pathways of interest
select <- c("ANNEXIN", "VISFATIN", "PARs", "IGF", "GDF", "SPP1", "IL16", "CXCL")
select <- c("ANNEXIN", "VISFATIN", "APRIL", "MIF", "COMPLEMENT")
select <- c("ANNEXIN", "APRIL", "CCL", "COMPLEMENT", "MIF")

# ---------- 8.2 Calculate Cell-type Specific Scores for Selected Pathways ----------
results <- vector("list", length(select))
names(results) <- select

for(i in 1:5){
  a <- filter(filtered_interactions, pathway_name == select[i])
  b <- NA
  
  # Loop through each L-R pair in the pathway
  for(j in 1:nrow(a)){
    a1 <- a[j,]
    L <- a1$ligand
    R <- a1$receptor
    R
    
    # Heterodimer receptor
    if(grepl("_", R)){         
      L.EM <- filter(pro.EM.Z, ligand == a1$ligand)
      R1.EM <- filter(RNA.EM.Z, gene == word(a1$receptor, 1, sep = "_"))
      R2.EM <- filter(RNA.EM.Z, gene == word(a1$receptor, 2, sep = "_"))
      R.EM <- R1.EM[, c(1, 2)]
      R.EM$gene <- a1$receptor
      R.EM$EM <- (R1.EM$EM * R2.EM$EM)^0.5
      colnames(L.EM)[3] <- "L.EM"
      colnames(R.EM)[4] <- "R.EM"
      
      LR.EM <- inner_join(L.EM, R.EM)
      LR.EM$LR.score <- LR.EM$L.EM * LR.EM$R.EM
      LR.EM$LR.score.percent <- sum(LR.EM$LR.score)
      b <- rbind(b, LR.EM)
    }
    # Single receptor
    else {                     
      L.EM <- filter(pro.EM.Z, ligand == a1$ligand)
      R.EM <- filter(RNA.EM.Z, gene == a1$receptor)
      colnames(L.EM)[3] <- "L.EM"
      colnames(R.EM)[4] <- "R.EM"
      
      LR.EM <- inner_join(L.EM, R.EM)
      LR.EM$LR.score <- LR.EM$L.EM * LR.EM$R.EM
      LR.EM$LR.score.percent <- sum(LR.EM$LR.score)
      b <- rbind(b, LR.EM)
    }
  }
  
  b <- na.omit(b)
  # Normalize percentages (if multiple L-R pairs in pathway)
  b$LR.score.percent <- b$LR.score.percent * 16 / sum(b$LR.score.percent) * 100
  b$LR.score <- b$LR.score * 1000
  print(b)
  
  # Separate before and after
  c1 <- filter(b, origin == "plateau_before")
  c2 <- filter(b, origin == "plateau_after")
  head(c1)  
  head(c2)  
  
  c <- c1[c(2, 3, 4, 5, 6, 8)]
  c$before.score <- c1$LR.score
  c$after.score <- c2$LR.score
  print(c)
  
  # Weight scores by percentage
  c$before.score1 <- c$before.score * c$LR.score.percent / 100
  c$after.score1 <- c$after.score * c$LR.score.percent / 100
  
  # Summarize by celltype
  d <- c %>%
    group_by(celltype) %>%
    summarise(
      before_sum = sum(before.score1),
      after_sum  = sum(after.score1)
    )
  d$pathway_name <- select[i]
  d$ligand <- paste(unique(c$ligand), collapse = ";")
  d$ligand_cell <- paste(d$ligand, d$celltype, sep = '-')
  d$receptor <- paste(unique(a$receptor), collapse = ";")
  print(d)
  
  results[[i]] <- d
}

results

# ---------- 8.3 Visualization Function: Circular Communication Plot ----------
plot_celltype_circle <- function(df,
                                 metric    = c("before_sum", "after_sum", "delta"),
                                 max_width = 5,
                                 min_width = 0.5,
                                 alpha     = 0.5,
                                 center_color = "tomato",
                                 palette8     = c("#0073c3", "#efc000", "#868686", "#ce534b",
                                                  "#7aa6dc", "#907700", "#003c68", "#63bc6a"),
                                 title = NULL) {
  metric <- match.arg(metric)
  
  # Calculate weights
  raw_w <- if(metric == "delta") (df$after_sum - df$before_sum) / df$before_sum else df[[metric]]
  
  # Global normalization
  scale_max <- if(metric == "delta") max(abs(raw_w), na.rm = TRUE) else max(c(df$before_sum, df$after_sum), na.rm = TRUE)
  
  # Width mapping
  norm_w <- if(scale_max > 0) abs(raw_w) / scale_max else rep(0, length(raw_w))
  tmp_w  <- pmax(norm_w * max_width, min_width)
  width_plot <- ifelse(raw_w == 0, 0, tmp_w)
  
  # Build graph
  edges <- data.frame(from = df$pathway_name, to = df$celltype, weight = raw_w, stringsAsFactors = FALSE)
  g <- graph_from_data_frame(edges, directed = TRUE)
  
  ligand <- df$pathway_name[1]
  celltypes <- unique(df$celltype)
  N <- length(celltypes)
  
  # Generate circular coordinates for celltypes
  radius <- 1
  coords <- matrix(NA, nrow = vcount(g), ncol = 2)
  rownames(coords) <- V(g)$name
  for(i in seq_along(celltypes)) {
    angle <- 2 * pi * (i - 1) / N
    coords[celltypes[i],] <- c(radius * cos(angle), radius * sin(angle))
  }
  
  # Place ligand at top-left
  coords[ligand,] <- c(-1.5 * radius, 1.5 * radius)
  lay <- coords[V(g)$name,]
  
  # Node colors
  names(palette8) <- celltypes
  V(g)$color <- adjustcolor(
    ifelse(V(g)$name == ligand, center_color, palette8[V(g)$name]),
    alpha.f = alpha
  )
  V(g)$size <- 10
  
  # Edge colors
  if(metric == "delta") {
    E(g)$color <- ifelse(raw_w > 0, "red",
                         ifelse(raw_w < 0, "#185abd", NA))
  } else {
    to_nodes <- ends(g, E(g))[, 2]
    base_cols <- V(g)$color[match(to_nodes, V(g)$name)]
    E(g)$color <- ifelse(raw_w == 0, NA, base_cols)
  }
  E(g)$width <- width_plot
  
  # Labels
  labels <- V(g)$name
  angles <- atan2(lay[, 2], lay[, 1])
  dists  <- rep(1.2, length(angles))
  
  # Title
  default_title <- switch(metric,
                          before_sum = "Before",
                          after_sum  = "After",
                          delta      = "Δ.Percent")
  plot_title <- if(is.null(title)) title else default_title
  
  # Plot
  plot(g,
       layout             = lay,
       edge.width         = E(g)$width,
       edge.color         = E(g)$color,
       edge.arrow.size    = 0.6,
       edge.arrow.mode    = 2,
       edge.curved        = 0.1,
       vertex.color       = V(g)$color,
       vertex.frame.color = NA,
       vertex.size        = V(g)$size,
       vertex.label       = labels,
       vertex.label.cex   = 1.2,
       vertex.label.color = "black",
       vertex.label.dist  = dists,
       vertex.label.degree = angles,
       main               = plot_title
  )
}

# ---------- 8.4 Generate Circular Plots for Selected Pathways ----------
names(results)

par(mfrow = c(3, 3), mar = c(1, 1, 2, 1))
plot_celltype_circle(results[[1]], metric = "before_sum",
                     max_width = 4.5, min_width = 0.5,
                     title = "Before")
plot_celltype_circle(results[[1]], metric = "after_sum",
                     max_width = 4.5, min_width = 0.5,
                     title = "After")
plot_celltype_circle(results[[1]], metric = "delta",
                     max_width = 4.5, min_width = 0.5,
                     title = "After−Before")

plot_celltype_circle(results[[2]], metric = "before_sum",
                     max_width = 4.5, min_width = 0.5,
                     title = "Before")
plot_celltype_circle(results[[2]], metric = "after_sum",
                     max_width = 4.5, min_width = 0.5,
                     title = "After")
plot_celltype_circle(results[[2]], metric = "delta",
                     max_width = 4.5, min_width = 0.5,
                     title = "After−Before")

plot_celltype_circle(results[[3]], metric = "before_sum",
                     max_width = 4.5, min_width = 0.5,
                     title = "Before")
plot_celltype_circle(results[[3]], metric = "after_sum",
                     max_width = 4.5, min_width = 0.5,
                     title = "After")
plot_celltype_circle(results[[3]], metric = "delta",
                     max_width = 4.5, min_width = 0.5,
                     title = "After−Before")

par(mfrow = c(3, 3), mar = c(1, 1, 2, 1))
plot_celltype_circle(results[[4]], metric = "before_sum",
                     max_width = 4.5, min_width = 0.5,
                     title = "Before")
plot_celltype_circle(results[[4]], metric = "after_sum",
                     max_width = 4.5, min_width = 0.5,
                     title = "After")
plot_celltype_circle(results[[4]], metric = "delta",
                     max_width = 4.5, min_width = 0.5,
                     title = "After−Before")

plot_celltype_circle(results[[5]], metric = "before_sum",
                     max_width = 4.5, min_width = 0.5,
                     title = "Before")
plot_celltype_circle(results[[5]], metric = "after_sum",
                     max_width = 4.5, min_width = 0.5,
                     title = "After")
plot_celltype_circle(results[[5]], metric = "delta",
                     max_width = 4.5, min_width = 0.5,
                     title = "After−Before")


# =============================================================================
# SECTION 9: RECEPTOR EXPRESSION VISUALIZATION
# =============================================================================

# ---------- 9.1 Select Receptors for Visualization ----------
select <- c("ANNEXIN", "VISFATIN", "PARs", "IGF", "GDF", "SPP1", "IL16", "CXCL")
select <- c("CCL", "COMPLEMENT")
select <- c("APRIL")


selected_receptors <- total_signal1 %>%
  dplyr::filter(pathway_name %in% select) %>%
  dplyr::select(pathway_name, receptor) %>% unique()

selected_receptors

# ---------- 9.2 Prepare Seurat Object ----------
#seurat_integrated <- readRDS("../Figure1/seurat_integrated250704_Neu_Platelet.rds")
table(seurat_integrated$origin)
seurat_integrated <- subset(seurat_integrated, origin != "plain_before")
seurat_integrated <- subset(seurat_integrated, origin != "plain_after")

DefaultAssay(seurat_integrated) <- "RNA"
seurat_integrated <- JoinLayers(seurat_integrated)

# ---------- 9.3 Define Receptor Genes of Interest ----------
features <- c("TGFBR2", "IGF2R", "F2R", "ITGA5", "ITGB1", "FPR2", "FPR1")
features <- c("FPR2")
features <- c("ITGA5", "ITGB1")
features <- c("IGF2R", "TGFBR2")
features <- c("CD4")
features <- c("CXCR2", "CXCR3", "CXCR4")
features <- c("CD44", "ITGA4", "ITGA5", "ITGB1")
features <- c("CCR1", "CCR2")
features <- c("C3AR1", "CR2", "C5AR1", "ITGAM", "ITGAX", "ITGB2")

features <- c("TNFRSF17", "TNFRSF13B")
features <- c("FPR2", 'TNFRSF13B', "TNFRSF17", "CCR1", "CCR2", "ITGAM", "ITGB2", "CD74", "CXCR2", "CXCR4")

# ---------- 9.4 Boxplot: Receptor Expression by Celltype (Seurat) ----------
df <- FetchData(
  object = seurat_integrated,
  vars   = c("predicted.celltype.l1", "origin", features)
) %>%
  rename(CellType = predicted.celltype.l1,
         Origin   = origin)

df_long <- df %>%
  pivot_longer(
    cols      = all_of(features),
    names_to  = "Gene",
    values_to = "Expression"
  ) %>%
  mutate(
    Origin = recode(Origin,
                    "plateau_before" = "Before",
                    "plateau_after"  = "After")
  )

df_long$Origin <- factor(df_long$Origin, levels = c("After", "Before"))

ggplot(df_long, aes(x = CellType, y = Expression, fill = Origin)) +
  geom_boxplot(
    outlier.size  = 0.1,
    width         = 0.7,
    position      = position_dodge(width = 0.7)
  ) +
  coord_flip() +
  stat_compare_means(
    aes(group = Origin),
    method      = "wilcox.test",
    label       = "p.signif",
    hide.ns     = FALSE,
    label.x.npc = "middle",
    label.y.npc = "top"
  ) +
  scale_fill_manual(values = c("Before" = "#83A6D7", "After" = "#D7E0F1")) +
  facet_wrap(~ Gene, scales = "free", ncol = 4) +
  theme_classic() +
  theme(
    panel.border     = element_blank(),
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold", size = 12),
    axis.text        = element_text(size = 10, color = "black"),
    axis.title.x     = element_blank(),
    legend.title     = element_blank(),
    legend.position = "top"
  ) +
  xlab("Celltype") + ylab("Normalized Genes Expression")

# ---------- 9.5 Bar Plot: Receptor EM Values ----------
features <- c("CCR1", "CCR2", "CCR5", "CCR7")

head(RNA.EM.Z)

# Filter genes of interest
plot_data <- RNA.EM.Z %>%
  filter(gene %in% features)

# Bar plot by gene
ggplot(plot_data, aes(x = celltype, y = EM, fill = origin)) +
  geom_bar(stat = "identity", 
           position = position_dodge(width = 0.7), 
           width = 0.6) +
  coord_flip() +
  scale_fill_manual(values = c("plateau_before" = "#2A5BB7", 
                               "plateau_after"  = "#CC3422")) +
  facet_wrap(~gene, scales = "free_y", nrow = 2) +
  labs(
    x = "Cell type",
    y = "Normalized Gene Expression"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text = element_text(size = 10, color = "black"),
    strip.text = element_text(size = 12, face = "bold"),
    legend.position = "top"
  )


# =============================================================================
# SECTION 10: LIGAND EXPRESSION VISUALIZATION
# =============================================================================

# ---------- 10.1 Select Ligands for Visualization ----------
select <- c("ANNEXIN", "VISFATIN", "PARs", "IGF", "GDF", "IL16", "SPP1", "CXCL", "MIF")
select <- c("CCL", "COMPLEMENT", "RESISTIN", "GDF")
select <- c("CCL")
select <- c("COMPLEMENT")
select <- c("APRIL")
select <- c("ANNEXIN")
select <- c("MIF")

head(total_signal1)

selected_ligands <- total_signal1 %>%
  dplyr::filter(pathway_name %in% select) %>%
  dplyr::select(pathway_name, ligand) %>% unique()

# ---------- 10.2 Extract Protein Data for Selected Ligands ----------
pro <- as.data.frame(read_excel("NA_normalized_data.xlsx"))

select.pro <- pro %>%
  filter(SYMBOL %in% selected_ligands$ligand) 

head(select.pro)

# ---------- 10.3 Violin Plot: Ligand Expression (Seurat) ----------
# Reshape data to long format
data_long <- select.pro %>%
  pivot_longer(cols = starts_with("C") | starts_with("T"), 
               names_to = "Group", 
               values_to = "Expression")

# Create Type column
data_long$Type <- ifelse(grepl("^C", data_long$Group), "Before", "After")
data_long$Type <- factor(data_long$Type, levels = c("Before", "After"))

# Generate violin plot
ggplot(data_long, aes(x = Type, y = Expression, fill = Type)) +
  geom_violin(trim = FALSE, alpha = 0.8) +
  geom_boxplot(width = 0.2, 
               fill = "white", 
               color = "black", 
               outlier.shape = NA) +
  stat_compare_means(
    method        = "wilcox.test",
    label         = "p.signif",
    hide.ns       = F,
    label.x.npc   = "middle",
    label.y.npc   = "top"
  ) +
  scale_fill_manual(values = c("Before" = "#83A6D7", "After" = "#D7E0F1")) +
  facet_wrap(~ SYMBOL, scales = "free", nrow = 1) +
  theme_classic() +
  theme(
    axis.title.x = element_blank(),
    axis.text  = element_text(size = 10, color = "black"),
    panel.border     = element_blank(),
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold", size = 12),
    legend.title = element_blank()
  ) +
  ylab("Expression")


# =============================================================================
# SECTION 11: CELL-LEVEL COMMUNICATION COMPARISON
# =============================================================================

# ---------- 11.1 Re-calculate Scores (Non-centered Z-score) ----------
pro.EM.Z <- pro.EM
pro.EM.Z$EM <- scale(pro.EM.Z$EM, center = F)

RNA.EM.Z <- RNA.EM
RNA.EM.Z$EM <- scale(RNA.EM.Z$EM, center = F)
RNA.EM.Z <- as.data.frame(RNA.EM.Z)

head(RNA.EM.Z)
head(pro.EM.Z)
colnames(pro.EM.Z)[2] <- "ligand"

tail(filtered_interactions)
filtered_interactions_single <- filter(filtered_interactions, !grepl("_", receptor))
filtered_interactions_double <- filter(filtered_interactions, grepl("_", receptor))

# ---------- 11.2 Calculate Cell-level Scores: Single Receptors ----------
head(filtered_interactions_single)
head(RNA.EM.Z)
head(pro.EM.Z)

cell_total <- NA
for(i in 1:nrow(filtered_interactions_single)){
  a <- filtered_interactions_single[i,]
  L <- a$ligand
  R <- a$receptor  
  
  L.EM <- filter(pro.EM.Z, ligand == a$ligand)
  R.EM <- filter(RNA.EM.Z, gene == a$receptor)
  colnames(L.EM)[3] <- "L.EM"
  colnames(R.EM)[4] <- "R.EM"
  
  LR.EM <- inner_join(L.EM, R.EM)
  LR.EM$LR.score <- LR.EM$L.EM * LR.EM$R.EM
  colnames(LR.EM)[5] <- "receptor"
  LR.EM$pathway_name <- a$pathway_name
  LR.EM$interaction_name <- a$interaction_name
  cell_total <- rbind(cell_total, LR.EM)
}

# ---------- 11.3 Calculate Cell-level Scores: Double Receptors ----------
head(filtered_interactions_double)
head(RNA.EM.Z)
head(pro.EM.Z)

for(i in 1:nrow(filtered_interactions_double)){
  a <- filtered_interactions_double[i,]
  L <- a$ligand
  R <- a$receptor
  
  L.EM <- filter(pro.EM.Z, ligand == a$ligand)
  R1.EM <- filter(RNA.EM.Z, gene == word(a$receptor, 1, sep = "_"))
  R2.EM <- filter(RNA.EM.Z, gene == word(a$receptor, 2, sep = "_"))
  R.EM <- R1.EM[, c(1, 2)]
  R.EM$gene <- a$receptor
  R.EM$EM <- (R1.EM$EM * R2.EM$EM)^0.5
  colnames(L.EM)[3] <- "L.EM"
  colnames(R.EM)[4] <- "R.EM"
  
  LR.EM <- inner_join(L.EM, R.EM)
  LR.EM$LR.score <- LR.EM$L.EM * LR.EM$R.EM
  colnames(LR.EM)[5] <- "receptor"
  LR.EM$pathway_name <- a$pathway_name
  LR.EM$interaction_name <- a$interaction_name
  
  cell_total <- rbind(cell_total, LR.EM)
}

cell_total <- na.omit(cell_total)
head(cell_total)

# ---------- 11.4 Bubble Plot: Celltype-Ligand Differential Percent ----------
# Calculate mean L-R scores by pathway, origin, celltype
pathway_cell_means <- cell_total %>%
  group_by(pathway_name, origin, celltype) %>%
  summarise(mean_LR = mean(LR.score, na.rm = TRUE)) %>%
  ungroup()
pathway_cell_means <- as.data.frame(pathway_cell_means)

# Calculate total L-R per origin and celltype
celltype_totals <- pathway_cell_means %>%
  group_by(origin, celltype) %>%
  summarise(total_LR = sum(mean_LR, na.rm = TRUE)) %>%
  ungroup()

print(celltype_totals)
print(pathway_cell_means)

# Calculate differential percent
diff_df <- pathway_cell_means %>%
  pivot_wider(
    names_from  = origin,
    values_from = mean_LR
  ) %>%
  rename(
    Before = plateau_before,
    After  = plateau_after
  ) %>%
  mutate(
    Diff.Percent = (After - Before) / Before * 100
  ) %>% filter(Diff.Percent != 0)

max(diff_df$Diff.Percent)
min(diff_df$Diff.Percent)

max_val <- max(abs(diff_df$Diff.Percent))

diff_df$pathway_name <- factor(diff_df$pathway_name, levels = rev(unique(diff_df$pathway_name)))

# Bubble plot: Diff.Percent (size = abs value)
ggplot(diff_df, aes(x = celltype, y = pathway_name, size = abs(Diff.Percent), fill = Diff.Percent)) +
  geom_point(shape = 21, stroke = 0.5) +
  scale_fill_gradientn(colours = c("#4D6EBD", "#89A6D2", "#89A6D2", "white", "#B46054", "#B46054", "#D54933"),
                       limits  = c(-max_val, max_val)) +
  scale_size_continuous(range = c(0.5, 7)) +
  labs(
    title = "Celltype-Ligand Diff.Percent
(After vs Before)",
    x     = "Celltype",
    y     = "Ligand",
    size  = "Percent",
    fill  = "Percent"
  ) +
  theme_classic() +
  theme(
    axis.text.x  = element_text(angle = 45, hjust = 1),
    plot.title   = element_text(hjust = 0.5, face = "bold"),
    axis.text  = element_text(size = 10, color = "black")
  )

# Bubble plot: Diff.Percent (size = Before score)
ggplot(diff_df, aes(x = celltype, y = pathway_name, size = Before, fill = Diff.Percent)) +
  geom_point(shape = 21, stroke = 0.5) +
  scale_fill_gradientn(colours = c("#185abd", "#185abd", "#185abd", "#185abd", "white", "red", "red", "red", "red"),
                       limits  = c(-max_val, max_val)) +
  scale_size_continuous(range = c(2, 10)) +
  labs(
    title = "Celltype-Ligand Diff.Percent
(After vs Before)",
    x     = "Celltype",
    y     = "Ligand",
    size  = "Comm. 
Strength",
    fill  = "Percent"
  ) +
  theme_classic() +
  theme(
    axis.text.x  = element_text(angle = 45, hjust = 1),
    plot.title   = element_text(hjust = 0.5, face = "bold"),
    axis.text  = element_text(size = 10, color = "black")
  )

# ---------- 11.5 Chord Diagram: Ligand-Celltype Communication ----------
# Sum interactions
df_sum <- pathway_cell_means %>%
  group_by(pathway_name, celltype) %>%
  summarise(weight = sum(mean_LR), .groups = "drop")

# Build adjacency matrix
mat <- acast(df_sum, pathway_name ~ celltype, value.var = "weight", fill = 0)

circos.clear()

# Define sector colors
ligand_cols <- setNames(
  c("grey", "grey", "grey", "grey", "grey",
    "grey", "grey", "#63bc6a", "#5A737B", '#907700',
    "grey", "grey", "grey", "grey", "#63bc6a",
    "#efc000", "#8095BC", "#ce534b", "#98A9AC", "#8F9D73",
    "#5A737C"),
  rownames(mat)
)
ligand_cols

celltype_cols <- setNames(c("#0073c3", "#efc000", "#868686", "#ce534b", "#7aa6dc", "#003c68", "#907700", "#63bc6a"), colnames(mat))
grid_cols     <- c(ligand_cols, celltype_cols)

# Plot chord diagram
chordDiagram(
  x          = mat,
  grid.col   = grid_cols,
  row.col    = ligand_cols,
  column.col = celltype_cols,
  transparency = 0.5
)

circos.clear()

# ---------- 11.6 Overall Bubble Plot: Pathway-Celltype Communication ----------
pathway_cell_means <- cell_total %>%
  group_by(pathway_name, celltype) %>%
  summarise(mean_LR = mean(LR.score, na.rm = TRUE)) %>%
  ungroup() %>% filter(mean_LR > 0)
pathway_cell_means <- as.data.frame(pathway_cell_means)
pathway_cell_means$score <- pathway_cell_means$mean_LR

ggplot(pathway_cell_means, aes(x = celltype, y = pathway_name, size = score, fill = score)) +
  geom_point(shape = 21, stroke = 0.5) +
  scale_size_continuous(range = c(1.5, 8)) +
  scale_fill_gradientn(colours = c("white", "red")) +
  labs(
    title = "",
    x     = "Celltype",
    y     = "Ligand",
    size  = "Score",
    fill  = "Score"
  ) +
  theme_classic() +
  theme(
    axis.text.x  = element_text(angle = 45, hjust = 1),
    plot.title   = element_text(hjust = 0.5, face = "bold"),
    axis.text  = element_text(size = 10, color = "black")
  )

#                              END OF SCRIPT                                   #
、