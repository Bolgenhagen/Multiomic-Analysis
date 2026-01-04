#### Library Loading & Setup ####
library(rhdf5)
library(tximportData)
library(tximport)
library(readr)
library(biomaRt)
library(DESeq2)
library(ggplot2)
library(PCAtools)
library(EnhancedVolcano)
library("pheatmap")
library(openxlsx)
library(grid)
library("showtext")
library(dplyr)
library(glmnet)
library(caret)
library(mixOmics)
library(ggrepel) 
library(MOFA2)
library(data.table)
library(pROC)
library(GGally)
library(gtools)

#### Transcriptomics Data Processing ####

# Set directory for Transcriptomics
setwd("C:/Users/felip/Documents/Mestrado/Tese/data_transport")

# Prepare file paths
samples <- list.files()
numeric_part <- as.numeric(gsub("\\D", "", samples))
ordered_samples <- samples[order(numeric_part)]
files <- file.path(getwd(), ordered_samples, "abundance.h5")
names(files) <- ordered_samples

# Ensembl Setup
ensembl <- useEnsembl(biomart = "genes")
my_ensembl <- useEnsembl(biomart = "genes", dataset = "dlabrax_gene_ensembl")
transcript2gene <- getBM(attributes=c("ensembl_transcript_id_version", "ensembl_gene_id"), mart = my_ensembl)

# Import transcript data using tximport
txi.kallisto.tsv <- tximport(files, type = "kallisto", tx2gene = transcript2gene)

# Define Phenotypes
phenotypes <- data.frame(Time = c(rep(0,4), rep(4,4), rep(24, 8)),
                         Treatment = c(rep("Without Stress",4), rep("With Stress",4), rep("Without Stress",4), rep("With Stress",4)))
row.names(phenotypes) <- names(txi.kallisto.tsv$infReps)

# Create DESeq2 Object and Normalize
data <- DESeqDataSetFromTximport(txi.kallisto.tsv, colData = phenotypes,
                                 design = ~ as.factor(Time) + as.factor(Treatment))
vsd <- varianceStabilizingTransformation(data)

# Extract Expression Matrix
expr_matrix <- assay(vsd)
expr_matrix <- as.data.frame(expr_matrix)

# Reorder and Rename Columns for consistency
transcript_matrix <- expr_matrix[, c(1:4, 9:12, 5:8, 13:16)]
colnames(transcript_matrix) <- c("Ctrl1_0h", "Ctrl1_0h.1","Ctrl1_0h.2","Ctrl1_0h.3", 
                                 "Ctrl2_24h", "Ctrl2_24h.1","Ctrl2_24h.2", "Ctrl2_24h.3",
                                 "Recov_24h", "Recov_24h.1", "Recov_24h.2","Recov_24h.3", 
                                 "Trans_4h", "Trans_4h.1", "Trans_4h.2", "Trans_4h.3")

#### Proteomics Data Processing ####

# Set directory for Proteomics
setwd("C:/Users/felip/Documents/Mestrado/Tese/Proteomics/Data")

# Load and Filter Data
protein_data <- read.csv("Results_I3S_Dicentrarchus_labrax.csv") %>%
  filter(Contaminant == "FALSE") 
protein_data <- dplyr::select(protein_data, -Contaminant, -X)

# Map UniProt IDs to Ensembl Gene IDs
uniprot_to_ensembl <- getBM(
  attributes = c('uniprotsptrembl', 'ensembl_gene_id'),
  filters = 'uniprotsptrembl',
  values = protein_data$Protein.ID,
  mart = my_ensembl
)

unique_mapping <- uniprot_to_ensembl %>% distinct(uniprotsptrembl, .keep_all = TRUE)
protein_annotated <- left_join(protein_data, unique_mapping, by = c("Protein.ID" = "uniprotsptrembl"))

# Subsample columns (Matching the experimental design)
set.seed(123)
Control0 <- sample(3:8, 4)
Control24 <-  sample(9:14, 4)
Recovery <-  sample(15:20, 4)
Stressed <-  sample(21:26, 4)
selected_cols <- c(Control0, Control24, Recovery, Stressed)

# Create Matrix
protein_matrix <- as.matrix(protein_annotated[, selected_cols])
colnames(protein_matrix) <- colnames(transcript_matrix) # Align column names with transcriptomics
row.names(protein_matrix) <- protein_annotated$ensembl_gene_id

#### Data Harmonization & Intersection ####

# Convert to data frames for processing
transcript <- as.data.frame(transcript_matrix)
protein <- as.data.frame(protein_matrix)

# Remove rows with NA or Inf values
transcript <- transcript[apply(transcript, 1, function(x) all(is.finite(x))), ]
protein <- protein[apply(protein, 1, function(x) all(is.finite(x))), ]

# Intersect Features (Common Genes)
common_ids <- intersect(rownames(transcript), rownames(protein))
common_ids_unique <- unique(common_ids)

# Subset both matrices to common genes
transcript <- transcript[rownames(transcript) %in% common_ids, ]
protein <- protein[rownames(protein) %in% common_ids, ]

# Convert back to matrices
transcript_matrix <- as.matrix(transcript)
protein_matrix <- as.matrix(protein)
protein_matrix <- protein_matrix[rownames(transcript_matrix), ]

#### MOFA Data Preparation ####


# Define matrices (RNA raw, Protein log2 transformed)
X_rna <- transcript_matrix
X_prot <- log2(protein_matrix)

# Transpose matrices (Rows = Samples, Cols = Features)
X_rna_t <- t(X_rna)
X_prot_t <- t(X_prot)

# Convert to Long Format (required for MOFA)
rna_long <- as.data.table(as.table(X_rna_t))
setnames(rna_long, c("sample", "feature", "value"))
rna_long[, view := "Transcriptomics"]

prot_long <- as.data.table(as.table(X_prot_t))
setnames(prot_long, c("sample", "feature", "value"))
prot_long[, view := "Proteomics"]

# Combine Views
omics_long <- rbind(rna_long, prot_long)

# Annotate Groups based on sample names
omics_long[, group := fifelse(grepl("^Ctrl1", sample), "Ctrl1",
                              fifelse(grepl("^Ctrl2", sample), "Ctrl2",
                                      fifelse(grepl("^Recov", sample), "Recovery",
                                              fifelse(grepl("^Trans", sample), "Stress", NA_character_))))]

# Reorder columns
setcolorder(omics_long, c("sample", "group", "feature", "view", "value"))

# Verify subsets
model_4h <- omics_long[group %in% c("Ctrl1", "Stress")]
print(head(model_4h))
model_24h <- omics_long[group %in% c("Ctrl2", "Recovery")]
print(head(model_24h))

#### MOFA Model Training ####

# Create MOFA Object
MOFAobject <- create_mofa(omics_long)
print(MOFAobject)
plot_data_overview(MOFAobject)

# Get and set options
data_opts <- get_default_data_options(MOFAobject)
model_opts <- get_default_model_options(MOFAobject)
train_opts <- get_default_training_options(MOFAobject)

MOFAobject <- prepare_mofa(
  object = MOFAobject,
  data_options = data_opts,
  model_options = model_opts,
  training_options = train_opts
)

# Train the model
outfile = file.path(getwd(),"model2.0.hdf5")
MOFAobject.trained <- run_mofa(MOFAobject, outfile)

# Load trained model path (Verify loading)
filepath <- system.file("extdata", "model2.0.hdf5", package = "MOFA2")
print(filepath)

#### Variance Decomposition ####

plot_data_overview(MOFAobject.trained)
head(MOFAobject.trained@cache$variance_explained$r2_per_factor[[1]])

# Plot Variance Explained by View
plot_variance_explained(MOFAobject.trained, x="view", y="factor") + 
  theme(strip.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14),
        axis.text.x = element_text(size = 14,angle = 45, hjust = 1),
        axis.text.y = element_text(size = 14))

# Plot Variance Explained by Group
plot_variance_explained(MOFAobject.trained, x="group", y="factor", plot_total = T) + 
  theme(strip.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14),
        axis.text.x = element_text(size = 14,angle = 45, hjust = 1),
        axis.text.y = element_text(size = 14))

#### Factor Visualization ####

# Basic Factor Plot
plot_factor(MOFAobject.trained, 
            factor = 1:5,
            color_by = "group"
)

# Customized Factor Plot with Violins
p <- plot_factor(MOFAobject.trained, 
                 factors = c(1,2,3,4,5),
                 color_by = "group",
                 dot_size = 3,        
                 dodge = T,           
                 legend = F,          
                 add_violin = T,      
                 violin_alpha = 0.25  
) + theme(strip.text.y = element_text(size = 14),
          axis.title.x = element_text(size = 14),
          axis.title.y = element_text(size = 14),
          axis.text.x = element_text(size = 14,angle = 45, hjust = 1),
          axis.text.y = element_text(size = 14),
          panel.spacing = unit(0, "lines"))

print(p)

# Pairwise Factor Plots
plot_factors(MOFAobject.trained, 
             factors = 1:5,
             color_by = "group"
)

#### Weight Analysis ####

# View Weights for Proteomics
plot_weights(MOFAobject.trained,
             view = "Proteomics",
             factor = 1,
             nfeatures = 5,    
             scale = T,          
             abs = F             
)

# View Weights for Transcriptomics
plot_weights(MOFAobject.trained,
             view = "Transcriptomics",
             factor = 1,
             nfeatures = 5,     
             scale = T,          
             abs = F             
)

# Top Weights for Factor 3
plot_top_weights(MOFAobject.trained,
                 view = "Proteomics",
                 factor = 3,
                 nfeatures = 10,
                 abs = FALSE,
                 scale = FALSE,
)
plot_top_weights(MOFAobject.trained,
                 view = "Transcriptomics",
                 factor = 3,
                 nfeatures = 10,
                 abs = FALSE,
                 scale = FALSE,
)

# Standard Heatmap (Transcriptomics, Factor 1)
plot_data_heatmap(MOFAobject.trained,
                  view = "Transcriptomics",         
                  factor = 1,             
                  features = 50,          
                  cluster_rows = TRUE, cluster_cols = FALSE,
                  show_rownames = TRUE, show_colnames = TRUE
)

#### Custom Heatmap (Top Features Factor 3) ####

# Combine all sample matrices
data_matrix <- do.call(cbind, get_data(MOFAobject.trained, views = "view_1")[[1]])

# Check dimensions
dim(data_matrix)         
colnames(data_matrix)    

# Extract Top 50 Features (Factor 1, view 0)
weights <- get_weights(MOFAobject.trained, 
                       views = "view_0", 
                       factors = 1,
                       as.data.frame = TRUE)

top_features <- weights %>%
  arrange(desc(abs(value))) %>%
  pull(feature) %>%
  unique() %>%
  head(50)
top_features <- as.character(top_features)
data_subset <- data_matrix[top_features, ]

# Sort columns
ordered_cols <- gtools::mixedsort(colnames(data_subset))
data_subset <- data_subset[, ordered_cols]

# Create Annotations
sample_groups <- c(
  "Ctrl_0h", "Ctrl_0h", "Ctrl_0h", "Ctrl_0h",
  "Ctrl_24h", "Ctrl_24h", "Ctrl_24h", "Ctrl_24h",
  "Recovery", "Recovery", "Recovery", "Recovery",
  "Stress", "Stress", "Stress", "Stress"
)
names(sample_groups) <- colnames(data_matrix)  

sample_names <- colnames(data_subset)
annotation_col <- data.frame(Group = sample_groups[sample_names])
rownames(annotation_col) <- sample_names 

annotation_colors <- list(
  Group = c(
    "Ctrl_0h" = "darkgreen",
    "Ctrl_24h" = "beige",
    "Recovery" = "olivedrab",
    "Stress" = "tan"
  )
)

# Plot Pheatmap
pheatmap::pheatmap(data_subset,
                   cluster_rows = TRUE,
                   cluster_cols = FALSE,
                   show_rownames = TRUE,
                   show_colnames = TRUE,
                   annotation_col = annotation_col,
                   annotation_colors = annotation_colors)

#### Dimensionality Reduction & Export ####


set.seed(42)

# Run t-SNE on MOFA factors
model <- run_tsne(MOFAobject.trained, perplexity = 2)

plot_dimred(model,
            method = "TSNE", 
            color_by = "group"
)

# Extract and Filter Weights
weights_df <- get_weights(MOFAobject.trained, view = "Transcriptomics", factor = 3, as.data.frame = TRUE)
strong_weights <- subset(weights_df, abs(value) > 0.5) 

length(strong_weights$feature)

# Export Weights
write.csv(weights_df, "C:/Users/felip/Documents/Mestrado/Tese/Multiomics/WeightsRecoveryTranscrip.csv", row.names = FALSE)