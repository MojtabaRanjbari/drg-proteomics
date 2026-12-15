# 1. Load packages ----

library(readxl)
library(dplyr)
library(stringr)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(grid)

# 2. Input and output paths ----
# Both paths are relative to the repository folder.

file_path <- file.path("data", "normalized_data.xlsx")
results_dir <- "results"

# Create the results folder if it does not exist yet
if (!dir.exists(results_dir)) {
  dir.create(results_dir, recursive = TRUE)}

# 3. Read the Excel file ----
# The data are on the first sheet

raw <- read_excel(
  file_path,
  sheet = 1,
  col_names = FALSE)

# 4. Keep the data rows and columns ----
# Drop the two header rows (sample names and group names)
# and the empty spacer column (column H)

df <- raw[-c(1, 2), c(1:7, 9:12)]

colnames(df) <- c( "Protein_full", "B2M_D3", "B2M_D2", "B2M_D1",
                   "Random_D3", "Random_D2", "Random_D1",
                   "Average_B2M_excel", "Average_Random_excel", "FC_excel","p_excel")

# 5. Check for missing values ----
# Both lines should print 0

print(sum(is.na(df$Protein_full) | df$Protein_full == ""))
print(sum(is.na(df)))

# 6. Convert columns to numbers ----

numeric_cols <- c( "B2M_D1", "B2M_D2", "B2M_D3", "Random_D1", "Random_D2", "Random_D3",
                   "Average_B2M_excel", "Average_Random_excel", "FC_excel","p_excel")

df <- df %>%
  mutate(
    Protein_full = as.character(Protein_full),
    across(all_of(numeric_cols), as.numeric))

# 7. Recalculate averages, fold change, log2 fold change and -log10(p) ----
# The p-value is not recalculated in R. It comes from the Excel file
# (Excel TTEST: two-tailed, two-sample, equal variance).

df <- df %>%
  mutate(
    Average_B2M_R = (B2M_D1 + B2M_D2 + B2M_D3) / 3,
    Average_Random_R = (Random_D1 + Random_D2 + Random_D3) / 3,

    FC_R = Average_B2M_R / Average_Random_R,

    log2FC_R = log2(FC_R),
    neg_log10_p = -log10(p_excel))

# 8. QC: compare R calculations with the Excel values ----
# Each line prints the largest difference; values close to 0 mean R and Excel agree

print(max(abs(df$Average_B2M_R - df$Average_B2M_excel)))
print(max(abs(df$Average_Random_R - df$Average_Random_excel)))
print(max(abs(df$FC_R - df$FC_excel)))

# 9. Thresholds ----
# Significant: p < 0.05 and fold change >= 1.5 (up) or <= 1/1.5 (down)

p_cutoff <- 0.05
fc_cutoff <- 1.5
down_cutoff <- 1 / fc_cutoff

# 10. Classify proteins ----

df <- df %>%
  mutate(
    regulation = case_when(
      p_excel < p_cutoff & FC_R >= fc_cutoff ~ "Up_in_assembled",
      p_excel < p_cutoff & FC_R <= down_cutoff ~ "Down_in_assembled",
      TRUE ~ "Not_significant"))

# 11. Clean protein labels ----
# Protein_full looks like "Q0P5M9|MFS10_BOVIN|protein name":
# UniProt ID, entry name, then the protein name

df <- df %>%
  mutate(
    UniProt_ID = str_extract(Protein_full, "^[^|]+"),
    Entry_name = str_extract(Protein_full, "(?<=\\|)[^|]+"),
    Protein_label = str_remove(Entry_name, "_BOVIN$"),
    Protein_label = ifelse(is.na(Protein_label), Protein_full, Protein_label))

# 12. Table of significant proteins ----

sig_df <- df %>%
  filter(regulation != "Not_significant")

# 13. Proteins to label on the volcano plot ----
# All up-regulated proteins and the 10 down-regulated proteins with the lowest p-values

label_df <- bind_rows(

  sig_df %>% filter(regulation == "Up_in_assembled"),

  sig_df %>% filter(regulation == "Down_in_assembled") %>% arrange(p_excel) %>%
    slice_head(n = 10))

# 14. Volcano plot ----
# ggrepel places the labels starting from random positions;
# seed = 1 keeps the label positions the same on every run

volcano_plot <- ggplot(df, aes(x = log2FC_R, y = neg_log10_p)) +
  geom_point( aes(color = log2FC_R, size = neg_log10_p),
    alpha = 0.70) +
  geom_vline( xintercept = log2(fc_cutoff), linetype = "dashed") +
  geom_vline( xintercept = -log2(fc_cutoff), linetype = "dashed") +
  geom_hline( yintercept = -log10(p_cutoff), linetype = "dashed") +
  geom_text_repel( data = label_df, aes(label = Protein_label), size = 3.2,
                   max.overlaps = 30, box.padding = 0.4, point.padding = 0.25,
                   seed = 1) +
  scale_color_gradient2( low = "blue3", mid = "lightgray", high = "red3", midpoint = 0,
                         name = "Log2(FC)") +
  scale_size_continuous( range = c(1, 6), breaks = -log10(c(0.1, 0.05, 0.01, 0.001)),
                         labels = c("0.1", "0.05", "0.01", "0.001"), name = "P-value") +
  labs( title = "Differential protein abundance: assembled vs monolayer",
        x = "log2 fold change (assembled / monolayer)",
        y = "-log10(p-value)") +
  theme_bw() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 9))

print(volcano_plot)

# 15. Save the volcano plot ----

ggsave( filename = file.path(results_dir, "volcano_assembled_vs_monolayer.png"),
        plot = volcano_plot, width = 10, height = 6, dpi = 300)

ggsave( filename = file.path(results_dir, "volcano_assembled_vs_monolayer.pdf"),
        plot = volcano_plot, width = 10, height = 6)

# 16. Save the result tables ----

write.csv( df,file.path(results_dir, "all_proteins_with_R_reanalysis.csv"),row.names = FALSE)

write.csv( sig_df, file.path(results_dir, "significant_proteins_76down_4up.csv"),
           row.names = FALSE)

write.csv( label_df, file.path(results_dir, "labeled_proteins_on_volcano.csv"),
           row.names = FALSE)

# 17. Heatmap of the significant proteins ----

heatmap_df <- sig_df %>%
  select(
    Protein_label, regulation,
    B2M_D1, B2M_D2, B2M_D3,
    Random_D1, Random_D2, Random_D3
  )

# Numeric matrix: one row per protein, one column per sample
heatmap_matrix <- heatmap_df %>%
  select(
    B2M_D1, B2M_D2, B2M_D3,
    Random_D1, Random_D2, Random_D3
  ) %>%
  as.matrix()

# Protein names as row names
rownames(heatmap_matrix) <- make.unique(heatmap_df$Protein_label)

# Scale each protein (row) to a z-score
heatmap_matrix_scaled <- t(scale(t(heatmap_matrix)))

# Shorter column names for the plot
colnames(heatmap_matrix_scaled) <- c(
  "Assembled_D1", "Assembled_D2", "Assembled_D3",
  "Monolayer_D1", "Monolayer_D2", "Monolayer_D3"
)

# Column annotation: the condition of each sample
sample_annotation <- data.frame(
  Condition = c(
    "Assembled", "Assembled", "Assembled",
    "Monolayer", "Monolayer", "Monolayer"
  )
)

rownames(sample_annotation) <- colnames(heatmap_matrix_scaled)

# Colors for the condition annotation
ann_colors <- list( Condition = c( Assembled = "seagreen3", Monolayer = "darkorange2"))

# Draw the heatmap (euclidean distance, complete linkage)
heatmap_plot <- pheatmap(
  heatmap_matrix_scaled,
  annotation_col = sample_annotation,
  annotation_colors = ann_colors,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method = "complete",
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 5,
  fontsize_col = 10,
  color = colorRampPalette(c("blue3", "white", "red4"))(100),
  main = "Differentially regulated proteins: assembled vs monolayer")

# 18. Save the heatmap ----

png( filename = file.path(results_dir, "heatmap_assembled_vs_monolayer.png"),
     width = 3000, height = 3600, res = 300, bg = "white")

grid.newpage()
grid.draw(heatmap_plot$gtable)
dev.off()

ggsave( filename = file.path(results_dir, "heatmap_assembled_vs_monolayer.pdf"),
        plot = heatmap_plot, width = 10, height = 12)
