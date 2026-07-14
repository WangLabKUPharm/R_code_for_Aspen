# Load required libraries
library(ggplot2)
library(dplyr)

# 1. Load the data
david_data <- read.csv("DAVIDChartReport_demolist1_2026-07-09.csv", stringsAsFactors = FALSE)

# 2. Preprocess and filter the data
# and create a -log10(P-Value) column for better visualization.
plot_data <- david_data %>%
  filter(FDR < 0.05) %>% 
  mutate(
    NegLogP = -log10(P.Value),
    # Clean up Term names if they contain IDs (e.g., "GO:0061844~antimicrobial...")
    Term = gsub(".*~", "", Term) 
  ) %>%
  # Select the top 20 most significant terms if the list is too long
  arrange(FDR) %>%
  slice_head(n = 20)

# 3. Create the bubble plot
bubble_plot <- ggplot(plot_data, aes(x = Fold.Enrichment, y = reorder(Term, Fold.Enrichment))) +
  geom_point(aes(size = Count, color = NegLogP), alpha = 0.8) +
  scale_color_gradientn(
    colors = c("blue", "green", "yellow", "red"),
    name = expression(-log[10] * "(P-Value)")
  ) +
  scale_size_continuous(
    range = c(3, 12), 
    name = "Gene Count"
  ) +
  labs(
    title = "DAVID Functional Enrichment Analysis",
    subtitle = "Top Significant Terms (FDR < 0.05)",
    x = "Fold Enrichment",
    y = "Functional Category / Term"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    axis.text.y = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, face = "italic"),
    legend.position = "right"
  )

# 4. Display and save the plot
print(bubble_plot)
ggsave("david_bubble_plot.png", plot = bubble_plot, width = 10, height = 8, dpi = 300)