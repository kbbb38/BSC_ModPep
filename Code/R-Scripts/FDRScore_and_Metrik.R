library(readr)
library(ggplot2)
library(viridis)
library(patchwork)  # Make sure to load patchwork for combining plots

# Read the .txt file
data <- read_delim('/Users/kilianmalek/Desktop/BSCModPep/Visuals/deNovo/Scatter/b1948_new.txt', 
                   delim = ' ', 
                   col_names = c('Coverage', 'FDR_Score', 'Group'))

# Calculate correlation if needed
correlation <- cor(data$FDR_Score, data$Coverage, method = "pearson")

# Create the scatter plot
plot1 <- ggplot(data, aes(x = Coverage, y = FDR_Score, color = as.factor(Group))) +
  geom_point(alpha = 0.4, size = 0.5) +
  theme_minimal() +
  labs(x = "Coverage",
       y = "FDR Score",
       color = 'Gruppe') +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.position = 'bottom',
    legend.direction = "horizontal",
    legend.box = "horizontal"
  ) +
  scale_color_manual(values = c("0" = "#D33F49", "1" = "#454E9E"),
                     labels = c("0" = "Nicht 'Masked'", "1" = "'Masked'"))

# Create the density plot
plot2 <- ggplot(data, aes(x = Coverage, fill = as.factor(Group))) +
  geom_density(alpha = 0.4) +
  theme_minimal() +
  labs(x = "Coverage",
       y = "Dichte") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.position = 'none'  # Ensure the legend is not shown here
  ) +
  scale_fill_manual(values = c("0" = "#D33F49", "1" = "#454E9E"),
                    labels = c("0" = "Nicht 'Masked'", "1" = "'Masked'"))

# Combine the plots and add a shared legend
combined_plot <- (plot1 | plot2) +
  plot_layout(guides = 'collect', axis_titles = 'collect') +
  plot_annotation(
    title = "Kermit-Datensatz",
    theme = theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
                  legend.position = 'bottom')
  ) 

# Display the combined plot
print(combined_plot)
correlation
