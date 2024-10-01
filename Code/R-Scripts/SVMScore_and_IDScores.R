library(readr)
library(ggplot2)
library(viridis)
library(patchwork)  # For arranging plots

# Read the .txt files
data1 <- read_delim('/Users/kilianmalek/Desktop/BSCModPep/Visuals/QC/SVM_v_PEP/b1948.txt', 
                    delim = ' ', 
                    col_names = c('SVM_Score', 'Identification_Score', 'Gruppe'))

data2 <- read_delim('/Users/kilianmalek/Desktop/BSCModPep/Visuals/QC/SVM_v_PEP/kermit.txt', 
                    delim = ' ', 
                    col_names = c('SVM_Score', 'Identification_Score', 'Gruppe'))

# Function to create a plot
create_plot <- function(data, title) {
  ggplot(data, aes(x = SVM_Score, y = Identification_Score, color = as.factor(Gruppe))) +
    geom_point(alpha = 0.4, size = 0.5) +
    theme_minimal() +
    labs(title = title,
         x = 'SVM Score',
         y = 'Fragger Score',
         color = 'Gruppe') +  # Removed x and y labels here
    theme(
      axis.title = element_blank(),  # Remove axis titles from individual plots
      axis.text = element_text(size = 10),
      plot.title = element_text(hjust = 0.5, size = 11, face = "plain")
    ) +
    scale_color_manual(values = c("0" = "#D33F49", "1" = "#454E9E"),
                       labels = c("0" = "Nicht 'Masked'", "1" = "'Masked'"))
}

# Create the plots with titles
plot1 <- create_plot(data1, "B1948")
plot2 <- create_plot(data2, "Kermit")

# Combine the plots and collect the legend
combined_plot <- plot1 + plot2 +
  plot_layout(guides = 'collect', axis_titles = 'collect') +  # Collect the legend
  plot_annotation(
    title = "Fragger Score gegen SVM Score",
    theme = theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))
  ) 

# Apply the legend settings to the combined plot
combined_plot <- combined_plot & 
  theme(legend.position = 'bottom',
        legend.direction = "horizontal",
        legend.box = "horizontal",
        # Adjust the position and style of the shared axis labels
        axis.title = element_text(size = 12),
        axis.title.x = element_text(margin = margin(t = 10, r = 0, b = 0, l = 0)),
        axis.title.y = element_text(margin = margin(t = 0, r = 10, b = 0, l = 0)))

# Display the combined plot
print(combined_plot)