# Load required libraries
library(ggplot2)
library(tidyr)
library(dplyr)

# Read the data (you'll need to do this for both datasets)
data1 <- read.csv("/Users/kilianmalek/Desktop/BSCModPep/Visuals/Dependent_Search/New/RT/b1948_Deamidation.csv", header=FALSE, stringsAsFactors=FALSE)
# Assuming you have a second dataset, read it similarly:
data2 <- read.csv("/Users/kilianmalek/Desktop/BSCModPep/Visuals/Dependent_Search/New/RT/kermit_Deamidation.csv", header=FALSE, stringsAsFactors=FALSE)

# Give meaningful names to the columns for both datasets
colnames(data1) <- c("Modifications", paste0("Rt_delta", 1:(ncol(data1)-1)))
# Do the same for data2 if you have it
colnames(data2) <- c("Modifications", paste0("Rt_delta", 1:(ncol(data2)-1)))

# Function to prepare data for plotting
prepare_data <- function(data, modification, dataset_name) {
  row <- data[data$Modifications == modification, ]
  values <- pivot_longer(row, cols = starts_with("Rt_delta"), names_to = "Rt_delta", values_to = "value")
  values <- values %>% 
    filter(!is.na(value)) %>%
    mutate(Datensatz = dataset_name)
  return(values)
}

# Function to create a comparative histogram
create_comparative_histogram <- function(data1, data2, modification1, modification2, dataset1_name = "b1948", dataset2_name = "Kermit") {
  # Prepare data
  values1 <- prepare_data(data1, modification1, dataset1_name)
  values2 <- prepare_data(data2, modification2, dataset2_name)
  
  # Combine data
  combined_values <- rbind(values1, values2)
  
  # Calculate statistics
  stats <- combined_values %>%
    group_by(Datensatz) %>%
    summarise(
      mean = mean(value, na.rm = TRUE),
      variance = var(value, na.rm = TRUE)
    )
  
  print(stats$variance[1])
  print(stats$variance[2])
  print(stats$mean[1])
  print(stats$mean[2])
  
  # Create the histogram using ggplot2
  p <- ggplot(combined_values, aes(x = value, fill = Datensatz)) +
    geom_histogram(position = "identity", alpha = 0.5, bins = 100) +
    labs(
      x = "∆RT",
      y = "Anzahl"
    ) +
    scale_fill_manual(values = c("#d33f49", "#454e9e")) +
    theme_minimal() +
    theme(
      plot.title = element_text(size = 14, face = "bold"),
      plot.subtitle = element_text(size = 10),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10),
      legend.position = c(.85, .75),
      legend.background = element_rect(fill = "#DDDDDD", color = NA),  # Darker background
      legend.key = element_rect(fill = "#DDDDDD", color = NA) 
    ) +
    xlim(-4000, 4000)
  
  return(p)
}

# Example usage (uncomment and modify as needed):
p <- create_comparative_histogram(data1, data2, "1", "1", "b1948", "Kermit")
# ggsave("comparative_histogram.png", p, width = 12, height = 8, dpi = 300)
print(p)