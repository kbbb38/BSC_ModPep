# Load necessary library
library(dplyr)

# Define the input and output file paths
input_file <- "/Users/kilianmalek/Desktop/BSCModPep/data/b1948_293T_proteinID_12B_QE3_122212/mzTab/b1948.mztab"  # Replace with your actual file name
output_file <- "/Users/kilianmalek/Desktop/BSCModPep/data/b1948_293T_proteinID_12B_QE3_122212/mzTab/b1948_correct_charge.mztab"  # Replace with your desired output file name

# Read the entire file as a vector of lines
lines <- readLines(input_file)

# Loop through each line, looking for PSM lines
for (i in seq_along(lines)) {
  # Check if the line starts with "PSM"
  if (startsWith(lines[i], "PSM")) {
    # Split the line by tab to get all fields
    fields <- strsplit(lines[i], "\t")[[1]]
    
    # Convert the 4th field (assuming it is the charge column) to an integer
    fields[12] <- as.integer(as.numeric(fields[12]))
    
    # Reassemble the line
    lines[i] <- paste(fields, collapse = "\t")
  }
}

# Write the modified lines back to a new file
writeLines(lines, con = output_file)