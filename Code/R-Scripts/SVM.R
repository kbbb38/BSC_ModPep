# Load required libraries
library(readr)
library(e1071)
library(caret)

# Read the CSV file
data <- read_csv("/Users/kilianmalek/Desktop/BSCModPep/data/b1948_293T_proteinID_12B_QE3_122212/svm/groups.csv")

# Ensure the 'group' column is a factor
data$group <- as.factor(data$group)

# Prepare the data
features <- names(data)[names(data) != "group"]
X <- data[, features]
y <- data$group

# Remove any rows with NA values
complete_cases <- complete.cases(X, y)
X <- X[complete_cases, ]
y <- y[complete_cases]

# Set up 10-fold cross-validation
set.seed(123)  # for reproducibility
folds <- createFolds(y, k = 10, list = TRUE, returnTrain = FALSE)

# Initialize vectors to store performance metrics
accuracies <- numeric(10)
precisions <- numeric(10)
recalls <- numeric(10)
f1_scores <- numeric(10)

# Perform 10-fold cross-validation
for (i in 1:10) {
  # Split data into training and test sets
  test_indices <- folds[[i]]
  X_train <- X[-test_indices, ]
  y_train <- y[-test_indices]
  X_test <- X[test_indices, ]
  y_test <- y[test_indices]
  
  # Create and train the SVM model with linear kernel
  tryCatch({
    svm_model <- svm(x = X_train, y = y_train, kernel = "linear", cost = 1)
    
    # Make predictions on the test set
    predictions <- predict(svm_model, X_test)
    
    # Ensure predictions and y_test have the same length
    if (length(predictions) != length(y_test)) {
      stop("Mismatch in length between predictions and actual values")
    }
    
    # Calculate performance metrics
    confusion_matrix <- table(Predicted = predictions, Actual = y_test)
    accuracies[i] <- sum(diag(confusion_matrix)) / sum(confusion_matrix)
    precisions[i] <- confusion_matrix[2,2] / sum(confusion_matrix[2,])
    recalls[i] <- confusion_matrix[2,2] / sum(confusion_matrix[,2])
    f1_scores[i] <- 2 * (precisions[i] * recalls[i]) / (precisions[i] + recalls[i])
  }, error = function(e) {
    cat("Error in fold", i, ":", conditionMessage(e), "\n")
    accuracies[i] <- precisions[i] <- recalls[i] <- f1_scores[i] <- NA
  })
}

# Calculate and print average performance metrics
cat("Average Accuracy:", mean(accuracies, na.rm = TRUE), "\n")
cat("Average Precision:", mean(precisions, na.rm = TRUE), "\n")
cat("Average Recall:", mean(recalls, na.rm = TRUE), "\n")
cat("Average F1 Score:", mean(f1_scores, na.rm = TRUE), "\n")

# Print standard deviations
cat("\nStandard Deviation of Accuracy:", sd(accuracies, na.rm = TRUE), "\n")
cat("Standard Deviation of Precision:", sd(precisions, na.rm = TRUE), "\n")
cat("Standard Deviation of Recall:", sd(recalls, na.rm = TRUE), "\n")
cat("Standard Deviation of F1 Score:", sd(f1_scores, na.rm = TRUE), "\n")

# If you want to train a final model on all data
final_model <- svm(x = X, y = y, kernel = "linear", cost = 1)
print(final_model)