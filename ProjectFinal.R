# Step 1: Load libraries

library(tidyverse)    
library(caret)        
library(ggplot2)      
library(corrplot)     
library(psych)        

# Step 2: Read the dataset
data <- read.csv("Data Analytics/nkiproject.csv", header = TRUE, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM", check.names = TRUE)


names(data)

# Step 3: Inspect structure
str(data)
summary(data)

# Check missing values
colSums(is.na(data))



vars_to_keep <- c(
  "B01_Profile_70_genes",
  "E02_Event_DMFS_2005",
  "Cl01_Age",
  "Cl02_pN_pos",
  "Cl03_Size_.mm.",
  "H02A_Type2007",
  "H03_ANGIOINV2001",
  "H04_centralcoll",
  "H05_matrix",
  "H06_necrosis",
  "H08D_grade_07",
  "H09A_lymphinf2005",
  "M01B_PIK3CA",
  "M02G_TP53",
  "I01_ER_2007",
  "I02_PR_2007",
  "I02B_ER_PR_clinical",
  "I03_HER2_2007",
  "I06_CMYC_2007",
  "I11_P53_2007"
)

data_sub <- data[, vars_to_keep]

# Check missing values
colSums(is.na(data_sub))

summary(data_sub)

# Columns with few missing values (<= 5)
cols_to_remove_na <- c("H04_centralcoll", "H05_matrix", "H06_necrosis")

library("dplyr")
library(tidyr)
library(tidyverse)

# Remove rows with NAs in those columns
data_sub <- data_sub %>% drop_na(all_of(cols_to_remove_na))

# Check missing values
colSums(is.na(data_sub))
summary(data_sub)

nrow(data_sub)

# Convert numeric scores into 3 ordered categories
data_sub$H08D_grade_07 <- cut(
  data_sub$H08D_grade_07,
  breaks = c(2, 5, 7, 9),
  labels = c("Grade_I", "Grade_II", "Grade_III"),
  ordered_result = TRUE
)

str(data_sub)

factor_cols <- c(
  "B01_Profile_70_genes", "E02_Event_DMFS_2005", "H02A_Type2007",
  "H03_ANGIOINV2001", "H04_centralcoll", "H05_matrix", "H06_necrosis",
  "H08D_grade_07", "H09A_lymphinf2005", "M01B_PIK3CA", "M02G_TP53",
  "I02B_ER_PR_clinical", "I03_HER2_2007"
)

numeric_cols <- c(
  "Cl01_Age", "Cl02_pN_pos", "Cl03_Size_.mm.",
  "I01_ER_2007", "I02_PR_2007", "I06_CMYC_2007", "I11_P53_2007"
)

names(data_sub)

# Convert categorical columns to factors
data_sub[factor_cols] <- lapply(data_sub[factor_cols], as.factor)

# Ensure numeric columns are numeric
data_sub[numeric_cols] <- lapply(data_sub[numeric_cols], as.numeric)

# Check structure
str(data_sub)


library(caret)

# Separate numeric and factor columns
num_cols <- sapply(data_sub, is.numeric)
fact_cols <- sapply(data_sub, is.factor) | sapply(data_sub, is.ordered)

num_cols

# Preprocess numeric data with median imputation
pre_proc_num <- preProcess(data_sub[, num_cols], method = "medianImpute")
data_num_imputed <- predict(pre_proc_num, data_sub[, num_cols])

# Replace NA in factors with the most frequent category
data_fact_imputed <- data_sub[, fact_cols]
data_fact_imputed <- lapply(data_fact_imputed, function(x) {
  x[is.na(x)] <- names(which.max(table(x)))
  return(x)
})
data_fact_imputed <- as.data.frame(data_fact_imputed)

# Combine imputed numeric and factor data
data_imputed <- cbind(data_num_imputed, data_fact_imputed)

# Reorder columns to match original order
data_imputed <- data_imputed[, names(data_sub)]

# Verify missing values
colSums(is.na(data_imputed))

str(data_imputed)

summary(data_imputed)

#### EDA

# Class balance
table(data_imputed$E02_Event_DMFS_2005)

# Numeric predictor comparison
library(ggplot2)
num_columns <- c("Cl01_Age", "Cl02_pN_pos", "Cl03_Size_.mm.")
for (col in num_columns) {
  print(
    ggplot(data_imputed, aes(x = E02_Event_DMFS_2005, y = .data[[col]], fill = E02_Event_DMFS_2005)) +
      geom_boxplot() +
      labs(title = paste("Distribution of", col, "by Metastasis Event")) +
      theme_minimal()
  )
}

ggplot(data_imputed, aes(x = E02_Event_DMFS_2005, y = .data[["Cl01_Age"]], fill = E02_Event_DMFS_2005)) +
  geom_boxplot() +
  labs(title = paste("Distribution of", "Cl01_Age", "by Metastasis Event")) +
  theme_minimal()

ggplot(data_imputed, aes(x = E02_Event_DMFS_2005, y = .data[["Cl02_pN_pos"]], fill = E02_Event_DMFS_2005)) +
  geom_boxplot() +
  labs(title = paste("Distribution of", "Cl02_pN_pos", "by Metastasis Event")) +
  theme_minimal()



# Tumor grade vs metastasis
ggplot(data_imputed, aes(x = H08D_grade_07, fill = E02_Event_DMFS_2005)) +
  geom_bar(position = "dodge") +
  labs(title = "Tumor Grade vs Metastasis", x = "Grade", y = "Count") +
  theme_minimal()

# ER, PR, HER2 vs Metastasis
ggplot(data_imputed, aes(x = factor(E02_Event_DMFS_2005), y = I01_ER_2007, fill = E02_Event_DMFS_2005)) +
  geom_boxplot() + labs(title = "ER % vs Metastasis", x = "Metastasis (0=No,1=Yes)", y = "ER %")

ggplot(data_imputed, aes(x = factor(E02_Event_DMFS_2005), y = I02_PR_2007, fill = E02_Event_DMFS_2005)) +
  geom_boxplot() + labs(title = "PR % vs Metastasis", x = "Metastasis", y = "PR %")

ggplot(data_imputed, aes(x = I03_HER2_2007, fill = E02_Event_DMFS_2005)) +
  geom_bar(position = "dodge") + labs(title = "HER2 Status vs Metastasis")

str(data_imputed)

library(corrplot)
# Select only numeric columns
numerical_data <- data_imputed[, sapply(data_imputed, is.numeric)]

# Check what got selected
names(numerical_data)

# Compute correlation (ignore missing values)
corr_matrix <- cor(numerical_data, use = "pairwise.complete.obs")

# Visualize
corrplot(corr_matrix, method = "color", type = "upper", 
         tl.col = "black", tl.srt = 45)

# Prognosis distribution
ggplot(data_imputed, aes(x = B01_Profile_70_genes, fill = B01_Profile_70_genes)) +
  geom_bar() + labs(title = "Prognosis Distribution (Good vs Poor)") +
  theme_minimal()

# check distribution

# Select only numeric columns
numerical_columns <- names(data_imputed)[sapply(data_imputed, is.numeric)]

# Check what got selected
print(numerical_columns)

# Plot histograms for all numeric columns
par(mfrow = c(3, 3))
for (col in numerical_columns) {
  hist(data_imputed[[col]],
       main = col,
       xlab = "",
       col = "skyblue",
       border = "white")
}
par(mfrow = c(1, 1))

# Log transform skewed ones safely
to_log <- c("Cl02_pN_pos", "Cl03_Size_.mm.", "I01_ER_2007", "I02_PR_2007", "I06_CMYC_2007", "I11_P53_2007")

for (col in to_log) {
  data_imputed[[col]] <- log1p(data_imputed[[col]])
}

# Standardize all numeric variables
data_imputed[numerical_columns] <- scale(data_imputed[numerical_columns])

# Check result
summary(data_imputed[numerical_columns])

apply(data_imputed[numerical_columns], 2, sd)



