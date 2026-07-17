install.packages(c(
  "readxl",
  "dplyr",
  "caret",
  "randomForest",
  "xgboost",
  "Metrics",
  "ggplot2"
))
library(readxl)
traits <- read_excel("Full_traits_dataset_499.xlsx")
cat("Traits shape:", dim(traits), "\n")
head(traits)
file.info("Biomass_962_all.maf005.vcf")$size / 1e6   # gives size in MB
# Reads just the header lines (the ones starting with ##) and the column line
header_line <- readLines("Biomass_962_all.maf005.vcf", n = 200)
header_line <- header_line[grepl("^#CHROM", header_line)]
# Count tab-separated fields, subtract the first 9 fixed columns
n_samples <- length(strsplit(header_line, "\t")[[1]]) - 9
n_samples
# Show the first 3 non-header lines
all_lines <- readLines("Biomass_962_all.maf005.vcf", n = 1000)
data_lines <- all_lines[!startsWith(all_lines, "#")]
cat(substr(data_lines[1], 1, 200), "\n")
# Show the sample names from the VCF
header_line <- readLines("Biomass_962_all.maf005.vcf", n = 200)
header_line <- header_line[grepl("^#CHROM", header_line)]
sample_names <- strsplit(header_line, "\t")[[1]][-(1:9)]
head(sample_names, 10)
install.packages("data.table")
# ============================================================
# VCF CONVERSION — run ONCE, then save as .rds
# ============================================================

library(data.table)

vcf_file <- "Biomass_962_all.maf005.vcf"

# Step A — get sample names from the header line
header_raw <- readLines(vcf_file, n = 500)
header_line <- header_raw[grepl("^#CHROM", header_raw)]
sample_names <- strsplit(header_line, "\t")[[1]][-(1:9)]
cat("Samples found:", length(sample_names), "\n")

# Step B — how many header lines are there? (so we can skip them)
n_skip <- sum(startsWith(header_raw, "#"))
cat("Header lines to skip:", n_skip, "\n")

# Step C — read the data portion with fread (very fast, low memory)
# We only keep the SNP ID column (col 3) and the genotype columns (cols 10+)
cat("Reading VCF data... (this takes a few minutes)\n")
t0 <- Sys.time()

vcf_dt <- fread(
  vcf_file,
  skip = n_skip,          # skip all ## and #CHROM header lines
  header = FALSE,
  sep = "\t",
  showProgress = TRUE
)

cat("Read time:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
cat("VCF dimensions:", dim(vcf_dt), "\n")

# Step D — extract SNP IDs and genotype columns
snp_ids <- vcf_dt[[3]]                          # S1_2163 etc.
gt_cols <- as.matrix(vcf_dt[, 10:ncol(vcf_dt)]) # genotype strings: "0/0", "0/1", "1/1", "./."
rm(vcf_dt); gc()                                # free memory

# Step E — convert genotype strings to 0/1/2/NA
# This is the slow-but-simple version. It takes ~2-5 min.
cat("Converting genotypes to 0/1/2...\n")
t0 <- Sys.time()

# Fast lookup: map each possible genotype string to a number
gt_to_num <- function(x) {
  out <- rep(NA_integer_, length(x))
  out[x == "0/0"] <- 0L
  out[x == "0/1" | x == "1/0"] <- 1L
  out[x == "1/1"] <- 2L
  out  # anything else (./. etc.) stays NA
}

# Apply column by column (each column is one sample)
snp_matrix <- apply(gt_cols, 2, gt_to_num)
rm(gt_cols); gc()

cat("Conversion time:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
cat("SNP matrix shape:", dim(snp_matrix), "\n")

# Step F — transpose so rows = accessions, cols = SNPs
# (VCF stores it the other way round)
snp_matrix <- t(snp_matrix)
rownames(snp_matrix) <- sample_names
colnames(snp_matrix) <- snp_ids

cat("After transpose:", dim(snp_matrix), "— rows are accessions now\n")

# Step G — save to compact binary format for fast reloading later
saveRDS(snp_matrix, "snp_matrix.rds")
cat("Saved to snp_matrix.rds\n")
cat("File size:", round(file.info("snp_matrix.rds")$size / 1e6, 1), "MB\n")
saveRDS(snp_matrix, "snp_matrix.rds")
cat("Saved! File size:", round(file.info("snp_matrix.rds")$size / 1e6, 1), "MB\n")
snp_matrix <- readRDS("snp_matrix.rds")   # ~2 seconds
# ============================================================
# SCI5003 Project 2 — Sorghum yield prediction (R)
# Tasks 1 through 6
# ============================================================

library(data.table)
library(readxl)
library(dplyr)
library(caret)
library(randomForest)
library(xgboost)
library(Metrics)
library(ggplot2)

set.seed(42)

# Reload if starting a fresh session:
# snp_matrix <- readRDS("snp_matrix.rds")
# traits     <- read_excel("Full_traits_dataset_499.xlsx")

# The traits file was read with all columns as character. Force numeric.
traits <- traits %>%
  mutate(across(-PI, ~ as.numeric(.)))

cat("SNP matrix:", dim(snp_matrix), "\n")
cat("Traits:    ", dim(traits), "\n")


# ============================================================
# TASK 1 — PCA on the SNP matrix (keep 95% variance)
# ============================================================

# Only keep accessions that are ALSO in the traits file
# (no point doing PCA on 962 if only 499 have phenotypes)
common_ids <- intersect(rownames(snp_matrix), traits$PI)
cat("Accessions in both datasets:", length(common_ids), "\n")

snp_subset <- snp_matrix[common_ids, ]
cat("SNP subset for PCA:", dim(snp_subset), "\n")

# ---- Handle missing values: impute with column mean ----
# Vectorised, much faster than looping
cat("Imputing missing SNP values...\n")
col_means <- colMeans(snp_subset, na.rm = TRUE)
# Replace any SNP where the entire column is NA with 0
col_means[is.na(col_means)] <- 0
na_positions <- which(is.na(snp_subset), arr.ind = TRUE)
snp_subset[na_positions] <- col_means[na_positions[, "col"]]

# Drop SNPs that have zero variance (can't contribute to PCA)
col_sd <- apply(snp_subset, 2, sd)
keep <- col_sd > 0
snp_subset <- snp_subset[, keep]
cat("SNPs after dropping zero-variance columns:", ncol(snp_subset), "\n")

# ---- Scale each SNP to [0, 1] range (brief: "numbers must range between 0-1") ----
cat("Scaling SNPs to [0, 1]...\n")
col_min <- apply(snp_subset, 2, min)
col_max <- apply(snp_subset, 2, max)
snp_scaled <- sweep(snp_subset, 2, col_min, "-")
snp_scaled <- sweep(snp_scaled, 2, col_max - col_min, "/")

# ---- Run PCA ----
cat("Running PCA... (this takes 1-2 minutes)\n")
t0 <- Sys.time()
pca_result <- prcomp(snp_scaled, center = TRUE, scale. = FALSE)
cat("PCA time:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")

# How many components explain 95% variance?
cumvar <- cumsum(pca_result$sdev^2) / sum(pca_result$sdev^2)
n_pcs <- which(cumvar >= 0.95)[1]
cat("PCs needed for 95% variance:", n_pcs, "\n")

# Keep just those PCs
X_pcs <- as.data.frame(pca_result$x[, 1:n_pcs])
X_pcs$PI <- rownames(X_pcs)

# Scree plot (save for the report)
png("pca_scree.png", width = 800, height = 500, res = 120)
plot(cumvar[1:min(200, length(cumvar))], type = "l", lwd = 2,
     xlab = "Number of principal components",
     ylab = "Cumulative variance explained",
     main = "PCA scree plot")
abline(h = 0.95, col = "red", lty = 2)
abline(v = n_pcs, col = "blue", lty = 3)
legend("bottomright", legend = c("95% threshold", paste0(n_pcs, " PCs")),
       col = c("red", "blue"), lty = c(2, 3))
dev.off()


# ============================================================
# TASK 3 — Merge genotype PCs with trait data
# ============================================================

merged_df <- inner_join(X_pcs, traits, by = "PI")
merged_df <- merged_df %>% filter(!is.na(Yield))
cat("Merged dataset:", dim(merged_df), "\n")


# ============================================================
# TASK 4 — 80:20 train/validation split
# ============================================================

pc_cols <- paste0("PC", 1:n_pcs)

train_idx <- createDataPartition(merged_df$Yield, p = 0.8, list = FALSE)
train_df  <- merged_df[train_idx, ]
val_df    <- merged_df[-train_idx, ]

X_train <- as.matrix(train_df[, pc_cols])
y_train <- train_df$Yield
X_val   <- as.matrix(val_df[, pc_cols])
y_val   <- val_df$Yield

cat("Train:", nrow(X_train), "  Val:", nrow(X_val), "\n")


# ============================================================
# TASK 5 — Random Forest and XGBoost with RANDOM search tuning
# ============================================================

ctrl <- trainControl(
  method = "cv",
  number = 5,
  search = "random",
  verboseIter = TRUE
)

# ---------- Random Forest ----------
cat("\nTraining Random Forest...\n")
rf_model <- train(
  x = X_train, y = y_train,
  method = "rf",
  trControl = ctrl,
  tuneLength = 15,
  ntree = 500
)
cat("\n--- Random Forest best ---\n")
print(rf_model$bestTune)
cat("Best CV RMSE:", min(rf_model$results$RMSE), "\n")

# ---------- XGBoost ----------
cat("\nTraining XGBoost...\n")
xgb_model <- train(
  x = X_train, y = y_train,
  method = "xgbTree",
  trControl = ctrl,
  tuneLength = 20,
  verbosity = 0
)
cat("\n--- XGBoost best ---\n")
print(xgb_model$bestTune)
cat("Best CV RMSE:", min(xgb_model$results$RMSE), "\n")


# ============================================================
# TASK 6 — Evaluate on the validation set
# ============================================================

evaluate <- function(name, model, X_val, y_val) {
  preds    <- predict(model, X_val)
  rmse_val <- rmse(y_val, preds)
  r2_val   <- cor(y_val, preds)^2
  cat(sprintf("%-15s  RMSE = %.4f   R^2 = %.4f\n", name, rmse_val, r2_val))
  list(preds = preds, rmse = rmse_val, r2 = r2_val)
}

cat("\n=== Validation performance ===\n")
rf_eval  <- evaluate("Random Forest", rf_model,  X_val, y_val)
xgb_eval <- evaluate("XGBoost",       xgb_model, X_val, y_val)

# Predicted vs observed plot
plot_df <- rbind(
  data.frame(observed = y_val, predicted = rf_eval$preds,  model = "Random Forest"),
  data.frame(observed = y_val, predicted = xgb_eval$preds, model = "XGBoost")
)
p <- ggplot(plot_df, aes(x = observed, y = predicted)) +
  geom_point(alpha = 0.7) +
  geom_abline(slope = 1, intercept = 0, color = "red", linetype = "dashed") +
  facet_wrap(~ model) +
  labs(x = "Observed Yield", y = "Predicted Yield",
       title = "Predicted vs observed (validation set)") +
  theme_minimal()
print(p)
ggsave("predicted_vs_observed.png", p, width = 10, height = 5, dpi = 150)

# Summary table for the report
results_table <- data.frame(
  Model = c("Random Forest", "XGBoost"),
  RMSE  = c(rf_eval$rmse,  xgb_eval$rmse),
  R2    = c(rf_eval$r2,    xgb_eval$r2)
)
cat("\n=== Summary ===\n")
print(results_table)
write.csv(results_table, "model_results.csv", row.names = FALSE)