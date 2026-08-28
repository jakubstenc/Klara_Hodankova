# Script to parse Heterospecific Pollen (HP) and test correlations

df <- read.csv("data/Pollen_height.csv", stringsAsFactors = FALSE)

# Function to parse HP column: splits by '+' and sums the values
parse_hp <- function(x) {
  if (is.na(x) || trimws(x) == "") return(NA)
  # Remove any spaces, split by +
  parts <- strsplit(as.character(x), "\\+")[[1]]
  sum(as.numeric(parts), na.rm = TRUE)
}

# Calculate total HP per flower
df$HP_total <- sapply(df$HP, parse_hp)
df$plant_height <- as.numeric(df$plant_height)
df$pollen <- as.numeric(df$pollen)
df$tubes <- as.numeric(df$tubes)

# Filter for valid rows
df_clean <- df[!is.na(df$HP_total), ]
df_clean$proportion <- ifelse(df_clean$pollen > 0, df_clean$tubes / df_clean$pollen, NA)

# Calculate correlations (Spearman to handle non-normal distributions)
cor_height <- cor.test(df_clean$HP_total, df_clean$plant_height, method = "spearman", exact=FALSE)
cor_pollen <- cor.test(df_clean$HP_total, df_clean$pollen, method = "spearman", exact=FALSE)
cor_tubes <- cor.test(df_clean$HP_total, df_clean$tubes, method = "spearman", exact=FALSE)
cor_prop <- cor.test(df_clean$HP_total, df_clean$proportion, method = "spearman", exact=FALSE)

cat("Summary of Total HP:\n")
print(summary(df_clean$HP_total))
cat("\nSpearman Correlations with Total HP:\n")
cat("Plant Height:       rho = ", round(cor_height$estimate, 3), ", p = ", round(cor_height$p.value, 4), "\n")
cat("Conspecific Pollen: rho = ", round(cor_pollen$estimate, 3), ", p = ", round(cor_pollen$p.value, 4), "\n")
cat("Pollen Tubes:       rho = ", round(cor_tubes$estimate, 3), ", p = ", round(cor_tubes$p.value, 4), "\n")
cat("Tubes Proportion:   rho = ", round(cor_prop$estimate, 3), ", p = ", round(cor_prop$p.value, 4), "\n")

# Create a 4-panel plot
jpeg("plot_hp_correlations.jpg", width = 1000, height = 1000, res = 100)
par(mfrow = c(2, 2))

# 1. HP vs Plant Height
plot(df_clean$plant_height, df_clean$HP_total, 
     xlab="Plant Height", ylab="Total Heterospecific Pollen", 
     main="HP vs Plant Height", pch=19, col=adjustcolor("purple", alpha.f=0.6))
legend("topright", bty="n", text.col="purple",
       legend=paste0("rho = ", round(cor_height$estimate, 2), "\np = ", round(cor_height$p.value, 3)))

# 2. HP vs Conspecific Pollen
plot(df_clean$pollen, df_clean$HP_total, 
     xlab="Conspecific Pollen", ylab="Total Heterospecific Pollen", 
     main="HP vs Conspecific Pollen", pch=19, col=adjustcolor("purple", alpha.f=0.6))
legend("topright", bty="n", text.col="purple",
       legend=paste0("rho = ", round(cor_pollen$estimate, 2), "\np = ", round(cor_pollen$p.value, 3)))

# 3. HP vs Tubes
plot(df_clean$tubes, df_clean$HP_total, 
     xlab="Pollen Tubes", ylab="Total Heterospecific Pollen", 
     main="HP vs Tubes", pch=19, col=adjustcolor("purple", alpha.f=0.6))
legend("topright", bty="n", text.col="purple",
       legend=paste0("rho = ", round(cor_tubes$estimate, 2), "\np = ", round(cor_tubes$p.value, 3)))

# 4. HP vs Proportion
plot(df_clean$proportion, df_clean$HP_total, 
     xlab="Tubes Proportion", ylab="Total Heterospecific Pollen", 
     main="HP vs Proportion", pch=19, col=adjustcolor("purple", alpha.f=0.6))
legend("topright", bty="n", text.col="purple",
       legend=paste0("rho = ", round(cor_prop$estimate, 2), "\np = ", round(cor_prop$p.value, 3)))

dev.off()

cat("Correlation plots saved to 'plot_hp_correlations.jpg'.\n")
