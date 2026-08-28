# Script to plot distribution of heights, pollen deposition vs height, tubes count vs height, and pollen tubes proportion

library(lme4)
library(glmmTMB)
library(ggeffects)

# ---------------------------------------------------------
# 1. Prepare Plant Heights Data
# ---------------------------------------------------------
df_heights <- read.csv("data/Plant_heights.csv", stringsAsFactors = FALSE)
height_cols <- grep("height", names(df_heights), ignore.case = TRUE, value = TRUE)

for (col in height_cols) {
  df_heights[[col]] <- as.numeric(df_heights[[col]])
}

all_heights <- unlist(df_heights[height_cols])
all_heights <- all_heights[!is.na(all_heights)]

avg_heights <- rowMeans(df_heights[height_cols], na.rm = TRUE)
avg_heights <- avg_heights[!is.nan(avg_heights)]

# ---------------------------------------------------------
# 2. Prepare Pollen Data & Fit Model
# ---------------------------------------------------------
df_pollen <- read.csv("data/Pollen_height.csv")
df_pollen$plant_height <- as.numeric(df_pollen$plant_height)
df_pollen$pollen <- as.numeric(df_pollen$pollen)
df_pollen$tubes <- as.numeric(df_pollen$tubes)

# Filter for pollen analysis
df_pollen_clean <- df_pollen[!is.na(df_pollen$plant_height) & !is.na(df_pollen$pollen) & df_pollen$pollen >= 0, ]
df_pollen_clean$plant <- as.factor(df_pollen_clean$plant)
df_pollen_clean$flower <- as.factor(df_pollen_clean$flower)

# Fit models for Pollen Count
m_pois <- glmer(pollen ~ poly(plant_height, 2) + (1 | plant / flower), data = df_pollen_clean, family = poisson(link = "log"))
m_nb <- glmmTMB(pollen ~ poly(plant_height, 2) + (1 | plant / flower), data = df_pollen_clean, family = nbinom2)
best_model <- if(AIC(m_nb) < AIC(m_pois)) m_nb else m_pois

# Get predictions for Pollen Count
pred_df <- as.data.frame(ggpredict(best_model, terms = "plant_height"))
pred_df_sorted <- pred_df[order(pred_df$x), ]

# ---------------------------------------------------------
# 3. Prepare Tubes Data & Fit Binomial Model
# ---------------------------------------------------------
df_tubes <- df_pollen_clean[!is.na(df_pollen_clean$tubes) & df_pollen_clean$pollen > 0, ]
df_tubes$proportion <- df_tubes$tubes / df_tubes$pollen

# Fit Binomial Model for proportion
m_bin <- glmer(cbind(tubes, pollen - tubes) ~ plant_height + (1 | plant / flower), 
               data = df_tubes, family = binomial(link = "logit"))

# Get predictions for Proportion
pred_bin <- as.data.frame(ggpredict(m_bin, terms = "plant_height"))
pred_bin_sorted <- pred_bin[order(pred_bin$x), ]

# ---------------------------------------------------------
# 3.5 Prepare Tubes Count Data & Fit Model
# ---------------------------------------------------------
df_tubes_count <- df_pollen_clean[!is.na(df_pollen_clean$tubes) & df_pollen_clean$tubes >= 0, ]

# Fit models for Tubes Count
m_pois_tubes <- glmer(tubes ~ poly(plant_height, 2) + (1 | plant / flower), data = df_tubes_count, family = poisson(link = "log"))
m_nb_tubes <- glmmTMB(tubes ~ poly(plant_height, 2) + (1 | plant / flower), data = df_tubes_count, family = nbinom2)
best_model_tubes <- if(AIC(m_nb_tubes) < AIC(m_pois_tubes)) m_nb_tubes else m_pois_tubes

# Get predictions for Tubes Count
pred_df_tubes <- as.data.frame(ggpredict(best_model_tubes, terms = "plant_height"))
pred_df_tubes_sorted <- pred_df_tubes[order(pred_df_tubes$x), ]


# ---------------------------------------------------------
# 4. Create Combined Plot
# ---------------------------------------------------------
# Calculate common x-axis limits
x_limits <- c(min(c(all_heights, df_pollen_clean$plant_height), na.rm = TRUE),
              max(c(all_heights, df_pollen_clean$plant_height), na.rm = TRUE))

jpeg("plot_combined_heights_and_pollen.jpg", width = 800, height = 3000, res = 100)
par(mfrow = c(5, 1))

# 4.1 TOP PLOT: Distribution of all heights
hist(all_heights, breaks = 15, col = "skyblue", border = "white",
     main = "Distribution of All Inflorescence Heights",
     xlab = "Height", ylab = "Density", probability = TRUE, xlim = x_limits)
lines(density(all_heights), col = "blue", lwd = 2)
rug(all_heights, col = "darkblue")

# 4.2 SECOND PLOT: Distribution of average heights
hist(avg_heights, breaks = 15, col = "lightgreen", border = "white",
     main = "Distribution of Average Plant Heights",
     xlab = "Height", ylab = "Density", probability = TRUE, xlim = x_limits)
lines(density(avg_heights), col = "darkgreen", lwd = 2)
rug(avg_heights, col = "darkgreen")

# 4.3 THIRD PLOT: Pollen Deposition vs Height
plot(df_pollen_clean$plant_height, df_pollen_clean$pollen,
     main = "Relationship between Plant Height and Pollen Count",
     sub = if(AIC(m_nb) < AIC(m_pois)) "Negative Binomial GLMM Fit" else "Poisson GLMM Fit",
     xlab = "Plant Height", ylab = "Pollen Count",
     pch = 19, col = adjustcolor("darkgray", alpha.f = 0.5), xlim = x_limits)

# Add predicted fit line and CIs
lines(pred_df_sorted$x, pred_df_sorted$predicted, col = "blue", lwd = 2)
lines(pred_df_sorted$x, pred_df_sorted$conf.low, col = "blue", lty = 2)
lines(pred_df_sorted$x, pred_df_sorted$conf.high, col = "blue", lty = 2)

# Add test results to plot
sum_res <- coef(summary(best_model))
if (inherits(best_model, "glmmTMB")) {
  pval_lin <- sum_res$cond[2, 4]
  pval_quad <- sum_res$cond[3, 4]
} else {
  pval_lin <- sum_res[2, 4]
  pval_quad <- sum_res[3, 4]
}
pval_lin_text <- ifelse(pval_lin < 0.001, "p < 0.001", paste0("p = ", round(pval_lin, 4)))
pval_quad_text <- ifelse(pval_quad < 0.001, "p < 0.001", paste0("p = ", round(pval_quad, 4)))
legend("topleft", legend = c(paste("Linear term", pval_lin_text), paste("Quadratic term", pval_quad_text)), bty = "n", text.col = "blue")


# 4.4 FOURTH PLOT: Absolute Number of Tubes vs Height
plot(df_tubes_count$plant_height, df_tubes_count$tubes,
     main = "Relationship between Plant Height and Number of Tubes",
     sub = if(AIC(m_nb_tubes) < AIC(m_pois_tubes)) "Negative Binomial GLMM Fit" else "Poisson GLMM Fit",
     xlab = "Plant Height", ylab = "Number of Tubes",
     pch = 19, col = adjustcolor("forestgreen", alpha.f = 0.5), xlim = x_limits)

# Add predicted fit line and CIs
lines(pred_df_tubes_sorted$x, pred_df_tubes_sorted$predicted, col = "darkgreen", lwd = 2)
lines(pred_df_tubes_sorted$x, pred_df_tubes_sorted$conf.low, col = "darkgreen", lty = 2)
lines(pred_df_tubes_sorted$x, pred_df_tubes_sorted$conf.high, col = "darkgreen", lty = 2)

# Add test results to plot
sum_res_tubes <- coef(summary(best_model_tubes))
if (inherits(best_model_tubes, "glmmTMB")) {
  pval_lin_tubes <- sum_res_tubes$cond[2, 4]
  pval_quad_tubes <- sum_res_tubes$cond[3, 4]
} else {
  pval_lin_tubes <- sum_res_tubes[2, 4]
  pval_quad_tubes <- sum_res_tubes[3, 4]
}
pval_lin_text_tubes <- ifelse(pval_lin_tubes < 0.001, "p < 0.001", paste0("p = ", round(pval_lin_tubes, 4)))
pval_quad_text_tubes <- ifelse(pval_quad_tubes < 0.001, "p < 0.001", paste0("p = ", round(pval_quad_tubes, 4)))
legend("topleft", legend = c(paste("Linear term", pval_lin_text_tubes), paste("Quadratic term", pval_quad_text_tubes)), bty = "n", text.col = "darkgreen")


# 4.5 FIFTH PLOT: Proportion of Pollen Tubes vs Height
plot(df_tubes$plant_height, df_tubes$proportion,
     main = "Proportion of Pollen Tubes vs Plant Height",
     sub = "Binomial GLMM Fit",
     xlab = "Plant Height", ylab = "Proportion (Tubes / Pollen)",
     pch = 19, col = adjustcolor("darkorange", alpha.f = 0.5), xlim = x_limits, ylim = c(0, 1))

# Add predicted fit line and CIs
lines(pred_bin_sorted$x, pred_bin_sorted$predicted, col = "red", lwd = 2)
lines(pred_bin_sorted$x, pred_bin_sorted$conf.low, col = "red", lty = 2)
lines(pred_bin_sorted$x, pred_bin_sorted$conf.high, col = "red", lty = 2)

# Add test results to plot
sum_res_bin <- coef(summary(m_bin))
pval_lin_bin <- sum_res_bin[2, 4]
pval_lin_text_bin <- ifelse(pval_lin_bin < 0.001, "p < 0.001", paste0("p = ", round(pval_lin_bin, 4)))
legend("topleft", legend = paste("Linear term", pval_lin_text_bin), bty = "n", text.col = "red")

dev.off()

cat("Combined plot saved as 'plot_combined_heights_and_pollen.jpg'.\n")
