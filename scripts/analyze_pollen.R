library(lme4)
library(glmmTMB)
library(DHARMa)
library(ggeffects)

# 1. Load the data
file_path <- "data/Pollen_height.csv"
df <- read.csv(file_path)

# Convert columns to numeric (read.csv might read them as character due to empty strings)
df$plant_height <- as.numeric(df$plant_height)
df$pollen <- as.numeric(df$pollen)
df$tubes <- as.numeric(df$tubes)

df <- df[!is.na(df$plant_height) & !is.na(df$pollen) & df$pollen >= 0, ]

# Ensure 'plant' and 'flower' are factors for random effects
df$plant <- as.factor(df$plant)
df$flower <- as.factor(df$flower)

# 2. Fit a Poisson GLMM (Mixed Model)
# Using (1 | plant/flower) accounts for stigmas (rows) nested within flowers, nested within plants
m_pois <- glmer(pollen ~ poly(plant_height, 2) + (1 | plant / flower), data = df, family = poisson(link = "log"))

# 3. Fit a Negative Binomial GLMM
m_nb <- glmmTMB(pollen ~ poly(plant_height, 2) + (1 | plant / flower), data = df, family = nbinom2)

# 4. Compare using AIC
aic_pois <- AIC(m_pois)
aic_nb <- AIC(m_nb)

cat("Poisson GLMM AIC:", aic_pois, "\n")
cat("Negative Binomial GLMM AIC:", aic_nb, "\n")

if (aic_nb < aic_pois) {
  cat("Negative Binomial model provides a better fit based on AIC.\n")
  best_model <- m_nb
} else {
  cat("Poisson model provides a better fit based on AIC.\n")
  best_model <- m_pois
}

# 5. Perform residual diagnostics for the best-fitting model using DHARMa
sim_res <- simulateResiduals(fittedModel = best_model)
# Plot residuals and save to jpeg
jpeg("plot_dharma_residuals.jpg", width = 800, height = 600, res = 100)
plot(sim_res)
dev.off()

# 6. Create a base R plot
# Using ggeffects to extract population-level predictions with confidence intervals
# (This predicts the fixed effect of plant_height, marginalizing over random effects)
pred_df <- as.data.frame(ggpredict(best_model, terms = "plant_height"))

# Sort predictions just in case
pred_df_sorted <- pred_df[order(pred_df$x), ]

# Plot the raw data points and save to jpeg
jpeg("plot_pollen_height.jpg", width = 800, height = 600, res = 100)
plot(df$plant_height, df$pollen,
     main = "Relationship between Plant Height and Pollen Count",
     sub = if(aic_nb < aic_pois) "Negative Binomial GLMM Fit" else "Poisson GLMM Fit",
     xlab = "Plant Height", ylab = "Pollen Count",
     pch = 19, col = adjustcolor("darkgray", alpha.f = 0.5))

# Add predicted fit line
lines(pred_df_sorted$x, pred_df_sorted$predicted, col = "blue", lwd = 2)

# Add 95% Confidence Intervals
lines(pred_df_sorted$x, pred_df_sorted$conf.low, col = "blue", lty = 2)
lines(pred_df_sorted$x, pred_df_sorted$conf.high, col = "blue", lty = 2)

# Add test results to plot (linear and quadratic)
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
legend_text <- c(
  paste("Linear term", pval_lin_text),
  paste("Quadratic term", pval_quad_text)
)
legend("topleft", legend = legend_text, bty = "n", text.col = "blue")
dev.off()

# 7. Test the relationship between pollen and tubes
df_tubes <- df[!is.na(df$tubes) & !is.na(df$pollen), ]

# An ANOVA on a linear model tests if the variance explained by 'pollen' is significant
cat("\n--- ANOVA: Tubes ~ Pollen (Simple Linear Model) ---\n")
lm_tubes <- lm(tubes ~ pollen, data = df_tubes)
print(anova(lm_tubes))

# To account for the 3 flowers per plant and 2 stigmas per flower, we use the nested Mixed Model:
cat("\n--- GLMM: Tubes ~ Pollen (Poisson Mixed Model) ---\n")
glmm_tubes <- glmer(tubes ~ pollen + (1 | plant / flower), data = df_tubes, family = poisson(link = "log"))
print(coef(summary(glmm_tubes)))

# 8. Create a base R plot correlating pollen and tubes with GLMM fit
pred_tubes <- as.data.frame(ggpredict(glmm_tubes, terms = "pollen"))
pred_tubes_sorted <- pred_tubes[order(pred_tubes$x), ]

jpeg("plot_pollen_tubes.jpg", width = 800, height = 600, res = 100)
plot(df_tubes$pollen, df_tubes$tubes,
     main = "Correlation between Pollen and Tubes",
     sub = "Poisson Nested GLMM Fit",
     xlab = "Pollen Count", ylab = "Tubes Count",
     pch = 19, col = adjustcolor("forestgreen", alpha.f = 0.5))

# Add GLMM predicted fit line
lines(pred_tubes_sorted$x, pred_tubes_sorted$predicted, col = "darkgreen", lwd = 2)

# Add GLMM 95% Confidence Intervals
lines(pred_tubes_sorted$x, pred_tubes_sorted$conf.low, col = "darkgreen", lty = 2)
lines(pred_tubes_sorted$x, pred_tubes_sorted$conf.high, col = "darkgreen", lty = 2)

# Add correlation coefficient and GLMM p-value
cor_val <- cor(df_tubes$pollen, df_tubes$tubes, method = "spearman")
sum_tubes <- coef(summary(glmm_tubes))
pval_tubes <- sum_tubes[2, 4]
pval_tubes_text <- ifelse(pval_tubes < 0.001, "p < 0.001", paste0("p = ", round(pval_tubes, 4)))
legend_text <- c(paste("Spearman r =", round(cor_val, 2)), paste("GLMM", pval_tubes_text))
legend("topleft", legend = legend_text, bty = "n", text.col = "darkgreen")
dev.off()

