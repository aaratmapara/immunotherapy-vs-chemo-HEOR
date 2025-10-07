# ===============================
# visualization.R
# Purpose: Plot CEAC (Cost-Effectiveness Acceptability Curve)
# Compatible with: markov_model_nsclc.R results
# ===============================

# Clean environment
rm(list = ls())

# ---- Load required libraries ----
library(ggplot2)

# ---- Load model summary ----
res_df <- read.csv("results/summary_table_inr.csv")

# Extract required data
cost_chemo  <- res_df$Total_Cost_INR[1]
cost_immuno <- res_df$Total_Cost_INR[2]
qaly_chemo  <- res_df$Total_QALY[1]
qaly_immuno <- res_df$Total_QALY[2]

# ---- Create a WTP range (₹ per QALY) ----
wtp_values <- seq(100000, 10000000, by = 100000)  # ₹1L to ₹1 crore

# ---- Compute NMB for each strategy ----
nmb_chemo  <- qaly_chemo  * wtp_values - cost_chemo
nmb_immuno <- qaly_immuno * wtp_values - cost_immuno

# Probability Immunotherapy is cost-effective (here deterministic → 0/1)
# In real PSA, this would be fraction of simulations; here just logical.
ceac_df <- data.frame(
  WTP = wtp_values,
  CE_Prob = as.numeric(nmb_immuno > nmb_chemo)
)

# ---- Plot CEAC ----
ceac_plot <- ggplot(ceac_df, aes(x = WTP, y = CE_Prob)) +
  geom_line(color = "#3C1818", size = 1.2) +
  geom_point(aes(y = CE_Prob), color = "#C97A40", size = 1) +
  labs(
    title = "Cost-Effectiveness Acceptability Curve (CEAC)",
    x = "Willingness-to-Pay Threshold (₹ per QALY)",
    y = "Probability Immunotherapy is Cost-Effective"
  ) +
  scale_y_continuous(limits = c(0,1), breaks = seq(0,1,0.2)) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", color = "#3C1818"),
    panel.grid.minor = element_blank()
  )

# Save plot
ggsave("results/ceac_plot_inr.png", plot = ceac_plot, width = 8, height = 5, dpi = 300)

# ---- Console message ----
cat("CEAC plot saved: results/ceac_plot_inr.png\n")