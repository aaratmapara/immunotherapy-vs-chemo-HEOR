# ===============================
# Markov Model (INR): NSCLC — Chemo vs Immunotherapy
# 3-state cohort model in base R
# Outputs: PNG plots + CSV summary (INR)
# Requires: folder "results/" already exists
# ===============================

rm(list = ls())
set.seed(42)

# ---- 1) Settings ----
cycles       <- 120            # 10 years, monthly cycles
cycle_len_y  <- 1/12           # years per cycle
disc_cost    <- 0.03           # annual discount (cost)
disc_qaly    <- 0.03           # annual discount (QALYs)
wtp_inr      <- 4000000        # INR per QALY

# Per-cycle discount factors (convert annual -> monthly)
df_cost <- 1 / ((1 + disc_cost)^((0:(cycles - 1)) * cycle_len_y))
df_qaly <- 1 / ((1 + disc_qaly)^((0:(cycles - 1)) * cycle_len_y))

icer_fun <- function(inc_cost, inc_qaly) {
  if (is.na(inc_cost) || is.na(inc_qaly)) return(NA_real_)
  if (abs(inc_qaly) < .Machine$double.eps) return(Inf)
  inc_cost / inc_qaly
}

# ---- 2) Transition probabilities (monthly) ----
# States: H (Stable/Responding), P (Progressed), D (Dead)

# Chemo (illustrative)
p_H_to_P_chemo <- 0.06
p_H_to_D_chemo <- 0.02
p_P_to_D_chemo <- 0.15

# Immunotherapy (illustrative)
p_H_to_P_immuno <- 0.045
p_H_to_D_immuno <- 0.015
p_P_to_D_immuno <- 0.14

make_tmat <- function(p_H_to_P, p_H_to_D, p_P_to_D) {
  H_stay <- 1 - p_H_to_P - p_H_to_D
  P_stay <- 1 - p_P_to_D
  matrix(
    c(H_stay,    p_H_to_P,  p_H_to_D,
      0,          P_stay,    p_P_to_D,
      0,          0,         1),
    nrow = 3, byrow = TRUE,
    dimnames = list(c("H","P","D"), c("H","P","D"))
  )
}

tmat_chemo  <- make_tmat(p_H_to_P_chemo,  p_H_to_D_chemo,  p_P_to_D_chemo)
tmat_immuno <- make_tmat(p_H_to_P_immuno, p_H_to_D_immuno, p_P_to_D_immuno)

# ---- 3) Costs (INR per month) & Utilities (QALY weights per year) ----
# Approximate magnitudes for India context (illustrative)

# Chemo
cost_H_chemo <- 1200 * 83      # ~ ₹99,600 / month
cost_P_chemo <- 1800 * 83      # ~ ₹149,400 / month
util_H_chemo <- 0.78
util_P_chemo <- 0.55

# Immunotherapy
cost_H_immuno <- 6000 * 83     # ~ ₹498,000 / month
cost_P_immuno <- 2000 * 83     # ~ ₹166,000 / month
util_H_immuno <- 0.82
util_P_immuno <- 0.57

util_D <- 0.0                  # absorbing

# ---- 4) Cohort simulator ----
run_strategy <- function(tmat, cost_H, cost_P, util_H, util_P, label) {
  trace <- matrix(NA_real_, nrow = cycles + 1, ncol = 3,
                  dimnames = list(0:cycles, c("H","P","D")))
  trace[1, ] <- c(1, 0, 0)
  
  costs <- numeric(cycles)
  qalys <- numeric(cycles)
  
  for (t in 1:cycles) {
    trace[t + 1, ] <- as.numeric(trace[t, ] %*% tmat)
    
    alive_H <- trace[t, "H"]
    alive_P <- trace[t, "P"]
    
    c_t <- alive_H * cost_H + alive_P * cost_P
    e_t <- (alive_H * util_H + alive_P * util_P + trace[t, "D"] * util_D) * cycle_len_y
    
    costs[t] <- c_t * df_cost[t]
    qalys[t] <- e_t * df_qaly[t]
  }
  
  list(
    label      = label,
    trace      = trace,
    total_cost = sum(costs),
    total_qaly = sum(qalys)
  )
}

res_chemo  <- run_strategy(tmat_chemo,  cost_H_chemo,  cost_P_chemo,  util_H_chemo,  util_P_chemo,  "Chemo")
res_immuno <- run_strategy(tmat_immuno, cost_H_immuno, cost_P_immuno, util_H_immuno, util_P_immuno, "Immunotherapy")

# ---- 5) Summaries (INR) ----
total_cost_chemo  <- res_chemo$total_cost
total_qaly_chemo  <- res_chemo$total_qaly
total_cost_immuno <- res_immuno$total_cost
total_qaly_immuno <- res_immuno$total_qaly

inc_cost_inr <- total_cost_immuno - total_cost_chemo
inc_qaly     <- total_qaly_immuno - total_qaly_chemo
icer_inr     <- icer_fun(inc_cost_inr, inc_qaly)

nmb_chemo_inr  <- total_qaly_chemo  * wtp_inr - total_cost_chemo
nmb_immuno_inr <- total_qaly_immuno * wtp_inr - total_cost_immuno

# ---- 6) Plots (saved) ----
# 6A) State traces
png("results/state_traces.png", width = 1400, height = 900, res = 150)
op <- par(mfrow = c(1, 2), mar = c(5, 5, 4, 2) + 0.1, cex = 1.1)

plot(0:cycles, res_chemo$trace[, "H"], type = "l", lwd = 3, col = "black",
     ylim = c(0, 1), xlab = "Cycle (months)", ylab = "State probability",
     main = "Trace - Chemo")
lines(0:cycles, res_chemo$trace[, "P"], lwd = 3, col = "red")
lines(0:cycles, res_chemo$trace[, "D"], lwd = 3, col = "darkgreen")
legend("topright", c("H","P","D"), col = c("black","red","darkgreen"), lwd = 3, bty = "n")

plot(0:cycles, res_immuno$trace[, "H"], type = "l", lwd = 3, col = "black",
     ylim = c(0, 1), xlab = "Cycle (months)", ylab = "State probability",
     main = "Trace - Immunotherapy")
lines(0:cycles, res_immuno$trace[, "P"], lwd = 3, col = "red")
lines(0:cycles, res_immuno$trace[, "D"], lwd = 3, col = "darkgreen")
legend("topright", c("H","P","D"), col = c("black","red","darkgreen"), lwd = 3, bty = "n")

par(op)
dev.off()

# 6B) Cost-Effectiveness Plane (INR)
png("results/ce_plane_inr.png", width = 1200, height = 800, res = 150)
par(mar = c(6, 6, 4, 2) + 0.1, cex = 1.1)
plot(inc_qaly, inc_cost_inr,
     xlab = "Incremental QALYs (Immunotherapy - Chemo)",
     ylab = "Incremental Cost (INR)",
     pch = 19, col = "red",
     xlim = c(0, max(inc_qaly * 1.2, 0.1)),
     ylim = c(0, max(inc_cost_inr * 1.2, 1e5)),
     main = "Cost-Effectiveness Plane (INR)")
abline(a = 0, b = wtp_inr, lty = 2, col = "blue")
points(0, 0, pch = 1, cex = 1.2)
text(inc_qaly, inc_cost_inr, labels = "Immunotherapy", pos = 4)
mtext(paste0("ICER ≈ \u20B9", format(round(icer_inr, 0), big.mark = ","), " per QALY"),
      side = 3, line = 0.5, cex = 0.9)
dev.off()

# ---- 7) Summary table (INR) -> CSV ----
summary_inr <- data.frame(
  Strategy              = c("Chemo", "Immunotherapy"),
  Total_Cost_INR        = c(total_cost_chemo, total_cost_immuno),
  Total_QALY            = c(total_qaly_chemo, total_qaly_immuno),
  Incremental_Cost_INR  = c(NA, inc_cost_inr),
  Incremental_QALY      = c(NA, inc_qaly),
  ICER_INR_per_QALY     = c(NA, icer_inr),
  NMB_INR_at_WTP        = c(nmb_chemo_inr, nmb_immuno_inr),
  check.names = FALSE
)

summary_inr$Total_Cost_INR       <- round(summary_inr$Total_Cost_INR, 0)
summary_inr$Total_QALY           <- round(summary_inr$Total_QALY, 3)
summary_inr$Incremental_Cost_INR <- round(summary_inr$Incremental_Cost_INR, 0)
summary_inr$Incremental_QALY     <- round(summary_inr$Incremental_QALY, 3)
summary_inr$ICER_INR_per_QALY    <- round(summary_inr$ICER_INR_per_QALY, 0)
summary_inr$NMB_INR_at_WTP       <- round(summary_inr$NMB_INR_at_WTP, 0)

write.csv(summary_inr, "results/summary_table_inr.csv", row.names = FALSE)

# ---- 8) Console output ----
cat("\n=== SUMMARY (INR) ===\n")
print(summary_inr)
cat("\nSaved:\n",
    "- results/state_traces.png\n",
    "- results/ce_plane_inr.png\n",
    "- results/summary_table_inr.csv\n")