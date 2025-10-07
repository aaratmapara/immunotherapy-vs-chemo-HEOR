# ==========================================================
# sensitivity_analysis.R  —  One-Way Sensitivity (INR)
# Minimal ±20% tornado on ICER for key inputs.
# Outputs: results/tornado_icer.png, results/tornado_data.csv
# ==========================================================

rm(list = ls())
set.seed(42)

# ---- 1) Settings (match your main script) ----
cycles       <- 120            # 10 years, monthly
cycle_len_y  <- 1/12
disc_cost    <- 0.03
disc_qaly    <- 0.03
wtp_inr      <- 4000000

# Monthly discount factors
df_cost <- 1 / ((1 + disc_cost)^((0:(cycles-1)) * cycle_len_y))
df_qaly <- 1 / ((1 + disc_qaly)^((0:(cycles-1)) * cycle_len_y))

icer_fun <- function(inc_cost, inc_qaly) {
  if (is.na(inc_cost) || is.na(inc_qaly)) return(NA_real_)
  if (abs(inc_qaly) < .Machine$double.eps) return(Inf)
  inc_cost / inc_qaly
}

# ---- 2) Base transition probabilities (monthly) ----
# States: H (Stable/Responding), P (Progressed), D (Dead)
# Chemo
p_H_to_P_chemo <- 0.06
p_H_to_D_chemo <- 0.02
p_P_to_D_chemo <- 0.15

# Immuno
p_H_to_P_immuno <- 0.045
p_H_to_D_immuno <- 0.015
p_P_to_D_immuno <- 0.14

# Helper: build transition matrix, fix feasibility if needed
make_tmat <- function(p_H_to_P, p_H_to_D, p_P_to_D) {
  # Ensure H transitions sum < 1 (cap at 0.95 if needed, keep ratio)
  sH <- p_H_to_P + p_H_to_D
  if (sH >= 0.95) {
    ratio <- ifelse(sH > 0, 0.95 / sH, 0)
    p_H_to_P <- p_H_to_P * ratio
    p_H_to_D <- p_H_to_D * ratio
  }
  # Ensure P->D <= 0.99
  p_P_to_D <- min(max(p_P_to_D, 0), 0.99)
  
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

tmat_chemo_base  <- make_tmat(p_H_to_P_chemo,  p_H_to_D_chemo,  p_P_to_D_chemo)
tmat_immuno_base <- make_tmat(p_H_to_P_immuno, p_H_to_D_immuno, p_P_to_D_immuno)

# ---- 3) Base costs/utilities (INR per month; utilities per year) ----
# Chemo
cost_H_chemo <- 1200 * 83
cost_P_chemo <- 1800 * 83
util_H_chemo <- 0.78
util_P_chemo <- 0.55

# Immuno
cost_H_immuno <- 6000 * 83
cost_P_immuno <- 2000 * 83
util_H_immuno <- 0.82
util_P_immuno <- 0.57

util_D <- 0.0

# ---- 4) Cohort simulator ----
run_strategy <- function(tmat, cost_H, cost_P, util_H, util_P) {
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
  
  list(total_cost = sum(costs), total_qaly = sum(qalys))
}

# ---- 5) Base results ----
base_chemo  <- run_strategy(tmat_chemo_base,  cost_H_chemo,  cost_P_chemo,  util_H_chemo,  util_P_chemo)
base_immuno <- run_strategy(tmat_immuno_base, cost_H_immuno, cost_P_immuno, util_H_immuno, util_P_immuno)

base_inc_cost <- base_immuno$total_cost - base_chemo$total_cost
base_inc_qaly <- base_immuno$total_qaly - base_chemo$total_qaly
base_icer     <- icer_fun(base_inc_cost, base_inc_qaly)

# ---- 6) One-Way Sensitivity: ±20% (probabilities vary +/−10% to stay feasible) ----
params <- list(
  cost_H_immuno = cost_H_immuno,
  cost_P_immuno = cost_P_immuno,
  util_H_immuno = util_H_immuno,
  util_P_immuno = util_P_immuno,
  p_H_to_P_immuno = p_H_to_P_immuno,
  p_H_to_D_immuno = p_H_to_D_immuno,
  p_P_to_D_immuno = p_P_to_D_immuno
)

is_prob <- c(
  cost_H_immuno = FALSE,
  cost_P_immuno = FALSE,
  util_H_immuno = FALSE,
  util_P_immuno = FALSE,
  p_H_to_P_immuno = TRUE,
  p_H_to_D_immuno = TRUE,
  p_P_to_D_immuno = TRUE
)

low_factor_cost_utility <- 0.8
high_factor_cost_utility <- 1.2
low_factor_prob <- 0.9
high_factor_prob <- 1.1

run_with_param <- function(name, val) {
  # Defaults
  cH_i <- cost_H_immuno; cP_i <- cost_P_immuno
  uH_i <- util_H_immuno; uP_i <- util_P_immuno
  pHP_i <- p_H_to_P_immuno; pHD_i <- p_H_to_D_immuno; pPD_i <- p_P_to_D_immuno
  
  # Replace one
  if (name == "cost_H_immuno") cH_i <- val
  if (name == "cost_P_immuno") cP_i <- val
  if (name == "util_H_immuno") uH_i <- val
  if (name == "util_P_immuno") uP_i <- val
  if (name == "p_H_to_P_immuno") pHP_i <- val
  if (name == "p_H_to_D_immuno") pHD_i <- val
  if (name == "p_P_to_D_immuno") pPD_i <- val
  
  tmat_i <- make_tmat(pHP_i, pHD_i, pPD_i)
  
  chemo   <- run_strategy(tmat_chemo_base,  cost_H_chemo,  cost_P_chemo,  util_H_chemo,  util_P_chemo)
  immuno  <- run_strategy(tmat_i,          cH_i,          cP_i,          uH_i,          uP_i)
  
  inc_cost <- immuno$total_cost - chemo$total_cost
  inc_qaly <- immuno$total_qaly - chemo$total_qaly
  icer_fun(inc_cost, inc_qaly)
}

results_list <- list()

for (nm in names(params)) {
  base_val <- params[[nm]]
  if (is_prob[[nm]]) {
    low_val  <- max(0, min(0.99, base_val * low_factor_prob))
    high_val <- max(0, min(0.99, base_val * high_factor_prob))
  } else {
    # For utility, clamp to [0,1]; for cost allow positives only
    if (grepl("^util_", nm)) {
      low_val  <- max(0, min(1, base_val * low_factor_cost_utility))
      high_val <- max(0, min(1, base_val * high_factor_cost_utility))
    } else {
      low_val  <- max(0, base_val * low_factor_cost_utility)
      high_val <- max(0, base_val * high_factor_cost_utility)
    }
  }
  
  icer_low  <- run_with_param(nm, low_val)
  icer_high <- run_with_param(nm, high_val)
  
  results_list[[nm]] <- data.frame(
    Parameter = nm,
    Low_Value = low_val,
    High_Value = high_val,
    ICER_Low  = icer_low,
    ICER_High = icer_high,
    stringsAsFactors = FALSE
  )
}

tornado_df <- do.call(rbind, results_list)

# Impact = max deviation from base ICER
tornado_df$Impact <- pmax(abs(tornado_df$ICER_Low - base_icer),
                          abs(tornado_df$ICER_High - base_icer))

# Order by impact
tornado_df <- tornado_df[order(-tornado_df$Impact), ]

# ---- 7) Save outputs ----
if (!dir.exists("results")) {
  dir.create("results", recursive = TRUE, showWarnings = FALSE)
}

write.csv(tornado_df, "results/tornado_data.csv", row.names = FALSE)

# Tornado plot (horizontal bars of impact on ICER)
png("results/tornado_icer.png", width = 1200, height = 800, res = 140)
op <- par(mar = c(6, 14, 4, 2) + 0.1, cex = 1.0)

bars <- barplot(
  height = tornado_df$Impact,
  names.arg = tornado_df$Parameter,
  horiz = TRUE, las = 1, col = "tomato",
  xlab = "ICER Change (INR per QALY)",
  main = "One-Way Sensitivity (±20% for costs/utilities, ±10% for probs)"
)
abline(v = 0, lwd = 2)
mtext(paste0("Base ICER ≈ \u20B9", format(round(base_icer, 0), big.mark=",")), side = 3, line = 0.5)

par(op)
dev.off()

# ---- 8) Console summary ----
cat("\n--- One-Way Sensitivity (Tornado) ---\n")
cat("Base ICER (INR/QALY): ", round(base_icer, 0), "\n\n")
print(tornado_df[, c("Parameter","Low_Value","High_Value","ICER_Low","ICER_High","Impact")])

cat("\nSaved:\n",
    "- results/tornado_icer.png\n",
    "- results/tornado_data.csv\n")