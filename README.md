# Immunotherapy vs Chemotherapy — Cost-Effectiveness (HEOR Model)

## Project Overview
This project implements a 3-state Markov cohort model to evaluate the cost-effectiveness of **Immunotherapy** versus **Chemotherapy** in non-small-cell lung cancer (NSCLC) from an Indian healthcare perspective.  
All analyses and visualizations are performed in **R** using base R functions and **ggplot2**, ensuring transparency and reproducibility.

---

## Model Design
**Model Type:** Cohort Markov model  
**Health States:**  
- **H:** Stable / Responding  
- **P:** Progressed Disease  
- **D:** Death (absorbing)

**Cycle Length:** 1 month  
**Time Horizon:** 10 years (120 cycles)  
**Discount Rate:** 3 % annually (costs & QALYs)  
**Currency:** Indian Rupees (INR)

---

## Key Results (Base Case)
| Strategy        | Total Cost (₹) | Total QALY | Incremental Cost (₹) | Incremental QALY | ICER (₹/QALY) |
|-----------------|----------------|-------------|-----------------------|------------------|----------------|
| Chemotherapy    | 19,25,348       | 1.009       | –                     | –                | –              |
| Immunotherapy   | 88,29,213       | 1.337       | 69,03,865             | 0.327            | 21,089,198     |

**Incremental QALYs:** +0.33  
**Incremental Cost:** ₹69 lakh per patient  
**ICER:** ₹2.1 crore per QALY

---

## Interpretation
At a willingness-to-pay threshold of **₹3–5 lakh per QALY** (typical for India), **immunotherapy is not cost-effective** compared to chemotherapy, despite offering a modest survival gain (~0.3 QALYs).  
This highlights real-world payer challenges in oncology, where incremental benefits are outweighed by high treatment costs.

---

## Tools Used
- **R (≥ 4.5.0)**
- Base R — Markov simulation & discounting  
- ggplot2 — visualization (CE plane & CEAC)  

---

## Visual Outputs
- **State Traces:** Cohort transitions across health states (H, P, D)  
- **Cost-Effectiveness Plane:** Incremental cost vs. incremental QALY  
- **CEAC (Cost-Effectiveness Acceptability Curve):** Probability of cost-effectiveness across WTP thresholds  
- **Tornado Plot:** One-way sensitivity analysis on key parameters  

---

## Possible Extensions
- Probabilistic sensitivity analysis (PSA) using Monte Carlo simulation  
- Parameter uncertainty via beta/gamma distributions  
- Subgroup ICER estimation (e.g., PD-L1-positive population)

---

## License
**MIT License** — free for educational and research use.

---

*"Demonstrating value beyond efficacy — bridging data science and health economics."*