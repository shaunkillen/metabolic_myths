# Shaun Killen
# 31/07/2025
# R Script for Models and Figures in the manuscript:
# The myth of the metabolic baseline: how sleep-wake cycles undermine a foundational assumption in organismal biology
# Helena Norman, Daphne Cortese, Amelia Munson, Jan Lindstrom, Shaun S. Killen

# reset R
rm(list=ls())

library(ggplot2)
library(reshape2)
library(dplyr)
library(RColorBrewer)
library(cowplot) 
library(tidyr)
library(patchwork)

##### FIGURE 2 #####
# Proportional contributions to total SMR (from Table S1)
processes <- c(
  "Ion Gradient (Brain)", "Ion Gradient (Peripheral)", "Protein Synthesis",
  "Immune Surveillance", "Thermoregulation", "Neural Plasticity",
  "Sensory Processing", "Glymphatic Clearance", "Nitrogen Waste Metabolism",
  "Substrate Cycling", "Gluconeogenesis", "Residual Background"
)

wake <- c(7.5, 7.2, 1.8, 1.75, 10.5, 1.8, 4.5, 1.5, 0.9, 4.2, 2.4, 1.98)
nrem <- c(2.25, 4.2, 10.8, 4.2, 3.75, 1.8, 0.25, 3, 0.7, 1.4, 2.4, 1.98)
rem  <- c(5.25, 0.6, 5.4, 1.05, 0.75, 1.8, 0.25, 0.5, 0.4, 1.4, 0.2, 1.98)

df <- data.frame(
  process = processes,
  wake = wake,
  nrem = nrem,
  rem = rem
)

# Convert data to proportions
df <- df %>%
  mutate(across(wake:rem, ~ . / 100))

# Reorder by Wake contribution
df <- df %>%
  arrange(desc(wake)) %>%
  mutate(process = factor(process, levels = rev(process))) %>%
  arrange(process)

# Calculate stacking
df <- df %>%
  mutate(
    wake_ymin = cumsum(lag(wake, default = 0)),
    wake_ymax = cumsum(wake),
    nrem_ymin = cumsum(lag(nrem, default = 0)),
    nrem_ymax = cumsum(nrem),
    rem_ymin = cumsum(lag(rem, default = 0)),
    rem_ymax = cumsum(rem)
  )

# Build transition polygons
make_polygon <- function(x1, y1, x2, y2, group, proc) {
  data.frame(
    x = c(x1, x2, x2, x1),
    y = c(y1[1], y2[1], y2[2], y1[2]),
    group = group,
    process = proc
  )
}

polys <- bind_rows(lapply(1:nrow(df), function(i) {
  rbind(
    make_polygon(0.9, c(df$wake_ymin[i], df$wake_ymax[i]),
                 1.6, c(df$nrem_ymin[i], df$nrem_ymax[i]),
                 paste0("w2n_", i), df$process[i]),
    make_polygon(1.9, c(df$nrem_ymin[i], df$nrem_ymax[i]),
                 2.6, c(df$rem_ymin[i], df$rem_ymax[i]),
                 paste0("n2r_", i), df$process[i])
  )
}))

polys$process <- factor(polys$process, levels = levels(df$process))

# Colour palette
palette <- setNames(RColorBrewer::brewer.pal(n = 12, "Set3"), levels(df$process))

# Plot
ggplot() +
  # Bars
  geom_rect(data = df, aes(xmin = 0.6, xmax = 0.9, ymin = wake_ymin, ymax = wake_ymax, fill = process), color = "black") +
  geom_rect(data = df, aes(xmin = 1.6, xmax = 1.9, ymin = nrem_ymin, ymax = nrem_ymax, fill = process), color = "black") +
  geom_rect(data = df, aes(xmin = 2.6, xmax = 2.9, ymin = rem_ymin, ymax = rem_ymax, fill = process), color = "black") +
  
  # Transitions
  geom_polygon(data = polys, aes(x = x, y = y, group = group, fill = process), alpha = 0.4) +
  
  # Formatting
  scale_x_continuous(breaks = c(0.75, 1.75, 2.75), labels = c("Wake", "NREM", "REM")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_fill_manual(values = palette, breaks = levels(df$process)) +
  labs(x = "State", y = "Proportion of Total SMR", fill = "Process") +
  theme_classic(base_size = 13) +
  theme(legend.position = "right", panel.grid = element_blank())

##### Model of Potential Errors if Measuring SMR in only one state #####
# Define contributions (% of total SMR) for each process
C <- c(20, 12, 18, 7, 15, 4, 5, 5, 2, 7, 4, 6) # Contribution of each process

# Proportion of each process occurring in wake, NREM, REM
wake_p <- c(50, 60, 10, 25, 70, 20, 90, 30, 45, 60, 35, 33) / 100
nrem_p <- c(15, 35, 60, 60, 25, 45, 5, 60, 35, 20, 60, 33) / 100
rem_p  <- c(35, 5, 30, 15, 5, 35, 5, 10, 20, 20, 5, 33) / 100

# Define REM proportions and line colors
rem_fractions <- c(0.1, 0.2, 0.3, 0.4, 0.5)
cols <- c("#ff9b54", "#ff7f51", "#ce4257", "#720026",'#4f000b')

# Generate data
prop_awake <- seq(0, 1, length.out = 500)

make_df <- function(rem, type) {
  true_bmr <- prop_awake * 0.4403 + (1 - prop_awake) * (rem * 0.1918 + (1 - rem) * 0.3673)
  
  est <- if (type == "Wake-only") rep(0.4403, length(prop_awake))
  else rep(rem * 0.1918 + (1 - rem) * 0.3673, length(prop_awake))
  
  error <- abs((est - true_bmr) / true_bmr) * 100
  
  data.frame(
    ProportionAwake = prop_awake,
    Error = error,
    REM = paste0("REM = ", rem * 100, "%"),
    Type = type
  )
}

# Combine all into one dataframe
df <- bind_rows(
  lapply(rem_fractions, make_df, type = "Wake-only"),
  lapply(rem_fractions, make_df, type = "Sleep-only")
)

# Plot FIGURE 3
ggplot(df, aes(x = ProportionAwake, y = Error, color = REM)) +
  geom_line(size = 1.5, alpha = 0.4) +
  facet_wrap(~ Type, ncol = 2) +
  scale_color_manual(values = cols) +
  labs(
    x = "Proportion of Day Awake",
    y = "Percent Error",
    color = "REM Sleep Proportion"
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 12),
    strip.text = element_text(face = "bold", size = 13),
    panel.grid.minor = element_blank()
  )

##### TRUE SMR Individual Based Model #####
# Set seed and constants
set.seed(123)
n_individuals <- 200
n_days <- 5
measurement_sd <- 0.01

# True BMR with 2.5-fold variation
true_bmr <- rnorm(n_individuals, mean = 0.35, sd = 0.05)

# Independent MMR (~5x SMR, with some log-scale variation)
log_mmr_mean <- log(5 * mean(true_bmr))
log_mmr_sd <- 0.01
true_mmr <- rlnorm(n_individuals, meanlog = log_mmr_mean, sdlog = log_mmr_sd)

# Assign each individual a mean sleep duration (h) and REM proportion
individual_sleep_mean <- rnorm(n_individuals, mean = 10, sd = 0.75)
individual_rem_mean <- rnorm(n_individuals, mean = 0.25, sd = 0.05)

# Biological limits
individual_sleep_mean <- pmin(pmax(individual_sleep_mean, 6), 12)
individual_rem_mean <- pmin(pmax(individual_rem_mean, 0.05), 0.5)

# State multipliers
nrem_multiplier <- 0.834
rem_multiplier <- 0.435

# Simulate measurements
results <- data.frame()
for (i in 1:n_individuals) {
  for (day in 1:n_days) {
    # Daily sleep and REM draw from individual means
    sleep_hours <- rnorm(1, mean = individual_sleep_mean[i], sd = 0.3)
    rem_prop <- rnorm(1, mean = individual_rem_mean[i], sd = 0.03)
    
    # Constrain to limits
    sleep_hours <- min(max(sleep_hours, 6), 12)
    rem_prop <- min(max(rem_prop, 0.05), 0.5)
    
    rem_hours <- rem_prop * sleep_hours
    nrem_hours <- sleep_hours - rem_hours
    
    # Estimated BMR during sleep window
    estimated_bmr <- (
      (rem_hours * rem_multiplier + nrem_hours * nrem_multiplier) / sleep_hours
    ) * true_bmr[i] + rnorm(1, 0, measurement_sd)
    
    # Slightly noisy "true" SMR
    noisy_true_bmr <- true_bmr[i] + rnorm(1, 0, measurement_sd)
    
    # Store all relevant info
    results <- rbind(results, data.frame(
      ID = i,
      Day = day,
      True_BMR = noisy_true_bmr,
      Estimated_BMR = estimated_bmr,
      True_MMR = true_mmr[i],
      Sleep_Proportion = sleep_hours / 24,
      REM_Proportion = rem_prop
    ))
  }
}

# Calculate aerobic scopes
results <- results %>%
  mutate(
    True_AS = True_MMR - True_BMR,
    Estimated_AS = True_MMR - Estimated_BMR
  )

# Add state-specific BMR and AS estimates
results <- results %>%
  mutate(
    Wake_BMR = true_bmr + rnorm(n(), 0, measurement_sd),
    NREM_BMR = true_bmr * nrem_multiplier + rnorm(n(), 0, measurement_sd),
    REM_BMR = true_bmr * rem_multiplier + rnorm(n(), 0, measurement_sd),
    AS_Wake = True_MMR - Wake_BMR,
    AS_NREM = True_MMR - NREM_BMR,
    AS_REM = True_MMR - REM_BMR
  )

# Reshape for plotting
as_long <- results %>%
  pivot_longer(cols = starts_with("AS_"), names_to = "State", values_to = "Aerobic_Scope") %>%
  mutate(State = recode(State,
                        AS_Wake = "Wake",
                        AS_NREM = "NREM",
                        AS_REM = "REM"))

# Panel A: True vs Estimated SMR
p1 <- ggplot(results, aes(x = True_BMR, y = Estimated_BMR)) +
  geom_point(color = "#63A1F8", alpha = 0.4, size = 1) +
  geom_smooth(method = "lm", color = "#63A1F8", fill = "#63A1F8", se = TRUE, size = 1) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#F87C63", size = 1) +
  labs(x = "True Time-Integrated SMR",
       y = "Estimated SMR (Sleep)") +
  theme_classic(base_size = 15)

# Reorder levels for plot order
as_long$State <- factor(as_long$State, levels = c("Wake", "NREM", "REM"))

# Colors
state_colors <- c("Wake" = "#F47C0B", "NREM" = "#F8AB63", "REM" = "#FCDABB")

# Panel B: Aerobic Scope across SMR states
p2 <- ggplot(as_long, aes(x = State, y = Aerobic_Scope, fill = State)) +
  geom_jitter(alpha= 0.9, width = 0.15, size = 1, shape = 21, stroke = 0.2,
              aes(color = State), show.legend = FALSE) +
  geom_boxplot(alpha = 0.5, color = "black", outlier.shape = NA) +
  scale_fill_manual(values = state_colors) +
  scale_color_manual(values = state_colors) +
  labs(x = "State",
       y = "Aerobic Scope (MMR − SMR)") +
  theme_classic(base_size = 15) +
  theme(legend.position = "none")

# Combine with labels
(p1 | p2) + plot_annotation(tag_levels = "A")

##### MODEL OF MISESTIMATION OF TREATMENT EFFECTS DUE TO INCORRECT MEASUREMENT WINDOW #####
processes <- c(
  "Ion Gradient (Brain)", "Ion Gradient (Peripheral)", "Protein Synthesis",
  "Immune Surveillance", "Thermoregulation", "Neural Plasticity",
  "Sensory Processing", "Glymphatic Clearance", "Nitrogen Waste Metabolism",
  "Substrate Cycling", "Gluconeogenesis", "Residual Background"
)

wake <- c(7.5, 7.2, 1.8, 1.75, 10.5, 0.8, 4.5, 1.5, 0.9, 4.2, 1.4, 1.98)
nrem <- c(2.25, 4.2, 10.8, 4.2, 3.75, 1.8, 0.25, 3, 0.7, 1.4, 2.4, 1.98)
rem  <- c(5.25, 0.6, 5.4, 1.05, 0.75, 1.8, 0.25, 0.5, 0.4, 1.4, 0.2, 1.98)

df <- data.frame(process = processes, wake = wake, nrem = nrem, rem = rem)

# Apply treatment effect to NREM + REM only 
df_treat <- df
df_treat[df_treat$process == "Protein Synthesis", "nrem"] <- 
  df[df$process == "Protein Synthesis", "nrem"] * 0.25
df_treat[df_treat$process == "Protein Synthesis", "rem"] <- 
  df[df$process == "Protein Synthesis", "rem"] * 0.25
df_treat[df_treat$process == "Protein Synthesis", "wake"] <- 
  df[df$process == "Protein Synthesis", "wake"] * 0.25

# Define weighted SMR calculator (IDME = Mi * Ti summed across states)
calculate_smr <- function(wake_prop, nrem_prop, rem_prop, df_mod) {
  sum(df_mod$wake * wake_prop + df_mod$nrem * nrem_prop + df_mod$rem * rem_prop)
}

# Simulate individuals and days
set.seed(123)
n_individuals <- 200
n_days <- 5

baseline_sleep <- rep(8 / 24, n_individuals)  # 33% of time asleep
baseline_rem <- rep(0.30, n_individuals)       # 30% of sleep = REM

results <- data.frame()

for (i in 1:n_individuals) {
  for (d in 1:n_days) {
    sleep_prop <- rnorm(1, mean = baseline_sleep[i], sd = 0.5 / 24)
    sleep_prop <- pmin(pmax(sleep_prop, 0.05), 0.95)
    
    rem_frac <- pmin(pmax(rnorm(1, mean = baseline_rem[i], sd = 0.025), 0.05), 0.5)
    rem_prop <- sleep_prop * rem_frac
    nrem_prop <- sleep_prop * (1 - rem_frac)
    wake_prop <- 1 - sleep_prop
    
    # Calculate true and misestimated SMRs
    ct_true <- calculate_smr(wake_prop, nrem_prop, rem_prop, df)
    tr_true <- calculate_smr(wake_prop, nrem_prop, rem_prop, df_treat)
    
    ct_wake <- calculate_smr(1, 0, 0, df)
    tr_wake <- calculate_smr(1, 0, 0, df_treat)
    
    # Sleep-only: normalize within-sleep proportions
    ct_sleep <- calculate_smr(0, nrem_prop / sleep_prop, rem_prop / sleep_prop, df)
    tr_sleep <- calculate_smr(0, nrem_prop / sleep_prop, rem_prop / sleep_prop, df_treat)
    
    # Treatment effect as % of baseline 24h IDME
    idme_baseline <- ct_true
    effect_true <- (tr_true - ct_true) / idme_baseline * 100
    effect_wake <- (tr_wake - ct_wake) / idme_baseline * 100
    effect_sleep <- (tr_sleep - ct_sleep) / idme_baseline * 100
    
    results <- rbind(results, data.frame(
      individual = i,
      day = d,
      wake_prop = wake_prop,
      nrem_prop = nrem_prop,
      rem_prop = rem_prop,
      effect_true = effect_true,
      effect_wake = effect_wake,
      effect_sleep = effect_sleep
    ))
  }
}

# Plot Figure 5C
panel_c <- ggplot(results, aes(x = effect_true, y = effect_sleep)) +
  geom_point(shape = 21, color = "#009E73", fill = NA, alpha = 0.5, size = 1.5, stroke = 0.7) +
  labs(
    x = "True 24 h Intregrated Effect (%)",
    y = "Sleep-only Effect (%)"
  ) +
  coord_fixed() +
  theme_classic(base_size = 10)
panel_c

# Panel 5A: Sleep-wake timeline with treatment effects
# Time and states
hours <- seq(0, 24, 0.1)
wake_state  <- ifelse(hours >= 6 & hours <= 22, 1, 0)
sleep_state <- 1 - wake_state
nrem_state  <- ifelse(sleep_state == 1 & (hours %% 2) < 1.5, 1, 0)
rem_state   <- ifelse(sleep_state == 1 & (hours %% 2) >= 1.5, 1, 0)

# Baseline BMR (from table, normalised to max wake)
baseline_bmr <- wake_state * 1.00 +
  nrem_state * 0.8345 +
  rem_state * 0.4358

# Define state-specific treatment profiles from table
# Each reflects: total SMR % * state % * treatment intensity
# Thermoregulation: 15% total SMR (Wake 70%, NREM 25%, REM 5%)
thermal_effect <- (
  wake_state * (0.15 * 0.70) +
    nrem_state * (0.15 * 0.25) +
    rem_state * (0.15 * 0.05)
) * 0.75  # stress effect

# Ion Regulation: 12% total (peripheral) (Wake 60%, NREM 35%, REM 50%)
ion_effect <- (
  wake_state * (0.12 * 0.60) +
    nrem_state * (0.12 * 0.35) +
    rem_state * (0.12 * 0.5)
) * 0.75  # ion challenge

# Protein Synthesis: 18% total (Wake 10%, NREM 60%, REM 30%)
protein_inhib_effect <- -(
  wake_state * (0.18 * 0.10) +
    nrem_state * (0.18 * 0.60) +
    rem_state * (0.18 * 0.30)
) * 0.75  # inhibition

# Create data frame
time_data <- data.frame(
  hours = hours,
  baseline_bmr = baseline_bmr,
  thermal_stress = thermal_effect,
  ion_challenge = ion_effect,
  protein_inhibitor = protein_inhib_effect
)

# Convert to long format
time_data_long <- time_data %>%
  pivot_longer(cols = -hours, names_to = "treatment", values_to = "bmr") %>%
  mutate(treatment = recode(treatment,
                            thermal_stress     = "Thermal stress",
                            ion_challenge      = "Ion blocker",
                            protein_inhibitor  = "Protein inhibitor",
                            baseline_bmr       = "Baseline SMR"
  ))

# Create background shading (sleep/wake)
state <- ifelse(wake_state == 1, "Wake", "Sleep")
rle_state <- rle(state)
ends <- cumsum(rle_state$lengths)
starts <- c(0, head(ends, -1))
bg_data <- data.frame(
  xmin = starts * 0.1,
  xmax = ends * 0.1,
  state = rle_state$values
)

# Plot FIGURE 5A
panel_a <- ggplot() +
  # Sleep/Wake shading
  geom_rect(data = bg_data, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = state),
            alpha = 0.15) +
  
  # Highlight
  annotate("rect", xmin = 2, xmax = 4, ymin = -Inf, ymax = Inf, fill = "purple", alpha = 0.15) +
  annotate("rect", xmin = 8, xmax = 10, ymin = -Inf, ymax = Inf, fill = "orange", alpha = 0.15) +
  
  # Plot lines
  geom_line(data = time_data_long, aes(x = hours, y = bmr, color = treatment), size = 0.8) +
  
  # Color scheme
  scale_color_manual(values = c(
    "Baseline SMR"     = "black",
    "Thermal stress"   = "#D55E00",
    "Ion blocker"   = "#0072B2",
    "Protein inhibitor"= "#009E73"
  ), name = "Treatment") +
  
  # Fill colors
  scale_fill_manual(values = c("Sleep" = "grey30", "Wake" = "khaki"), name = "State") +
  
  # Labels and theme
  labs(x = "Time (hours)", y = "Metabolic Rate (relative units)") +
  scale_x_continuous(breaks = seq(0, 24, 4)) +
  theme_classic(base_size = 10) +
  theme(
    legend.position = "right",
    legend.spacing = unit(6, "pt"),  # add spacing between legend items
    legend.margin = margin(t = 6, unit = "pt"),  # add margin around legend box
    axis.title.y = element_text(margin = margin(r = 5)),
    plot.margin = margin(t = 10, r = 5, b = 5, l = 5),
    axis.text = element_text(size = 9),
    axis.title = element_text(size = 10)
  )

# Display
panel_a

# FIGURE 5B: Heatmap
treatments <- c("Thermal stress", "Ion blocker", "Protein inhibitor", "Control")
measurement_times <- c("Wake only", "NREM only", "REM only", "24-hr integrated")

effect_matrix <- matrix(c(
  1.0, 0.36, 0.07, 0.75,   # Thermal stress
  1.0, 0.30, 0.70, 0.75,  # Ion Blocker
  0.17, 1.0, 0.50, 0.65,   # Protein inhibitor
  0.0, 0.0, 0.0, 0.0      # Control
), nrow = 4, byrow = TRUE)

rownames(effect_matrix) <- treatments
colnames(effect_matrix) <- measurement_times

matrix_data <- melt(effect_matrix, varnames = c("Treatment", "Measurement"), value.name = "Effect_Size")

panel_b <- ggplot(matrix_data, aes(x = Measurement, y = Treatment, fill = Effect_Size)) +
  geom_tile(color = "white", size = 0.5) +
  geom_text(aes(label = round(Effect_Size, 2)), size = 4, fontface = "bold") +
  scale_fill_gradient(
    low = "#FFE5B4",
    high = "#FF8C00",
    name = "Effect\nSize",
    limits = c(0, 1.0)
  ) + 
  labs(x = "Measurement Timing", y = "Treatment Type") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")
panel_b

# Adjust margins so all plots align 
panel_a <- panel_a +
  theme(plot.margin = margin(10, 10, 5, 15))  # top, right, bottom, left

panel_b <- panel_b +
  theme(plot.margin = margin(5, 10, 10, 15)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

panel_c <- panel_c +
  theme(plot.margin = margin(5, 10, 10, 5))

# Combine B and C horizontally with label
bottom_row <- plot_grid(
  panel_b, panel_c,
  labels = c("B", "C"),
  label_size = 14,
  nrow = 1,
  align = "h",
  rel_widths = c(1.2, 1)
)

# Combine A on top
combined_plot <- plot_grid(
  panel_a,
  bottom_row,
  labels = c("A", ""),
  label_size = 14,
  ncol = 1,
  rel_heights = c(1.2, 1.6)
)

combined_plot