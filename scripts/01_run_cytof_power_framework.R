
## please run this script from the repository root:
## source("scripts/01_run_cytof_power_framework.R")

############################################################
## CyTOF relative abundance power framework
## Input: summary statistics only
## Required columns:
## population, mean_HC, sd_HC, mean_PD, sd_PD
############################################################


############################################################
## 0. Packages
############################################################

packages <- c(
  "dplyr",
  "tidyr",
  "purrr",
  "ggplot2",
  "readr",
  "stringr",
  "readxl",
  "scales"
)

installed <- rownames(installed.packages())

for (pkg in packages) {
  if (!pkg %in% installed) {
    install.packages(pkg)
  }
}

library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(readr)
library(stringr)
library(readxl)
library(scales)


############################################################
## 1. User settings
############################################################

input_file <- "data/example/cytof_power_calc_template.xlsx"

output_dir <- "results"

if (!dir.exists(output_dir)) {
  dir.create(output_dir)
}

## Candidate sample sizes per group for simulations
n_grid <- c(10, 20, 30, 40, 50, 60, 80, 100)

## Start with 100 or 200 for testing.
## For final results, use 1000 or 2000 
nsim <- 200

alpha_nominal <- 0.05

## Simulation settings
adjust_methods <- c("none", "BH")
simulation_distribution <- "beta"

set.seed(12345)

############################################################
## PART 1. DATA PREPARATION AND ANALYTICAL POWER
############################################################


############################################################
## 2. Read and clean input data
############################################################

cytof_raw <- read_xlsx(input_file)

required_cols <- c("population", "mean_HC", "sd_HC", "mean_PD", "sd_PD")

missing_cols <- setdiff(required_cols, colnames(cytof_raw))

if (length(missing_cols) > 0) {
  stop(
    "The input file is missing the following required columns: ",
    paste(missing_cols, collapse = ", ")
  )
}

cytof <- cytof_raw %>%
  mutate(
    population = as.character(population),
    population = str_squish(population),
    mean_HC = as.numeric(mean_HC),
    sd_HC = as.numeric(sd_HC),
    mean_PD = as.numeric(mean_PD),
    sd_PD = as.numeric(sd_PD)
  )

## Your input is percentage-scale.
## Example: 25.3 means 25.3%.
values_are_percentages <- TRUE

if (values_are_percentages) {
  message("Using percentage-scale input. Converting to fractions for calculations.")
  
  cytof <- cytof %>%
    mutate(
      mean_HC_prop = mean_HC / 100,
      sd_HC_prop   = sd_HC / 100,
      mean_PD_prop = mean_PD / 100,
      sd_PD_prop   = sd_PD / 100
    )
  
} else {
  message("Using proportion-scale input.")
  
  cytof <- cytof %>%
    mutate(
      mean_HC_prop = mean_HC,
      sd_HC_prop   = sd_HC,
      mean_PD_prop = mean_PD,
      sd_PD_prop   = sd_PD
    )
}

## Helper function to keep values inside the valid 0-1 range
clamp01 <- function(x, eps = 1e-6) {
  pmin(pmax(x, eps), 1 - eps)
}

cytof <- cytof %>%
  mutate(
    mean_HC_prop = clamp01(mean_HC_prop),
    mean_PD_prop = clamp01(mean_PD_prop),
    sd_HC_prop = pmax(sd_HC_prop, 1e-8),
    sd_PD_prop = pmax(sd_PD_prop, 1e-8)
  )


############################################################
## 3. Calculate observed effect sizes
############################################################

cytof_effects <- cytof %>%
  mutate(
    diff_prop = mean_PD_prop - mean_HC_prop,
    abs_diff_prop = abs(diff_prop),
    
    ## Difference in original biological units:
    ## percentage points, e.g. +5 means +5 percentage points in PD
    diff_percentage_points = diff_prop * 100,
    
    ## Relative change compared with HC
    relative_change_percent = ((mean_PD_prop - mean_HC_prop) / mean_HC_prop) * 100,
    
    ## Average variability across HC and PD
    pooled_sd_prop = sqrt((sd_HC_prop^2 + sd_PD_prop^2) / 2),
    
    ## Standardized effect size
    cohen_d_observed = abs_diff_prop / pooled_sd_prop,
    
    direction = case_when(
      diff_prop > 0 ~ "higher in PD",
      diff_prop < 0 ~ "lower in PD",
      TRUE ~ "no difference"
    )
  ) %>%
  arrange(desc(cohen_d_observed))

write_csv(
  cytof_effects,
  file.path(output_dir, "01_observed_effect_sizes.csv")
)

print(cytof_effects)


############################################################
## 4. Analytical sample-size estimation
############################################################

calc_n_two_sample <- function(d, power = 0.80, alpha = 0.05) {
  
  if (is.na(d) || is.infinite(d) || d <= 0) {
    return(Inf)
  }
  
  out <- tryCatch(
    {
      power.t.test(
        n = NULL,
        delta = d,
        sd = 1,
        sig.level = alpha,
        power = power,
        type = "two.sample",
        alternative = "two.sided"
      )$n
    },
    error = function(e) Inf
  )
  
  ceiling(out)
}

n_tests <- nrow(cytof_effects)
alpha_bonferroni <- alpha_nominal / n_tests

message("Number of populations tested: ", n_tests)
message("Nominal alpha: ", alpha_nominal)
message("Bonferroni alpha: ", signif(alpha_bonferroni, 3))

analytical_results <- cytof_effects %>%
  mutate(
    n_80_nominal = map_dbl(
      cohen_d_observed,
      calc_n_two_sample,
      power = 0.80,
      alpha = alpha_nominal
    ),
    
    n_90_nominal = map_dbl(
      cohen_d_observed,
      calc_n_two_sample,
      power = 0.90,
      alpha = alpha_nominal
    ),
    
    n_80_bonferroni = map_dbl(
      cohen_d_observed,
      calc_n_two_sample,
      power = 0.80,
      alpha = alpha_bonferroni
    ),
    
    n_90_bonferroni = map_dbl(
      cohen_d_observed,
      calc_n_two_sample,
      power = 0.90,
      alpha = alpha_bonferroni
    )
  ) %>%
  arrange(n_80_nominal)

write_csv(
  analytical_results,
  file.path(output_dir, "02_analytical_sample_size_results.csv")
)

print(analytical_results)

############################################################
## 5. Summarise analytical sample-size results
############################################################

sample_size_thresholds <- c(20, 30, 40, 50, 60, 80, 100, 150, 200)

analytical_threshold_summary <- tibble(
  threshold_n_per_group = sample_size_thresholds
) %>%
  mutate(
    n_pop_80_nominal = map_int(
      threshold_n_per_group,
      ~ sum(analytical_results$n_80_nominal <= .x, na.rm = TRUE)
    ),
    n_pop_90_nominal = map_int(
      threshold_n_per_group,
      ~ sum(analytical_results$n_90_nominal <= .x, na.rm = TRUE)
    ),
    n_pop_80_bonferroni = map_int(
      threshold_n_per_group,
      ~ sum(analytical_results$n_80_bonferroni <= .x, na.rm = TRUE)
    ),
    n_pop_90_bonferroni = map_int(
      threshold_n_per_group,
      ~ sum(analytical_results$n_90_bonferroni <= .x, na.rm = TRUE)
    )
  )

write_csv(
  analytical_threshold_summary,
  file.path(output_dir, "03_analytical_threshold_summary.csv")
)

print(analytical_threshold_summary)


############################################################
## 6. Top feasible populations under analytical estimates
############################################################

top_feasible_analytical <- analytical_results %>%
  select(
    population,
    mean_HC,
    sd_HC,
    mean_PD,
    sd_PD,
    diff_percentage_points,
    relative_change_percent,
    direction,
    cohen_d_observed,
    n_80_nominal,
    n_90_nominal,
    n_80_bonferroni,
    n_90_bonferroni
  ) %>%
  arrange(n_80_nominal)

write_csv(
  top_feasible_analytical,
  file.path(output_dir, "04_top_feasible_populations_analytical.csv")
)

print(top_feasible_analytical, n = 25)

############################################################
## 7. Plot theoretical sample-size curves by Cohen's d
############################################################

d_grid <- seq(0.10, 1.50, by = 0.01)

effect_size_curve <- expand.grid(
  cohen_d = d_grid,
  power_target = c(0.80, 0.90),
  alpha_type = c("Nominal alpha = 0.05", "Bonferroni alpha")
) %>%
  as_tibble() %>%
  mutate(
    alpha_value = case_when(
      alpha_type == "Nominal alpha = 0.05" ~ alpha_nominal,
      alpha_type == "Bonferroni alpha" ~ alpha_bonferroni
    ),
    n_per_group = pmap_dbl(
      list(cohen_d, power_target, alpha_value),
      ~ calc_n_two_sample(d = ..1, power = ..2, alpha = ..3)
    ),
    power_label = case_when(
      power_target == 0.80 ~ "80% power",
      power_target == 0.90 ~ "90% power"
    )
  )

p_effect_curve <- ggplot(
  effect_size_curve,
  aes(
    x = cohen_d,
    y = n_per_group,
    linetype = alpha_type
  )
) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ power_label, nrow = 1) +
  scale_y_log10(
    labels = label_number(),
    breaks = c(10, 20, 30, 50, 100, 200, 500, 1000, 5000, 10000)
  ) +
  labs(
    title = "Estimated sample size as a function of standardized effect size",
    subtitle = paste0(
      "Two-sample test; ",
      n_tests,
      " populations; Bonferroni alpha = ",
      signif(alpha_bonferroni, 3)
    ),
    x = "Standardized effect size, Cohen's d",
    y = "Required sample size per group",
    linetype = "Testing threshold"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(face = "bold")
  )

print(p_effect_curve)

ggsave(
  filename = file.path(output_dir, "05_effect_size_vs_required_sample_size.png"),
  plot = p_effect_curve,
  width = 10,
  height = 5.5,
  dpi = 300
)


############################################################
## 8. Plot observed populations by effect size and n required
############################################################

observed_n_plot_data <- analytical_results %>%
  select(
    population,
    cohen_d_observed,
    n_80_nominal,
    n_90_nominal,
    n_80_bonferroni,
    n_90_bonferroni
  ) %>%
  pivot_longer(
    cols = starts_with("n_"),
    names_to = "analysis",
    values_to = "n_per_group"
  ) %>%
  mutate(
    power_label = case_when(
      str_detect(analysis, "80") ~ "80% power",
      str_detect(analysis, "90") ~ "90% power"
    ),
    alpha_label = case_when(
      str_detect(analysis, "nominal") ~ "Nominal alpha = 0.05",
      str_detect(analysis, "bonferroni") ~ "Bonferroni alpha"
    )
  ) %>%
  filter(is.finite(n_per_group))

p_observed_n <- ggplot(
  observed_n_plot_data,
  aes(
    x = cohen_d_observed,
    y = n_per_group,
    shape = alpha_label
  )
) +
  geom_point(alpha = 0.75, size = 2.4) +
  facet_wrap(~ power_label, nrow = 1) +
  scale_y_log10(
    labels = label_number(),
    breaks = c(10, 20, 30, 50, 100, 200, 500, 1000, 5000, 10000)
  ) +
  labs(
    title = "Observed CyTOF populations: effect size versus required sample size",
    subtitle = "Each point represents one immune population",
    x = "Observed standardized effect size, Cohen's d",
    y = "Required sample size per group",
    shape = "Testing threshold"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(face = "bold")
  )

print(p_observed_n)

ggsave(
  filename = file.path(output_dir, "06_observed_populations_effect_size_vs_n.png"),
  plot = p_observed_n,
  width = 10,
  height = 5.5,
  dpi = 300
)
#############################################################################################
############################################################
## 8B. Plot observed populations by effect size and n required
## Highlight and annotate top-15 populations
############################################################
library(ggrepel)

## Number of top populations to highlight
top_n_populations <- 15

## Define top-15 populations by observed Cohen's d
top15_effect_populations <- analytical_results %>%
  arrange(desc(cohen_d_observed)) %>%
  slice_head(n = top_n_populations) %>%
  pull(population)

## Make a short label function
make_short_population_label <- function(x) {
  x %>%
    str_replace_all(" among living cells", "") %>%
    str_replace_all(" among live cells", "") %>%
    str_replace_all(" among CD45\\+ cells", "") %>%
    str_replace_all(" among total cells", "") %>%
    str_replace_all(" among cells", "") %>%
    str_squish()
}

observed_n_plot_data <- analytical_results %>%
  select(
    population,
    cohen_d_observed,
    n_80_nominal,
    n_90_nominal,
    n_80_bonferroni,
    n_90_bonferroni
  ) %>%
  pivot_longer(
    cols = starts_with("n_"),
    names_to = "analysis",
    values_to = "n_per_group"
  ) %>%
  mutate(
    power_label = case_when(
      str_detect(analysis, "80") ~ "80% power",
      str_detect(analysis, "90") ~ "90% power"
    ),
    alpha_label = case_when(
      str_detect(analysis, "nominal") ~ "Nominal alpha = 0.05",
      str_detect(analysis, "bonferroni") ~ "Bonferroni alpha"
    ),
    is_top15 = population %in% top15_effect_populations,
    population_short = make_short_population_label(population),
    population_highlight = if_else(
      is_top15,
      population_short,
      "Other populations"
    )
  ) %>%
  filter(is.finite(n_per_group))

## Label only the nominal-alpha points for the top-15.
## This avoids labeling the same population twice per panel.
label_data_top15 <- observed_n_plot_data %>%
  filter(
    is_top15,
    alpha_label == "Nominal alpha = 0.05"
  )

p_observed_n_top15 <- ggplot(
  observed_n_plot_data,
  aes(
    x = cohen_d_observed,
    y = n_per_group
  )
) +
  ## Background: all non-top populations
  geom_point(
    data = observed_n_plot_data %>% filter(!is_top15),
    aes(shape = alpha_label),
    color = "grey75",
    alpha = 0.55,
    size = 2
  ) +
  
  ## Highlight: top-15 populations
  geom_point(
    data = observed_n_plot_data %>% filter(is_top15),
    aes(
      color = population_highlight,
      shape = alpha_label
    ),
    alpha = 0.9,
    size = 2.8
  ) +
  geom_hline(yintercept = 40, linetype = "dotted", alpha = 0.5) +
  geom_hline(yintercept = 60, linetype = "dotted", alpha = 0.5) +
  geom_hline(yintercept = 100, linetype = "dotted", alpha = 0.5) +
  facet_wrap(~ power_label, nrow = 1) +
  
  scale_y_log10(
    labels = label_number(),
    breaks = c(10, 20, 30, 50, 100, 200, 500, 1000, 5000, 10000)
  ) +
  
  labs(
    title = "Observed CyTOF populations: effect size versus required sample size",
    subtitle = paste0(
      "Top ", top_n_populations,
      " populations by observed Cohen's d are highlighted and labelled"
    ),
    x = "Observed standardized effect size, Cohen's d",
    y = "Required sample size per group",
    color = "Top populations",
    shape = "Testing threshold"
  ) +
  
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 8),
    legend.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  ) +
  guides(
    color = guide_legend(ncol = 3),
    shape = guide_legend(ncol = 1)
  )

print(p_observed_n_top15)

ggsave(
  filename = file.path(output_dir, "06_observed_populations_effect_size_vs_n_top15_annotated.png"),
  plot = p_observed_n_top15,
  width = 12,
  height = 7,
  dpi = 300
)



#############################################################################################
#############################################################################################

############################################################
## PART 2. SIMULATION-BASED POWER ANALYSIS
############################################################


############################################################
## 9. Helper functions for simulation
############################################################

beta_params_from_mean_sd <- function(mean, sd) {
  
  mean <- clamp01(mean)
  var <- sd^2
  
  max_var <- mean * (1 - mean)
  
  if (is.na(var) || var <= 0 || var >= max_var) {
    return(NULL)
  }
  
  common <- mean * (1 - mean) / var - 1
  
  if (common <= 0) {
    return(NULL)
  }
  
  alpha <- mean * common
  beta <- (1 - mean) * common
  
  if (alpha <= 0 || beta <= 0) {
    return(NULL)
  }
  
  list(alpha = alpha, beta = beta)
}


simulate_abundance <- function(n, mean, sd, distribution = "beta") {
  
  mean <- clamp01(mean)
  sd <- max(sd, 1e-8)
  
  if (distribution == "beta") {
    
    pars <- beta_params_from_mean_sd(mean, sd)
    
    if (!is.null(pars)) {
      return(rbeta(n, shape1 = pars$alpha, shape2 = pars$beta))
    }
  }
  
  ## Fallback: normal approximation with bounds
  x <- rnorm(n, mean = mean, sd = sd)
  clamp01(x)
}


test_one_population <- function(
    mean_HC,
    sd_HC,
    mean_PD,
    sd_PD,
    n_per_group,
    distribution = "beta"
) {
  
  x_HC <- simulate_abundance(
    n = n_per_group,
    mean = mean_HC,
    sd = sd_HC,
    distribution = distribution
  )
  
  x_PD <- simulate_abundance(
    n = n_per_group,
    mean = mean_PD,
    sd = sd_PD,
    distribution = distribution
  )
  
  test <- tryCatch(
    {
      t.test(x_PD, x_HC, var.equal = FALSE)
    },
    error = function(e) NULL
  )
  
  if (is.null(test)) {
    return(NA_real_)
  }
  
  test$p.value
}


############################################################
## 10. Define simulation scenarios
############################################################

make_scenario_data <- function(cytof_effects, scenario = "observed") {
  
  if (scenario == "observed") {
    
    out <- cytof_effects %>%
      mutate(
        scenario = "Observed published effect",
        sim_mean_HC = mean_HC_prop,
        sim_sd_HC = sd_HC_prop,
        sim_mean_PD = mean_PD_prop,
        sim_sd_PD = sd_PD_prop
      )
    
  } else if (scenario == "conservative_50") {
    
    out <- cytof_effects %>%
      mutate(
        scenario = "Conservative 50% effect",
        sim_mean_HC = mean_HC_prop,
        sim_sd_HC = sd_HC_prop,
        sim_mean_PD = clamp01(mean_HC_prop + 0.5 * diff_prop),
        sim_sd_PD = sd_PD_prop
      )
    
  } else {
    
    stop("Unknown scenario: ", scenario)
  }
  
  out
}

scenario_list <- c("observed", "conservative_50")


############################################################
## 11. Main simulation function
############################################################

run_power_simulation <- function(
    cytof_effects,
    n_grid,
    nsim = 1000,
    scenario = "observed",
    alpha = 0.05,
    adjust_method = "BH",
    distribution = "beta"
) {
  
  scenario_data <- make_scenario_data(cytof_effects, scenario = scenario)
  
  all_results <- list()
  counter <- 1
  
  for (n_current in n_grid) {
    
    message(
      "Running scenario = ", unique(scenario_data$scenario),
      " | n/group = ", n_current,
      " | p.adjust = ", adjust_method
    )
    
    detection_matrix <- matrix(
      NA,
      nrow = nsim,
      ncol = nrow(scenario_data)
    )
    
    colnames(detection_matrix) <- scenario_data$population
    
    for (sim_i in seq_len(nsim)) {
      
      p_values <- purrr::pmap_dbl(
        list(
          scenario_data$sim_mean_HC,
          scenario_data$sim_sd_HC,
          scenario_data$sim_mean_PD,
          scenario_data$sim_sd_PD
        ),
        ~ test_one_population(
          mean_HC = ..1,
          sd_HC = ..2,
          mean_PD = ..3,
          sd_PD = ..4,
          n_per_group = n_current,
          distribution = distribution
        )
      )
      
      if (adjust_method == "none") {
        p_adj <- p_values
      } else {
        p_adj <- p.adjust(p_values, method = adjust_method)
      }
      
      detection_matrix[sim_i, ] <- p_adj < alpha
    }
    
    power_per_population <- colMeans(detection_matrix, na.rm = TRUE)
    
    result_current <- tibble(
      population = names(power_per_population),
      scenario = unique(scenario_data$scenario),
      n_per_group = n_current,
      adjust_method = adjust_method,
      power = as.numeric(power_per_population)
    )
    
    all_results[[counter]] <- result_current
    counter <- counter + 1
  }
  
  bind_rows(all_results)
}


############################################################
## 12. Run simulations
############################################################

simulation_results_all <- list()
counter <- 1

for (sc in scenario_list) {
  
  for (adj in adjust_methods) {
    
    sim_res <- run_power_simulation(
      cytof_effects = cytof_effects,
      n_grid = n_grid,
      nsim = nsim,
      scenario = sc,
      alpha = alpha_nominal,
      adjust_method = adj,
      distribution = simulation_distribution
    )
    
    simulation_results_all[[counter]] <- sim_res
    counter <- counter + 1
  }
}

simulation_results <- bind_rows(simulation_results_all) %>%
  mutate(
    adjustment_label = case_when(
      adjust_method == "none" ~ "No p-value adjustment",
      adjust_method == "BH" ~ "BH/FDR adjustment",
      TRUE ~ adjust_method
    ),
    scenario = factor(
      scenario,
      levels = c("Observed published effect", "Conservative 50% effect")
    )
  )

write_csv(
  simulation_results,
  file.path(output_dir, "07_simulation_power_results_long.csv")
)

print(simulation_results)


############################################################
## 13. Extract n/group required for 80% and 90% power
############################################################

simulation_summary <- simulation_results %>%
  group_by(population, scenario, adjust_method, adjustment_label) %>%
  summarise(
    max_power = max(power, na.rm = TRUE),
    
    n_for_80_power = {
      powered_n <- n_per_group[power >= 0.80]
      if (length(powered_n) == 0) Inf else min(powered_n, na.rm = TRUE)
    },
    
    n_for_90_power = {
      powered_n <- n_per_group[power >= 0.90]
      if (length(powered_n) == 0) Inf else min(powered_n, na.rm = TRUE)
    },
    
    .groups = "drop"
  ) %>%
  left_join(
    cytof_effects %>%
      select(
        population,
        mean_HC,
        sd_HC,
        mean_PD,
        sd_PD,
        diff_percentage_points,
        relative_change_percent,
        pooled_sd_prop,
        cohen_d_observed,
        direction
      ),
    by = "population"
  ) %>%
  arrange(scenario, adjust_method, n_for_80_power)

write_csv(
  simulation_summary,
  file.path(output_dir, "08_simulation_sample_size_summary.csv")
)

print(simulation_summary)


############################################################
## 14. Summarise how many populations reach 80% power
############################################################

simulation_threshold_summary <- simulation_summary %>%
  crossing(threshold_n_per_group = sample_size_thresholds) %>%
  mutate(
    reaches_80_power = n_for_80_power <= threshold_n_per_group,
    reaches_90_power = n_for_90_power <= threshold_n_per_group
  ) %>%
  group_by(scenario, adjustment_label, threshold_n_per_group) %>%
  summarise(
    n_pop_80_power = sum(reaches_80_power, na.rm = TRUE),
    n_pop_90_power = sum(reaches_90_power, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(scenario, adjustment_label, threshold_n_per_group)

write_csv(
  simulation_threshold_summary,
  file.path(output_dir, "09_simulation_threshold_summary.csv")
)

print(simulation_threshold_summary)

############################################################
## 15. Plot power curves for top 15 populations, BH/FDR
############################################################

top_n_populations <- 15

top_populations <- cytof_effects %>%
  arrange(desc(cohen_d_observed)) %>%
  slice_head(n = top_n_populations) %>%
  pull(population)

plot_data_BH_top15 <- simulation_results %>%
  filter(
    population %in% top_populations,
    adjust_method == "BH"
  ) %>%
  mutate(
    population_short = population %>%
      str_replace_all(" among living cells", "") %>%
      str_replace_all(" among live cells", "") %>%
      str_replace_all(" among CD45\\+ cells", "") %>%
      str_replace_all(" among total cells", "") %>%
      str_squish(),
    population_short = factor(
      population_short,
      levels = cytof_effects %>%
        filter(population %in% top_populations) %>%
        arrange(desc(cohen_d_observed)) %>%
        mutate(
          population_short = population %>%
            str_replace_all(" among living cells", "") %>%
            str_replace_all(" among live cells", "") %>%
            str_replace_all(" among CD45\\+ cells", "") %>%
            str_replace_all(" among total cells", "") %>%
            str_squish()
        ) %>%
        pull(population_short)
    )
  )

p_power_top15_BH <- ggplot(
  plot_data_BH_top15,
  aes(
    x = n_per_group,
    y = power,
    group = population_short,
    color = population_short
  )
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.8) +
  geom_hline(yintercept = 0.80, linetype = "dashed") +
  facet_wrap(~ scenario, nrow = 1) +
  scale_y_continuous(
    limits = c(0, 1),
    labels = percent_format(accuracy = 1)
  ) +
  scale_x_continuous(
    breaks = n_grid
  ) +
  labs(
    title = "Simulation-based power curves for top CyTOF populations",
    subtitle = paste0(
      "Top ", top_n_populations,
      " populations by observed Cohen's d; BH/FDR-adjusted testing; nsim = ",
      nsim
    ),
    x = "Sample size per group",
    y = "Power",
    color = "Population"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 8),
    legend.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  ) +
  guides(
    color = guide_legend(ncol = 3)
  )

print(p_power_top15_BH)

ggsave(
  filename = file.path(output_dir, "10_power_curves_top15_BH.png"),
  plot = p_power_top15_BH,
  width = 12,
  height = 7,
  dpi = 300
)

############################################################
## 16. Optional plot: no adjustment versus BH/FDR
############################################################

plot_data_adjustment_top15 <- simulation_results %>%
  filter(
    population %in% top_populations
  ) %>%
  mutate(
    population_short = population %>%
      str_replace_all(" among living cells", "") %>%
      str_replace_all(" among live cells", "") %>%
      str_replace_all(" among CD45\\+ cells", "") %>%
      str_replace_all(" among total cells", "") %>%
      str_squish()
  )

p_power_adjustment <- ggplot(
  plot_data_adjustment_top15,
  aes(
    x = n_per_group,
    y = power,
    group = population_short,
    color = population_short
  )
) +
  geom_line(linewidth = 0.75) +
  geom_point(size = 1.5) +
  geom_hline(yintercept = 0.80, linetype = "dashed") +
  facet_grid(adjustment_label ~ scenario) +
  scale_y_continuous(
    limits = c(0, 1),
    labels = percent_format(accuracy = 1)
  ) +
  scale_x_continuous(
    breaks = n_grid
  ) +
  labs(
    title = "Effect of multiple-testing adjustment on simulation-based power",
    subtitle = paste0(
      "Top ", top_n_populations,
      " populations by observed Cohen's d; nsim = ",
      nsim
    ),
    x = "Sample size per group",
    y = "Power",
    color = "Population"
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 7),
    legend.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  ) +
  guides(
    color = guide_legend(ncol = 3)
  )

print(p_power_adjustment)

ggsave(
  filename = file.path(output_dir, "11_power_curves_top15_none_vs_BH.png"),
  plot = p_power_adjustment,
  width = 12,
  height = 9,
  dpi = 300
)

############################################################
## 17. Final clean reporting table
############################################################

final_reporting_table <- analytical_results %>%
  select(
    population,
    mean_HC,
    sd_HC,
    mean_PD,
    sd_PD,
    diff_percentage_points,
    relative_change_percent,
    direction,
    cohen_d_observed,
    n_80_nominal,
    n_90_nominal,
    n_80_bonferroni,
    n_90_bonferroni
  ) %>%
  left_join(
    simulation_summary %>%
      filter(
        scenario == "Observed published effect",
        adjust_method == "BH"
      ) %>%
      select(
        population,
        sim_observed_BH_max_power = max_power,
        sim_observed_BH_n80 = n_for_80_power,
        sim_observed_BH_n90 = n_for_90_power
      ),
    by = "population"
  ) %>%
  left_join(
    simulation_summary %>%
      filter(
        scenario == "Conservative 50% effect",
        adjust_method == "BH"
      ) %>%
      select(
        population,
        sim_conservative50_BH_max_power = max_power,
        sim_conservative50_BH_n80 = n_for_80_power,
        sim_conservative50_BH_n90 = n_for_90_power
      ),
    by = "population"
  ) %>%
  arrange(n_80_nominal)

write_csv(
  final_reporting_table,
  file.path(output_dir, "12_final_reporting_table.csv")
)

print(final_reporting_table, n = 30)








