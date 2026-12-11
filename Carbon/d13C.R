# 1. Data ####
# 1.1 Load data ####
require(tidyverse)
require(magrittr)
require(here)

# Core meta-data
cores <- here("Carbon", "Cores.csv") %>%
  read_csv() %T>%
  print()

# Sediment dry mass
mass <- here("Carbon", "Mass.csv") %>%
  read_csv() %T>%
  print()

# Organic mass
acid <- here("Carbon", "Acidification.csv") %>%
  read_csv() %>%
  mutate(
    Residual = (Final - Tube) / Initial, # Proportion of mass that is not CaCO3
    CaCO3 = 1 - Residual # Proportion of mass that is CaCO3
  ) %>%
  select(ID, Residual, CaCO3) %T>%
  print()

# Sediment carbon
sed_carb <- here("Carbon", "d13C_Sediment.csv") %>%
  read_csv() %>%
  mutate(Date = Date %>% dmy()) %>%
  filter(Reliable) %T>% # Take only reliable samples
  print()

sed_carb %>%
  group_by(ID) %>%
  count() %>%
  filter(n > 1) %>%
  print(n = 20)
# 18 reliable samples have duplicated IDs 

# Check if they are true replicates that may be averaged
sed_carb %>%
  group_by(ID) %>%
  filter(n() > 1) %>%
  mutate(Replicate = row_number()) %>%
  select(ID, Replicate, Mass) %>%
  pivot_wider(names_from = Replicate, values_from = Mass) %>%
  mutate(
    Unique = n_distinct(c_across(1:3), na.rm = TRUE) ==
      sum(!is.na(c_across(1:3)))
  )
# All replicates are true, unique replicates

# I'm taking the mean of samples mass, carbon content and d13C,
# and picking the first 
sed_carb %<>%
  group_by(ID) %>%
  summarise(
    across(where(is.numeric), ~mean(.x)),
    across(c(where(is.character), where(is.logical)), first),
    n = n() # Save number of reps
  ) %T>%
  print()

sed_carb %>%
  group_by(ID) %>%
  count() %>%
  filter(n > 1)
# No more duplicates

# Kelp carbon
kelp_carb <- here("Carbon", "d13C_Kelp.csv") %>%
  read_csv() %T>%
  print()

# 1.2 Combine sediment data ####
sed <- mass %>%
  full_join(acid) %>%
  full_join(
    sed_carb %>% 
      rename(Sample = Mass) %>%
      mutate(
        Acidified = if_else(
          ID %>% str_detect("inorganic"),
          FALSE, TRUE
        ),
        ID = ID %>% 
          str_remove("_inorganic")
      )
  ) %>%
  mutate(ID_core = ID %>% str_extract("^[A-Za-z]+(?:_[A-Za-z]+)?_\\d+_\\d+")) %>%
  full_join(cores %>% rename(ID_core = ID)) %T>%
  print()

# 1.3 Extract and calculate variables ####
# Experimental units and duration are contained in ID and sampling dates.
# The variable C is %C of the acidified sample, but this is not %Corg
# of sediment dry mass. For this I need to account for CaCO3 mass lost
# during acidification. To do so, I convert C from % to proportion and 
# multiply by the porportion of dry mass left after acidification.
# CaCO3 can be converted to Cinorg as CaCO3 / 100.0869 * 12.0107.

sed %<>%
  mutate(
    Experiment = if_else(
      ID %>% str_detect("L"),
      "United Kingdom", "Australia"
    ),
    Tank = if_else(
      ID %>% str_count("_") == 3,
      ID %>% str_split_i("_", 2),
      ID %>% str_split_i("_", 3)
    ) %>% as.numeric(),
    Core = if_else(
      ID %>% str_count("_") == 3,
      ID %>% str_split_i("_", 3),
      ID %>% str_split_i("_", 4)
    ) %>% as.numeric(),
    Depth = if_else(
      ID %>% str_count("_") == 3,
      ID %>% str_split_i("_", 4),
      ID %>% str_split_i("_", 5)
    ) %>% as.numeric() - 0.5,
    Corg = C / 100 * Residual,
    Cinorg = CaCO3 / 100.0869 * 12.0107,
    Added = Added %>% dmy(),
    Sampled = Sampled %>% dmy(),
    Day = Added %--% Sampled / ddays(),
    Day = if_else(Species == "Control", 0, Day)
  ) %>%
  arrange(Experiment, Species, Tank, Core, Depth) %T>%
  print()

# 1.4 Calculate source material summaries ####
# 1.4.1 Baseline sediment ####
baseline_summary <- sed %>%
  filter(Species == "Control") %>%
  select(Sediment, Cinorg, Corg, d13C) %>%
  mutate(Cinorg = Cinorg * 100, # Convert to percentage
         Corg = Corg * 100) %>%
  group_by(Sediment) %>%
  summarise(
    across(
      everything(),
      list(
        mean = ~ .x %>% mean(na.rm = T),
        sd = ~ .x %>% sd(na.rm = T),
        median = ~ .x %>% median(na.rm = T),
        n = ~ sum(!is.na(.x))
      )
    )
  ) %T>%
  print()
# Mean and median are practically identical in all cases.
# Summarise for Table 2:
require(glue)
baseline_summary %<>%
  mutate(
    # Round
    across(
      where(is.numeric),
      ~ .x %>% signif(2)
    ),
    # Glue
    Cinorg = glue("{Cinorg_mean} ± {Cinorg_sd} ({Cinorg_n})"),
    Corg = glue("{Corg_mean} ± {Corg_sd} ({Corg_n})"),
    d13C = glue("{d13C_mean} ± {d13C_sd} ({d13C_n})")
  ) %>%
  select(Sediment, Cinorg, Corg, d13C) %T>%
  print()

baseline_summary %>%
  write_csv(here("Tables", "Table_3b.csv"))

require(officer)
read_docx() %>%
  body_add_table(value = baseline_summary) %>%
  print(target = here("Tables", "Table_3b.docx"))

# 1.4.2 Enriched kelp ####
kelp_summary <- kelp_carb %>%
  filter(Date == "26.09.25" & Species != "Saccharina latissima") %>%
  select(Species, C, d13C) %>%
  group_by(Species) %>%
  summarise(
    across(
      everything(),
      list(mean = mean, sd = sd, median = median)
    ),
    n = n()
  ) %T>%
  print()
# Mean and median are practically identical in all cases.
# Summarise for Table 2:
kelp_summary %<>%
  mutate(
    # Round
    across(
      where(is.numeric),
      ~ case_when(
          .x < 100 ~ .x %>% signif(2),
          .x < 1e3 ~ .x %>% signif(3),
          T ~ .x %>% signif(4)
        )
    ),
    # Glue
    C = glue("{C_mean} ± {C_sd}"),
    d13C = glue("{d13C_mean} ± {d13C_sd}")
  ) %>%
  select(Species, C, d13C) %T>%
  print()

kelp_summary %>%
  write_csv(here("Tables", "Table_2.csv"))

read_docx() %>%
  body_add_table(value = kelp_summary) %>%
  print(target = here("Tables", "Table_2.docx"))

# 1.5 Filter data for model ####
# # Filter only cores that have been processed
# sed %<>%
#   filter(
#     (Experiment == "United Kingdom" | Depth < 10.5) &
#       !is.na(Organic)
#   ) %T>%
#   print()
  
sed %<>%
  filter(
    !is.na(d13C) & Acidified
  ) %T>%
  print()

# 1.6 Assign control to treatments at t0 ####
sed %<>%
  mutate(
    # Assign controls to species
    Species = case_when(
      Species == "Control" & Experiment == "Australia" ~
        "Ecklonia radiata",
      ID_core %in% c("L_1_1", "L_2_1", "L_2_3") ~ "Laminaria hyperborea",
      ID_core %in% c("L_1_2", "L_2_2", "L_2_7") ~ "Laminaria ochroleuca",
      TRUE ~ Species
    ),
    # Round kelp load
    Load = case_when(
      Kelp == 0 ~ 0,
      Kelp < 2 ~ 1,
      Kelp < 8 ~ 7.5,
      Kelp < 11 ~ 10,
      Kelp > 11 ~ 15
    ),
    # Assign controls to loads
    Load = case_when(
      Load == 0 & Experiment == "Australia" ~ 10,
      ID_core %in% c("L_1_1", "L_1_2") ~ 1,
      ID_core %in% c("L_2_1", "L_2_2") ~ 7.5,
      ID_core %in% c("L_2_3", "L_2_7") ~ 15,
      TRUE ~ Load
    )
  ) %T>%
  print()

# 1.6 Calculate fraction of kelp ####
sed %<>%
  full_join( # Sediment source material
    sed %>% 
      filter(Day == 0) %>%
      summarise(d13C_sed = mean(d13C),
                .by = c(Sediment, Depth))
  ) %>%
  full_join( # Kelp source material
    kelp_carb %>%
      filter(Date == "26.09.25" & Species != "Saccharina latissima") %>%
      summarise(Corg_kelp = mean(C/100),
                d13C_kelp = mean(d13C),
                .by = Species)
  ) %>%
  full_join( # Empty bag mass
    mass %>%
      filter(ID %>% str_detect("blank") & !is.na(Mass)) %>%
      summarise(Blank = mean(Mass), .by = ID) %>%
      mutate(
        Experiment = if_else(
          ID %>% str_detect("L"),
          "United Kingdom", "Australia"
        )
      ) %>% 
      select(-ID)
  ) %>%
  mutate(
    # Calculate kelp fraction of sediment organic carbon (mixing model)
    Fraction = ( d13C - d13C_sed ) / ( d13C_kelp - d13C_sed ),
    # Correct total sediment mass for empty bag mass
    Mass_c = Mass - Blank,
    # Infer kelp fraction at t0
    Fraction = case_when(
      Day == 0 & Depth == 0.5 ~ # All kelp is initially on surface
        Load * Corg_kelp / (Load * Corg_kelp + Mass_c * Corg),
      Day == 0 & Depth > 1 ~ 0, # No kelp below
      TRUE ~ Fraction
    )
  ) %T>%
  print()

sed %$% range(Fraction)
# Some negative fractions, meaning the sediment baseline d13C is
# greater than the sediment sample d13C. Negative values can be 
# replaced with zero.

sed %<>%
  mutate(
    Fraction = if_else( Fraction < 0 , 0 , Fraction )
  ) %T>%
  print()

sed %$% range(Fraction) # Fixed

# 1.7 Calculate remaining kelp carbon ####
sed %<>%
  mutate(
    # Calculate added kelp carbon
    C_kelp_initial = Kelp * Corg_kelp, 
    # Calculate remaining kelp carbon
    C_kelp_final = Mass_c * Corg * Fraction,
    # Represent as areal carbon stock rather than total carbon
    C_kelp_m2 = C_kelp_final / ( pi * 0.052^2 ), # cores had 104 mm inner diameter (radius = 0.052 m)
    # Calculate remaining proportion of initial kelp carbon
    Proportion = C_kelp_final / C_kelp_initial,
    # Proportion is 1 at t0 on surface, 0 below
    Proportion = case_when(
      Day == 0 & Depth == 0.5 ~ 1,
      Day == 0 & Depth > 1 ~ 0,
      TRUE ~ Proportion
    )
  ) %T>%
  print()

sed %$% range(Proportion) # All good

# Convert categorical variables to factors
sed %<>%
  mutate(
    Species = Species %>% fct(), 
    Sediment = Sediment %>% fct()
  ) %T>%
  print()

# Save data
sed %>%
  write_rds(here("Carbon", "RDS", "sed.rds"))

# 1.8 Sum across horizons per 10-cm core ####
sed_sum <- sed %>%
  filter(Depth < 10) %>% # Filter out 11th cm horizons for Laminaria
  summarise(
    across(
      # Fraction cannot be summed because it is the fraction of total sediment
      # carbon per horizon and can add up to more than 1
      c(Mass, Mass_c, C_kelp_final, C_kelp_m2, Proportion), 
      sum
    ),
    .by = c(ID_core, Species, Sediment, Kelp, Load, Day)
  ) %T>%
  print(n = 100)

# 2. Models ####
# 2.1 Time ####
# 2.1.1 Prior simulation ####
require(extraDistr)
# I first used a compartmentalised exponential decay model but this is less 
# realistic so now I am using a composite exponential decay model following 
# Rovira & Rovira (2010) https://doi.org/10.1016/j.geoderma.2009.11.033.

# tibble(n = 1:1e3,
#        alpha_mu = rnorm( 1e3 , log(0.1) , 1 ),
#        alpha_sigma_sp = rhnorm( 1e3 , 1 ),
#        alpha_sigma_sed = rhnorm( 1e3 , 1 ),
#        beta = rnorm( 1e3 , 0 , 0.1 ),
#        gamma_mu = rnorm( 1e3 , qlogis(0.1) , 1 ),
#        gamma_sigma_sp = rhnorm( 1e3 , 1 ),
#        gamma_sigma_sed = rhnorm( 1e3 , 1 ),
#        delta = rnorm( 1e3 , 0 , 0.1 ),
#        nu = rgamma( 1e3 , 30^2 / 20^2 , 30 / 20^2 )) %>%
#   mutate(
#     k = exp(
#       alpha_mu +
#         rnorm( n() , 0 , alpha_sigma_sp ) + 
#         rnorm( n() , 0 , alpha_sigma_sed ) + 
#         beta * 10 # for 10 g kelp
#     ),
#     r = plogis(
#       gamma_mu +
#         rnorm( n() , 0 , gamma_sigma_sp ) + 
#         rnorm( n() , 0 , gamma_sigma_sed ) + 
#         delta * 10 # for 10 g kelp
#     )
#   ) %>%
#   expand_grid(Day = sed_sum %$% 
#                 seq(min(Day), max(Day), length.out = 100)) %>%
#   mutate(
#     mu = (1 - r) * exp( -k * Day ) + r,
#     Proportion = rbeta( n() , mu * nu , (1 - mu) * nu )
#   ) %>%
#   pivot_longer(cols = c(mu, Proportion),
#                names_to = "parameter") %>%
#   ggplot(aes(Day, value, group = n)) +
#     geom_line(alpha = 0.05) +
#     coord_cartesian(expand = F, clip = "off") +
#     facet_wrap(~parameter, scale = "free", nrow = 1) +
#     theme_minimal() +
#     theme(panel.grid = element_blank())

tibble(
  n = 1:1e3,
  log_alpha_mu = rnorm( 1e3 , log(0.1) , 1 ),
  log_alpha_sigma_sp = rhnorm( 1e3 , 0.5 ),
  log_alpha_sigma_sed = rhnorm( 1e3 , 0.5 ),
  beta = rnorm( 1e3 , 0 , 0.1 ),
  log_tau_mu = rnorm( 1e3 , log(0.1) , 1 ),
  log_tau_sigma_sp = rhnorm( 1e3 , 0.5 ),
  log_tau_sigma_sed = rhnorm( 1e3 , 0.5 ),
  gamma = rnorm( 1e3 , 0 , 0.1 ),
  log_lambda_mu = rnorm( 1e3 , log(0.1) , 1 ),
  log_lambda_sigma_sp = rhnorm( 1e3 , 0.5 ),
  log_lambda_sigma_sed = rhnorm( 1e3 , 0.5 ),
  delta = rnorm( 1e3 , 0 , 0.1 ),
  nu = rgamma( 1e3 , 30^2 / 20^2 , 30 / 20^2 )
) %>%
  mutate(
    alpha = exp(
      rnorm( n() , log_alpha_mu , log_alpha_sigma_sp ) + 
        rnorm( n() , 0 , log_alpha_sigma_sed ) + 
        beta * 10 # for 10 g kelp
    ),
    tau = exp(
      rnorm( n() , log_tau_mu , log_tau_sigma_sp ) + 
        rnorm( n() , 0 , log_tau_sigma_sed ) + 
        gamma * 10
    ),
    lambda = exp(
      rnorm( n() , log_lambda_mu , log_lambda_sigma_sp ) + 
        rnorm( n() , 0 , log_lambda_sigma_sed ) + 
        delta * 10
    )
  ) %>%
  expand_grid(
    Day = sed_sum %$% seq(min(Day), max(Day), length.out = 100)
  ) %>%
  mutate(
    mu = exp(
      -tau * Day + ( alpha - tau ) / lambda * ( exp( -lambda * Day ) - 1 )
    ),
    Proportion = rbeta( n() , mu * nu , (1 - mu) * nu )
  ) %>%
  pivot_longer(cols = c(mu, Proportion),
               names_to = "parameter") %>%
  ggplot(aes(Day, value, group = n)) +
    geom_line(alpha = 0.05) +
    coord_cartesian(expand = F, clip = "off") +
    facet_wrap(~parameter, scale = "free", nrow = 1) +
    theme_minimal() +
    theme(panel.grid = element_blank())
# Looks reasonable

# 2.1.2 Stan model ####
require(cmdstanr)
time_model <- here("Carbon", "Stan", "time.stan") %>% 
  read_file() %>%
  write_stan_file() %>%
  cmdstan_model()

require(tidybayes)
time_samples <- time_model$sample(
          data = sed_sum %>%
            filter(Day != 0) %>% # remove t0
            mutate(Load = Load - 10) %>% # centre load
            select(Day, Proportion, Species, 
                   Sediment, Load) %>%
            compose_data(),
          chains = 8,
          parallel_chains = parallel::detectCores(),
          iter_warmup = 1e4,
          iter_sampling = 1e4
        ) %T>%
  print()

# Save draws
time_samples$draws() %>%
  write_rds(here("Carbon", "RDS", "time_samples.rds"))
time_samples$draws(format = "df") %>%
  write_rds(here("Carbon", "RDS", "time_samples_df.rds"))

# 2.1.3 Model checks ####
# Rhat
time_samples$summary() %>%
  summarise(rhat_1.001 = mean( rhat > 1.001 ),
            rhat_mean = mean(rhat),
            rhat_sd = sd(rhat))
# No rhat above 1.001. rhat = 1.00 ± 0.0000952.

# Chains
require(bayesplot)
time_samples$draws(format = "df") %>%
  mcmc_rank_overlay()

# Pairs
time_samples$draws(format = "df") %>%
  mcmc_pairs(pars = c("log_alpha_mu", "log_tau_mu", "log_lambda_mu"))
time_samples$draws(format = "df") %>%
  mcmc_pairs(pars = c("log_alpha_mu", "log_alpha_sp[1]", "log_alpha_sed[1]"))
time_samples$draws(format = "df") %>%
  mcmc_pairs(pars = c("log_tau_mu", "log_tau_sp[1]", "log_tau_sed[1]"))
time_samples$draws(format = "df") %>%
  mcmc_pairs(pars = c("log_lambda_mu", "log_lambda_sp[1]", "log_lambda_sed[1]"))
time_samples$draws(format = "df") %>%
  mcmc_pairs(pars = c("beta", "gamma", "delta"))
# Some correlation between species and sediment, and between beta and delta 
# suggesting nonidentifiability between the effect of load on the initial 
# decay rate and the decay constant of the decay rate. Nothing concerning.

# 2.1.4 Prior-posterior comparison ####
source("functions.R")
time_prior <- prior_samples(
  model = time_model,
  data = sed_sum %>%
    filter(Day != 0) %>%
    mutate(Load = Load - 10) %>%
    select(Day, Proportion, Species, 
           Sediment, Load) %>%
    compose_data()
)

time_prior %>% 
  prior_posterior_draws(
    posterior_samples = time_samples,
    group = sed_sum %>% select(Species, Sediment),
    parameters = c(
      "log_alpha_mu", "log_alpha_sigma_sp", "log_alpha_sp[Species]",
      "log_alpha_sigma_sed", "log_alpha_sed[Sediment]", 
      "log_tau_mu", "log_tau_sigma_sp", "log_tau_sp[Species]",
      "log_tau_sigma_sed", "log_tau_sed[Sediment]",
      "log_lambda_mu", "log_lambda_sigma_sp", "log_lambda_sp[Species]",
      "log_lambda_sigma_sed", "log_lambda_sed[Sediment]",
      "beta", "gamma", "delta", "nu"
    ),
    format = "long"
    ) %>%
  prior_posterior_plot(
    group_name = "Species",
    second_group_name = "Sediment"
  )
# Priors do not constrain posteriors

# 2.1.5 Parameters ####
time_prior_posterior_global <- time_prior %>% 
  prior_posterior_draws(
    posterior_samples = time_samples,
    parameters = c(
      "log_alpha_mu", "log_alpha_sigma_sp", "log_alpha_sigma_sed", "beta", 
      "log_tau_mu", "log_tau_sigma_sp", "log_tau_sigma_sed", "gamma",
      "log_lambda_mu", "log_lambda_sigma_sp", "log_lambda_sigma_sed", "delta",
      "nu"
    ),
    format = "short"
  ) %>% 
  mutate( # Calculate alpha, tau and lambda for new kelp species and sediment types
    alpha = exp(
      rnorm( n() , log_alpha_mu , log_alpha_sigma_sp ) +
        rnorm( n() , 0 , log_alpha_sigma_sed ) +
        beta * 0 # prediction for 10 g kelp because load is centred on 10
    ),
    tau = exp(
      rnorm( n() , log_tau_mu , log_tau_sigma_sp ) +
        rnorm( n() , 0 , log_tau_sigma_sed ) +
        gamma * 0
    ),
    lambda = exp(
      rnorm( n() , log_lambda_mu , log_lambda_sigma_sp ) +
        rnorm( n() , 0 , log_lambda_sigma_sed ) +
        delta * 0
    ),
    # alpha and tau are just decay rates (day^-1) so it is possible to calculate
    # the corresponding initial and final half-lives (days) as
    t0.5_initial = log(2)/alpha,
    t0.5_final = log(2)/tau,
    # Prediction for the remaining proportion after one year
    mu_365 = exp( 
      -tau * 365 + ( alpha - tau ) / lambda * ( exp( -lambda * 365 ) - 1 )
    ),
    Proportion_365 = rbeta( n() , mu_365 * nu , (1 - mu_365) * nu )
  ) %T>%
  print()

time_prior_posterior <- sed_sum %>% # Get treatment combinations
  distinct(Species, Sediment, Load) %>%
  full_join( # Join species parameters
    time_prior %>% 
      prior_posterior_draws(
        posterior_samples = time_samples,
        group = sed_sum %>% select(Species),
        parameters = c(
          "log_alpha_sp[Species]", "log_tau_sp[Species]", "log_lambda_sp[Species]",
          "beta", "gamma", "delta", "nu"
        ),
        format = "short"
      ),
    relationship = "many-to-many"
  ) %>%
  full_join( # Join sediment parameters
    time_prior %>% 
      prior_posterior_draws(
        posterior_samples = time_samples,
        group = sed_sum %>% select(Sediment),
        parameters = c(
          "log_alpha_sed[Sediment]", "log_tau_sed[Sediment]", "log_lambda_sed[Sediment]"
        ),
        format = "short"
      ),
    relationship = "many-to-many"
  ) %>%
  mutate( # Calculate alpha, tau and lambda for existing treatments
    Load_c = Load - 10, # centred load
    alpha = exp( log_alpha_sp + log_alpha_sed + beta * Load_c ),
    tau = exp( log_tau_sp + log_tau_sed + gamma * Load_c ),
    lambda = exp( log_lambda_sp + log_lambda_sed + delta * Load_c ),
    t0.5_initial = log(2)/alpha,
    t0.5_final = log(2)/tau,
    # Prediction for the remaining proportion after one year
    mu_365 = exp( 
      -tau * 365 + ( alpha - tau ) / lambda * ( exp( -lambda * 365 ) - 1 )
    ),
    Proportion_365 = rbeta( n() , mu_365 * nu , (1 - mu_365) * nu )
  ) %>% # Embed prior in treatments
  filter(Species == "Ecklonia radiata" & Sediment == "Coarse sand" &
           Load == 10 & distribution == "prior" |
             distribution == "posterior") %>%
  mutate(
    Species = if_else(
      distribution == "prior", "Prior", Species
    ) %>% fct(),
    Sediment = if_else(
      distribution == "prior", "Prior", Sediment
    ) %>% fct(),
    Load = if_else(
      distribution == "prior", NA, Load
    )
  ) %>%
  select(starts_with("."), Species, Sediment, Load, 
         alpha, tau, lambda, nu, t0.5_initial, t0.5_final,
         mu_365, Proportion_365) %T>%
  print()

# Save parameter distributions
time_prior_posterior_global %>%
  write_rds(here("Carbon", "RDS", "time_prior_posterior_global.rds"))
time_prior_posterior %>%
  write_rds(here("Carbon", "RDS", "time_prior_posterior.rds"))

# 2.1.6 Prediction ####
time_prediction <- time_prior_posterior %>%
  mutate(
    Treatment = str_c(Species, Sediment, Load) %>%
      if_else(is.na(.), "Prior", .)
  ) %>%
  spread_continuous(
    data = sed_sum %>%
      mutate(Treatment = str_c(Species, Sediment, Load)),
    predictor_name = "Day",
    group_name = "Treatment"
  ) %>%
  mutate(
    k = ( alpha - tau ) * exp( -lambda * Day ) + tau, # dynamic k (day^-1)
    t0.5 = log(2)/k, # dynamic half-life (days) derived from k
    mu = exp( # the mean prediction for the remaining proportion of mass
      -tau * Day + ( alpha - tau ) / lambda * ( exp( -lambda * Day ) - 1 )
    ),
    Proportion = rbeta( n() , mu * nu , (1 - mu) * nu )
  ) %>%
  group_by(Species, Sediment, Load, Day) %>%
  median_qi(k, t0.5, mu, Proportion, .width = c(.5, .8, .9)) %T>%
  print()

time_prediction %>%
  write_rds(here("Carbon", "RDS", "time_prediction.rds"))

# Predict realised half-life, i.e. the actual time when the remaining 
# proportion is a half?

# 2.2 Depth ####


# 3. Figures ####
# Define custom theme
mytheme <- theme(
  panel.background = element_blank(),
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank(),
  panel.border = element_blank(),
  plot.margin = margin(0.2, 0.2, 0.2, 0.2, unit = "cm"),
  axis.line = element_line(),
  axis.title = element_text(size = 12, hjust = 0),
  axis.text = element_text(size = 10, colour = "black"),
  axis.ticks.length = unit(.25, "cm"),
  axis.ticks = element_line(colour = "black", lineend = "square"),
  legend.key = element_blank(),
  legend.key.width = unit(.25, "cm"),
  legend.key.height = unit(.45, "cm"),
  legend.key.spacing.x = unit(.5, "cm"),
  legend.key.spacing.y = unit(.05, "cm"),
  legend.background = element_blank(),
  legend.position = "top",
  legend.justification = 0,
  legend.text = element_text(size = 12, hjust = 0),
  legend.title = element_blank(),
  legend.margin = margin(0, 0, 0, 0, unit = "cm"),
  strip.background = element_blank(),
  strip.text.x = element_text(
    size = 12, hjust = 0, margin = margin(
      4.4, 4.4, 4.4, 0
    )
  ),
  strip.text.y = element_text(
    size = 12, hjust = 0, margin = margin(
      0, 4.4, 4.4, 4.4
    )
  ),
  panel.spacing.x = unit(.8, "cm"),
  panel.spacing.y = unit(.8, "cm"),
  text = element_text(family = "Futura")
)

# 2.1 Figure S1 ####
require(ggh4x)
Fig_S1 <- sed %>%
  filter(Depth < 10) %>% # Remove 11th cm horizon for Laminaria
  # mutate(
  #   alpha = if_else(
  #     Sediment == "Fine sand" & Day == 0,
  #     .5, 1 # halve opacity for replicated control cores
  #   )
  # ) %>%
  ggplot() +
    geom_point(
      aes(Day, Fraction * 100, colour = Species, alpha = alpha), 
      shape = 16, size = 2.5, alpha = 0.8
    ) +
    geom_hline(yintercept = 0, lineend = "square") +
    scale_colour_manual(values = c("#c3b300", "#627d0e", "#f1c700"),
                        guide = "none") +
    facet_nested(
      Depth ~ Species + Sediment + Load, 
      nest_line = TRUE, solo_line = TRUE,
      # axes = "x", remove_labels = "all", switch = "y", 
      scales = "free", space = "free_x",
      strip = strip_nested(
        clip = "off", by_layer_x = TRUE,
        text_x = list(element_text(face = "italic"), NULL, NULL),
        text_y = element_text(angle = 270, hjust = 0, vjust = 1)
      ),
      labeller = labeller(
        Depth = c(
          "0.5" = "0–1 cm",
          "1.5" = "1–2 cm",
          "2.5" = "2–3 cm",
          "3.5" = "3–4 cm",
          "4.5" = "4–5 cm",
          "5.5" = "5–6 cm",
          "6.5" = "6–7 cm",
          "7.5" = "7–8 cm",
          "8.5" = "8–9 cm",
          "9.5" = "9–10 cm"
        ),
        Load = c(
          "1" = "1 g",
          "7.5" = "7.5 g",
          "10" = "10 g",
          "15" = "15 g"
        )
      )
    ) +
    facetted_pos_scales(
      x = list(
        Species == "Ecklonia radiata" ~ 
          scale_x_continuous(limits = c(0, 120),
                             breaks = seq(0, 120, 30)),
        Species %>% str_detect("Laminaria") ~
          scale_x_continuous(limits = c(0, 30),
                             breaks = c(0, 30))
      ),
      y = list(
        Depth > 3 ~ 
          scale_y_continuous(limits = c(0, 5),
                             breaks = seq(0, 5, 2.5),
                             labels = scales::label_number(accuracy = c(1, 0.1, 1))),
        Depth == 2.5 ~
          scale_y_continuous(limits = c(0, 8),
                             breaks = seq(0, 8, 4)),
        Depth == 1.5 ~
          scale_y_continuous(limits = c(0, 30),
                             breaks = seq(0, 30, 15)),
        Depth == 0.5 ~
          scale_y_continuous(limits = c(0, 100),
                             breaks = seq(0, 100, 50))
      )
    ) +
    labs(x = "Time since kelp addition (days)",
         y = expression("Kelp fraction of sediment C"["org"]*" (%)")) +
    coord_cartesian(expand = FALSE, clip = "off") +
    mytheme

Fig_S1

Fig_S1 %>%
  ggsave(filename = "Fig_S1.pdf", path = "Figures",
         device = cairo_pdf, height = 28.5, width = 21, units = "cm")

# 2.2 Figure 1 ####
Fig_1 <- sed %>%
  filter(Depth < 10) %>%
  ggplot() +
    geom_point(aes(Day, Proportion * 100, colour = Species), 
               shape = 16, size = 2.5, alpha = 0.8) +
    geom_hline(yintercept = 0, lineend = "square") +
    scale_colour_manual(values = c("#c3b300", "#627d0e", "#f1c700"),
                        guide = "none") +
    facet_nested(
      Depth ~ Species + Sediment + Load, 
      nest_line = TRUE, solo_line = TRUE,
      # axes = "x", remove_labels = "all", switch = "y", 
      scales = "free", space = "free_x",
      strip = strip_nested(
        clip = "off", by_layer_x = TRUE,
        text_x = list(element_text(face = "italic"), NULL, NULL),
        text_y = element_text(angle = 270, hjust = 0, vjust = 1)
      ),
      labeller = labeller(
        Depth = c(
          "0.5" = "0–1 cm",
          "1.5" = "1–2 cm",
          "2.5" = "2–3 cm",
          "3.5" = "3–4 cm",
          "4.5" = "4–5 cm",
          "5.5" = "5–6 cm",
          "6.5" = "6–7 cm",
          "7.5" = "7–8 cm",
          "8.5" = "8–9 cm",
          "9.5" = "9–10 cm"
        ),
        Load = c(
          "1" = "1 g",
          "7.5" = "7.5 g",
          "10" = "10 g",
          "15" = "15 g"
        )
      )
    ) +
    facetted_pos_scales(
      x = list(
        Species == "Ecklonia radiata" ~
          scale_x_continuous(limits = c(0, 120),
                             breaks = seq(0, 120, 30)),
        Species %>% str_detect("Laminaria") ~
          scale_x_continuous(limits = c(0, 30),
                             breaks = c(0, 30))
      ),
      y = list(
        Depth > 4 ~
          scale_y_continuous(limits = c(0, 1.2),
                             breaks = seq(0, 1.2, 0.6),
                             labels = scales::label_number(accuracy = c(1, 0.1, 0.1))),
        Depth > 2 & Depth < 4 ~
          scale_y_continuous(limits = c(0, 3),
                             breaks = seq(0, 3, 1.5),
                             labels = scales::label_number(accuracy = c(1, 0.1, 1))),
        Depth == 1.5 ~
          scale_y_continuous(limits = c(0, 5),
                             breaks = seq(0, 5, 2.5),
                             labels = scales::label_number(accuracy = c(1, 0.1, 1))),
        Depth == 0.5 ~
          scale_y_continuous(limits = c(0, 100),
                             breaks = seq(0, 100, 50))
      )
    ) +
    labs(x = "Time since kelp addition (days)",
         y = "Remaining kelp (%)") +
    coord_cartesian(expand = FALSE, clip = "off") +
    mytheme

Fig_1

Fig_1 %>%
  ggsave(filename = "Fig_1.pdf", path = "Figures",
         device = cairo_pdf, height = 28.5, width = 21, units = "cm")

# 2.3 Figure 2 ####
# Proportion over time
Fig_2a <- time_prediction %>%
  filter(Species != "Prior") %>%
  ggplot() +
    geom_point(data = sed_sum %>% filter(Day != 0),
               aes(Day, Proportion * 100, colour = Species), 
               shape = 16, size = 2.5, alpha = 0.8) +
    geom_line(aes(Day, Proportion * 100, colour = Species)) +
    geom_ribbon(aes(Day, ymin = Proportion.lower * 100, 
                    ymax = Proportion.upper * 100,
                    alpha = factor(.width),
                    fill = Species)) +
    scale_colour_manual(values = c("#c3b300", "#627d0e", "#f1c700"),
                        guide = "none") +
    scale_fill_manual(values = c("#c3b300", "#627d0e", "#f1c700"),
                      guide = "none") +
    scale_alpha_manual(values = c(0.5, 0.4, 0.3), guide = "none") +
    scale_y_continuous(limits = c(0, 100)) +
    facet_nested(
      ~ Species + Sediment + Load, 
      nest_line = TRUE, solo_line = TRUE,
      scales = "free", space = "free_x",
      strip = strip_nested(
        clip = "off", by_layer_x = TRUE,
        text_x = list(element_text(face = "italic"), NULL, NULL)
      ),
      labeller = labeller(
        Load = c(
          "1" = "1 g",
          "7.5" = "7.5 g",
          "10" = "10 g",
          "15" = "15 g"
        )
      )
    ) +
    facetted_pos_scales(
      x = list(
        Species == "Ecklonia radiata" ~
          scale_x_continuous(limits = c(0, 120),
                             breaks = seq(0, 120, 30)),
        Species %>% str_detect("Laminaria") ~
          scale_x_continuous(limits = c(0, 30),
                             breaks = c(0, 30))
      )
    ) +
    labs(x = "Time since kelp addition (days)",
         y = "Remaining kelp (%)") +
    coord_cartesian(expand = FALSE, clip = "off") +
    mytheme +
    theme(
      plot.margin = margin(0, 0.5, 0.5, 0.2, unit = "cm")
    )

Fig_2a

# Half-life
Fig_2b <- time_prediction %>%
  filter(Species != "Prior") %>%
  ggplot() +
    geom_line(aes(Day, t0.5, colour = Species)) +
    geom_ribbon(aes(Day, ymin = t0.5.lower, 
                    ymax = t0.5.upper,
                    alpha = factor(.width),
                    fill = Species)) +
    scale_colour_manual(values = c("#c3b300", "#627d0e", "#f1c700"),
                        guide = "none") +
    scale_fill_manual(values = c("#c3b300", "#627d0e", "#f1c700"),
                      guide = "none") +
    scale_alpha_manual(values = c(0.5, 0.4, 0.3), guide = "none") +
    facet_grid(
      ~ Species + Sediment + Load,
      scales = "free", space = "free_x",
      labeller = labeller(
        Load = c(
          "1" = "1 g",
          "7.5" = "7.5 g",
          "10" = "10 g",
          "15" = "15 g"
        )
      )
    ) +
    facetted_pos_scales(
      x = list(
        Species == "Ecklonia radiata" ~
          scale_x_continuous(limits = c(0, 120),
                             breaks = seq(0, 120, 30)),
        Species %>% str_detect("Laminaria") ~
          scale_x_continuous(limits = c(0, 30),
                             breaks = c(0, 30))
      )
    ) +
    labs(x = "Time since kelp addition (days)",
         y = "Half-life (days)") +
    coord_cartesian(ylim = c(0, 300), expand = FALSE, clip = "off") +
    mytheme +
    theme(
      plot.margin = margin(0.2, 0.5, 0, 0.2, unit = "cm"),
      strip.text.x = element_blank(), # already clear from Fig_2a
      strip.text.y = element_blank()
    )

Fig_2b

# Decay rate
Fig_2b_alt <- time_prediction %>%
  filter(Species != "Prior") %>%
  ggplot() +
    geom_line(aes(Day, k, colour = Species)) +
    geom_ribbon(aes(Day, ymin = k.lower, 
                    ymax = k.upper,
                    alpha = factor(.width),
                    fill = Species)) +
    scale_colour_manual(values = c("#c3b300", "#627d0e", "#f1c700"),
                        guide = "none") +
    scale_fill_manual(values = c("#c3b300", "#627d0e", "#f1c700"),
                      guide = "none") +
    scale_alpha_manual(values = c(0.5, 0.4, 0.3), guide = "none") +
    scale_y_continuous(labels = scales::label_number(accuracy = c(1, .1, 1, .1, 1))) +
    facet_grid(
      ~ Species + Sediment + Load, 
      scales = "free", space = "free_x",
      labeller = labeller(
        Load = c(
          "1" = "1 g",
          "7.5" = "7.5 g",
          "10" = "10 g",
          "15" = "15 g"
        )
      )
    ) +
    facetted_pos_scales(
      x = list(
        Species == "Ecklonia radiata" ~
          scale_x_continuous(limits = c(0, 120),
                             breaks = seq(0, 120, 30)),
        Species %>% str_detect("Laminaria") ~
          scale_x_continuous(limits = c(0, 30),
                             breaks = c(0, 30))
      )
    ) +
    labs(x = "Time since kelp addition (days)",
         y = expression("Decay rate ("*italic("k")*", day"^-1*")")) +
    coord_cartesian(ylim = c(0, 2), expand = FALSE, clip = "off") +
    mytheme +
    theme(
      plot.margin = margin(0.2, 0.5, 0, 0.2, unit = "cm"),
      strip.text.x = element_blank(),
      strip.text.y = element_blank()
    )

Fig_2b_alt

# Initial and final half-lives
Fig_2c <- time_prior_posterior %>%
  filter(Species != "Prior") %>%
  pivot_longer(
    cols = starts_with("t0.5"),
    values_to = "t0.5",
    names_to = "Stage",
    names_prefix = "t0.5_"
  ) %>%
  ggplot() +
    geom_density(aes(t0.5, fill = Species, alpha = Stage %>% fct_relevel("initial")),
                 n = 2^10, bw = 6 * 0.02, colour = NA) +
    scale_fill_manual(
      values = c("#c3b300", "#627d0e", "#f1c700"),
      guide = "none"
    ) +
    scale_alpha_manual(
      values = c(1, .5),
      labels = c(initial = "Initial", final = "Final"),
      guide = guide_legend(
        override.aes = list(fill = "#5b5b5e")
      )
    ) +
    scale_x_log10(
      limits = 10^c(-2, 4),
      breaks = 10^seq(-1, 3, 2),
      labels = scales::label_log(),
      oob = scales::oob_keep
    ) +
    facet_grid(
      ~ Species + Sediment + Load,
      labeller = labeller(
        Load = c(
          "1" = "1 g",
          "7.5" = "7.5 g",
          "10" = "10 g",
          "15" = "15 g"
        ),
        Sediment = c( # Abbreviate sand
          "Coarse sand" = "Coarse",
          "Fine sand" = "Fine"
        )
      )
    ) +
    labs(x = "Half-life (days)") +
    coord_cartesian(
      xlim = 10^c(-1, 3), ylim = c(0, 1.6),
      expand = FALSE, clip = "off"
    ) +
    mytheme +
    theme(
      plot.margin = margin(0, 0.5, 0, 0.2, unit = "cm"),
      axis.title.y = element_blank(),
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.y = element_blank(),
      legend.justification = "right",
      strip.text.x = element_blank(),
      strip.text.y = element_blank()
    )

Fig_2c

require(patchwork)
Fig_2 <- (
  ( Fig_2a + 
      theme( # x axis is already contained in Fig_2b
        axis.text.x = element_blank(), 
        axis.title.x = element_blank()
      ) ) / 
    Fig_2b / Fig_2c
) +
  plot_layout(heights = c(1, 1, 0.3))

Fig_2

Fig_2 %>%
  ggsave(filename = "Fig_2.pdf", path = "Figures",
         device = cairo_pdf, height = 16, width = 21, units = "cm")

# 2.4 Figure 3 ####
Fig_3 <- sed %>%
  mutate(
    Proportion = if_else(
      Proportion == 0, 
      min(Proportion[Proportion > 0]), 
      Proportion
    )
  ) %>%
  filter(Depth < 10 & Day == max(Day), .by = Species) %>%
  ggplot() +
    geom_col(aes(Depth, Proportion * 100, fill = Species)) +
    scale_fill_manual(values = c("#c3b300", "#627d0e", "#f1c700"),
                        guide = "none") +
    scale_x_reverse(limits = c(0, 10), breaks = 0:10) +
    facet_nested(
      ~ Species + Sediment + Load,
      nest_line = TRUE, solo_line = TRUE,
      scales = "free", space = "free",
      strip = strip_nested(
        clip = "off", by_layer_x = TRUE,
        text_x = list(element_text(face = "italic"), NULL, NULL)
      ),
      labeller = labeller(
        Load = c(
          "1" = "1 g",
          "7.5" = "7.5 g",
          "10" = "10 g",
          "15" = "15 g"
        ),
        Sediment = c( # Abbreviate sand
          "Coarse sand" = "Coarse",
          "Fine sand" = "Fine"
        )
      )
    ) +
    facetted_pos_scales(
      y = list(
        Load %in% c(1, 7.5, 10) ~ 
          scale_y_continuous(limits = c(0, 6), breaks = seq(0, 6, 3)),
        Load == 15 ~
          scale_y_continuous(limits = c(0, 12), breaks = seq(0, 12, 3))
      )
    ) +
    labs(y = "Remaining kelp (%)",
         x = "Depth (cm)") +
    coord_flip(expand = FALSE, clip = "off") +
    mytheme +
    theme(plot.margin = margin(0.2, 0.5, 0.2, 0.2, unit = "cm"))

Fig_3

Fig_3 %>%
  ggsave(filename = "Fig_3.pdf", path = "Figures",
         device = cairo_pdf, height = 12, width = 21, units = "cm")

# 2.5 Figure S2 ####
Fig_S2 <- sed %>%
  filter(Depth < 10 & Day == max(Day), .by = Species) %>%
  ggplot() +
    geom_col(aes(Depth, C_kelp_m2, fill = Species)) +
    # geom_point(aes(Depth, C_kelp_m2), colour = "black",
    #            shape = 16, size = 2.5) +
    scale_fill_manual(values = c("#c3b300", "#627d0e", "#f1c700"),
                        guide = "none") +
    scale_x_reverse(limits = c(0, 10), breaks = 0:10) +
    facet_nested(
      ~ Species + Sediment + Load,
      nest_line = TRUE, solo_line = TRUE,
      scales = "free",
      strip = strip_nested(
        clip = "off", by_layer_x = TRUE,
        text_x = list(element_text(face = "italic"), NULL, NULL)
      ),
      labeller = labeller(
        Load = c(
          "1" = "1 g",
          "7.5" = "7.5 g",
          "10" = "10 g",
          "15" = "15 g"
        ),
        Sediment = c( # Abbreviate sand
          "Coarse sand" = "Coarse",
          "Fine sand" = "Fine"
        )
      )
    ) +
    facetted_pos_scales(
      y = list(
        Load == 1 ~
          scale_y_continuous(limits = c(0, 3),
                             breaks = seq(0, 3, 1)),
        Load == 7.5 ~ 
          scale_y_continuous(limits = c(0, 20),
                             breaks = seq(0, 20, 10)),
        Load == 10 ~
          scale_y_continuous(limits = c(0, 20),
                             breaks = seq(0, 20, 10)),
        Load == 15 ~
          scale_y_continuous(limits = c(0, 90),
                             breaks = seq(0, 90, 45))
      )
    ) +
    labs(y = expression("Final kelp carbon stock (g C m"^-2*")"),
         x = "Depth (cm)") +
    coord_flip(expand = FALSE, clip = "off") +
    mytheme +
    theme(plot.margin = margin(0.2, 0.5, 0.2, 0.2, unit = "cm"))

Fig_S2

Fig_S2 %>%
  ggsave(filename = "Fig_S2.pdf", path = "Figures",
         device = cairo_pdf, height = 12, width = 21, units = "cm")

# Alternative using proportion (on log scale)
Fig_S2_alt <- sed %>%
  mutate(
    Proportion = if_else(
      Proportion == 0, 
      min(Proportion[Proportion > 0]), 
      Proportion
    )
  ) %>%
  filter(Depth < 10 & Day == max(Day), .by = Species) %>%
  ggplot() +
    geom_rect(
      aes(xmin = Depth - 0.45, xmax = Depth + 0.45,
          ymin = 1e-6, ymax = Proportion, fill = Species)
    ) +
    # geom_col(aes(Depth, Proportion, fill = Species)) +
    scale_fill_manual(values = c("#c3b300", "#627d0e", "#f1c700"),
                        guide = "none") +
    scale_x_reverse(limits = c(0, 10), breaks = 0:10) +
    # scale_y_continuous(
    #   limits = c(0, 1),
    #   breaks = seq(0, 1, .5),
    #   labels = scales::label_number(accuracy = c(1, .1, 1))
    # ) +
    scale_y_log10(
      limits = 10^c(-6, 0),
      breaks = 10^seq(-6, 0, 3),
      labels = scales::label_log()
    ) +
    facet_nested(
      ~ Species + Sediment + Load,
      nest_line = TRUE, solo_line = TRUE,
      scales = "free",
      strip = strip_nested(
        clip = "off", by_layer_x = TRUE,
        text_x = list(element_text(face = "italic"), NULL, NULL)
      ),
      labeller = labeller(
        Load = c(
          "1" = "1 g",
          "7.5" = "7.5 g",
          "10" = "10 g",
          "15" = "15 g"
        ),
        Sediment = c( # Abbreviate sand
          "Coarse sand" = "Coarse",
          "Fine sand" = "Fine"
        )
      )
    ) +
    labs(y = "Remaining proportion of kelp",
         x = "Depth (cm)") +
    coord_flip(expand = FALSE, clip = "off") +
    mytheme +
    theme(plot.margin = margin(0.2, 0.5, 0.2, 0.2, unit = "cm"))

Fig_S2_alt

# 4. Tables ####
# Calculate corresponding carbon influx loads
loads <- cores %>% 
  filter(Kelp > 0) %>%
  select(Species, Kelp) %>%
  mutate(
    Load = case_when(
      Kelp == 0 ~ 0,
      Kelp < 2 ~ 1,
      Kelp < 8 ~ 7.5,
      Kelp < 11 ~ 10,
      Kelp > 11 ~ 15
    )
  ) %>%
  add_count(Species, Load) %>%
  left_join(
    kelp_carb %>% 
      filter(Date == "26.09.25") %>%
      add_count(Species),
    by = "Species",
    relationship = "many-to-many"
  ) %>%
  mutate(
    g_C = Kelp * C / 100,
    g_m2 = Kelp / ( pi * 0.052^2 ),
    g_C_m2 = g_C / ( pi * 0.052^2 )
  ) %>%
  summarise(
    across(
      c(Kelp, g_C, g_m2, g_C_m2),
      list(
        mean = mean,
        sd = sd
      )
    ),
    n_g = unique(n.x),
    n_C = unique(n.y),
    n = n(),
    .by = c(Species, Load)
  ) %>%
  mutate(
    across( 
      where(is.numeric), 
      ~ case_when(
        .x > 1e3 ~ signif(.x, 4), 
        .x > 100 ~ signif(.x, 3),
        TRUE ~ signif(.x, 2)
      )
    ),
    g = glue("{Kelp_mean} ± {Kelp_sd}"),
    g_C = glue("{g_C_mean} ± {g_C_sd}"),
    g_m2 = glue("{g_m2_mean} ± {g_m2_sd}"),
    g_C_m2 = glue("{g_C_m2_mean} ± {g_C_m2_sd}")
  ) %>%
  select(!c(ends_with("mean"), ends_with("sd"), ends_with("median"))) %T>%
  print()

# Calculate baseline carbon stocks
sed %>%
  filter(Day == 0) %>%
  mutate(g_C_m2 = Mass_c * Corg / ( pi * 0.052^2 )) %>%
  summarise(g_C_m2_mean = mean(g_C_m2),
            g_C_m2_sd = sd(g_C_m2),
            n = n(),
            .by = Sediment) %>%
  mutate(
    across(c(ends_with("mean"), ends_with("sd")),
           ~ if_else(.x < 100, signif(.x, 2), signif(.x, 3))),
    g_C_m2 = glue("{g_C_m2_mean} ± {g_C_m2_sd} (n = {n})")
  )

# Summarise global parameters
time_prior_posterior_global %>%
  pivot_longer(
    cols = !c(starts_with("."), distribution),
    names_to = "parameter"
  ) %>%
  summarise(
    across(
      value,
      list(
        mean = mean,
        median = median,
        sd = sd
      )
    ),
    n = n(),
    P_below_0 = mean( value < 0 ), # Probabilities that values are smaller than zero
    .by = c(distribution, parameter)
  ) %>%
  mutate(
    across( where(is.numeric) , ~ signif(.x, 2) ),
    value = glue("{value_mean} ± {value_sd} ({value_median})")
  ) %>%
  select(!c(ends_with("mean"), ends_with("sd"), ends_with("median"))) %>%
  filter(
    parameter %in% 
      c("alpha", "tau", "lambda", "t0.5_initial", "t0.5_final",
        "beta", "gamma", "delta", "mu_365", "Proportion_365")
  )

# Summarise parameters for treatment combinations
time_summary <- time_prior_posterior %>%
  summarise(
    across(
      c(alpha, tau, lambda,
        t0.5_initial, t0.5_final,
        Proportion_365),
      list(
        mean = mean,
        median = median,
        sd = sd
      )
    ),
    n = n(),
    .by = c(Species, Sediment, Load)
  ) %>%
  mutate(
    across( where(is.numeric) , ~ if_else(.x < 100, signif(.x, 2), signif(.x, 3)) ),
    alpha = glue("{alpha_mean} ± {alpha_sd} ({alpha_median})"),
    tau_percent = glue("{tau_mean * 100} ± {tau_sd * 100} ({tau_median * 100})"),
    lambda = glue("{lambda_mean} ± {lambda_sd} ({lambda_median})"),
    t0.5_initial = glue("{t0.5_initial_mean} ± {t0.5_initial_sd} ({t0.5_initial_median})"),
    t0.5_final = glue("{t0.5_final_mean} ± {t0.5_final_sd} ({t0.5_final_median})"),
    Percentage_365 = glue("{Proportion_365_mean * 100} ± {Proportion_365_sd * 100} ({Proportion_365_median * 100})")
  ) %>%
  select(!c(ends_with("mean"), ends_with("sd"), ends_with("median"))) %T>%
  print()

Table_4 <- time_summary %>%
  select(Species, Load, Sediment, tau_percent, t0.5_final, Percentage_365) %>%
  filter(Species != "Prior") %>%
  full_join(loads %>% select(Species, Load, g_m2, g_C_m2)) %>%
  arrange(Species) %T>%
  print()

Table_4 %>%
  write_csv(here("Tables", "Table_4.csv"))

read_docx() %>%
  body_add_table(value = Table_4) %>%
  print(target = here("Tables", "Table_4.docx"))