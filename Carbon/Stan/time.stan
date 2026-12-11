data{
  int n;
  vector[n] Day;
  vector[n] Proportion;
  array[n] int Species;
  int n_Species;
  array[n] int Sediment;
  int n_Sediment;
  vector[n] Load;
}

parameters{
  // Initial decay rate
  real log_alpha_mu; // Global intercept
  real<lower=0> log_alpha_sigma_sp; // Interspecific variation
  real<lower=0> log_alpha_sigma_sed; // Sediment variation
  vector[n_Species] log_alpha_z_sp; // z-scores
  vector[n_Sediment] log_alpha_z_sed;
  real beta; // Slope over carbon load
  
  // Final decay rate
  real log_tau_mu;
  real<lower=0> log_tau_sigma_sp;
  real<lower=0> log_tau_sigma_sed;
  vector[n_Species] log_tau_z_sp;
  vector[n_Sediment] log_tau_z_sed;
  real gamma;
  
  // Decay constant of decay rate
  real log_lambda_mu;
  real<lower=0> log_lambda_sigma_sp;
  real<lower=0> log_lambda_sigma_sed;
  vector[n_Species] log_lambda_z_sp;
  vector[n_Sediment] log_lambda_z_sed;
  real delta;
  
  // Likelihood precision
  real<lower=0> nu;
}

transformed parameters{
  // Convert z-scores
  vector[n_Species] log_alpha_sp = log_alpha_z_sp * log_alpha_sigma_sp + log_alpha_mu;
  vector[n_Sediment] log_alpha_sed = log_alpha_z_sed * log_alpha_sigma_sed + 0;
  vector[n_Species] log_tau_sp = log_tau_z_sp * log_tau_sigma_sp + log_tau_mu;
  vector[n_Sediment] log_tau_sed = log_tau_z_sed * log_tau_sigma_sed + 0;
  vector[n_Species] log_lambda_sp = log_lambda_z_sp * log_lambda_sigma_sp + log_lambda_mu;
  vector[n_Sediment] log_lambda_sed = log_lambda_z_sed * log_lambda_sigma_sed + 0;
}

model{
  // Priors
  // Initial decay rate
  log_alpha_mu ~ normal( log(0.1) , 1 );
  log_alpha_sigma_sp ~ normal( 0 , 0.5 )T[0,];
  log_alpha_sigma_sed ~ normal( 0 , 0.5 )T[0,];
  log_alpha_z_sp ~ std_normal(); // standard normal for z-scores
  log_alpha_z_sed ~ std_normal();
  beta ~ normal( 0 , 0.1 );
  
  // Final decay rate
  log_tau_mu ~ normal( log(0.1) , 1 );
  log_tau_sigma_sp ~ normal( 0 , 0.5 )T[0,];
  log_tau_sigma_sed ~ normal( 0 , 0.5 )T[0,];
  log_tau_z_sp ~ std_normal(); // standard normal for z-scores
  log_tau_z_sed ~ std_normal();
  gamma ~ normal( 0 , 0.1 );
  
  // Decay constant of decay rate
  log_lambda_mu ~ normal( log(0.1) , 1 );
  log_lambda_sigma_sp ~ normal( 0 , 0.5 )T[0,];
  log_lambda_sigma_sed ~ normal( 0 , 0.5 )T[0,];
  log_lambda_z_sp ~ std_normal(); // standard normal for z-scores
  log_lambda_z_sed ~ std_normal();
  delta ~ normal( 0 , 0.1 );
  
  // Likelihood precision
  nu ~ gamma( square(30) / square(20) , 30 / square(20) );
  
  // Model
  vector[n] alpha = exp(
    log_alpha_sp[Species] + log_alpha_sed[Sediment] + beta * Load
  );
  
  vector[n] tau = exp(
    log_tau_sp[Species] + log_tau_sed[Sediment] + gamma * Load
  );
  
  vector[n] lambda = exp(
    log_lambda_sp[Species] + log_lambda_sed[Sediment] + delta * Load
  );
  
  // The function describing the exponential decay rate k is
  // ( alpha - tau ) * exp( -lambda * Day ) + tau
  vector[n] mu = exp(
    -tau .* Day + ( alpha - tau ) ./ lambda .* ( exp( -lambda .* Day ) - 1 )
  );

  // Beta likelihood
  Proportion ~ beta( mu * nu , (1 - mu) * nu );
}