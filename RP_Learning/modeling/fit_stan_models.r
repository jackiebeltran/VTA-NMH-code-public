# Clear workspace
rm(list=ls())

# Import libraries
library(rstan)
library(shinystan)
library(here)
library(tictoc)
library(loo)
library(gridExtra)
library(bayesplot)
library(ggplot2)

tic()

# Specify number of samples to take, length of warm-up period, and number of chains

# model 2 pop settings:
n_samples <- 7000
n_warmup <- 3500
n_chains <- 4

# Specify model to sample
model_to_sample = 'model2_pop'

# Specify paths
model_dir = '/Users/jackiebeltran/Documents/stan/model_fitting_stan/updated_models/'
model_file = paste(model_to_sample, '.stan', sep="")
model_path = paste(model_dir, model_file, sep="")
samples_path = paste(model_dir, 'samples/', model_to_sample, '.Rdata', sep="")

##### Format data for Stan #####

# Load data
data_file = '/Users/jackiebeltran/Documents/stan/model_fitting_stan/data_N75.csv'
data = read.csv(data_file, header = TRUE) 

# Initialize variables
sub = data$sub_ID; 
Nsubs_HC = length(unique(as.character(sub[startsWith(as.character(sub), "5")])))
Nsubs_MDD = length(unique(as.character(sub[startsWith(as.character(sub), "4")])))
Ntrials = length(data$actions);
choices = data$actions;
outcomes = data$rewards;
condition = data$condition;
group = data$group;
newSub <- c(1,diff(data$sub_ID)); newSub[newSub!=0] = 1;

# Put into a list
stan_data = list(
  Ntrials = Ntrials,
  Nsubs_HC = Nsubs_HC,
  Nsubs_MDD = Nsubs_MDD,
  newSub = newSub,
  sub = sub,
  choices = choices,
  outcomes = outcomes,
  conditions = condition,
  group = as.integer(factor(group, levels = c("MDD", "HC")))
)

##### Sample with Stan #####

# Set parallel options
rstan_options(auto_write = TRUE)
options(mc.cores=min(n_chains, parallel::detectCores()), buildtools.check = function(action) TRUE )

# Draw samples and save them to disk
samples <- stan(file = model_path,
            data = stan_data,
            save_warmup=F,
            iter=n_samples,
            chains=n_chains,
            thin=1,
            warmup = n_warmup  
)

model_samples <- extract(samples) # this gets a matrix of samples by datapoints

output_file = ('/Users/jackiebeltran/Documents/stan/model_fitting_stan/updated_models/samples/')
save.image(file = paste0(output_file, "model2_pop_jmb.RData"))
