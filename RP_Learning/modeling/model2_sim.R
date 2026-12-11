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
library(ggpubr)

# define the model
modelName = 'model_2'

# set sampler settings
n_samples <- 5000
n_warmup <- 2500
n_chains <- 4

# Specify paths
model_dir = '../../../../../../parameter_recovery/'
model_file = paste(modelName, '.stan', sep="")
model_path = paste(model_dir, model_file, sep="")
samples_path = paste(model_dir, 'samples/', modelName, '.Rdata', sep="")

##### Simulation #####

r_p <- c(rep(1, 24), rep(0,6)) # 80% reward prob
r_p <- sample(r_p) 

p_p <- c(rep(0, 24), rep(-1, 6))
p_p <- sample(p_p)

inv_rp <- c(rep(0, 24), rep(1, 6)) # 20% reward prob
inv_rp <- sample(inv_rp)

inv_pp <- c(rep(-1, 24), rep(0, 6))
inv_pp <- sample(inv_pp)

RewardProb = c(0.8, 0.2) 
Nsubs <- 100 
Ntrials <- 90
Nactions <- length(RewardProb) 
best_action <- sample(1:2, 1) 
Ndata <- Nsubs*Ntrials 

# simulate parameters & save these as true parameters
# define group-level hyperparameters based on the median of the real data
eta_p_m_pos <- 0.59 
eta_p_s_pos <- 0.91
eta_p_m_neg <- 0.33 
eta_p_s_neg <- 0.90

beta_p_m <- 4.26 
beta_p_s <- 2.08 

# subject-level parameters  
eta_s_pos <- rbeta(Nsubs, eta_p_m_pos, eta_p_s_pos) 
eta_s_neg <- rbeta(Nsubs, eta_p_m_neg, eta_p_s_neg)
beta_s <- rnorm(Nsubs, beta_p_m, beta_p_s) 

true_params <- cbind(subject = seq(1,Nsubs),
                     eta_p_m_pos = eta_p_m_pos,
                     eta_p_s_pos = eta_p_s_pos,
                     eta_p_m_neg = eta_p_m_neg,
                     eta_p_s_neg = eta_p_s_neg,
                     beta_p_m = beta_p_m,
                     beta_p_s = beta_p_s,
                     eta_s_pos = eta_s_pos,
                     eta_s_neg = eta_s_neg,
                     beta_s = beta_s)

# initialize q values
Q0_pos <- rep(0, Nactions)
Q0_neg <- rep(0, Nactions)

# Simulate data

# Initialize output containers
rm(data)

Subject = rep(0, Nsubs * Ntrials)
Actions = rep(0, Nsubs * Ntrials)
Rewards = rep(0, Nsubs * Ntrials)
Conditions = rep(0, Nsubs * Ntrials)
Optimal_action = rep(0, Nsubs * Ntrials)

n <- 0

for (s in 1:Nsubs) {
  
  reward_count <- 0
  punish_count <- 0
  
  cat("This is subject number: ", s, "\n")
  cat("reward eta for this subject is: ", eta_s_pos[s], "\n")
  cat("punishment eta for this subject is: ", eta_s_neg[s], "\n")
  cat("beta for this subject is ", beta_s[s], "\n")
  cat("best action for this simulation is ", best_action, "\n")
  
  # define conditions to index through
  r_t <- rep(1, 30)  # reward
  p_t <- rep(2, 30)  # punishment
  n_t <- rep(3, 30)  # neutral
  
  conds <- c(r_t, p_t, n_t)
  conds_order <- sample(conds)
  
  for (t in 1:Ntrials){ 
    
    if (t == 1) {
      qvals_pos = Q0_pos 
      qvals_neg = Q0_neg
    } else {
      qvals_pos = qvals_pos 
      qvals_neg = qvals_neg
    }  
    condition = conds_order[t] 
    cat("Trial", t, "Condition:", condition, "\n")
    
    # reward condition
    if (condition == 1) {
      
      choice_prob <- exp(beta_s[s] * qvals_pos) / sum(exp(beta_s[s] * qvals_pos)) 
      cat("Choice prob was: ", choice_prob, "\n")
      
      choices <- sample(1:Nactions, 1, prob = choice_prob)
      cat("Choice was: ", choices, "\n")
      
      if (choices == best_action) {
        
        reward_count <- reward_count + 1 
        cat("Reward trial number: ", reward_count, "\n")
        
        outcomes = r_p[reward_count]
        took_best_action <- 1 
        cat("Reward was: ", outcomes, "\n")
        
        qvals_pos[choices] <- qvals_pos[choices] + eta_s_pos[s]*(outcomes - qvals_pos[choices]);
        cat("q_vals_pos are: ", qvals_pos, "\n")
      }
      
      else {
        reward_count <- reward_count + 1 
        cat("Reward trial number: ", reward_count, "\n")
        
        outcomes = inv_rp[reward_count]
        took_best_action <- 0 
        cat("Reward was: ", outcomes, "\n")
        
        qvals_pos[choices] <- qvals_pos[choices] + eta_s_pos[s]*(outcomes - qvals_pos[choices]);
        cat("q_vals_pos are: ", qvals_pos, "\n")
        
        
      }
      
    # punishment condition  
    } else if (condition == 2) {
      
      choice_prob <- exp(beta_s[s] * qvals_neg) / sum(exp(beta_s[s] * qvals_neg))
      choices <- sample(1:Nactions, 1, prob = choice_prob)
      
      if (choices == best_action) {
        
        punish_count <- punish_count + 1 
        cat("Punishment trial number: ", punish_count, "\n")
        
        outcomes = p_p[punish_count]
        took_best_action <- 1 # true, best action was taken
        cat("Reward was: ", outcomes, "\n")
        # update learning
        qvals_neg[choices] <- qvals_neg[choices] + eta_s_neg[s]*(outcomes - qvals_neg[choices]);
        cat("q_vals_neg are: ", qvals_neg, "\n")
      }
      
      else {
        
        punish_count <- punish_count + 1 
        cat("Punishment trial number: ", punish_count, "\n")
        
        outcomes = inv_pp[punish_count]
        took_best_action <- 0 # false
        cat("Reward was: ", outcomes, "\n")
        # update learning
        qvals_neg[choices] <- qvals_neg[choices] + eta_s_neg[s]*(outcomes - qvals_neg[choices]);
        cat("q_vals_neg are: ", qvals_neg, "\n")
        
      }
    }
    
    else {
      outcomes = 0
      took_best_action <- 3
    }
    
    n <- n + 1;
    Subject[n] <- s
    Actions[n] = choices
    Rewards[n] = outcomes
    Conditions[n] = condition
    Optimal_action[n] = took_best_action
    
  }}

data = data.frame(Subject, Actions, Rewards, Conditions, Optimal_action)

write.csv(data, file = ("./sim_data_m2.csv"))

##### Stan #####

# Initialize variables
sub = data$Subject; 
Nsubs = length(unique(sub));
Ntrials = length(data$Actions);
choices = data$Actions;
outcomes = data$Rewards;
condition = data$Conditions;
newSub <- c(1,diff(data$Subject)); newSub[newSub!=0] = 1;

sim_data = list(
  Ntrials = Ntrials,
  Nsubs = Nsubs,
  newSub = newSub,
  sub = sub,
  choices = choices,
  outcomes = outcomes,
  conditions = condition
)

##### Fit the data to model #####

rstan_options(auto_write = TRUE)
options(mc.cores=min(n_chains, parallel::detectCores()), buildtools.check = function(action) TRUE )

fit <- stan(file = model_path,
            data = sim_data,
            save_warmup=F,
            iter = n_samples,
            chains = n_chains,
            thin = 1,
            warmup = n_warmup)

print(fit)

# save fitted data
model_samples <- extract(fit) 
save("model_samples", file=samples_path)

output_file = ('/../../../../../../../samples/')
save.image(file = paste0(output_file, "model2_sim.RData"))

##### Obtain median point estimates #####

eta_s_pos <- model_samples$eta_s_pos 
eta_s_neg <- model_samples$eta_s_neg 
beta <- model_samples$beta_s 

# credible intervals
cred_int_eta_pos <- as.data.frame(posterior_interval(eta_s_pos, prob = 0.95))
colnames(cred_int_eta_pos) <- c("ci_lower", "ci_upper")

cred_int_eta_neg <- as.data.frame(posterior_interval(eta_s_neg, prob = 0.95))
colnames(cred_int_eta_neg) <- c("ci_lower", "ci_upper")

cred_int_beta <- as.data.frame(posterior_interval(beta, prob = 0.95))
colnames(cred_int_beta) <- c("ci_lower", "ci_upper")

sub_ids <- as.data.frame(unique(sub))
colnames(sub_ids) <- "subject"

median_pos_lr <- as.data.frame(apply(eta_s_pos, MARGIN = 2, median))
median_neg_lr <- as.data.frame(apply(eta_s_neg, MARGIN = 2, median))
colnames(median_pos_lr) <- "fitted_pos_eta"
colnames(median_neg_lr) <- "fitted_neg_eta"

median_pos_lr <- cbind(median_pos_lr, sub_ids)
median_neg_lr <- cbind(median_neg_lr, sub_ids)

true_params <- as.data.frame(true_params)
sim_pos_eta <- true_params %>% dplyr::select('subject', 'eta_s_pos')
sim_neg_eta <- true_params %>% dplyr::select('subject', 'eta_s_neg')

# positive
pos_lr_recovery <- merge(median_pos_lr, sim_pos_eta)
neg_lr_recovery <- merge(median_neg_lr, sim_neg_eta)

pos_lr_recovery_ci <- cbind(pos_lr_recovery, cred_int_eta_pos)
pos_lr_recovery_ci$subject <- as.factor(pos_lr_recovery_ci$subject)

pos_lr_ci <- pos_lr_recovery_ci %>%
  mutate(within_interval = (eta_s_pos >= ci_lower & eta_s_pos <= ci_upper))

# negative
neg_lr_recovery_ci <- cbind(neg_lr_recovery, cred_int_eta_neg)

neg_lr_recovery_ci$subject <- as.factor(neg_lr_recovery_ci$subject)

neg_lr_ci <- neg_lr_recovery_ci %>%
  mutate(within_interval = (eta_s_neg >= ci_lower & eta_s_neg <= ci_upper))

# plot pos lr
shapiro.test(pos_lr_recovery$eta_s_pos) 
shapiro.test(pos_lr_recovery$fitted_pos_eta) 

ggqqplot(pos_lr_recovery$eta_s_pos) 
ggqqplot(pos_lr_recovery$fitted_pos_eta)

cor.test(pos_lr_recovery$eta_s_pos, pos_lr_recovery$fitted_pos_eta, method = "spearman")

model2_eta_pos <- ggplot(pos_lr_ci, aes(x = eta_s_pos, y = fitted_pos_eta, color = within_interval)) +
  geom_point(size = 3) +
  stat_smooth(method = "lm", linewidth = 0.5,
              formula = y ~ x,
              geom = "smooth", colour = "grey26", se = F) +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), width = 0, color = "lightsteelblue1") +
  labs(title = "Model 2",
       x = "Simulated eta (gain)",
       y = "Fitted eta (gain)") +
  scale_x_continuous(limits = c(0,1)) +
  
  scale_color_manual(name = "Within CI",
                     labels = c("True", "False"),
                     values = c("TRUE" = "steelblue3", "FALSE" = "red")) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 0, hjust = 1),
        axis.text = element_text(size = 20),
        axis.title = element_text(size = 20),
        legend.position = ""
  )

# plot neg lr

shapiro.test(neg_lr_recovery$eta_s_neg) 
shapiro.test(neg_lr_recovery$fitted_neg_eta) 

ggqqplot(neg_lr_recovery$eta_s_neg) 
ggqqplot(neg_lr_recovery$fitted_neg_eta)

cor.test(neg_lr_recovery$eta_s_neg, neg_lr_recovery$fitted_neg_eta, method = "spearman")

model2_eta_neg <- ggplot(neg_lr_ci, aes(x = eta_s_neg, y = fitted_neg_eta, color = within_interval)) +
  geom_point(size = 3) +
  stat_smooth(method = "lm", linewidth = 0.5,
              formula = y ~ x,
              geom = "smooth", colour = "grey26", se = F) +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), width = 0, color = "lightsteelblue1") +
  labs(title = "",
       x = "Simulated eta (loss)",
       y = "Fitted eta (loss)") +
  scale_x_continuous(limits = c(0,1)) +
  
  scale_color_manual(name = "Within CI",
                     labels = c("True", "False"),
                     values = c("TRUE" = "steelblue3", "FALSE" = "red")) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 0, hjust = 1),
        axis.text = element_text(size = 20),
        axis.title = element_text(size = 20),
        legend.position = ""
  )

### beta estimates

median_beta <- as.data.frame(apply(beta, MARGIN = 2, median))
colnames(median_beta) <- "fitted_beta"

median_beta <- cbind(median_beta, sub_ids)

sim_beta <- true_params %>% dplyr::select('subject', 'beta_s')

beta_recovery <- merge(median_beta, sim_beta)

beta_recovery_ci <- cbind(beta_recovery, cred_int_beta)
beta_ci <- beta_recovery_ci %>% mutate(within_interval = (beta_s >= ci_lower & beta_s <= ci_upper))

# plot
shapiro.test(beta_recovery$beta_s) 
shapiro.test(beta_recovery$fitted_beta) 

ggqqplot(beta_recovery$beta_s) 
ggqqplot(beta_recovery$fitted_beta)

# with credible intervals
model2_beta <- ggplot(beta_ci, aes(x = beta_s, y = fitted_beta, color = within_interval)) +
  geom_point(size = 3) +
  stat_smooth(method = "lm", linewidth = 0.5,
              formula = y ~ x,
              geom = "smooth", colour = "grey26", se = F) +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), width = 0, color = "lightsteelblue1") +
  labs(title = "",
       x = "Simulated beta",
       y = "Fitted beta") +
  
  scale_y_continuous(limits = c(0,10.0)) +
  
  scale_color_manual(name = "Within CI",
                     labels = c("True", "False"),
                     values = c("TRUE" = "steelblue3", "FALSE" = "red")) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 0, hjust = 1),
        axis.text = element_text(size = 20),
        axis.title = element_text(size = 20),
        legend.text = element_text(size = 20),
        legend.title = element_text(size=20)
  )

# patchwork
(model2_eta_pos | model2_eta_neg | model2_beta)

#### model recovery: fitting sim data from model 1 to model 2 ####

# define the model
modelName = 'model_2'

# set sampler settings
n_samples <- 5000
n_warmup <- 2500
n_chains <- 4

# Specify paths
model_dir = '/../../../../../../parameter_recovery/'
model_file = paste(modelName, '.stan', sep="")
model_path = paste(model_dir, model_file, sep="")
samples_path = paste(model_dir, 'samples/', modelName, '.Rdata', sep="")

##### Stan #####

# load the data 
data_m1 = read.csv('sim_data_m1.csv')

# Initialize variables
sub = data_m1$Subject; 
Nsubs = length(unique(sub));
Ntrials = length(data_m1$Actions);
choices = data_m1$Actions;
outcomes = data_m1$Rewards;
condition = data_m1$Conditions;
newSub <- c(1,diff(data_m1$Subject)); newSub[newSub!=0] = 1;

sim_data = list(
  Ntrials = Ntrials,
  Nsubs = Nsubs,
  newSub = newSub,
  sub = sub,
  choices = choices,
  outcomes = outcomes,
  conditions = condition
)

##### Fit the data to model 2 #####

rstan_options(auto_write = TRUE)
options(mc.cores=min(n_chains, parallel::detectCores()), buildtools.check = function(action) TRUE )

fit <- stan(file = model_path,
            data = sim_data,
            save_warmup=F,
            iter = n_samples,
            chains = n_chains,
            thin = 1,
            warmup = n_warmup)

print(fit)

# save fitted data

filename = "model1sim_fit_to_2"
samples_path = paste(model_dir, 'samples/', filename, '.Rdata', sep="")

model1_samples <- extract(fit) 
save("model1_samples", file=samples_path)