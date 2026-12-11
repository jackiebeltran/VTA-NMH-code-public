library(tidyverse)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

# posterior predictive check

# load model data
choice_pred <- as.data.frame(model_samples$choice_pred) 

# load choice data
corr_choice <-
  all_subs_recoded_behavior %>% 
  select("sub_ID", "best_action", "group") %>%
  mutate(group = factor(group),
         sub_ID = factor(sub_ID))

# transpose choice data
choice_pred_t <- as.data.frame(t(choice_pred))
colnames(choice_pred_t) <- paste0("choice_pred_", seq_along(choice_pred_t))

# transpose sub_data
sub_data <- as.data.frame(t(rbind(sub, group, condition, choices)))
sub_data <- sub_data %>% group_by(sub) %>% mutate (trial_number = row_number()) %>% ungroup() 

# merge
sub_data <- cbind(sub_data, corr_choice) %>% dplyr::select( "trial_number", "sub", "group","condition", "choices","best_action")

df <- cbind(sub_data, choice_pred_t)

##### reward trials #####

df_reward_trials <- df %>% filter(condition == "1")

df_reward_trials <- df_reward_trials %>% group_by(sub) %>%  mutate (trial_num = row_number()) %>% ungroup() 

choice_cols <- grep("^choice_pred_", names(df_reward_trials), value = TRUE)

corr_choice_reward_df <- data.frame(matrix(nrow = nrow(df_reward_trials), ncol = 0)) # create empty df

# for loop
for (col in choice_cols){ 
  
  iter <- sub("choice_pred_", "", col) 
  
  new_col_name <- paste0("corr_choice_", iter) 
  
  corr_choice_reward_df[[new_col_name]] <- ifelse(df_reward_trials[[col]] == df_reward_trials$best_action, 1, 0)
  
}

# combine corr_choice_df with subj data
subj_cols <- c("trial_number", "trial_num", "sub", "group", "condition")

reward_choice_df <- cbind(df_reward_trials[, subj_cols, drop = FALSE], corr_choice_reward_df)

########## determine mean & se of correct choices per iteration ##########
corr_cols <- grep("^corr_choice_", names(reward_choice_df), value = TRUE)
reward_summary_df <- data.frame() # empty df

for (col in corr_cols){
  
  if (col %in% names(reward_choice_df)) {
    
    temp_result <- reward_choice_df %>%
      select(group, trial_num, !!col) %>%
      group_by(group, trial_num) %>%
      summarise(
        mean_corr = mean(!!sym(col)),
        n = n(),
        sd = sd(!!sym(col)),
        se = sd(!!sym(col)) / sqrt(n),
        iter_number = as.numeric(gsub("corr_choice_", "", col)),
        .groups = "drop"
        
      )
    
    reward_summary_df <- bind_rows(reward_summary_df, temp_result)
} else
{
  cat("Column", col_name, "not found. Skipping. \n")
}
}

median_reward_sum <-
  reward_summary_df %>% group_by(group, trial_num) %>%
  summarise(median_corr = median(mean_corr), median_se = median(se))

gain_trials <- ggplot(median_reward_sum, aes(x=trial_num, y=median_corr, group=group, color = group)) +
  geom_line(aes(color=group), size = 1)+
  geom_errorbar(aes(ymin=median_corr-median_se, ymax=median_corr+median_se), width=.5, position=position_dodge(0.05)) + 
  geom_point(aes(color=group), size = 2) +
  labs(title = "Gain trials", x = "Trial number", y = "Proportion correct (median)") +
  scale_color_manual(values=c('gray70', 'deepskyblue')) +
  scale_y_continuous(limits = c(0,1)) +
  theme_classic() +
  theme(title = element_text(size = 15),
        axis.text = element_text(size = 20),
        axis.title = element_text(size = 15),
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 15),
        plot.title = element_text(hjust=0.5),
        legend.position = "")
  

##### punishment condition #####

df_punish_trials <- df %>% filter(condition == "2")
df_punish_trials <- df_punish_trials %>% group_by(sub) %>%  mutate (trial_num = row_number()) %>% ungroup() 

choice_cols <- grep("^choice_pred_", names(df_punish_trials), value = TRUE)

corr_choice_punish_df <- data.frame(matrix(nrow = nrow(df_punish_trials), ncol = 0)) # create empty df

# for loop
for (col in choice_cols){ 
  
  iter <- sub("choice_pred_", "", col) 
  
  new_col_name <- paste0("corr_choice_", iter) 
  
  corr_choice_punish_df[[new_col_name]] <- ifelse(df_punish_trials[[col]] == df_punish_trials$best_action, 1, 0)
  
}

# combine corr_choice_df with subj data
subj_cols <- c("trial_number", "trial_num", "sub", "group", "condition")

punish_choice_df <- cbind(df_punish_trials[, subj_cols, drop = FALSE], corr_choice_punish_df)

########## determine mean & se of correct choices per iteration ##########
corr_cols <- grep("^corr_choice_", names(punish_choice_df), value = TRUE)
punish_summary_df <- data.frame() # empty df

for (col in corr_cols){
  
  if (col %in% names(punish_choice_df)) {
    
    temp_result <- punish_choice_df %>%
      select(group, trial_num, !!col) %>%
      group_by(group, trial_num) %>%
      summarise(
        mean_corr = mean(!!sym(col)),
        n = n(),
        sd = sd(!!sym(col)),
        se = sd(!!sym(col)) / sqrt(n),
        iter_number = as.numeric(gsub("corr_choice_", "", col)),
        .groups = "drop"
        
      )
    
    punish_summary_df <- bind_rows(punish_summary_df, temp_result)
  } else
  {
    cat("Column", col_name, "not found. Skipping. \n")
  }
}

median_punish_sum <-
  punish_summary_df %>% group_by(group, trial_num) %>%
  summarise(median_corr = median(mean_corr), median_se = median(se))

loss_trials <- ggplot(median_punish_sum, aes(x=trial_num, y=median_corr, group=group, color = group)) +
  geom_line(aes(color=group), size = 1)+
  geom_errorbar(aes(ymin=median_corr-median_se, ymax=median_corr+median_se), width=.5, position=position_dodge(0.05)) + 
  geom_point(aes(color=group), size = 2) +
  labs(title = "Loss trials", x = "Trial number", y = "Proportion Correct (median)") +
  scale_y_continuous(limits = c(0,1.0)) +
  scale_color_manual(values=c('gray70', 'deepskyblue')) +
  
  theme_classic() +
  theme(title = element_text(size = 15),
        axis.text = element_text(size = 20),
        axis.title = element_text(size = 15),
        legend.text = element_text(size = 15),
        legend.title = element_blank(),
        plot.title = element_text(hjust=0.5))

# patchwork
(gain_trials + loss_trials) + plot_annotation(title = "Model 3 Posterior Predictive Check",
                                              theme = theme(plot.title = element_text(size = 20)))

output_file = ('/Users/jackiebeltran/Documents/stan/model_fitting_stan/updated_models/PPC/')
save.image(file = paste0(output_file, "model2pop_PPC_revision3.RData"))

