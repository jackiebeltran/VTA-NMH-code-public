require(ggplot2)
require(tidyr)
require(dplyr)
require(ggpubr)
require(data.table)

require(tidyverse)
require(rstatix)
require(plyr)
require(patchwork)
require(car)
require(stats)

model_samples_df <- as.data.frame(model_samples)

#### positive LR ####
HC_model_pos <- model_samples$eta_s_pos_HC 
MDD_model_pos <- model_samples$eta_s_pos_MDD 

sub_ids <- as.data.frame(unique(sub))
colnames(sub_ids) <- "subj"
sub_ids <- sub_ids %>% mutate(group = ifelse(substr(subj, 1, 1) == "4", "MDD", "HC"))

hc_ids <- sub_ids %>% filter(sub_ids$group == "HC")
mdd_ids <- sub_ids %>% filter(sub_ids$group == "MDD")

# point estimates for each subject
median_pos_LR_HC <- as.data.frame(apply(HC_model_pos, MARGIN = 2, median))
colnames(median_pos_LR_HC) <- "median_pos_LR"

median_pos_LR_MDD <- as.data.frame(apply(MDD_model_pos, MARGIN = 2, median))
colnames(median_pos_LR_MDD) <- "median_pos_LR"

median_pos_LR_HC <- cbind(median_pos_LR_HC, hc_ids)
median_pos_LR_MDD <- cbind(median_pos_LR_MDD, mdd_ids)

median_pos_LR = rbind(median_pos_LR_HC, median_pos_LR_MDD)
median_pos_LR$group = as.factor(median_pos_LR$group)

# plot

pos_LR <- ggboxplot(median_pos_LR, x = "group", y = "median_pos_LR", fill = "group", 
          add = "jitter", add.params = list(size = 1.5, color = "group")) +
  scale_fill_manual(values = c('gray70', 'deepskyblue')) +
  scale_color_manual( values = c('gray40', 'deepskyblue4')) + 
  labs(x = "", y = "Learning rate", title = "Gain trials") +
  theme_classic() +
  theme(
    title = element_text(size = 15),
    axis.text = element_text(size = 15),
    axis.title = element_text(size = 15),
    axis.ticks = element_line(size = 0.5),
    legend.title = element_blank(),
    legend.position = "",
  )

# stats

median_pos_LR_m <- reshape2::melt(median_pos_LR, id.vars = c("group", "subj"))

median_pos_LR_HC %>% 
  summarize(mean = mean(median_pos_LR),
            sd=sd(median_pos_LR))

median_pos_LR_MDD %>% 
  summarize(mean = mean(median_pos_LR),
            sd=sd(median_pos_LR))

with(median_pos_LR_m, shapiro.test(value[group == "HC"])) 
with(median_pos_LR_m, shapiro.test(value[group == "MDD"])) 

res.ftest <- var.test(value ~ group, data = median_pos_LR_m)
res.ftest

wilcox.test(value ~ group, data = median_pos_LR_m) 
wilcox_effsize(value ~ group, data = median_pos_LR_m, paired = FALSE)

#### negative LR ####
HC_model_neg <- model_samples$eta_s_neg_HC 
MDD_model_neg <- model_samples$eta_s_neg_MDD 

sub_ids <- as.data.frame(unique(sub))
colnames(sub_ids) <- "subj"
sub_ids <- sub_ids %>% mutate(group = ifelse(substr(subj, 1, 1) == "4", "MDD", "HC"))

hc_ids <- sub_ids %>% filter(sub_ids$group == "HC")
mdd_ids <- sub_ids %>% filter(sub_ids$group == "MDD")

# point estimates for each subject
median_neg_LR_HC <- as.data.frame(apply(HC_model_neg, MARGIN = 2, median))
colnames(median_neg_LR_HC) <- "median_neg_LR"

median_neg_LR_MDD <- as.data.frame(apply(MDD_model_neg, MARGIN = 2, median))
colnames(median_neg_LR_MDD) <- "median_neg_LR"

median_neg_LR_HC <- cbind(median_neg_LR_HC, hc_ids)
median_neg_LR_MDD <- cbind(median_neg_LR_MDD, mdd_ids)

median_neg_LR = rbind(median_neg_LR_HC, median_neg_LR_MDD)
median_neg_LR$group = as.factor(median_neg_LR$group)

# plot

neg_LR <- ggboxplot(median_neg_LR, x = "group", y = "median_neg_LR", fill = "group", 
                    add = "jitter", add.params = list(size = 1.5, color = "group")) +
  scale_fill_manual(values = c('gray70', 'deepskyblue')) +
  scale_color_manual( values = c('gray40', 'deepskyblue4')) + 
  labs(x = "", y = "Learning rate", title = "Loss trials") +
  scale_y_continuous(breaks = seq(0,1.01, by = 0.25), limits = c(0,1)) +
  theme_classic() +
  theme(
    title = element_text(size = 15),
    axis.text = element_text(size = 15),
    axis.title = element_text(size = 15),
    axis.ticks = element_line(size = 0.5),
    legend.title = element_blank(),
    legend.position = "",
  )

### stats

median_neg_LR_m <- reshape2::melt(median_neg_LR, id.vars = c("group", "subj"))

median_neg_LR_HC %>% 
  summarize(mean = mean(median_neg_LR),
            sd=sd(median_neg_LR))

median_neg_LR_MDD %>% 
  summarize(mean = mean(median_neg_LR),
            sd=sd(median_neg_LR))

with(median_neg_LR_m, shapiro.test(value[group == "HC"])) 
with(median_neg_LR_m, shapiro.test(value[group == "MDD"]))

res.ftest <- var.test(value ~ group, data = median_neg_LR_m)
res.ftest

wilcox.test(value ~ group, data = median_neg_LR_m) 
wilcox_effsize(value ~ group, data = median_neg_LR_m, paired = FALSE)

##### beta ##### 
HC_beta <- model_samples$beta_s_HC # N = 38
MDD_beta <- model_samples$beta_s_MDD # N = 37

sub_ids <- as.data.frame(unique(sub))
colnames(sub_ids) <- "subj"
sub_ids <- sub_ids %>% mutate(group = ifelse(substr(subj, 1, 1) == "4", "MDD", "HC"))

hc_ids <- sub_ids %>% filter(sub_ids$group == "HC")
mdd_ids <- sub_ids %>% filter(sub_ids$group == "MDD")

# point estimate for each subject
median_beta_HC <- as.data.frame(apply(HC_beta, MARGIN = 2, median))
colnames(median_beta_HC) <- "beta"

median_beta_MDD <- as.data.frame(apply(MDD_beta, MARGIN = 2, median))
colnames(median_beta_MDD) <- "beta"

median_beta_HC <- cbind(median_beta_HC, hc_ids)
median_beta_MDD <- cbind(median_beta_MDD, mdd_ids)

median_beta = rbind(median_beta_HC, median_beta_MDD)
median_beta$group = as.factor(median_beta$group)

# plot

beta <- ggboxplot(median_beta, x = "group", y = "beta", fill = "group", 
                    add = "jitter", add.params = list(size = 1.5, color = "group")) +
  scale_fill_manual(values = c('gray70', 'deepskyblue')) +
  scale_color_manual( values = c('gray40', 'deepskyblue4')) + 
  labs(x = "", y = "Beta", title = "") +
  theme_classic() +
  theme(
    title = element_text(size = 15),
    axis.text = element_text(size = 15),
    axis.title = element_text(size = 15),
    axis.ticks = element_line(size = 0.5),
    legend.title = element_blank(),
    legend.position = "",
  )


### stats

median_beta_m <- reshape2::melt(median_beta, id.vars = c("group", "subj"))

median_beta_HC %>% 
  summarize(mean = mean(beta),
            sd=sd(beta))

median_beta_MDD %>% 
  summarize(mean = mean(beta),
            sd=sd(beta))

# test for normalcy:
with(median_beta_m, shapiro.test(value[group == "HC"])) 
with(median_beta_m, shapiro.test(value[group == "MDD"])) 

res.ftest <- var.test(value ~ group, data = median_beta_m)
res.ftest

wilcox.test(value ~ group, data = median_beta_m) 
wilcox_effsize(value ~ group, data = median_beta_m, paired = FALSE) 

leveneTest(value ~ group, data = median_beta_m) 

#### patchwork ####
pos_LR + neg_LR + beta