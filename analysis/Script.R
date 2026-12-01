## load libraries
library(tidyverse)
library(broom)
library(purrr)
library(kinship2)
library(lme4)      # mixed-effects logistic regression
library(car)       # variance inflation factors
library(brglm2)    # bias-reduced logistic regression (for Kanzi, who made very few errors)

## load data
dat<-read.csv("data/core_vs_flake_training.csv")
flakes<-read.csv("data/flake data.csv")%>%
  transmute(flake_id = ID, f_mass = Mass, f_length = Length, f_width = Width,
            f_utility = utility, f_flat = area.mass, f_edge = Edge.mass)
nodules<-read.csv("data/nodule data.csv")%>%
  transmute(nodule_id = ID, n_mass = Weight, n_length = Length, n_width = Width,
            n_density = Weight.Volume)
trial<-read.csv("data/Trial_record.csv")

#### merging datasets####
merged_df <- dat %>%
  bind_cols(trial %>% select(core_id, flake_id, flake_pos))%>%
  rename(nodule_id = core_id)

dat <- merged_df %>%
  left_join(flakes,  by = "flake_id") %>%
  left_join(nodules, by = "nodule_id") %>%
  mutate(flake = as.integer(Results == "f"),
         valid = Results %in% c("f", "c"),            # "na" = no response
         size_gap = log10(n_mass / f_mass))           # larger value = larger size difference

stopifnot(!anyNA(dat$f_mass[dat$valid]), !anyNA(dat$n_mass[dat$valid]))  # every trial matched to stones

################Visualization################
## calculate the accuracy by session
session_results <- dat %>% group_by(Individual,Session) %>% count(Results)
accuracy<- session_results %>% filter(Results=='f') %>% mutate(Accuracy=n/10)

## plot the diachronic changes of accuracy by individual
p1 <- ggplot(accuracy, aes(x=Session, y=Accuracy, shape=Individual, color=Individual))+
  geom_point()+
  geom_smooth(se=FALSE)+
  ylim(0, 1)
ggplot2::ggsave("accuracy changes.png", width = 10, height = 5, path="output", dpi = 600)

p1 <- ggplot(accuracy, aes(x=Session, y=Accuracy))+
  geom_point()+
  geom_smooth(se=FALSE)+
  ylim(0, 1)
p1 + facet_wrap(~Individual)

ggplot2::ggsave("accuracy changes panel.png", width = 10, height = 5, path="output", dpi = 600)

################Stats################

# Convert response to binary
dat <- dat %>%
  mutate(
    flake = if_else(Results == "f", 1, 0)
  )

# ---------------------------------------------------------
# 1. Overall accuracy and exact binomial tests
# ---------------------------------------------------------

overall <- dat %>%
  group_by(Individual) %>%
  summarise(
    flakes = sum(flake),
    trials = n(),
    accuracy = flakes / trials
  ) %>%
  mutate(
    p_value = map2_dbl(
      flakes, trials,
      ~ binom.test(.x, .y, p = 0.5)$p.value
    ),
    p_adjusted = p.adjust(p_value, method = "holm")
  )

overall

# ---------------------------------------------------------
# 2. Changes across sessions
# ---------------------------------------------------------
# Number of flakes selected in each session
session_dat <- dat %>%
  group_by(Individual, Session) %>%
  summarise(
    flakes = sum(flake),
    non_flakes = n() - flakes,
    trials = n(),
    accuracy = flakes / trials,
    .groups = "drop"
  )

# Run separate binomial logistic regression for each individual
# Individual learning models
individual_models <- session_dat %>%
  group_by(Individual) %>%
  group_modify(~ {
    
    model <- glm(
      cbind(flakes, non_flakes) ~ Session,
      family = binomial,
      data = .x
    )
    
    broom::tidy(model) %>%
      filter(term == "Session") %>%
      mutate(
        OR = exp(estimate),
        CI_lower = exp(estimate - 1.96 * std.error),
        CI_upper = exp(estimate + 1.96 * std.error)
      ) %>%
      select(
        Estimate = estimate,
        SE = std.error,
        OR,
        CI_lower,
        CI_upper,
        p = p.value
      )
  }) %>%
  ungroup()

# Holm correction
individual_models <- individual_models %>%
  mutate(
    p_Holm = p.adjust(p, method = "holm")
  )

# Format for export
table2 <- individual_models %>%
  mutate(
    Estimate = sprintf("%.3f", Estimate),
    SE = sprintf("%.3f", SE),
    OR = sprintf("%.3f", OR),
    CI = paste0(
      sprintf("%.3f", CI_lower),
      " - ",
      sprintf("%.3f", CI_upper)
    ),
    p = if_else(p < 0.001, "<0.001", sprintf("%.3f", p)),
    p_Holm = if_else(
      p_Holm < 0.001,
      "<0.001",
      sprintf("%.3f", p_Holm)
    )
  ) %>%
  select(
    Individual,
    Estimate,
    SE,
    OR,
    CI,
    p,
    p_Holm
  )

# Display
print(table2)

# Export
write_csv(
  table2,
  "output/Table_2_individual_learning_models.csv"
)

############Table 1####################
# Summarize flake data
# Flakes do not have a Thickness column, so NA is assigned to keep dimensions consistent

# Identify unique flake and nodule IDs present in dat
unique_flake_ids <- dat %>%
  pull(flake_id) %>%
  unique()

unique_nodule_ids <- dat %>%
  pull(nodule_id) %>%
  unique()

# Filter flakes and nodules to unique items used in dat
unique_flakes <- flakes %>%
  filter(flake_id %in% unique_flake_ids)

unique_nodules <- nodules %>%
  filter(nodule_id %in% unique_nodule_ids)

# Helper function to summarize flakes or nodules
summarize_artifacts <- function(df, label, prefix, has_thickness = FALSE) {
  len_col <- sym(paste0(prefix, "_length"))
  wid_col <- sym(paste0(prefix, "_width"))
  mass_col <- sym(paste0(prefix, "_mass"))
  thick_col <- if (has_thickness) sym(paste0(prefix, "_thickness")) else NULL
  
  thick_avg <- if (has_thickness) mean(!!thick_col, na.rm = TRUE) else NA_real_
  thick_sd <- if (has_thickness) sd(!!thick_col, na.rm = TRUE) else NA_real_
  
  df %>%
    summarize(
      Artifact = label,
      `Sample Size` = n(),
      `Average Length` = mean(!!len_col, na.rm = TRUE),
      `SD Length` = sd(!!len_col, na.rm = TRUE),
      `Average Width` = mean(!!wid_col, na.rm = TRUE),
      `SD Width` = sd(!!wid_col, na.rm = TRUE),
      `Average Thickness` = thick_avg,
      `SD Thickness` = thick_sd,
      `Average Mass` = mean(!!mass_col, na.rm = TRUE),
      `SD Mass` = sd(!!mass_col, na.rm = TRUE)
    )
}

# Build summary rows
flake_summary <- summarize_artifacts(flakes, "Flakes (All)", "f", has_thickness = FALSE)
nodule_summary <- summarize_artifacts(nodules, "Nodules (All)", "n", has_thickness = FALSE)
unique_flake_summary <- summarize_artifacts(unique_flakes, "Flakes (Unique in dat)", "f", has_thickness = FALSE)
unique_nodule_summary <- summarize_artifacts(unique_nodules, "Nodules (Unique in dat)", "n", has_thickness = FALSE)

# Combine all four rows and round numeric columns to two decimal places
summary_table_data <- bind_rows(
  flake_summary,
  nodule_summary,
  unique_flake_summary,
  unique_nodule_summary
) %>%
  mutate(across(where(is.numeric), ~ round(.x, 2)))

# Export
write_csv(
  summary_table_data,
  "output/Table_1_metrics.csv"
)


# Compute flatness index for selected (unique) flakes and nodules
unique_flakes_flat <- unique_flakes %>%
  mutate(flatness = (f_length * f_width) / (f_mass^(2 / 3)))

unique_nodules_flat <- unique_nodules %>%
  mutate(flatness = (n_length * n_width) / (n_mass^(2 / 3)))

# Summarize median and interquartile range (IQR) for each group
flatness_summary <- bind_rows(
  unique_flakes_flat %>%
    summarize(
      Artifact = "Flakes (Unique in dat)",
      n = sum(!is.na(flatness)),
      median = median(flatness, na.rm = TRUE),
      q25 = quantile(flatness, 0.25, na.rm = TRUE),
      q75 = quantile(flatness, 0.75, na.rm = TRUE),
      iqr = IQR(flatness, na.rm = TRUE)
    ),
  unique_nodules_flat %>%
    summarize(
      Artifact = "Nodules (Unique in dat)",
      n = sum(!is.na(flatness)),
      median = median(flatness, na.rm = TRUE),
      q25 = quantile(flatness, 0.25, na.rm = TRUE),
      q75 = quantile(flatness, 0.75, na.rm = TRUE),
      iqr = IQR(flatness, na.rm = TRUE)
    )
) %>%
  mutate(across(where(is.numeric), ~ round(.x, 2)))

print(flatness_summary)

# Mann-Whitney U test comparing flatness between selected flakes and nodules
mw_test <- wilcox.test(
  unique_flakes_flat$flatness,
  unique_nodules_flat$flatness,
  exact = FALSE
)

print(mw_test)

# Note: wilcox.test() reports W, which equals the Mann-Whitney U statistic
# for two independent samples.


############kinship figure######################
# ------------------------------------------------------------
# Individuals
# ------------------------------------------------------------

id <- c(
  "Bosondjo",
  "Lorel",
  "Matata",
  "P-suke",
  "Panbanisha",
  "Kanzi",
  "Nyota",
  "Maisha",
  "Elikya",
  "Teco"
)


# ------------------------------------------------------------
# Parents
# ------------------------------------------------------------

dadid <- c(
  NA,
  NA,
  NA,
  NA,
  "Bosondjo",     # Panbanisha
  "Bosondjo",     # Kanzi
  "P-suke",       # Nyota
  "P-suke",       # Maisha
  "P-suke",       # Elikya
  "Nyota"         # Teco
)

momid <- c(
  NA,
  NA,
  NA,
  NA,
  "Matata",       # Panbanisha
  "Lorel",        # Kanzi
  "Panbanisha",   # Nyota
  "Matata",       # Maisha
  "Matata",       # Elikya
  "Elikya"        # Teco
)


# ------------------------------------------------------------
# Sex
#
# 1 = male
# 2 = female
# ------------------------------------------------------------

sex <- c(
  1,  # Bosondjo  - male
  2,  # Lorel     - female
  2,  # Matata    - female
  1,  # P-suke    - male
  2,  # Panbanisha- female
  1,  # Kanzi     - male
  1,  # Nyota     - male
  1,  # Maisha    - male
  2,  # Elikya    - female
  1   # Teco      - male
)


# ------------------------------------------------------------
# Create pedigree
# ------------------------------------------------------------

ped <- pedigree(
  id = id,
  dadid = dadid,
  momid = momid,
  sex = sex
)


# Open the PNG device with specified resolution and dimensions
png(
  filename = "output/bonobo_kinship_pedigree.png",
  width = 10,          # Width in inches
  height = 8,          # Height in inches
  units = "in",        # Unit for width/height
  res = 600            # Resolution in DPI
)

# Render your plot
plot(
  ped,
  id = id,
  align = TRUE,
  packed = FALSE,
  cex = 0.9,
  symbolsize = 1.5
)

# Save and close the graphic file
dev.off()


##############New analysis#################

## 1. Individual-by-session interaction (likelihood-ratio test)
lrt <- function(d) {
  m0 <- glm(flake ~ Individual + Session, family = binomial, data = d)
  m1 <- glm(flake ~ Individual * Session, family = binomial, data = d)
  anova(m0, m1, test = "Chisq")
}
lrt(dat)                    # no-response trials scored as non-flake (main analysis); expect chi2(3) = 81.6
lrt(filter(dat, valid))     # no-response trials removed; expect chi2(3) = 70.4

## 2. Learning criterion: >= 80% flake choices in each of 3 consecutive sessions
sess <- dat %>% filter(valid) %>% group_by(Individual, Session) %>%
  summarise(acc = mean(flake), .groups = "drop")
criterion <- sess %>% group_by(Individual) %>% arrange(Session, .by_group = TRUE) %>%
  mutate(met = acc >= .8 & lead(acc) >= .8 & lead(acc, 2) >= .8) %>%
  summarise(first_session = suppressWarnings(min(Session[met], na.rm = TRUE)))
criterion                   # expect Kanzi 2, Teco 20, Maisha and Nyota never (Inf)

## 3. Collinearity among stimulus measures
dat %>% filter(valid) %>%
  select(size_gap, f_length, f_mass, f_utility, f_flat, f_edge, n_mass, n_length) %>%
  cor(use = "pairwise.complete.obs") %>% round(2)

## 4. Cue models, one per bonobo: do choices follow the size gap or flake utility?
fit_cue <- function(d, who, predictors = c("z_gap", "z_util")) {
  d <- d %>% mutate(session_c = as.numeric(scale(Session, scale = FALSE)),
                    z_gap  = as.numeric(scale(size_gap)),
                    z_util = as.numeric(scale(f_utility)))
  f_fixed <- reformulate(c("session_c", predictors), response = "flake")
  if (who == "Kanzi") {       # very few errors: bias-reduced fit, no random effects
    m <- glm(f_fixed, family = binomial, data = d, method = brglmFit)
  } else {
    f_mixed <- update(f_fixed, . ~ . + (1 | flake_id) + (1 | nodule_id))
    m <- glmer(f_mixed, family = binomial, data = d,
               control = glmerControl(optimizer = "bobyqa"))
  }
  vif_vals <- if (length(predictors) > 1) car::vif(glm(f_fixed, family = binomial, data = d)) else NA
  cf <- as.data.frame(coef(summary(m))); cf$term <- rownames(cf)
  list(table = cf %>% filter(term %in% c("z_gap", "z_util")) %>%
         transmute(Subject = who,
                   Predictor = dplyr::case_when(term == "z_gap" ~ "Size gap", term == "z_util" ~ "Flake utility"),
                   Estimate, SE = `Std. Error`, OR = exp(Estimate), p = `Pr(>|z|)`),
       vif = vif_vals)
}

valid <- filter(dat, valid)
res <- map(unique(valid$Individual), ~ fit_cue(filter(valid, Individual == .x), .x))
table3 <- map_dfr(res, "table")
table3                                   # Table 3 in the revised manuscript
map(res, "vif")                          # report in the Results

## each predictor alone (check that collinearity does not drive the result)
alone <- map_dfr(unique(valid$Individual), function(who) {
  d <- filter(valid, Individual == who)
  bind_rows(fit_cue(d, who, "z_gap")$table, fit_cue(d, who, "z_util")$table)
})
alone

write_csv(table3, "output/Table_3_cue_models.csv")
write_csv(alone,  "output/Table_S_cue_models_single_predictor.csv")

## 5. Side bias (only if FlakeSide was recorded)
if ("FlakeSide" %in% names(dat)) {
  side <- dat %>% filter(valid) %>%
    mutate(chose_left = as.integer((flake == 1 & FlakeSide == "L") | (flake == 0 & FlakeSide == "R"))) %>%
    group_by(Individual) %>%
    summarise(n = n(), left = sum(chose_left), prop_left = left / n,
              p = binom.test(left, n, 0.5)$p.value)
  side
}






fit_cue <- function(d, who, predictors = c("z_fmass", "z_nmass", "z_util"), size = "mass") {
  fs <- if (size == "mass") log10(d$f_mass) else log10(d$f_length)
  ns <- if (size == "mass") log10(d$n_mass) else log10(d$n_length)
  d <- d %>% mutate(session_c = as.numeric(scale(Session, scale = FALSE)),
                    z_fmass = as.numeric(scale(fs)),
                    z_nmass = as.numeric(scale(ns)),
                    z_util  = as.numeric(scale(f_utility)))
  f_fixed <- reformulate(c("session_c", predictors), response = "flake")
  if (who == "Kanzi") {       # very few errors: bias-reduced fit, no random effects
    m <- glm(f_fixed, family = binomial, data = d, method = brglmFit)
  } else {
    f_mixed <- update(f_fixed, . ~ . + (1 | flake_id) + (1 | nodule_id))
    m <- glmer(f_mixed, family = binomial, data = d,
               control = glmerControl(optimizer = "bobyqa"))
  }
  vif_vals <- if (length(predictors) > 1) car::vif(glm(f_fixed, family = binomial, data = d)) else NA
  cf <- as.data.frame(coef(summary(m))); cf$term <- rownames(cf)
  list(table = cf %>% filter(term %in% c("z_fmass", "z_nmass", "z_util")) %>%
         transmute(Subject = who,
                   Predictor = dplyr::case_when(term == "z_fmass" ~ "Flake mass",
                                                term == "z_nmass" ~ "Nodule mass",
                                                term == "z_util"  ~ "Flake utility"),
                   Estimate, SE = `Std. Error`, OR = exp(Estimate), p = `Pr(>|z|)`),
       vif = vif_vals)
}

valid <- filter(dat, valid)
inds  <- unique(valid$Individual)
res   <- map(inds, ~ fit_cue(filter(valid, Individual == .x), .x)); names(res) <- inds
table3 <- map_dfr(res, "table")
table3                                   # Table 3 in the revised manuscript
map(res, "vif")                          # report in the Results

## each predictor alone (check that collinearity does not drive the result)
alone <- map_dfr(inds, function(who) {
  d <- filter(valid, Individual == who)
  map_dfr(c("z_fmass", "z_nmass", "z_util"), ~ fit_cue(d, who, .x)$table)
})
alone

## exploratory check 1: length instead of mass
length_version <- map_dfr(inds, ~ fit_cue(filter(valid, Individual == .x), .x, size = "length")$table)
length_version

## exploratory check 2: only sessions after the learning criterion was met (Kanzi and Teco)
post <- criterion %>% filter(is.finite(first_session), Individual %in% c("Kanzi", "Teco"))
post_tab <- map_dfr(seq_len(nrow(post)), function(i) {
  d <- filter(valid, Individual == post$Individual[i], Session >= post$first_session[i])
  fit_cue(d, post$Individual[i])$table
})
post_tab

write_csv(table3, "output/Table_3_cue_models.csv")
write_csv(alone,  "output/Table_S_cue_models_single_predictor.csv")
write_csv(length_version, "output/Table_S_cue_models_length.csv")
write_csv(post_tab, "output/Table_S_cue_models_post_criterion.csv")

## side bias
if ("flake_pos" %in% names(dat)) {
  side <- dat %>% filter(valid) %>%
    mutate(chose_left = as.integer((flake == 1 & flake_pos == "left") | (flake == 0 & flake_pos == "right"))) %>%
    group_by(Individual) %>%
    summarise(n = n(), left = sum(chose_left), prop_left = left / n,
              p = binom.test(left, n, 0.5)$p.value)
  side
}

side_dat <- dat %>%
  filter(valid) %>%
  mutate(chose_left = as.integer((flake == 1 & flake_pos == "left") |
                                   (flake == 0 & flake_pos == "right"))) %>%
  arrange(Individual, Session, Trial)

## 1. Permutation test: shuffle the chosen sides within each session.
## This keeps each session's share of left choices, so it tests whether choices
## repeat the previous side more often than expected, not whether there is a side bias.
sess_stats <- function(ss) c(
  repeat_rate   = mean(sapply(ss, function(x) mean(x[-1] == x[-length(x)]))),
  longest_run   = mean(sapply(ss, function(x) max(rle(x)$lengths))),
  prop_all_same = mean(sapply(ss, function(x) length(unique(x)) == 1)))

perm_test <- function(d, nperm = 5000) {
  ss  <- Filter(function(x) length(x) >= 2, split(d$chose_left, d$Session))
  obs <- sess_stats(ss)
  null <- replicate(nperm, sess_stats(lapply(ss, function(x) x[sample.int(length(x))])))
  tibble(stat = names(obs), observed = obs, null_mean = rowMeans(null),
         p_sticky = rowMeans(null >= obs))      # small p = stickier than chance
}

set.seed(1)
perseveration <- side_dat %>% group_by(Individual) %>%
  group_modify(~ perm_test(.x)) %>% ungroup()
perseveration

## 2. Sessions locked onto one side (at least 90% of choices on one side),
## compared with the number expected if sides were chosen at random
locked <- side_dat %>%
  group_by(Individual, Session) %>%
  summarise(n = n(), left = sum(chose_left), .groups = "drop") %>%
  mutate(prop_left = left / n,
         locked = pmax(left, n - left) / n >= 0.9,
         expected = 2 * pbinom(n - ceiling(0.9 * n), n, 0.5))
locked %>% group_by(Individual) %>%
  summarise(sessions = n(), locked = sum(locked), expected = round(sum(expected), 1))

## 3. Does the bonobo repeat the previous side after a rewarded or an unrewarded choice?
repeat_dat <- side_dat %>% group_by(Individual, Session) %>%
  mutate(repeat_side = as.integer(chose_left == lag(chose_left)),
         prev_rewarded = lag(flake)) %>% ungroup() %>% filter(!is.na(repeat_side))
repeat_dat %>% group_by(Individual, prev_rewarded) %>%
  summarise(n = n(), p_repeat = mean(repeat_side), .groups = "drop")

## 4. Look at it: share of left choices in each session
ggplot(locked, aes(Session, prop_left)) +
  geom_hline(yintercept = 0.5, linetype = 2) + geom_line() + geom_point() +
  facet_wrap(~ Individual) + ylim(0, 1) + labs(y = "Proportion of left choices")