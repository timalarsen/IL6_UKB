install.packages("tidyverse")
library(tidyverse)


# Load data
proteomics <- read.csv("Outputs/data.csv")

# Remove those who have chosen to drop from the study
# dx download Data -r
exclusion_list <- read.csv("Data/w26999_20241217.csv")

proteomics %>% select(eid, starts_with("il"), 
                      starts_with("interleukin"),
                      starts_with("tnf"),
                      starts_with("ifn"),
                      starts_with("cxcl8")) %>%
  colnames()

# Select variables to keep for correlation plots
var_list <- c("il2", "il4", "cxcl8", "il10", "il12a_il12b", "il13",
              "tnfaip2", "tnfaip8", "ifng")

il6_activity <- proteomics %>% 
  select(eid, starts_with("il6"), all_of(var_list)) %>%
  filter(!eid %in% exclusion_list$X1005501)

il6_activity %>% summary()

## Histograms
ggplot(il6_activity, aes(x = il6)) + 
  geom_histogram(col = "black", fill = "blue", aes(y = ..density..)) + 
  geom_density(alpha = 0.1, fill = "blue") +
  ggtitle("IL6 values")

ggplot(il6_activity, aes(x = il6r)) + 
  geom_histogram(col = "black", fill = "blue", aes(y = ..density..)) + 
  geom_density(alpha = 0.1, fill = "blue") +
  ggtitle("IL6R values")

ggplot(il6_activity, aes(x = il6st)) + 
  geom_histogram(col = "black", fill = "blue", aes(y = ..density..)) + 
  geom_density(alpha = 0.1, fill = "blue") + 
  ggtitle("IL6ST values")


# -----------------------------------------------------#
### Extreme values - filter using +/- 3*s.d. ###
# -----------------------------------------------------#
il6_activity <- il6_activity %>% 
  filter(between(scale(il6), -3, 3),
         between(scale(il6r), -3, 3),
         between(scale(il6st), -3, 3))

il6_activity <- il6_activity %>%
  mutate(il6 = 2^(il6),
         il6r = 2^(il6r),
         il6st = 2^(il6st))


# Transformations based on means and standard deviations from 
# other studies

## Biobank data
il6_ukb_mean = mean(il6_activity$il6, na.rm = TRUE)
il6_ukb_sd = sd(il6_activity$il6, na.rm = TRUE)

il6r_ukb_mean = mean(il6_activity$il6r, na.rm = TRUE)
il6r_ukb_sd = sd(il6_activity$il6r, na.rm = TRUE)

il6st_ukb_mean = mean(il6_activity$il6st, na.rm = TRUE)
il6st_ukb_sd = sd(il6_activity$il6st, na.rm = TRUE)

# il6 - pg/ml
il6_new_mean = 2.19085
il6_new_sd = 3.131343

# il6r - ng/ml
il6r_new_mean = 102.46
il6r_new_sd = 53.59

# il6st - ng/ml
il6st_new_mean = 307.13
il6st_new_sd = 63.47


# Use new means and standard deviations to transform data

il6_activity <- il6_activity %>%
  mutate(il6_new = il6_new_mean + (il6 - il6_ukb_mean)*(il6_new_sd/il6_ukb_sd),
         il6r_new = il6r_new_mean + (il6r - il6r_ukb_mean)*(il6r_new_sd/il6r_ukb_sd),
         il6st_new = il6st_new_mean + (il6st - il6st_ukb_mean)*(il6st_new_sd/il6st_ukb_sd))


# Check
gather(il6_activity, factor_key = TRUE) %>%
  group_by(key) %>%
  summarise(mean = mean(value, na.rm = TRUE), 
            sd = sd(value, na.rm = TRUE),
            min = min(value, na.rm = TRUE),
            max = max(value, na.rm = TRUE))

round(mean(il6_activity$il6_new, na.rm = TRUE) - il6_new_mean, 10)
round(sd(il6_activity$il6_new, na.rm = TRUE) - il6_new_sd, 10)
round(mean(il6_activity$il6r_new, na.rm = TRUE) - il6r_new_mean, 10)
round(sd(il6_activity$il6r_new, na.rm = TRUE) - il6r_new_sd, 10)
round(mean(il6_activity$il6st_new, na.rm = TRUE) - il6st_new_mean, 10)
round(sd(il6_activity$il6st_new, na.rm = TRUE) - il6st_new_sd, 10)


## Histograms
ggplot(il6_activity, aes(x = il6_new)) + 
  geom_histogram(col = "black", fill = "red", aes(y = ..density..)) + 
  geom_density(alpha = 0.1, fill = "red") +
  ggtitle("IL6 new values")

ggplot(il6_activity, aes(x = il6r_new)) + 
  geom_histogram(col = "black", fill = "red", aes(y = ..density..)) + 
  geom_density(alpha = 0.1, fill = "red") +
  ggtitle("IL6R new values")

ggplot(il6_activity, aes(x = il6st_new)) + 
  geom_histogram(col = "black", fill = "red", aes(y = ..density..)) + 
  geom_density(alpha = 0.1, fill = "red") + 
  ggtitle("IL6ST new values")


# ggplot(gather(il6_activity %>% select(il6, il6_new), factor_key = TRUE), 
#        aes(x=value, fill=key, y = ..density..)) +
#   geom_histogram( color='#e9ecef', alpha=0.5, position='identity')


# -----------------------------------------------------#
### Deal with negative values ###
# -----------------------------------------------------#

il6_lod = 0.1
il6r_lod = 0.008
il6st_lod = 0.01 # change this

# il6_filtered <- il6_activity %>% 
#   filter(il6_new > il6_lod,
#          il6r_new > il6r_lod,
#          il6st_new >il6st_lod)

il6_filtered <- il6_activity %>%
  mutate(il6_new = ifelse(il6_new < il6_lod, il6_lod, il6_new),
         il6r_new = ifelse(il6r_new < il6r_lod, il6r_lod, il6r_new),
         il6st_new = ifelse(il6st_new < il6st_lod, il6st_lod, il6st_new))

# -----------------------------------------------------#
### IL6 activity calculation ###
# -----------------------------------------------------#

# binding affinities
k1 <- 0.5
k2 <- 0.05

il6_filtered <- il6_filtered %>% 
  mutate(il6_nm = il6_new/(1000*23.7),
         il6r_nm = il6r_new/50,
         il6st_nm = il6st_new/100)

il6_filtered <- il6_filtered %>%
  mutate(
    bin_1 = 0.5*(il6_nm + il6r_nm + k1),
#    bin_2 = il6r_nm**2 + il6_nm**2 + 2*(il6_nm*k1) + k1**2) %>%
    bin_2 = ((il6_nm + il6r_nm  + k1)/2)**2 - (il6_nm*il6r_nm)) %>%
  mutate(bin_3 = sqrt(bin_2)) %>%
  mutate(bin_complex = bin_1 - bin_3)

il6_filtered <- il6_filtered %>%
  mutate(tern_1 = 0.5*(bin_complex + il6st_nm + k2),
#         tern_2 = bin_complex**2 + il6st_nm**2 + 2*(bin_complex*k2) + k2**2) %>%
         tern_2 = ((bin_complex + il6st_nm + k2)/2)**2 - (bin_complex*il6st_nm)) %>%
  mutate(tern_3 = sqrt(tern_2)) %>%
  mutate(tern_complex = tern_1 - tern_3) %>%
  mutate(dimer2 = bin_complex - tern_complex) %>%
  mutate(activity_score_sub = dimer2/tern_complex,
         il6_activity_score = bin_complex/tern_complex)

il6_filtered <- il6_filtered %>%
  filter(between(scale(il6_activity_score), -3, 3))


ggplot(il6_filtered, aes(x = il6_activity_score)) + 
  geom_histogram(col = "black", fill = "red", aes(y = ..density..)) + 
  geom_density(alpha = 0.1, fill = "red") + 
  ggtitle("IL6 activity score")

ggplot(il6_filtered, aes(x = activity_score_sub)) + 
  geom_histogram(col = "black", fill = "red", aes(y = ..density..)) + 
  geom_density(alpha = 0.1, fill = "red") + 
  ggtitle("IL6 activity score (including substitution step)")



# Check
il6_filtered %>% 
  select(il6_new, il6r_new, il6st_new, il6_activity_score) %>%
  gather(factor_key = TRUE) %>% 
  group_by(key) %>%
  summarise(mean = mean(value, na.rm = TRUE), 
            sd = sd(value, na.rm = TRUE),
            min = min(value, na.rm = TRUE),
            max = max(value, na.rm = TRUE))



# -----------------------------------------------------#
### Protein correlation plots ###
# -----------------------------------------------------#

install.packages("corrplot")
library(corrplot)


correlation_plot <- corrplot(cor(il6_filtered %>% 
                                   select(il6_activity_score, activity_score_sub, 
                                          il6, il6r, il6st, all_of(var_list)), 
                                 use = 'complete.obs'), tl.cex = 0.5, 
                             number.cex = 0.6, col = COL2('RdBu', 10),
                             method = "number")


ggsave(filename = "Outputs/Plots/protein_correlation.png", 
       plot = last_plot(), device = "png", dpi = 300)

# -----------------------------------------------------#
### Depression and confounders data ###
# -----------------------------------------------------#

dep_data <- read.csv("Data/confounders_data_icd.csv")

dep_data %>% colnames()
dep_data %>% dim()
dep_data %>% head()
dep_data %>% glimpse()

dep_data <- dep_data %>% 
  rename("crp" = "p30710_i0")

dep_data %>% count(p29004)

dep_data <- dep_data %>%
  mutate(dep_anhedonia = case_when(p29002 == "Not at all" ~ 0,
                                   p29002 == "Several days" ~ 1,
                                   p29002 == "More than half the days" ~ 2,
                                   p29002 == "Nearly every day" ~ 3,
                                   TRUE ~ NA_real_),
         dep_mood = case_when(p29003 == "Not at all" ~ 0,
                              p29003 == "Several days" ~ 1,
                              p29003 == "More than half the days" ~ 2,
                              p29003 == "Nearly every day" ~ 3,
                              TRUE ~ NA_real_),
         dep_sleep = case_when(p29004 == "Not at all" ~ 0,
                               p29004 == "Several days" ~ 1,
                               p29004 == "More than half the days" ~ 2,
                               p29004 == "Nearly every day" ~ 3,
                               TRUE ~ NA_real_),
         dep_fatigue = case_when(p29005 == "Not at all" ~ 0,
                                 p29005 == "Several days" ~ 1,
                                 p29005 == "More than half the days" ~ 2,
                                 p29005 == "Nearly every day" ~ 3,
                                 TRUE ~ NA_real_),
         dep_appetite = case_when(p29006 == "Not at all" ~ 0,
                                  p29006 == "Several days" ~ 1,
                                  p29006 == "More than half the days" ~ 2,
                                  p29006 == "Nearly every day" ~ 3,
                                  TRUE ~ NA_real_),
         dep_inadequacy = case_when(p29007 == "Not at all" ~ 0,
                                    p29007 == "Several days" ~ 1,
                                    p29007 == "More than half the days" ~ 2,
                                    p29007 == "Nearly every day" ~ 3,
                                    TRUE ~ NA_real_),
         dep_cognitive = case_when(p29008 == "Not at all" ~ 0,
                                   p29008 == "Several days" ~ 1,
                                   p29008 == "More than half the days" ~ 2,
                                   p29008 == "Nearly every day" ~ 3,
                                   TRUE ~ NA_real_),
         dep_psychomotor = case_when(p29009 == "Not at all" ~ 0,
                                     p29009 == "Several days" ~ 1,
                                     p29009 == "More than half the days" ~ 2,
                                     p29009 == "Nearly every day" ~ 3,
                                     TRUE ~ NA_real_),
         dep_suicidal = case_when(p29010 == "Not at all" ~ 0,
                                  p29010 == "Several days" ~ 1,
                                  p29010 == "More than half the days" ~ 2,
                                  p29010 == "Nearly every day" ~ 3,
                                  TRUE ~ NA_real_)
  ) %>% 
  # GAD variables
  mutate(a1_anxiety = case_when(p20506 == "Not at all" ~ 0,
                                p20506 == "Several days" ~ 1,
                                p20506 == "More than half the days" ~ 2,
                                p20506 == "Nearly every day" ~ 3,
                                TRUE ~ NA_real_),
         a2_worrying = case_when(p20509 == "Not at all" ~ 0,
                                p20509 == "Several days" ~ 1,
                                p20509 == "More than half the days" ~ 2,
                                p20509 == "Nearly every day" ~ 3,
                                TRUE ~ NA_real_),
         a3_gen_worrying = case_when(p20520 == "Not at all" ~ 0,
                                     p20520 == "Several days" ~ 1,
                                     p20520 == "More than half the days" ~ 2,
                                     p20520 == "Nearly every day" ~ 3,
                                     TRUE ~ NA_real_),
         a4_relax = case_when(p20515 == "Not at all" ~ 0,
                              p20515 == "Several days" ~ 1,
                              p20515 == "More than half the days" ~ 2,
                              p20515 == "Nearly every day" ~ 3,
                              TRUE ~ NA_real_),
         a5_restless = case_when(p20516 == "Not at all" ~ 0,
                                 p20516 == "Several days" ~ 1,
                                 p20516 == "More than half the days" ~ 2,
                                 p20516 == "Nearly every day" ~ 3,
                                 TRUE ~ NA_real_),
         a6_irritability = case_when(p20505 == "Not at all" ~ 0,
                                     p20505 == "Several days" ~ 1,
                                     p20505 == "More than half the days" ~ 2,
                                     p20505 == "Nearly every day" ~ 3,
                                     TRUE ~ NA_real_),
         a7_foreboding = case_when(p20512 == "Not at all" ~ 0,
                                   p20512 == "Several days" ~ 1,
                                   p20512 == "More than half the days" ~ 2,
                                   p20512 == "Nearly every day" ~ 3,
                                   TRUE ~ NA_real_))

# Total scores for depression and GAD
dep_data <- dep_data %>% 
  rowwise() %>%
  mutate(dep_psychological = sum(dep_anhedonia, 
                                 dep_mood, 
                                 dep_inadequacy, 
                                 dep_suicidal),
         dep_somatic = sum(dep_sleep,
                           dep_fatigue,
                           dep_appetite,
                           dep_cognitive,
                           dep_psychomotor),
         gad_score = sum(a1_anxiety, 
                         a2_worrying,
                         a3_gen_worrying,
                         a4_relax,
                         a5_restless,
                         a6_irritability,
                         a7_foreboding))

dep_data <- dep_data %>%
  mutate(
         # If 'Source of report of F32 (depressive episode)' or 
         # 'Source of report of F33 (recurrent depressive disorder)' are blank,
         # dep_diagnosis = 0, otherwise 1
         dep_diagnosis = ifelse(p130895 == "" & p130897 == "", 0, 1)) %>%
  mutate(
         # If 'Source of report of F40 (phobic anxiety disorders)' or 
         # 'Source of report of F41 (other anxiety disorders)' are blank,
         # gad_diagnosis = 0, otherwise 1
         gad_diagnosis = ifelse(p130905 == "" & p130907 == "", 0, 1)) %>%
  mutate(dep_total_score = dep_psychological + dep_somatic)

# Psychosis diagnosis
dep_data$psychosis <- ifelse(grepl("F20|F21|F22|F23|F24|F25|F28|F29",
                                   dep_data$p41270),1,0)

# Rescale confounders
dep_data <- dep_data %>% 
  mutate(bmi_cat = case_when(
    p21001_i0 < 18.5 ~ "Underweight",
    p21001_i0 >= 18.5 & p21001_i0 < 25 ~ "Healthy weight",
    p21001_i0 >= 25 & p21001_i0 < 30 ~ "Overweight",
    p21001_i0 >= 30 & p21001_i0 < 40 ~ "Obese",
    p21001_i0 >= 40 ~ "Severely obese",
    TRUE ~ NA_character_
  )
)


# -----------------------------------------------------#
### Join proteomics to depression data ###
# -----------------------------------------------------#

joined_table <- merge(il6_filtered, dep_data, by = "eid") %>%
  rename("age_at_assessment_0" = "p21003_i0",
         "sex" = "p31",
         "smoking_status" = "p20116_i0",
         "bmi" = "p21001_i0",
         "townsend_deprivation" = "p22189",
         "alcohol_intake_frequency" = "p1558_i0",
         "physical_activity" = "p6164_i0",
         "diabetes_diagnosis" = "p2443_i0",
         "vascular_heart_diagnoses" = "p6150_i0",
         "fasting_time" = "p74_i0",
         "biobank_centre" = "p54_i0")

# Standard deviation units for regression. Makes the proteins more comparable
joined_table <- joined_table %>% mutate(il6_sd_trans = il6_new/sd(il6_new, na.rm = TRUE),
                                        il6r_sd_trans = il6r_new/sd(il6r_new, na.rm = TRUE),
                                        il6st_sd_trans = il6st_new/sd(il6st_new, na.rm = TRUE),
                                        il6_activity_sd_trans = il6_activity_score/sd(il6_activity_score, na.rm = TRUE),
                                        activity_score_trans = activity_score_sub/sd(activity_score_sub, na.rm = TRUE),
                                        crp_sd_trans = crp/sd(crp, na.rm = TRUE))

# test_join <- dep_data %>% left_join(il6_filtered, by = "eid") %>%
#   filter(!is.na(il6_activity_score))

# -----------------------------------------------------#
### Protein correlation plots  and histograms ###
# -----------------------------------------------------#

install.packages("corrplot")
library(corrplot)


correlation_plot <- corrplot(cor(joined_table %>% 
                                   select(il6_activity_score, il6, il6r, 
                                          il6st, crp, all_of(var_list)), 
                                 use = 'complete.obs'), tl.cex = 0.5, 
                             number.cex = 0.6, col = COL2('RdBu', 10),
                             method = "number")

# Depression total score histogram
ggplot(joined_table, aes(x = dep_total_score)) + 
  geom_histogram(col = "black", fill = "red", aes(y = ..density..), bins = 28) + 
  geom_density(alpha = 0.1, fill = "red") + 
  ggtitle("PHQ-9 score")

# -----------------------------------------------------#
### Regression models ###
# -----------------------------------------------------#
install.packages("gtsummary")
library(gtsummary)

# Confounder list
confounder_list <- c("age_assessment_0", "sex")

## Lifetime depression diagnosis using logistic regression

exposure_vars <- c("il6_sd_trans", "il6r_sd_trans", "il6st_sd_trans", 
                      "il6_activity_sd_trans", "crp_sd_trans")


# IL6
uv_model <- glm(formula = dep_diagnosis ~ il6_sd_trans, 
                family = "binomial", data = joined_table)

mv_model <- glm(formula = dep_diagnosis ~ 
                  il6_sd_trans + age_at_assessment_0 + sex + bmi + 
                  townsend_deprivation + alcohol_intake_frequency + 
                  smoking_status + 
                  biobank_centre, 
      family = "binomial", data = joined_table)

uv_model <- broom::tidy(uv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "il6_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "il6_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

il6_combined_table <- merge(uv_model, mv_model)


# IL6R
uv_model <- glm(formula = dep_diagnosis ~ il6r_sd_trans, 
                family = "binomial", data = joined_table)

mv_model <- glm(formula = dep_diagnosis ~ 
                  il6r_sd_trans + age_at_assessment_0 + sex + bmi + 
                  townsend_deprivation + alcohol_intake_frequency + 
                  smoking_status + 
                  biobank_centre, 
                family = "binomial", data = joined_table)

uv_model <- broom::tidy(uv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "il6r_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "il6r_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

il6r_combined_table <- merge(uv_model, mv_model)

# IL6ST
uv_model <- glm(formula = dep_diagnosis ~ il6st_sd_trans, 
                family = "binomial", data = joined_table)

mv_model <- glm(formula = dep_diagnosis ~ 
                  il6st_sd_trans + age_at_assessment_0 + sex + bmi + 
                  townsend_deprivation + alcohol_intake_frequency + 
                  smoking_status +  
                  biobank_centre, 
                family = "binomial", data = joined_table)

uv_model <- broom::tidy(uv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "il6st_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "il6st_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

il6st_combined_table <- merge(uv_model, mv_model)


# IL6 activity score
uv_model <- glm(formula = dep_diagnosis ~ il6_activity_sd_trans, 
                family = "binomial", data = joined_table)

mv_model <- glm(formula = dep_diagnosis ~ 
                  il6_activity_sd_trans + age_at_assessment_0 + sex + bmi + 
                  townsend_deprivation + alcohol_intake_frequency + 
                  smoking_status +  
                  biobank_centre, 
                family = "binomial", data = joined_table)

uv_model <- broom::tidy(uv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "il6_activity_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "il6_activity_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

il6_activity_combined_table <- merge(uv_model, mv_model)


# Activity score including substitution step
uv_model <- glm(formula = dep_diagnosis ~ activity_score_trans, 
                family = "binomial", data = joined_table)

mv_model <- glm(formula = dep_diagnosis ~ 
                  activity_score_trans + age_at_assessment_0 + sex + bmi + 
                  townsend_deprivation + alcohol_intake_frequency + 
                  smoking_status +  
                  biobank_centre, 
                family = "binomial", data = joined_table)

uv_model <- broom::tidy(uv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "activity_score_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "activity_score_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

activity_score_combined_table <- merge(uv_model, mv_model)


# CRP
uv_model <- glm(formula = dep_diagnosis ~ crp_sd_trans, 
                family = "binomial", data = joined_table)

mv_model <- glm(formula = dep_diagnosis ~ 
                  crp_sd_trans + age_at_assessment_0 + sex + bmi + 
                  townsend_deprivation + alcohol_intake_frequency + 
                  smoking_status +  
                  biobank_centre, 
                family = "binomial", data = joined_table)

uv_model <- broom::tidy(uv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "crp_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "crp_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

crp_combined_table <- merge(uv_model, mv_model)


# Combine all exposures
all_exposures_dep_binary <- rbind(il6_combined_table,
                                  il6r_combined_table,
                                  il6st_combined_table,
                                  il6_activity_combined_table,
                                  activity_score_combined_table,
                                  crp_combined_table)

write.csv(all_exposures_dep_binary, "Outputs/all_exposures_dep_binary.csv")

# ## Psychological symptoms
# 
# # il6
# model_dep_psychological_il6 = lm(dep_psychological ~ 
#                                    il6_new + age_at_assessment_0 + sex, 
#                                  data = joined_table) %>%
#   tbl_regression() %>% as.data.frame()
# 
# # il6r
# model_dep_psychological_il6r <- lm(dep_psychological ~ 
#                                      il6r_new + age_at_assessment_0 + sex, 
#                                    data = joined_table) %>%
#   tbl_regression() %>% as.data.frame()
# 
# # il6st
# model_dep_psychological_il6st <- lm(dep_psychological ~ 
#                                       il6st_new + age_at_assessment_0 + sex, 
#                                     data = joined_table) %>%
#   tbl_regression() %>% as.data.frame()
# 
# 
# # il6 activity
# model_dep_psychological_il6_activity <- lm(dep_psychological ~ 
#                                              il6_activity_score + age_at_assessment_0 + sex,
#                                            data = joined_table) %>%
#   tbl_regression() %>% as.data.frame()
# 
# 
# ## Somatic symptoms
# 
# # il6
# model_dep_somatic_il6 <- lm(dep_somatic ~ 
#                               il6_new + age_at_assessment_0 + sex,
#                             data = joined_table) %>%
#   tbl_regression() %>% as.data.frame()
# 
# 
# # il6r
# model_dep_somatic_il6r <- lm(dep_somatic ~ 
#                                il6r_new + age_at_assessment_0 + sex, 
#                              data = joined_table) %>%
#   tbl_regression() %>% as.data.frame()
# 
# # il6st
# model_dep_somatic_il6st <- lm(dep_somatic ~
#                                 il6st_new + age_at_assessment_0 + sex, 
#                               data = joined_table) %>%
#   tbl_regression() %>% as.data.frame()
# 
# # il6 activity
# model_dep_somatic_il6_activity <- lm(dep_somatic ~ 
#                                        il6_activity_score + age_at_assessment_0 + sex,
#                                      data = joined_table) %>%
#   tbl_regression() %>% as.data.frame()
# 

# -----------------------------------------------------#
### Depression score
# -----------------------------------------------------#
## 


# IL6
uv_model <- lm(formula = dep_total_score ~ il6_sd_trans, 
                data = joined_table)

mv_model <- lm(formula = dep_total_score ~ 
                  il6_sd_trans + age_at_assessment_0 + sex + bmi + 
                  townsend_deprivation + alcohol_intake_frequency + 
                  smoking_status + 
                  biobank_centre, 
                data = joined_table)

uv_model <- broom::tidy(uv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "il6_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "il6_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

il6_combined_table <- merge(uv_model, mv_model)


# IL6R
uv_model <- lm(formula = dep_total_score ~ il6r_sd_trans, 
                data = joined_table)

mv_model <- lm(formula = dep_total_score ~ 
                  il6r_sd_trans + age_at_assessment_0 + sex + bmi + 
                  townsend_deprivation + alcohol_intake_frequency + 
                  smoking_status + 
                  biobank_centre, 
                data = joined_table)

uv_model <- broom::tidy(uv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "il6r_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "il6r_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

il6r_combined_table <- merge(uv_model, mv_model)

# IL6ST
uv_model <- lm(formula = dep_total_score ~ il6st_sd_trans, 
                data = joined_table)

mv_model <- lm(formula = dep_total_score ~ 
                  il6st_sd_trans + age_at_assessment_0 + sex + bmi + 
                  townsend_deprivation + alcohol_intake_frequency + 
                  smoking_status +  
                  biobank_centre, 
                data = joined_table)

uv_model <- broom::tidy(uv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "il6st_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "il6st_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

il6st_combined_table <- merge(uv_model, mv_model)

# IL6 activity score
uv_model <- lm(formula = dep_total_score ~ il6_activity_sd_trans, 
                data = joined_table)

mv_model <- lm(formula = dep_total_score ~ 
                  il6_activity_sd_trans + age_at_assessment_0 + sex + bmi + 
                  townsend_deprivation + alcohol_intake_frequency + 
                  smoking_status + 
                  biobank_centre, 
                data = joined_table)

uv_model <- broom::tidy(uv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "il6_activity_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "il6_activity_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

il6_activity_combined_table <- merge(uv_model, mv_model)


# Activity score including substitution step
uv_model <- lm(formula = dep_total_score ~ activity_score_trans, 
               data = joined_table)

mv_model <- lm(formula = dep_total_score ~ 
                 activity_score_trans + age_at_assessment_0 + sex + bmi + 
                 townsend_deprivation + alcohol_intake_frequency + 
                 smoking_status + 
                 biobank_centre, 
               data = joined_table)

uv_model <- broom::tidy(uv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "activity_score_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "activity_score_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

activity_score_combined_table <- merge(uv_model, mv_model)


# CRP
uv_model <- lm(formula = dep_total_score ~ crp_sd_trans, 
                data = joined_table)

mv_model <- lm(formula = dep_total_score ~ 
                  crp_sd_trans + age_at_assessment_0 + sex + bmi + 
                  townsend_deprivation + alcohol_intake_frequency + 
                  smoking_status +  
                  biobank_centre, 
                data = joined_table)

uv_model <- broom::tidy(uv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "crp_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "crp_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

crp_combined_table <- merge(uv_model, mv_model)


# Combine all exposures
all_exposures_dep_score <- rbind(il6_combined_table,
                                  il6r_combined_table,
                                  il6st_combined_table,
                                  il6_activity_combined_table,
                                  activity_score_combined_table,
                                  crp_combined_table)

write.csv(all_exposures_dep_score, "Outputs/all_exposures_dep_score.csv")



# -----------------------------------------------------#
### GAD score
# -----------------------------------------------------#
## 

# IL6
uv_model <- lm(formula = gad_score ~ il6_sd_trans, 
               data = joined_table)

mv_model <- lm(formula = gad_score ~ 
                 il6_sd_trans + age_at_assessment_0 + sex + bmi + 
                 townsend_deprivation + alcohol_intake_frequency + 
                 smoking_status + 
                 biobank_centre, 
               data = joined_table)

uv_model <- broom::tidy(uv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "il6_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "il6_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

il6_combined_table <- merge(uv_model, mv_model)


# IL6R
uv_model <- lm(formula = gad_score ~ il6r_sd_trans, 
               data = joined_table)

mv_model <- lm(formula = gad_score ~ 
                 il6r_sd_trans + age_at_assessment_0 + sex + bmi + 
                 townsend_deprivation + alcohol_intake_frequency + 
                 smoking_status +  
                 biobank_centre, 
               data = joined_table)

uv_model <- broom::tidy(uv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "il6r_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "il6r_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

il6r_combined_table <- merge(uv_model, mv_model)

# IL6ST
uv_model <- lm(formula = gad_score ~ il6st_sd_trans, 
               data = joined_table)

mv_model <- lm(formula = gad_score ~ 
                 il6st_sd_trans + age_at_assessment_0 + sex + bmi + 
                 townsend_deprivation + alcohol_intake_frequency + 
                 smoking_status + 
                 biobank_centre, 
               data = joined_table)

uv_model <- broom::tidy(uv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "il6st_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "il6st_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

il6st_combined_table <- merge(uv_model, mv_model)

# IL6 activity score
uv_model <- lm(formula = gad_score ~ il6_activity_sd_trans, 
               data = joined_table)

mv_model <- lm(formula = gad_score ~ 
                 il6_activity_sd_trans + age_at_assessment_0 + sex + bmi + 
                 townsend_deprivation + alcohol_intake_frequency + 
                 smoking_status + 
                 biobank_centre, 
               data = joined_table)

uv_model <- broom::tidy(uv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "il6_activity_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "il6_activity_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

il6_activity_combined_table <- merge(uv_model, mv_model)



# Activity score including substitution step
uv_model <- lm(formula = gad_score ~ activity_score_trans, 
               data = joined_table)

mv_model <- lm(formula = gad_score ~ 
                 activity_score_trans + age_at_assessment_0 + sex + bmi + 
                 townsend_deprivation + alcohol_intake_frequency + 
                 smoking_status + 
                 biobank_centre, 
               data = joined_table)

uv_model <- broom::tidy(uv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "activity_score_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "activity_score_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

activity_score_combined_table <- merge(uv_model, mv_model)



# CRP
uv_model <- lm(formula = gad_score ~ crp_sd_trans, 
               data = joined_table)

mv_model <- lm(formula = gad_score ~ 
                 crp_sd_trans + age_at_assessment_0 + sex + bmi + 
                 townsend_deprivation + alcohol_intake_frequency + 
                 smoking_status + 
                 biobank_centre, 
               data = joined_table)

uv_model <- broom::tidy(uv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "crp_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = FALSE, conf.int = TRUE) %>%
  filter(term == "crp_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

crp_combined_table <- merge(uv_model, mv_model)


# Combine all exposures
all_exposures_gad_score <- rbind(il6_combined_table,
                                 il6r_combined_table,
                                 il6st_combined_table,
                                 il6_activity_combined_table,
                                 activity_score_combined_table,
                                 crp_combined_table)

write.csv(all_exposures_gad_score, "Outputs/all_exposures_gad_score.csv")



# -----------------------------------------------------#
### Lifetime GAD diagnosis
# -----------------------------------------------------#
## 


# IL6
uv_model <- glm(formula = gad_diagnosis ~ il6_sd_trans, 
                family = "binomial", data = joined_table)

mv_model <- glm(formula = gad_diagnosis ~ 
                  il6_sd_trans + age_at_assessment_0 + sex + bmi + 
                  townsend_deprivation + alcohol_intake_frequency + 
                  smoking_status +  
                  biobank_centre, 
                family = "binomial", data = joined_table)

uv_model <- broom::tidy(uv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "il6_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "il6_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

il6_combined_table <- merge(uv_model, mv_model)


# IL6R
uv_model <- glm(formula = gad_diagnosis ~ il6r_sd_trans, 
                family = "binomial", data = joined_table)

mv_model <- glm(formula = gad_diagnosis ~ 
                  il6r_sd_trans + age_at_assessment_0 + sex + bmi + 
                  townsend_deprivation + alcohol_intake_frequency + 
                  smoking_status + 
                  biobank_centre, 
                family = "binomial", data = joined_table)

uv_model <- broom::tidy(uv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "il6r_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "il6r_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

il6r_combined_table <- merge(uv_model, mv_model)

# IL6ST
uv_model <- glm(formula = gad_diagnosis ~ il6st_sd_trans, 
                family = "binomial", data = joined_table)

mv_model <- glm(formula = gad_diagnosis ~ 
                  il6st_sd_trans + age_at_assessment_0 + sex + bmi + 
                  townsend_deprivation + alcohol_intake_frequency + 
                  smoking_status + 
                  biobank_centre, 
                family = "binomial", data = joined_table)

uv_model <- broom::tidy(uv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "il6st_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "il6st_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

il6st_combined_table <- merge(uv_model, mv_model)

# IL6 activity score
uv_model <- glm(formula = gad_diagnosis ~ il6_activity_sd_trans, 
                family = "binomial", data = joined_table)

mv_model <- glm(formula = gad_diagnosis ~ 
                  il6_activity_sd_trans + age_at_assessment_0 + sex + bmi + 
                  townsend_deprivation + alcohol_intake_frequency + 
                  smoking_status + 
                  biobank_centre, 
                family = "binomial", data = joined_table)

uv_model <- broom::tidy(uv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "il6_activity_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "il6_activity_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

il6_activity_combined_table <- merge(uv_model, mv_model)


# Activity score including substitution step
uv_model <- glm(formula = gad_diagnosis ~ activity_score_trans, 
                family = "binomial", data = joined_table)

mv_model <- glm(formula = gad_diagnosis ~ 
                  activity_score_trans + age_at_assessment_0 + sex + bmi + 
                  townsend_deprivation + alcohol_intake_frequency + 
                  smoking_status +  
                  biobank_centre, 
                family = "binomial", data = joined_table)

uv_model <- broom::tidy(uv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "activity_score_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "activity_score_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

activity_score_combined_table <- merge(uv_model, mv_model)



# CRP
uv_model <- glm(formula = gad_diagnosis ~ crp_sd_trans, 
                family = "binomial", data = joined_table)

mv_model <- glm(formula = gad_diagnosis ~ 
                  crp_sd_trans + age_at_assessment_0 + sex + bmi + 
                  townsend_deprivation + alcohol_intake_frequency + 
                  smoking_status + 
                  biobank_centre, 
                family = "binomial", data = joined_table)

uv_model <- broom::tidy(uv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "crp_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model1 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model1)

mv_model <- broom::tidy(mv_model, exp = TRUE, conf.int = TRUE) %>%
  filter(term == "crp_sd_trans") %>% 
  # round to 2 decimal places
  mutate(across(where(is.numeric), round, digits = 2)) %>%
  mutate(model2 = paste0(estimate, " [", conf.low, " - ", conf.high, "]")) %>%
  select(term, model2)

crp_combined_table <- merge(uv_model, mv_model)


# Combine all exposures
all_exposures_gad_binary <- rbind(il6_combined_table,
                                  il6r_combined_table,
                                  il6st_combined_table,
                                  il6_activity_combined_table,
                                  activity_score_combined_table,
                                  crp_combined_table)

write.csv(all_exposures_gad_binary, "Outputs/all_exposures_gad_binary.csv")
