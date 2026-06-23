# =============================================================================
# NHANES Lifestyle Score & Cardiovascular Risk
# Authors: Shobana & Nikitha
# =============================================================================
#
# WHAT IS THIS STUDY?
#   We want to know: do people who sleep well, move more, and eat better
#   have lower blood pressure and cholesterol?
#
#   Instead of looking at sleep, activity, and diet separately, we combine
#   them into a single "lifestyle score" (0 to 3 points) and see how that
#   score relates to heart health markers.
#
# WHERE DOES THE DATA COME FROM?
#   NHANES = National Health and Nutrition Examination Survey
#   Run by the CDC. Every 2 years, they survey thousands of Americans —
#   measuring blood pressure, doing blood tests, asking about sleep and diet.
#   Because of HOW they sample people, the results represent ALL U.S. adults.
# =============================================================================


# -----------------------------------------------------------------------------
# SECTION 1: PACKAGES
# -----------------------------------------------------------------------------

install.packages("nhanesA")
install.packages("survey")
install.packages("tidyverse")
install.packages("ggplot2")
install.packages("gtsummary")

library(nhanesA)
library(survey)
library(tidyverse)
library(ggplot2)
library(gtsummary)


# -----------------------------------------------------------------------------
# SECTION 2: DOWNLOAD THE DATA FROM NHANES
# -----------------------------------------------------------------------------

# === CYCLE 1: 2017-2018 (suffix _J) ===
demo_J  <- nhanes("DEMO_J")
sleep_J <- nhanes("SLQ_J")
pa_J    <- nhanes("PAQ_J")
bp_J    <- nhanes("BPX_J")
chol_J  <- nhanes("TCHOL_J")
diet_J  <- nhanes("DR1TOT_J")
bmi_J   <- nhanes("BMX_J")
smk_J   <- nhanes("SMQ_J")
bpq_J   <- nhanes("BPQ_J")

# === CYCLE 2: 2019-2020 pre-pandemic (suffix _L) ===
demo_L  <- nhanes("DEMO_L")
sleep_L <- nhanes("SLQ_L")
pa_L    <- nhanes("PAQ_L")
bp_L    <- nhanes("BPXO_L")
chol_L  <- nhanes("TCHOL_L")
diet_L  <- nhanes("DR1TOT_L")
bmi_L   <- nhanes("BMX_L")
smk_L   <- nhanes("SMQ_L")
bpq_L   <- nhanes("BPQ_L")

# Harmonize medication variable names across cycles
bpq_J <- bpq_J %>% rename(chol_meds = BPQ100D, bp_meds = BPQ050A)
bpq_L <- bpq_L %>% rename(chol_meds = BPQ101D, bp_meds = BPQ150)


# -----------------------------------------------------------------------------
# SECTION 3: MERGE THE TABLES TOGETHER
# -----------------------------------------------------------------------------

merge_cycle <- function(demo, sleep, pa, bp, chol, diet, bmi, smk, bpq, bp_sbp_var) {
  demo %>%
    left_join(select(sleep, SEQN, SLD012),           by = "SEQN") %>%
    left_join(select(pa,    SEQN, PAD680),             by = "SEQN") %>%
    left_join(select(bp,    SEQN, all_of(bp_sbp_var)), by = "SEQN") %>%
    left_join(select(chol,  SEQN, LBXTC),              by = "SEQN") %>%
    left_join(select(diet,  SEQN, DR1TKCAL, DR1TFIBE, DR1TSFAT, DR1TSUGR),
              by = "SEQN") %>%
    left_join(select(bmi,   SEQN, BMXBMI),             by = "SEQN") %>%
    left_join(select(smk,   SEQN, SMQ020),             by = "SEQN") %>%
    left_join(select(bpq,   SEQN, chol_meds, bp_meds), by = "SEQN") %>%
    rename(SBP = all_of(bp_sbp_var))
}

# Run the function for each cycle
df_J <- merge_cycle(demo_J, sleep_J, pa_J, bp_J, chol_J, diet_J, bmi_J, smk_J, bpq_J, "BPXSY1")
df_L <- merge_cycle(demo_L, sleep_L, pa_L, bp_L, chol_L, diet_L, bmi_L, smk_L, bpq_L, "BPXOSY2")

# Divide weights for 4-year combined analysis
df_J <- df_J %>% mutate(WTMEC4YR = WTMEC2YR / 2)
df_L <- df_L %>% mutate(WTMEC4YR = WTMEC2YR / 2)
df_J <- df_J %>% select(-DMDHHSIZ)
df_L <- df_L %>% select(-DMDHHSIZ)

# Stack cycles
df_all <- bind_rows(df_J, df_L)
nrow(df_all)


# =============================================================================
# PRIMARY ANALYSIS: Full sample (no medication exclusions)
# =============================================================================

# -----------------------------------------------------------------------------
# SECTION 4: FILTER & CLEAN THE DATA
# -----------------------------------------------------------------------------

df <- df_all %>%
  filter(RIDAGEYR >= 18 & RIDAGEYR <= 65) %>%
  filter(!is.na(SBP)) %>%
  filter(!is.na(LBXTC)) %>%
  filter(!is.na(BMXBMI)) %>%
  filter(WTMEC4YR > 0) %>%
  mutate(
    sex = factor(RIAGENDR,
                 levels = c("Male", "Female")),
    
    age_group = cut(as.numeric(RIDAGEYR),
                    breaks = c(17, 35, 50, 65),
                    labels = c("18–35", "36–50", "51–65"),
                    right  = TRUE),
    
    smoker = factor(
      ifelse(SMQ020 == "Yes", "Ever", "Never"),
      levels = c("Never", "Ever")
    ),
    
    race_eth = factor(RIDRETH3)
  )

# Verify
table(df$sex,      useNA = "always")
table(df$smoker,   useNA = "always")
table(df$race_eth, useNA = "always")
nrow(df)
summary(df[, c("SBP", "LBXTC", "BMXBMI", "SLD012", "PAD680")])


# -----------------------------------------------------------------------------
# SECTION 5: BUILD THE COMPOSITE LIFESTYLE SCORE
# -----------------------------------------------------------------------------

df <- df %>%
  mutate(
    sleep_score = case_when(
      SLD012 >= 7 & SLD012 <= 9 ~ 1,
      is.na(SLD012)              ~ NA_real_,
      TRUE                        ~ 0
    ),
    
    pa_score = case_when(
      PAD680 >= 7777     ~ NA_real_,
      PAD680 <= 360      ~ 1,
      is.na(PAD680)      ~ NA_real_,
      TRUE               ~ 0
    ),
    
    diet_score = case_when(
      DR1TFIBE >= 15 & DR1TSFAT <= 22        ~ 1,
      is.na(DR1TFIBE) | is.na(DR1TSFAT)      ~ NA_real_,
      TRUE                                    ~ 0
    ),
    
    lifestyle_score = sleep_score + pa_score + diet_score,
    
    lifestyle_cat = factor(lifestyle_score,
                           levels = c(0, 1, 2, 3),
                           labels = c("0 – Poor", "1", "2", "3 – Optimal"))
  ) %>%
  filter(!is.na(lifestyle_score))

# Sanity checks
table(df$lifestyle_score)
mean(df$sleep_score, na.rm = TRUE) * 100
mean(df$pa_score,    na.rm = TRUE) * 100
mean(df$diet_score,  na.rm = TRUE) * 100


# -----------------------------------------------------------------------------
# SECTION 6: SET UP THE SURVEY DESIGN
# -----------------------------------------------------------------------------

nhanes_design <- svydesign(
  id      = ~SDMVPSU,
  strata  = ~SDMVSTRA,
  weights = ~WTMEC4YR,
  nest    = TRUE,
  data    = df
)


# -----------------------------------------------------------------------------
# SECTION 7: TABLE 1 — SAMPLE CHARACTERISTICS
# -----------------------------------------------------------------------------

my_table1 <- df %>%
  select(
    age_group, sex, race_eth, BMXBMI, smoker,
    sleep_score, pa_score, diet_score, lifestyle_score,
    lifestyle_cat,
    SBP, LBXTC
  ) %>%
  tbl_summary(
    by = lifestyle_cat,
    statistic = list(
      all_continuous()  ~ "{mean} ({sd})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    label = list(
      age_group       ~ "Age Group",
      sex             ~ "Sex",
      race_eth        ~ "Race/Ethnicity",
      BMXBMI          ~ "BMI (kg/m²)",
      smoker          ~ "Smoking Status",
      SBP             ~ "Systolic Blood Pressure (mmHg)",
      LBXTC           ~ "Total Cholesterol (mg/dL)",
      lifestyle_score ~ "Composite Lifestyle Score"
    ),
    missing = "no"
  ) %>%
  add_overall() %>%
  bold_labels()

my_table1


# -----------------------------------------------------------------------------
# SECTION 8: PRIMARY REGRESSION MODELS
# -----------------------------------------------------------------------------

# --- MODEL 1: Does lifestyle score predict systolic blood pressure? ---
model_sbp <- svyglm(
  SBP ~ lifestyle_score + RIDAGEYR + sex + BMXBMI + smoker,
  design = nhanes_design,
  family = gaussian()
)
summary(model_sbp)

# --- MODEL 2: Does lifestyle score predict total cholesterol? ---
model_chol <- svyglm(
  LBXTC ~ lifestyle_score + RIDAGEYR + sex + BMXBMI + smoker,
  design = nhanes_design,
  family = gaussian()
)
summary(model_chol)

# --- MODEL 3: Does the SBP effect differ by sex? ---
model_sex_bp <- svyglm(
  SBP ~ lifestyle_score * sex + RIDAGEYR + BMXBMI + smoker,
  design = nhanes_design,
  family = gaussian()
)
summary(model_sex_bp)

# --- MODEL 4: Does the cholesterol effect differ by sex? ---
model_sex_chol <- svyglm(
  LBXTC ~ lifestyle_score * sex + RIDAGEYR + BMXBMI + smoker,
  design = nhanes_design,
  family = gaussian()
)
summary(model_sex_chol)

# --- MODEL 5: Does the SBP effect differ by age group? ---
model_age_bp <- svyglm(
  SBP ~ lifestyle_score * age_group + sex + BMXBMI + smoker,
  design = nhanes_design,
  family = gaussian()
)
summary(model_age_bp)

# --- MODEL 6: Does the cholesterol effect differ by age group? ---
model_age_chol <- svyglm(
  LBXTC ~ lifestyle_score * age_group + sex + BMXBMI + smoker,
  design = nhanes_design,
  family = gaussian()
)
summary(model_age_chol)

# Pull out clean coefficient tables
coef_sbp  <- broom::tidy(model_sbp,  conf.int = TRUE)
coef_chol <- broom::tidy(model_chol, conf.int = TRUE)
print(coef_sbp)
print(coef_chol)

# Individual component models for SBP
model_sleep_sbp <- svyglm(
  SBP ~ sleep_score + RIDAGEYR + sex + BMXBMI + smoker,
  design = nhanes_design, family = gaussian()
)
summary(model_sleep_sbp)

model_pa_sbp <- svyglm(
  SBP ~ pa_score + RIDAGEYR + sex + BMXBMI + smoker,
  design = nhanes_design, family = gaussian()
)
summary(model_pa_sbp)

model_diet_sbp <- svyglm(
  SBP ~ diet_score + RIDAGEYR + sex + BMXBMI + smoker,
  design = nhanes_design, family = gaussian()
)
summary(model_diet_sbp)

# Individual component models for cholesterol
model_sleep_chol <- svyglm(
  LBXTC ~ sleep_score + RIDAGEYR + sex + BMXBMI + smoker,
  design = nhanes_design, family = gaussian()
)
summary(model_sleep_chol)

model_pa_chol <- svyglm(
  LBXTC ~ pa_score + RIDAGEYR + sex + BMXBMI + smoker,
  design = nhanes_design, family = gaussian()
)
summary(model_pa_chol)

model_diet_chol <- svyglm(
  LBXTC ~ diet_score + RIDAGEYR + sex + BMXBMI + smoker,
  design = nhanes_design, family = gaussian()
)
summary(model_diet_chol)



# =============================================================================
# SENSITIVITY ANALYSIS: Excluding medication users
# This section repeats the main models after removing participants
# currently taking BP or cholesterol medications.
# =============================================================================

df_nomed <- df %>%
  filter(is.na(chol_meds) | chol_meds != "Yes") %>%
  filter(is.na(bp_meds) | bp_meds != "Yes")

nrow(df_nomed)

nhanes_design_nomed <- svydesign(
  id      = ~SDMVPSU,
  strata  = ~SDMVSTRA,
  weights = ~WTMEC4YR,
  nest    = TRUE,
  data    = df_nomed
)

# Sensitivity Model 1: SBP without medication users
sens_sbp <- svyglm(
  SBP ~ lifestyle_score + RIDAGEYR + sex + BMXBMI + smoker,
  design = nhanes_design_nomed,
  family = gaussian()
)
summary(sens_sbp)

# Sensitivity Model 2: Cholesterol without medication users
sens_chol <- svyglm(
  LBXTC ~ lifestyle_score + RIDAGEYR + sex + BMXBMI + smoker,
  design = nhanes_design_nomed,
  family = gaussian()
)
summary(sens_chol)

# Sensitivity Model 3: Cholesterol x age without medication users
sens_age_chol <- svyglm(
  LBXTC ~ lifestyle_score * age_group + sex + BMXBMI + smoker,
  design = nhanes_design_nomed,
  family = gaussian()
)
summary(sens_age_chol)

model_sleep_chol_nomed <- svyglm(
  LBXTC ~ sleep_score + RIDAGEYR + sex + BMXBMI + smoker,
  design = nhanes_design_nomed, family = gaussian()
)
summary(model_sleep_chol_nomed)

model_pa_chol_nomed <- svyglm(
  LBXTC ~ pa_score + RIDAGEYR + sex + BMXBMI + smoker,
  design = nhanes_design_nomed, family = gaussian()
)
summary(model_pa_chol_nomed)

model_diet_chol_nomed <- svyglm(
  LBXTC ~ diet_score + RIDAGEYR + sex + BMXBMI + smoker,
  design = nhanes_design_nomed, family = gaussian()
)
summary(model_diet_chol_nomed)

# Compare primary vs sensitivity cholesterol coefficients
cat("\n=== PRIMARY vs SENSITIVITY COMPARISON ===\n")
cat("Primary cholesterol β:    ", coef(model_chol)["lifestyle_score"], "\n")
cat("Sensitivity cholesterol β:", coef(sens_chol)["lifestyle_score"], "\n")
cat("Primary SBP β:            ", coef(model_sbp)["lifestyle_score"], "\n")
cat("Sensitivity SBP β:        ", coef(sens_sbp)["lifestyle_score"], "\n")


# -----------------------------------------------------------------------------
# SECTION 9: FIGURES
# -----------------------------------------------------------------------------

theme_paper <- theme_minimal(base_size = 13) +
  theme(
    legend.position  = "bottom",
    plot.title       = element_text(face = "bold"),
    plot.caption     = element_text(color = "gray50", size = 9)
  )

# --- FIGURE 1: Boxplot of Systolic BP by Lifestyle Score ---
fig1 <- ggplot(df, aes(x = lifestyle_cat, y = SBP, fill = lifestyle_cat)) +
  geom_boxplot(outlier.alpha = 0.3, width = 0.5) +
  scale_fill_brewer(palette = "Blues") +
  labs(
    title   = "Systolic Blood Pressure by Composite Lifestyle Score",
    x       = "Lifestyle Score Category",
    y       = "Systolic Blood Pressure (mmHg)",
    fill    = "Lifestyle Score",
    caption = "Source: NHANES 2017–2020 Pre-Pandemic"
  ) +
  theme_paper
fig1

# --- FIGURE 2: Cholesterol by Lifestyle Score, Split by Sex ---
fig2 <- ggplot(df, aes(x = lifestyle_cat, y = LBXTC, fill = lifestyle_cat)) +
  geom_boxplot(outlier.alpha = 0.3, width = 0.5) +
  facet_wrap(~sex) +
  scale_fill_brewer(palette = "Greens") +
  labs(
    title   = "Total Cholesterol by Lifestyle Score, Stratified by Sex",
    x       = "Lifestyle Score Category",
    y       = "Total Cholesterol (mg/dL)",
    fill    = "Lifestyle Score",
    caption = "Source: NHANES 2017–2020 Pre-Pandemic"
  ) +
  theme_paper
fig2

# --- FIGURE 3: Mean SBP by Lifestyle Score & Age Group ---
df_summary <- df %>%
  filter(!is.na(age_group)) %>%
  group_by(lifestyle_cat, age_group) %>%
  summarise(
    mean_sbp = mean(SBP, na.rm = TRUE),
    se_sbp   = sd(SBP, na.rm = TRUE) / sqrt(n()),
    .groups  = "drop"
  )

fig3 <- ggplot(df_summary,
               aes(x = lifestyle_cat, y = mean_sbp,
                   color = age_group, group = age_group)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = mean_sbp - se_sbp, ymax = mean_sbp + se_sbp),
    width = 0.15
  ) +
  scale_color_brewer(palette = "Set2") +
  labs(
    title   = "Mean Systolic BP by Lifestyle Score and Age Group",
    x       = "Lifestyle Score Category",
    y       = "Mean Systolic Blood Pressure (mmHg)",
    color   = "Age Group",
    caption = "Error bars = ±1 SE. Source: NHANES 2017–2020 Pre-Pandemic"
  ) +
  theme_paper
fig3

# --- FIGURE 4: What % of people met each lifestyle component? ---
df_components <- df %>%
  summarise(
    Sleep    = mean(sleep_score, na.rm = TRUE),
    Activity = mean(pa_score,    na.rm = TRUE),
    Diet     = mean(diet_score,  na.rm = TRUE)
  ) %>%
  pivot_longer(everything(), names_to = "Component", values_to = "Proportion")

fig4 <- ggplot(df_components, aes(x = Component, y = Proportion, fill = Component)) +
  geom_col(width = 0.5) +
  scale_fill_brewer(palette = "Pastel1") +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(
    title   = "Proportion of Sample Meeting Each Lifestyle Component",
    x       = NULL,
    y       = "Proportion of Sample (%)",
    caption = "Source: NHANES 2017–2020 Pre-Pandemic"
  ) +
  theme_paper +
  theme(legend.position = "none")
fig4


# -----------------------------------------------------------------------------
# SECTION 10: SAVE FIGURES
# -----------------------------------------------------------------------------

ggsave("fig1_sbp_by_lifestyle.png",  fig1, width = 7, height = 5, dpi = 300)
ggsave("fig2_chol_by_sex.png",       fig2, width = 9, height = 5, dpi = 300)
ggsave("fig3_sbp_age_group.png",     fig3, width = 8, height = 5, dpi = 300)
ggsave("fig4_component_bars.png",    fig4, width = 6, height = 4, dpi = 300)

message("✓ All figures saved. Analysis complete!")

range(demo_L$RIDAGEYR, na.rm = TRUE)
nrow(demo_L)
# Also check if SDDSRVYR exists — it tells you the cycle number
table(demo_L$SDDSRVYR)
