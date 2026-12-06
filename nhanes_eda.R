# =============================================================
# EDA: NHANES 2009-2012 (clean extract) -- diabetes, BP, BMI, etc.
# Columns: id, sbp, dbp, age, bmi, income_poverty_ratio, total_chol,
#          sleep_hrs, sex, race, education, smoker, phys_active, diabetes
# =============================================================
# install.packages(c("tidyverse","skimr","corrplot","mgcv","broom","pROC"))
library(tidyverse)
library(skimr)
library(corrplot)
library(mgcv)
library(broom)

theme_set(theme_minimal(base_size = 12))

# ---- 1. Load & types ------------------------------------------------------
nh <- read_csv("NHANES_2009_2012_GAM_clean.csv", show_col_types = FALSE) |>
  mutate(
    sex         = factor(sex),
    race        = factor(race, levels = c("White","Black","Hispanic","Mexican","Other")),
    education   = factor(education,
                         levels = c("8th Grade","9 - 11th Grade","High School",
                                    "Some College","College Grad")),
    smoker      = factor(smoker, levels = c("No","Yes")),
    phys_active = factor(phys_active, levels = c("No","Yes")),
    diabetes    = factor(diabetes, levels = c("No","Yes")),
    diab01      = as.integer(diabetes == "Yes")
  )

num_vars <- c("sbp","dbp","age","bmi","income_poverty_ratio","total_chol","sleep_hrs")

# ---- 2. Structure, missingness, duplicates -------------------------------
glimpse(nh)
skim(nh)
sum(is.na(nh)); sum(duplicated(nh$id))

# Top-/bottom-coding and odd values worth knowing about
nh |> summarise(
  pct_income_at_5   = mean(income_poverty_ratio == 5),   # top-coded at 5
  pct_age_at_80     = mean(age == 80),                   # top-coded at 80
  n_dbp_lt40        = sum(dbp < 40),                     # implausibly low
  n_bmi_gt50        = sum(bmi > 50),
  n_chol_gt9        = sum(total_chol > 9),
  n_sbp_gt200       = sum(sbp > 200)
)

# ---- 3. Univariate distributions -----------------------------------------
nh |>
  pivot_longer(all_of(num_vars)) |>
  ggplot(aes(value)) +
  geom_histogram(bins = 40, fill = "steelblue", colour = "white") +
  facet_wrap(~name, scales = "free") +
  labs(title = "Distributions of numeric variables")

nh |>
  select(sex, race, education, smoker, phys_active, diabetes) |>
  pivot_longer(everything()) |>
  count(name, value) |>
  group_by(name) |> mutate(pct = n / sum(n)) |>
  ggplot(aes(pct, reorder(value, pct))) +
  geom_col(fill = "steelblue") +
  facet_wrap(~name, scales = "free_y") +
  scale_x_continuous(labels = scales::percent) +
  labs(title = "Categorical variables", x = NULL, y = NULL)

# Sleep is integer-valued -> look at it as counts
count(nh, sleep_hrs)

# ---- 4. Correlations ------------------------------------------------------
cor_mat <- cor(nh[num_vars], method = "spearman")
round(cor_mat, 2)
corrplot(cor_mat, method = "color", type = "upper", addCoef.col = "black",
         tl.col = "black", number.cex = 0.7)

# ---- 5. Diabetes prevalence by predictor ---------------------------------
prev <- function(data, var) {
  data |>
    group_by({{ var }}) |>
    summarise(n = n(), prevalence = mean(diab01), .groups = "drop")
}

nh <- nh |>
  mutate(
    age_grp   = cut(age, c(17,29,39,49,59,69,80)),
    bmi_grp   = cut(bmi, c(0,18.5,25,30,35,40,Inf),
                    labels = c("<18.5","18.5-25","25-30","30-35","35-40","40+")),
    inc_grp   = cut(income_poverty_ratio, c(-Inf,1,2,3,4,Inf),
                    labels = c("<1","1-2","2-3","3-4","4-5")),
    sleep_grp = cut(sleep_hrs, c(0,5,6,7,8,Inf),
                    labels = c("<=5","6","7","8","9+"))
  )

prev(nh, age_grp); prev(nh, bmi_grp); prev(nh, inc_grp); prev(nh, sleep_grp)
prev(nh, race); prev(nh, education); prev(nh, smoker); prev(nh, phys_active)

nh |>
  pivot_longer(c(age_grp, bmi_grp, inc_grp, sleep_grp, race, education,
                 smoker, phys_active, sex),
               names_to = "var", values_to = "level") |>
  group_by(var, level) |>
  summarise(prev = mean(diab01), n = n(), .groups = "drop") |>
  ggplot(aes(level, prev)) +
  geom_col(fill = "firebrick") +
  facet_wrap(~var, scales = "free_x") +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Diabetes prevalence by group", x = NULL, y = "Prevalence") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# ---- 6. Numeric predictors by diabetes status ----------------------------
nh |>
  pivot_longer(all_of(num_vars)) |>
  ggplot(aes(diabetes, value, fill = diabetes)) +
  geom_boxplot(show.legend = FALSE) +
  facet_wrap(~name, scales = "free_y") +
  labs(title = "Numeric variables by diabetes status")

nh |> group_by(diabetes) |> summarise(across(all_of(num_vars), mean)) |> print()

# ---- 7. Interesting relationships ----------------------------------------
# (a) Blood pressure vs age by sex: SBP rises faster in women; lines cross ~60
ggplot(nh, aes(age, sbp, colour = sex)) +
  geom_point(alpha = .08) + geom_smooth(method = "gam", formula = y ~ s(x)) +
  labs(title = "Systolic BP vs age, by sex")

# (b) DBP is NOT monotone with age: peaks ~50s then falls (stiffening arteries)
ggplot(nh, aes(age, dbp)) +
  geom_point(alpha = .08) + geom_smooth(method = "gam", formula = y ~ s(x)) +
  labs(title = "Diastolic BP vs age")

# (c) Total cholesterol vs age: rises to ~50s then falls
ggplot(nh, aes(age, total_chol)) +
  geom_point(alpha = .08) + geom_smooth(method = "gam", formula = y ~ s(x)) +
  labs(title = "Total cholesterol vs age")

# (d) Diabetes vs BMI, split by physical activity
nh |>
  group_by(bmi_grp, phys_active) |>
  summarise(prev = mean(diab01), n = n(), .groups = "drop") |>
  ggplot(aes(bmi_grp, prev, fill = phys_active)) +
  geom_col(position = "dodge") +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Diabetes prevalence by BMI and physical activity")

# (e) Socioeconomic gradient: education <-> income <-> activity <-> smoking
nh |> group_by(education) |>
  summarise(income = mean(income_poverty_ratio),
            pct_active = mean(phys_active == "Yes"),
            pct_smoker = mean(smoker == "Yes"),
            mean_bmi   = mean(bmi),
            diabetes   = mean(diab01))

# (f) Sleep: possible U-shape with diabetes
nh |> group_by(sleep_hrs) |>
  summarise(n = n(), prev = mean(diab01)) |>
  filter(n >= 30) |>
  ggplot(aes(sleep_hrs, prev)) + geom_line() + geom_point(aes(size = n)) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Diabetes prevalence by sleep hours (n >= 30)")

# ---- 8. Quick multivariable check (logistic + GAM) ------------------------
fit_glm <- glm(diab01 ~ age + bmi + income_poverty_ratio + total_chol +
                 sleep_hrs + sbp + dbp + sex + race + smoker +
                 phys_active + education,
               data = nh, family = binomial)
tidy(fit_glm, exponentiate = TRUE, conf.int = TRUE) |>
  mutate(across(where(is.numeric), ~ round(.x, 3))) |> print(n = Inf)

fit_gam <- gam(diab01 ~ s(age) + s(bmi) + s(income_poverty_ratio) +
                 s(total_chol) + s(sleep_hrs, k = 6) + s(sbp) +
                 sex + race + smoker + phys_active,
               data = nh, family = binomial, method = "REML")
summary(fit_gam)
plot(fit_gam, pages = 1, shade = TRUE, scale = 0)

AIC(fit_glm, fit_gam)

# ---- 9. Check outliers / influential points -------------------------------
nh |> filter(dbp < 40) |> select(id, sbp, dbp, age, diabetes) |> head(20)
nh |> filter(bmi > 50)  |> select(id, bmi, age, diabetes) |> head(20)
