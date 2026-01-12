#Figure 2
rm(list = ls())

library(dplyr)
library(data.table)
library(lme4)
library(lmerTest)
library(rlang)
library(ggplot2)


baseline_mri <- read.csv("/vf/users/MRPAD/Joe/ADNI_MB_DTI/AAIC_script/baseline_mri.csv", stringsAsFactors = FALSE)
baseline_amyloid <- read.csv("/vf/users/MRPAD/Joe/ADNI_MB_DTI/AAIC_script/baseline_amyloid.csv", stringsAsFactors = FALSE)
baseline_tau <- read.csv("/vf/users/MRPAD/Joe/ADNI_MB_DTI/AAIC_script/baseline_tau.csv", stringsAsFactors = FALSE)


feature <- "Deperp_wb"
baseline_mri$Age_c70 <- baseline_mri$Age - 70
baseline_mri$Sex <- factor(baseline_mri$Sex)
baseline_mri$Sex <- relevel(baseline_mri$Sex, ref = "M")
baseline_mri$Group <- factor(baseline_mri$Group)
baseline_mri$Group <- relevel(baseline_mri$Group, ref = "CN")
# 
feature <- "CENTILOIDS"
baseline_amyloid$Age_c70 <- baseline_amyloid$Age - 70
baseline_amyloid$Sex <- factor(baseline_amyloid$Sex)
baseline_amyloid$Sex <- relevel(baseline_amyloid$Sex, ref = "M")
baseline_amyloid$Group <- factor(baseline_amyloid$Group)
baseline_amyloid$Group <- relevel(baseline_amyloid$Group, ref = "CN")

feature <- "META_TEMPORAL_SUVR"
baseline_tau$Age_c70 <- baseline_tau$Age - 70
baseline_tau$Sex <- factor(baseline_tau$Sex)
baseline_tau$Sex <- relevel(baseline_tau$Sex, ref = "M")
baseline_tau$Group <- factor(baseline_tau$Group)
baseline_tau$Group <- relevel(baseline_tau$Group, ref = "CN")

fit1 <- lm(
  as.formula(
    paste0(feature, "_z ~ Age_c70 + Group + Sex")
  ),
  data = baseline_mri
)

ggplot(
  baseline_mri,
  aes(x = Age, y = .data[[paste0(feature, "_z")]], color = Group)
) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE) +
  scale_color_manual(
    values = c(
      "CI" = "red",
      "CN" = "blue"
    )
  ) +
  labs(
    x = "Age",
    y = "Deave (z-score)",
    color = "Group",
    title = ""
  ) +
  theme_bw()

summary(fit1)




#Figure 3

cog_final <- read.csv("/vf/users/MRPAD/Joe/ADNI_MB_DTI/AAIC_script/cognition.csv", stringsAsFactors = FALSE)
joint <- cog_final %>%
  left_join(select(baseline_mri, ID, Deave_wb_z, Deperp_wb_z), by = "ID") %>%
  left_join(select(baseline_amyloid, ID, CENTILOIDS_z), by = "ID") %>%
  left_join(select(baseline_tau, ID, META_TEMPORAL_SUVR_z), by = "ID") %>%
  mutate(
    Sex   = factor(Sex, levels = c("M","F")),
    Group = factor(Group, levels = c("CN","CI"))
  )


feature <- "CENTILOIDS"   # e.g. "Depar_wb", "Deave_wb" "Deperp_wb", "CENTILOIDS", "META_TEMPORAL_SUVR"

feature_scaled <- paste0(feature, "_z")

############################################################
# 1. CLEAN DATA
############################################################

joint_clean <- joint %>%
  filter(
    !is.na(Group),
    is.finite(time_from_mri),
    is.finite(CogScore),
    is.finite(.data[[feature_scaled]])
  )

############################################################
# 3. FIT MODEL (DYNAMIC FORMULA)
############################################################

model_formula <- as.formula(
  paste0(
    "CogScore ~ Age + Sex + ",
    "Group * time_from_mri * ", feature_scaled,
    " + (1 | ID)"
  )
)
model <- lmer(
  model_formula,
  data = joint_clean,
  REML = FALSE
)

summary(model)

############################################################
# 4. FEATURE QUARTILES
############################################################

qs <- quantile(joint_clean[[feature_scaled]],
               probs = c(0.25, 0.5, 0.75),
               na.rm = TRUE)

############################################################
# 5. PREDICTION GRID
############################################################

newdat <- expand.grid(
  time_from_mri = seq(
    min(joint_clean$time_from_mri, na.rm = TRUE),
    max(joint_clean$time_from_mri, na.rm = TRUE),
    length.out = 200
  ),
  Group = levels(joint_clean$Group),
  Age = mean(joint_clean$Age, na.rm = TRUE),
  Sex = levels(joint_clean$Sex)[1],
  quartile = names(qs)
)

# Map quartile values
newdat[[feature_scaled]] <- qs[newdat$quartile]

# Scale feature using training mean/sd
# newdat[[feature_scaled]] <-
#   (newdat[[feature]] - feature_mean) / feature_sd

############################################################
# 6. PREDICTION
############################################################

pred <- predict(model, newdata = newdat, re.form = NA, se.fit = TRUE)

newdat$pred  <- pred$fit
newdat$lower <- newdat$pred - 1.96 * pred$se.fit
newdat$upper <- newdat$pred + 1.96 * pred$se.fit

############################################################
# 7. PLOT
############################################################

ggplot() +
  geom_point(
    data = joint_clean,
    aes(x = time_from_mri, y = CogScore),
    alpha = 0.25,
    color = "grey60"
  ) +
  geom_ribbon(
    data = newdat,
    aes(
      x = time_from_mri,
      ymin = lower,
      ymax = upper,
      fill = quartile
    ),
    alpha = 0.20,
    color = NA
  ) +
  geom_line(
    data = newdat,
    aes(
      x = time_from_mri,
      y = pred,
      color = quartile
    ),
    linewidth = 1.2
  ) +
  facet_wrap(~ Group) +
  scale_color_manual(
    values = c("25%" = "green", "50%" = "blue", "75%" = "red")
  ) +
  scale_fill_manual(
    values = c("25%" = "green", "50%" = "blue", "75%" = "red")
  ) +
  labs(
    x = "Years from baseline MRI",
    y = "Predicted CDRSB",
    title = paste0(
      "MRI-Anchored Cognitive Trajectories by Baseline Feature: ",
      feature
    ),
    color = " Tertiles",
    fill  = " Tertiles"
  ) +
  ylim(-0.5,7.5) + #CDRSB
  theme_minimal(base_size = 14)

