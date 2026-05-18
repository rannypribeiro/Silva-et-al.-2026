###############################################
# 0. Working directory = folder of this script
###############################################
if (requireNamespace("rstudioapi", quietly = TRUE)) {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
}

###############################################
# 1. Load packages
###############################################
library(dplyr)
library(car)        # Levene's test
library(ggplot2)
library(ARTool)

###############################################
# 2. Load raw data
###############################################
df <- read.csv("molluscs combined WB monograph.csv",
               header = TRUE, sep = ",")

###############################################
# 3. Summaries on raw long data (optional)
###############################################

# 3.1 Fauna + Zone + Site + Month
sum_Fauna_Zone_Site_Month <- df %>%
  group_by(Fauna, Zone, Site, Month) %>%
  summarise(N_ind_total = sum(N.ind., na.rm = TRUE), .groups = "drop")

write.csv(sum_Fauna_Zone_Site_Month,
          "sum_Fauna_Zone_Site_Month.csv",
          row.names = FALSE)

# 3.2 Fauna + Zone + Month
sum_Fauna_Zone_Month <- df %>%
  group_by(Fauna, Zone, Month) %>%
  summarise(N_ind_total = sum(N.ind., na.rm = TRUE), .groups = "drop")

write.csv(sum_Fauna_Zone_Month,
          "sum_Fauna_Zone_Month.csv",
          row.names = FALSE)

# 3.3 Fauna + Zone + Site + Especie
sum_Fauna_Zone_Site_Species <- df %>%
  group_by(Fauna, Zone, Site, Especie) %>%
  summarise(N_ind_total = sum(N.ind., na.rm = TRUE), .groups = "drop")

write.csv(sum_Fauna_Zone_Site_Species,
          "sum_Fauna_Zone_Site_Especie.csv",
          row.names = FALSE)

# 3.4 Fauna + Zone + Site + Familia
sum_Fauna_Zone_Site_Family <- df %>%
  group_by(Fauna, Zone, Site, Familia) %>%
  summarise(N_ind_total = sum(N.ind., na.rm = TRUE), .groups = "drop")

write.csv(sum_Fauna_Zone_Site_Family,
          "sum_Fauna_Zone_Site_Familia.csv",
          row.names = FALSE)

# 3.5 Fauna + Month + Especie
sum_Fauna_Month_Species <- df %>%
  group_by(Fauna, Month, Especie) %>%
  summarise(N_ind_total = sum(N.ind., na.rm = TRUE), .groups = "drop")

write.csv(sum_Fauna_Month_Species,
          "sum_Fauna_Month_Especie.csv",
          row.names = FALSE)

# 3.6 Fauna + Month + Familia
sum_Fauna_Month_Family <- df %>%
  group_by(Fauna, Month, Familia) %>%
  summarise(N_ind_total = sum(N.ind., na.rm = TRUE), .groups = "drop")

write.csv(sum_Fauna_Month_Family,
          "sum_Fauna_Month_Familia.csv",
          row.names = FALSE)

###############################################
# 4. Create short dataset (df_short)
###############################################
df$Zone    <- as.factor(df$Zone)
df$Site    <- as.factor(df$Site)
df$Month   <- as.factor(df$Month)
df$Fauna   <- as.factor(df$Fauna)
df$Especie <- as.factor(df$Especie)

df_short <- df %>%
  group_by(Zone, Site, Month, Especie, Fauna) %>%
  summarise(Count = sum(N.ind., na.rm = TRUE), .groups = "drop")

write.csv(df_short,
          "short_dataset_Zone_Site_Month_Especie_Fauna.csv",
          row.names = FALSE)

###############################################
# 5. Set up df_short and theme
###############################################
df_short$Zone   <- as.factor(df_short$Zone)
df_short$Site   <- as.factor(df_short$Site)
df_short$Month  <- as.factor(df_short$Month)
df_short$Fauna  <- as.factor(df_short$Fauna)

big_fonts <- theme(
  text = element_text(size = 18),
  axis.title = element_text(size = 20),
  axis.text = element_text(size = 18),
  legend.title = element_text(size = 18),
  legend.text = element_text(size = 16),
  plot.title = element_text(size = 22, face = "bold")
)

###############################################
# 6. Normality & homogeneity
###############################################
lm_zs <- lm(Count ~ Zone * Site, data = df_short)

# Normality (Shapiro–Wilk on residuals)
residuals_zs <- residuals(lm_zs)
normality_test <- shapiro.test(residuals_zs)

print("===== Normality Test (Shapiro-Wilk) =====")
print(normality_test)

write.csv(
  data.frame(
    statistic = normality_test$statistic,
    pvalue    = normality_test$p.value
  ),
  "normality_Count_Shapiro.csv",
  row.names = FALSE
)

# Homogeneity (Levene’s test)
levene_test <- leveneTest(Count ~ Zone * Site, data = df_short)

print("===== Homogeneity Test (Levene’s Test) =====")
print(levene_test)

write.csv(as.data.frame(levene_test),
          "homogeneity_Count_Levene.csv")

# Diagnostic plots
pdf("QQplot_Count_residuals.pdf", colormodel = "gray")
qqnorm(residuals_zs)
qqline(residuals_zs)
dev.off()

pdf("Histogram_Count_residuals.pdf", colormodel = "gray")
hist(residuals_zs, breaks = 20, col = "gray80",
     main = "Residuals Histogram", xlab = "Residuals")
dev.off()

############################################################
# 7. ART MODELS (Zone, Site, Month, Fauna)
############################################################
library(ARTool)
library(dplyr)

df_art <- df_short
df_art$Zone   <- as.factor(df_art$Zone)
df_art$Site   <- as.factor(df_art$Site)
df_art$Month  <- as.factor(df_art$Month)
df_art$Fauna  <- as.factor(df_art$Fauna)

# Helper to convert anova() output to a tidy data frame
extract_anova <- function(anova_obj, model_label) {
  tab <- as.data.frame(anova_obj)
  tab$Term <- rownames(tab)
  tab$Model <- model_label
  tab %>%
    dplyr::select(Model, Term, dplyr::everything())
}

# ----------------- MODEL 1: Count ~ Zone ------------------
model_zone <- art(Count ~ Zone, data = df_art)
anova_zone <- anova(model_zone)
print("=== ART ANOVA: Count ~ Zone ===")
print(anova_zone)
write.csv(anova_zone, "ART_Model_Zone.csv", row.names = FALSE)
posthoc_zone <- art.con(model_zone, "Zone")
write.csv(summary(posthoc_zone),
          "ART_Model_Zone_posthoc.csv")

# ----------------- MODEL 2: Count ~ Site ------------------
model_site <- art(Count ~ Site, data = df_art)
anova_site <- anova(model_site)
print("=== ART ANOVA: Count ~ Site ===")
print(anova_site)
write.csv(anova_site, "ART_Model_Site.csv", row.names = FALSE)
posthoc_site <- art.con(model_site, "Site")
write.csv(summary(posthoc_site),
          "ART_Model_Site_posthoc.csv")

# ----------------- MODEL 3: Count ~ Month -----------------
model_month <- art(Count ~ Month, data = df_art)
anova_month <- anova(model_month)
print("=== ART ANOVA: Count ~ Month ===")
print(anova_month)
write.csv(anova_month, "ART_Model_Month.csv", row.names = FALSE)
posthoc_month <- art.con(model_month, "Month")
write.csv(summary(posthoc_month),
          "ART_Model_Month_posthoc.csv")

############################################################
# COMBINE ALL ANOVA TABLES INTO ONE SUMMARY CSV
############################################################
all_models_anova <- bind_rows(
  extract_anova(anova_zone,        "Count ~ Zone"),
  extract_anova(anova_site,        "Count ~ Site"),
  extract_anova(anova_month,       "Count ~ Month"),
)

write.csv(all_models_anova,
          "ART_All_Models_Summary.csv",
          row.names = FALSE)


############################################################
# ART MODELS PER FAUNA TYPE
############################################################

library(ARTool)
library(dplyr)

df_art <- df_short

# Make sure factors are factors
df_art$Zone  <- as.factor(df_art$Zone)
df_art$Site  <- as.factor(df_art$Site)
df_art$Month <- as.factor(df_art$Month)
df_art$Fauna <- as.factor(df_art$Fauna)

# Split dataset by fauna
df_epi  <- df_art %>% filter(Fauna == "epifauna")
df_endo <- df_art %>% filter(Fauna == "endofauna")

#--- helper function -------------------------------------------------------
extract_anova <- function(anova_obj, label){
  tab <- as.data.frame(anova_obj)
  tab$Term <- rownames(tab)
  tab$Model <- label
  tab %>% select(Model, Term, everything())
}

results_list <- list()   # to store all ANOVA tables

################################################################
# ===============  EPIFAUNA MODELS  ============================
################################################################

### 1. Epifauna: Count ~ Zone
model_epi_zone <- art(Count ~ Zone, data = df_epi)
anova_epi_zone <- anova(model_epi_zone)
write.csv(anova_epi_zone, "ART_epifauna_Zone.csv", row.names=FALSE)
results_list[["epi_zone"]] <- extract_anova(anova_epi_zone, "Epifauna: Count ~ Zone")

### 2. Epifauna: Count ~ Month
model_epi_month <- art(Count ~ Month, data = df_epi)
anova_epi_month <- anova(model_epi_month)
write.csv(anova_epi_month, "ART_epifauna_Month.csv", row.names=FALSE)
results_list[["epi_month"]] <- extract_anova(anova_epi_month, "Epifauna: Count ~ Month")

### 3. Epifauna: Count ~ Site
model_epi_site <- art(Count ~ Site, data = df_epi)
anova_epi_site <- anova(model_epi_site)
write.csv(anova_epi_site, "ART_epifauna_Site.csv", row.names=FALSE)
results_list[["epi_site"]] <- extract_anova(anova_epi_site, "Epifauna: Count ~ Site")


################################################################
# ===============  ENDOFAUNA MODELS  ===========================
################################################################

### 1. Endofauna: Count ~ Zone
model_endo_zone <- art(Count ~ Zone, data = df_endo)
anova_endo_zone <- anova(model_endo_zone)
write.csv(anova_endo_zone, "ART_endofauna_Zone.csv", row.names=FALSE)
results_list[["endo_zone"]] <- extract_anova(anova_endo_zone, "Endofauna: Count ~ Zone")

### 2. Endofauna: Count ~ Month
model_endo_month <- art(Count ~ Month, data = df_endo)
anova_endo_month <- anova(model_endo_month)
write.csv(anova_endo_month, "ART_endofauna_Month.csv", row.names=FALSE)
results_list[["endo_month"]] <- extract_anova(anova_endo_month, "Endofauna: Count ~ Month")

### 3. Endofauna: Count ~ Site
model_endo_site <- art(Count ~ Site, data = df_endo)
anova_endo_site <- anova(model_endo_site)
write.csv(anova_endo_site, "ART_endofauna_Site.csv", row.names=FALSE)
results_list[["endo_site"]] <- extract_anova(anova_endo_site, "Endofauna: Count ~ Site")


################################################################
# ===============  COMBINED SUMMARY TABLE  =====================
################################################################

all_models_anova <- dplyr::bind_rows(results_list)
write.csv(all_models_anova,
          "ART_All_Models_BY_FAUNA_Summary.csv",
          row.names = FALSE)

print("=== Combined ANOVA summary saved as ART_All_Models_BY_FAUNA_Summary.csv ===")



###############################################
# END OF SCRIPT
###############################################



