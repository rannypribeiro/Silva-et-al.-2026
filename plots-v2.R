###############################################
# FINAL ANALYSIS + FIGURES (BY FAUNA TYPE)
# - ART models per fauna: Zone / Site / Month
# - One combined ANOVA summary CSV
# - MEPS / Marine Biology style multipanel figures
###############################################

###############################################
# 0) Working directory = folder of this script
###############################################
if (requireNamespace("rstudioapi", quietly = TRUE)) {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
}

###############################################
# 1) Packages
###############################################
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ARTool)
})

# For multi-panel figures + automatic panel labels
# (patchwork is lightweight and ideal for this)
if (!requireNamespace("patchwork", quietly = TRUE)) {
  install.packages("patchwork")
}
library(patchwork)

###############################################
# 2) Load data and create df_short
###############################################
# If you already have df_short saved from earlier, you can load it instead:
# df_short <- read.csv("short_dataset_Zone_Site_Month_Especie_Fauna.csv")

df <- read.csv("molluscs combined WB monograph.csv",
               header = TRUE, sep = ",")

# Make factors (raw)
df$Zone    <- as.factor(df$Zone)
df$Site    <- as.factor(df$Site)
df$Month   <- as.factor(df$Month)
df$Fauna   <- as.factor(df$Fauna)
df$Especie <- as.factor(df$Especie)

# Short dataset: Count = sum of individuals per Zone/Site/Month/Especie/Fauna
df_short <- df %>%
  group_by(Zone, Site, Month, Especie, Fauna) %>%
  summarise(Count = sum(N.ind., na.rm = TRUE), .groups = "drop")

write.csv(df_short,
          "short_dataset_Zone_Site_Month_Especie_Fauna.csv",
          row.names = FALSE)

###############################################
# 3) Prepare data: clean Fauna + split
###############################################
df_art <- df_short %>%
  mutate(
    Fauna_clean = tolower(trimws(as.character(Fauna)))
  )

# Ensure Count numeric (prevents silent plotting problems)
df_art$Count <- as.numeric(df_art$Count)

# Split by Fauna type
df_epi  <- df_art %>% filter(Fauna_clean == "epifauna")
df_endo <- df_art %>% filter(Fauna_clean == "endofauna")

cat("Epifauna rows:", nrow(df_epi), "\n")
cat("Endofauna rows:", nrow(df_endo), "\n")
cat("Fauna_clean distribution:\n")
print(table(df_art$Fauna_clean, useNA = "ifany"))

###############################################
# 4) ART MODELS (per Fauna): Zone / Site / Month
###############################################
extract_anova <- function(anova_obj, model_label, fauna_label) {
  tab <- as.data.frame(anova_obj)
  tab$Term <- rownames(tab)
  tab$Model <- model_label
  tab$Fauna <- fauna_label
  tab %>% select(Fauna, Model, Term, everything())
}

results_list <- list()

run_art_onefactor <- function(df_sub, fauna_label, factor_name) {
  # factor_name must be one of "Zone", "Site", "Month"
  if (nrow(df_sub) == 0) return(NULL)
  
  # keep only relevant columns, ensure factor
  df_sub[[factor_name]] <- as.factor(df_sub[[factor_name]])
  
  fml <- as.formula(paste0("Count ~ ", factor_name))
  model <- art(fml, data = df_sub)
  anov  <- anova(model)
  
  # Save individual model table
  out_csv <- paste0("ART_", fauna_label, "_", factor_name, ".csv")
  write.csv(anov, out_csv, row.names = FALSE)
  
  # Return tidy summary
  extract_anova(anov,
                model_label = paste0("Count ~ ", factor_name),
                fauna_label = fauna_label)
}

# Epifauna
results_list[["Epifauna_Zone"]]  <- run_art_onefactor(df_epi,  "epifauna",  "Zone")
results_list[["Epifauna_Site"]]  <- run_art_onefactor(df_epi,  "epifauna",  "Site")
results_list[["Epifauna_Month"]] <- run_art_onefactor(df_epi,  "epifauna",  "Month")

# Endofauna
results_list[["Endofauna_Zone"]]  <- run_art_onefactor(df_endo, "endofauna", "Zone")
results_list[["Endofauna_Site"]]  <- run_art_onefactor(df_endo, "endofauna", "Site")
results_list[["Endofauna_Month"]] <- run_art_onefactor(df_endo, "endofauna", "Month")

# Combine all into one summary CSV
anova_summary <- bind_rows(results_list)
write.csv(anova_summary,
          "ART_All_Models_BY_FAUNA_Summary.csv",
          row.names = FALSE)

print("=== Combined ANOVA summary saved as ART_All_Models_BY_FAUNA_Summary.csv ===")

###############################################
# 5) Journal-style theme (MEPS / Marine Biology style)
###############################################
# - Clean black/white
# - Larger fonts (including legend)
# - Strong axes
# - No distracting minor grids
theme_meps <- theme_bw(base_size = 16) +
  theme(
    plot.title   = element_text(size = 18, face = "bold", hjust = 0.5),
    axis.title.x = element_text(size = 18),
    axis.title.y = element_text(size = 18),
    axis.text    = element_text(size = 20, color = "black"),
    legend.title = element_text(size = 20, face = "bold"),
    legend.text  = element_text(size = 20),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank()
  )

# Boxplot aesthetics requested
box_width   <- 0.35
line_thick  <- 0.85
y_lab_text  <- "Number of individuals"

###############################################
# 6) Helper to build a single boxplot (one fauna)
###############################################
make_boxplot <- function(df_sub, xvar, fauna_title) {
  ggplot(df_sub, aes(x = .data[[xvar]], y = Count)) +
    geom_boxplot(
      width = box_width,
      linewidth = line_thick,
      fill = "gray80",
      color = "black"
    ) +
    labs(
      title = fauna_title,
      x = xvar,
      y = y_lab_text
    ) +
    theme_meps
}

###############################################
# 7) Make aligned multi-panel figures (A/B) and export
###############################################
dir.create("plots", showWarnings = FALSE)

save_two_panel <- function(xvar, filename_base) {
  # Build plots (if one fauna missing, still produce the other)
  have_epi  <- nrow(df_epi)  > 0
  have_endo <- nrow(df_endo) > 0
  
  if (!have_epi && !have_endo) {
    message("Skipping ", filename_base, ": no data in either fauna subset.")
    return(invisible(NULL))
  }
  
  pA <- if (have_epi)  make_boxplot(df_epi,  xvar, "Epifauna")  else ggplot() + theme_void()
  pB <- if (have_endo) make_boxplot(df_endo, xvar, "Endofauna") else ggplot() + theme_void()
  
  # Combine with automatic panel labels A/B
  fig <- (pA | pB) +
    plot_annotation(tag_levels = "A") &
    theme(
      plot.tag = element_text(size = 18, face = "bold")
    )
  
  pdf(file.path("plots", paste0(filename_base, ".pdf")), colormodel = "gray",
      width = 11, height = 5)
  print(fig)
  dev.off()
  
  message("Saved: ", file.path(getwd(), "plots", paste0(filename_base, ".pdf")))
}

# Minimal figure set:
# Figure 1: Zone (A=epi, B=endo)
save_two_panel("Zone",  "Figure1_Count_by_Zone_Epi_vs_Endo")

# Figure 2: Site
save_two_panel("Site",  "Figure2_Count_by_Site_Epi_vs_Endo")

# Figure 3: Month
save_two_panel("Month", "Figure3_Count_by_Month_Epi_vs_Endo")






############################################################
# Interaction plots by Fauna (4 panels in one PDF)
############################################################
library(dplyr)
library(ggplot2)
library(patchwork)

# Assumes you already have df_short created
dfp <- df_short %>%
  mutate(
    Fauna_clean = tolower(trimws(as.character(Fauna))),
    Zone  = as.factor(Zone),
    Site  = as.factor(Site),
    Month = as.factor(Month),
    Count = as.numeric(Count)
  )

df_epi  <- dfp %>% filter(Fauna_clean == "epifauna")
df_endo <- dfp %>% filter(Fauna_clean == "endofauna")

# (Recommended) order months chronologically if your labels are like "25-Mar", "25-Jun", "25-Sep"
# If you prefer your original order, delete this block.
month_levels <- c("25-Mar", "25-Jun", "25-Sep")
df_epi$Month  <- factor(df_epi$Month,  levels = intersect(month_levels, levels(df_epi$Month)))
df_endo$Month <- factor(df_endo$Month, levels = intersect(month_levels, levels(df_endo$Month)))

# Use your existing theme if you have it; otherwise define a clean journal style theme
theme_meps <- theme_bw(base_size = 16) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 16, face = "bold"),
    axis.text  = element_text(size = 14, color = "black"),
    legend.title = element_text(size = 14, face = "bold"),
    legend.text  = element_text(size = 13),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank()
  )

# line/point thickness settings (match your examples but slightly bolder)
line_thick  <- 1.6
point_size  <- 4.2

make_interaction_plot <- function(df_sub, xvar, title_text) {
  # If a subset is empty, return an empty plot (prevents errors)
  if (nrow(df_sub) == 0) return(ggplot() + theme_void() + labs(title = title_text))
  
  ggplot(df_sub, aes(x = .data[[xvar]], y = Count, color = Site, group = Site)) +
    stat_summary(fun = mean, geom = "line", linewidth = line_thick) +
    stat_summary(fun = mean, geom = "point", size = point_size) +
    scale_color_grey(start = 0.2, end = 0.7) +
    labs(
      title = title_text,
      x = xvar,
      y = "Mean count (individuals per species)"
    ) +
    theme_meps
}

# 4 panels
pA <- make_interaction_plot(df_epi,  "Zone",  "Epifauna: Zone × Site")
pB <- make_interaction_plot(df_epi,  "Month", "Epifauna: Month × Site")
pC <- make_interaction_plot(df_endo, "Zone",  "Endofauna: Zone × Site")
pD <- make_interaction_plot(df_endo, "Month", "Endofauna: Month × Site")

# Combine into one figure (2x2) with panel labels
fig_interactions <- (pA | pB) / (pC | pD) +
  plot_layout(guides = "collect") &  # one shared legend for the whole figure
  theme(legend.position = "right")

fig_interactions <- fig_interactions +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 18, face = "bold"))

# Save as one PDF (grayscale)
dir.create("plots", showWarnings = FALSE)
pdf(file.path("plots", "Figure_Interactions_Site_by_Zone_and_Month_by_Fauna.pdf"),
    width = 13, height = 9, colormodel = "gray")
print(fig_interactions)
dev.off()


###############################################
# END
###############################################








