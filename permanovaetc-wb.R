############################################################
# community_composition.R
# PERMANOVA, NMDS, SIMPER / indicator species
############################################################

# 1. Packages
library(dplyr)
library(tidyr)
library(vegan)
# optional for indicator species:
# install.packages("indicspecies")
# library(indicspecies)

# 2. Load or create df_short -------------------------------
# If running standalone, read the short dataset:
df_short <- read.csv("short_dataset_Zone_Site_Month_Especie_Fauna.csv")

df_short$Zone    <- as.factor(df_short$Zone)
df_short$Site    <- as.factor(df_short$Site)
df_short$Month   <- as.factor(df_short$Month)
df_short$Especie <- as.factor(df_short$Especie)

# 3. Build species matrix (samples x species) --------------
# Here we treat each Zone-Site-Month combination as a "sample"
comm_long <- df_short %>%
  group_by(Zone, Site, Month, Especie) %>%
  summarise(Count = sum(Count), .groups = "drop")

comm_wide <- comm_long %>%
  tidyr::pivot_wider(
    names_from  = Especie,
    values_from = Count,
    values_fill = 0
  )

# Keep metadata and species matrix separate
meta <- comm_wide %>%
  dplyr::select(Zone, Site, Month)

species_mat <- comm_wide %>%
  dplyr::select(-Zone, -Site, -Month)

# 4. PERMANOVA (Bray–Curtis) -------------------------------
set.seed(123)  # for reproducibility

permanova_all <- adonis2(
  species_mat ~ Zone + Site + Month,
  data   = meta,
  method = "bray"
)

print("=== PERMANOVA: species_mat ~ Zone + Site + Month ===")
print(permanova_all)

write.csv(as.data.frame(permanova_all),
          "PERMANOVA_Zone_Site_Month.csv")

# If you want interactions (careful with df):
# permanova_int <- adonis2(
#   species_mat ~ Zone * Site * Month,
#   data   = meta,
#   method = "bray"
# )

# 5. NMDS ordination ---------------------------------------
set.seed(123)
nmds <- metaMDS(species_mat, distance = "bray", k = 2, trymax = 100)

# Basic NMDS plot
pdf("NMDS_Zone_Site_Month.pdf")
plot(nmds, type = "n")
points(nmds, display = "sites",
       pch = 21,
       bg = "grey80")
# Color by Zone, for example:
cols <- as.numeric(meta$Zone)
points(nmds, display = "sites",
       pch = 21,
       bg  = grey(0.2 + 0.6 * (cols / max(cols))))
legend("topright", legend = levels(meta$Zone),
       pt.bg = grey(0.2 + 0.6 * (1:length(levels(meta$Zone)) / length(levels(meta$Zone)))),
       pch = 21, bty = "n", title = "Zone")
dev.off()

# 6. SIMPER (which species drive differences) --------------
# Example: differences among Zones
simper_zone <- with(meta, simper(species_mat, Zone))
sink("SIMPER_Zone.txt")
print("=== SIMPER: Zone ===")
print(simper_zone)
sink()


############################################################
# END OF community_composition.R
############################################################





############################################################
# NMDS plot (publication-ready)
############################################################

pdf("NMDS_Community_Composition_by_Zone.pdf",
    width = 7, height = 6)

plot(nmds, type = "n", main = "NMDS of Mollusc Community Composition")

points(nmds,
       display = "sites",
       pch = 21,
       bg  = "grey80",
       col = "black",
       cex = 1.3)

# Color points by Zone
zone_cols <- grey(seq(0.3, 0.8, length.out = length(levels(meta$Zone))))
points(nmds,
       display = "sites",
       pch = 21,
       bg  = zone_cols[as.numeric(meta$Zone)],
       cex = 1.4)

legend("topright",
       legend = levels(meta$Zone),
       pt.bg  = zone_cols,
       pch = 21,
       title = "Zone",
       bty = "n")

dev.off()


############################################################
# NMDS with Zone centroids
############################################################

scores_sites <- as.data.frame(scores(nmds, display = "sites"))
scores_sites$Zone <- meta$Zone

centroids <- scores_sites %>%
  group_by(Zone) %>%
  summarise(
    NMDS1 = mean(NMDS1),
    NMDS2 = mean(NMDS2)
  )

pdf("NMDS_with_Zone_Centroids.pdf",
    width = 7, height = 6)

plot(nmds, type = "n",
     main = "NMDS of Mollusc Communities (with Zone centroids)")

points(scores_sites$NMDS1, scores_sites$NMDS2,
       pch = 21, bg = "grey80", cex = 1.3)

points(centroids$NMDS1, centroids$NMDS2,
       pch = 4, lwd = 3, cex = 2)

text(centroids$NMDS1, centroids$NMDS2,
     labels = centroids$Zone,
     pos = 3, cex = 1.1)

dev.off()


############################################################
# SIMPER barplot for Zone (top species)
############################################################

simper_df <- summary(simper_zone)[[1]]  # first pairwise comparison

top_simper <- head(simper_df, 10)

pdf("SIMPER_Top_Species_Zone.pdf", width = 7, height = 5)
barplot(top_simper$average,
        names.arg = rownames(top_simper),
        las = 2,
        col = "grey70",
        main = "Top Species Contributing to Zone Differences",
        ylab = "Average Bray-Curtis Contribution")
dev.off()


run_nmds_by_fauna <- function(df_short, fauna_label) {
  
  df_fauna <- df_short %>%
    filter(tolower(trimws(Fauna)) == fauna_label)
  
  if (nrow(df_fauna) == 0) {
    message("No data for fauna: ", fauna_label)
    return(NULL)
  }
  
  # Build species matrix
  comm_long <- df_fauna %>%
    group_by(Zone, Site, Month, Especie) %>%
    summarise(Count = sum(Count), .groups = "drop")
  
  comm_wide <- comm_long %>%
    pivot_wider(
      names_from  = Especie,
      values_from = Count,
      values_fill = 0
    )
  
  meta <- comm_wide %>% select(Zone, Site, Month)
  species_mat <- comm_wide %>% select(-Zone, -Site, -Month)
  
  # PERMANOVA
  set.seed(123)
  perm <- adonis2(
    species_mat ~ Zone + Site + Month,
    data = meta,
    method = "bray"
  )
  
  print(paste("=== PERMANOVA for", fauna_label, "==="))
  print(perm)
  
  write.csv(as.data.frame(perm),
            paste0("PERMANOVA_", fauna_label, ".csv"))
  
  # NMDS
  set.seed(123)
  nmds <- metaMDS(species_mat, distance = "bray", k = 2, trymax = 100)
  
  # NMDS plot
  pdf(paste0("NMDS_", fauna_label, ".pdf"), width = 7, height = 6)
  plot(nmds, type = "n",
       main = paste("NMDS –", fauna_label))
  points(nmds, display = "sites",
         pch = 21, bg = "grey80", cex = 1.4)
  legend("topright",
         legend = levels(meta$Zone),
         pch = 21, pt.bg = "grey80",
         title = "Zone", bty = "n")
  dev.off()
  
  return(list(PERMANOVA = perm, NMDS = nmds))
}

res_epi  <- run_nmds_by_fauna(df_short, "epifauna")
res_endo <- run_nmds_by_fauna(df_short, "endofauna")


