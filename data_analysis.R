library(tidyverse)
library(ggplot2)
library(readxl)
library(ggprism)
library(ggpubr)
source("Scripts/utilities.R")

# ----- Data Cleanup and Normalization ----- #
data <- read_excel("Data/Glycan.xlsx", sheet = 3) |> 
  select(!contains(c("Mabthera", "Endoxan")))
data$Molecule <- as.character(data$Molecule)
groups <- unique(str_split(names(data)[-1], "_", simplify = TRUE)[,1])

normalized_data <- data %>%
  normalizeData(method = "relative")
print(groups)
nt_data <- normalized_data %>%
  select(contains("Non-Treated"))
avonex_data <- normalized_data %>%
  select(contains("Avonex"))
gilenya <- normalized_data %>%
  select(contains("Gilenya"))
rebif <- normalized_data %>%
  select(contains("Rebif"))
tysabri <- normalized_data %>%
  select(contains("Tysabri"))
cellcept <- normalized_data %>%
  select(contains("Cellcept"))
color_scheme <- c(
  "Non-Treated" = "#A9A9A9",
  "Avonex" = "#1f77b4",
  "Gilenya" = "#ff7f0e",
  "Rebif" = "#2ca02c",
  "Tysabri" = "#d62728",
  "Cellcept" = "#9467bd"
)
makePCA <- function(df, groups) {
  group1 <- groups[1]
  group2 <- groups[2]
  group1_count <- ncol(df %>% select(contains(group1)))
  group2_count <- ncol(df %>% select(contains(group2)))
  group1_data <- df %>%
    select(contains(group1)) %>%
    as.data.frame()
  group2_data <- df %>%
    select(contains(group2)) %>%
    as.data.frame()
  combined_data <- cbind(group1_data, group2_data)
  pca <- combined_data %>%
    performPCA(sample = c(rep(group1, group1_count), rep(group2, group2_count))) %>%
    plotPCA() +
    scale_fill_manual(values = color_scheme) +
    stat_ellipse(geom = "polygon", alpha = 0.2, linetype = 0)
}

cbind(nt_data, avonex_data, gilenya, rebif, tysabri, cellcept) %>%
  performPCA(sample = c(rep("Non-Treated", ncol(nt_data)), rep("Avonex", ncol(avonex_data)), rep("Gilenya", ncol(gilenya)), rep("Rebif", ncol(rebif)), rep("Tysabri", ncol(tysabri)), rep("Cellcept", ncol(cellcept)))) %>%
  plotPCA() +
  scale_fill_manual(values = color_scheme) +
  stat_ellipse(geom = "polygon", alpha = 0.2, linetype = 0) +
  labs(title = "PCA: Overall Glycomics") +
  scale_y_continuous(limits = c(-15, 10)) +
  scale_x_continuous(limits = c(-10, 10))
ggsave(
  filename = "Figures/GlycanPCA/PCA_Overall.png",
  width = 7,
  height = 7,
  units = "in",
  dpi = 300
)


makePCA(normalized_data, c("Non-Treated", "Avonex")) +
  labs(title = "PCA: Non-Treated vs Avonex") +
  scale_y_continuous(limits = c(-6, 6)) +
  scale_x_continuous(limits = c(-6, 6))
ggsave(
  filename = "Figures/GlycanPCA/PCA_NT_vs_Avonex.png",
  width = 7,
  height = 7,
  units = "in",
  dpi = 300
)
  
makePCA(normalized_data, c("Non-Treated", "Gilenya")) +
  labs(title = "PCA: Non-Treated vs Gilenya") +
  scale_y_continuous(limits = c(-5, 5)) +
  scale_x_continuous(limits = c(-10, 10))
ggsave(
  filename = "Figures/GlycanPCA/PCA_NT_vs_Gilenya.png",
  width = 7,
  height = 7,
  units = "in",
  dpi = 300
)

makePCA(normalized_data, c("Non-Treated", "Rebif")) +
  labs(title = "PCA: Non-Treated vs Rebif") +
  scale_y_continuous(limits = c(-5, 5)) +
  scale_x_continuous(limits = c(-6, 6))
ggsave(
  filename = "Figures/GlycanPCA/PCA_NT_vs_Rebif.png",
  width = 7,
  height = 7,
  units = "in",
  dpi = 300
)

makePCA(normalized_data, c("Non-Treated", "Tysabri")) +
  labs(title = "PCA: Non-Treated vs Tysabri") +
  scale_y_continuous(limits = c(-5, 5)) +
  scale_x_continuous(limits = c(-6, 10))
ggsave(
  filename = "Figures/GlycanPCA/PCA_NT_vs_Tysabri.png",
  width = 7,
  height = 7,
  units = "in",
  dpi = 300
)

makePCA(normalized_data, c("Non-Treated", "Cellcept")) +
  labs(title = "PCA: Non-Treated vs Cellcept") +
  scale_y_continuous(limits = c(-10, 5)) +
  scale_x_continuous(limits = c(-15, 10))
ggsave(
  filename = "Figures/GlycanPCA/PCA_NT_vs_Cellcept.png",
  width = 7,
  height = 7,
  units = "in",
  dpi = 300
)



# ----- Statistical Analysis ----- #

nt_avonex <- performTTest(nt_data, avonex_data)%>%
  mutate(Molecule = normalized_data$Molecule)
nt_gilenya <- performTTest(nt_data, gilenya)%>%
  mutate(Molecule = normalized_data$Molecule)
nt_rebif <- performTTest(nt_data, rebif)%>%
  mutate(Molecule = normalized_data$Molecule)
nt_tysabri <- performTTest(nt_data, tysabri)%>%
  mutate(Molecule = normalized_data$Molecule)
nt_cellcept <- performTTest(nt_data, cellcept)%>%
  mutate(Molecule = normalized_data$Molecule)

# ----- Boxplots ----- #

long_data <- normalized_data %>%
  pivot_longer(cols = -Molecule, names_to = "Group", values_to = "value") %>%
  mutate(group = case_when(
    str_detect(Group, "Non-Treated") ~ "Non-Treated",
    str_detect(Group, "Avonex") ~ "Avonex",
    str_detect(Group, "Gilenya") ~ "Gilenya",
    str_detect(Group, "Rebif") ~ "Rebif",
    str_detect(Group, "Tysabri") ~ "Tysabri",
    str_detect(Group, "Cellcept") ~ "Cellcept"
  )) %>%
  mutate(group = factor(
    group,
    levels = c("Non-Treated", "Avonex", "Gilenya", "Rebif", "Tysabri", "Cellcept")
  ))

for (molecule in normalized_data$Molecule) {
  plot_data <- long_data %>%
    filter(Molecule == molecule)
  p <- create_grouped_boxplot(plot_data) + 
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
    scale_fill_manual(values = color_scheme) +
    labs(x = NULL, y = "Relative Abundance (%)", title = molecule)
  ggsave(
    filename = paste0("Figures/GlycanBoxplots/", molecule, "_boxplot.png"),
    plot = p,
    width = 7,
    height = 5,
    units = "in",
    dpi = 300
  )
}

# ----- glycan type barplots ----- #
agalactosylated <- c("2300", "3300")
sialylated <- c("3501", "3502", "4501", "4502", "2401")
bisecting <- c("4300", "4400", "4500", "4502")
galactosylated <- c("3400", "3500", "4400", "4500")

agalactosylated_data <- long_data %>%
  filter(Molecule %in% agalactosylated) %>%
  group_by(Group, group) %>%
  summarise(value = sum(value))

create_grouped_barplot(agalactosylated_data, start = 0.65) +
  ggprism::theme_prism(base_size = 16) + 
  scale_fill_manual(values = color_scheme) +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
  labs(x = NULL, y = "Relative Abundance (%)", title = "Agalactosylated Glycans") + 
  scale_y_continuous(expand = c(0,0)) +
  coord_cartesian(ylim = c(0, 60))
ggsave(
  filename = "Figures/GlycanBarplots/Agalactosylated_Glycans_barplot.png",
  width = 7,
  height = 6,
  units = "in",
  dpi = 300
)  

sialylated_data <- long_data %>%
  filter(Molecule %in% sialylated) %>%
  group_by(Group, group) %>%
  summarise(value = sum(value))
create_grouped_barplot(sialylated_data, start = 0.55, step = 0.13) +
  ggprism::theme_prism(base_size = 16) + 
  scale_fill_manual(values = color_scheme) +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
  labs(x = NULL, y = "Relative Abundance (%)", title = "Sialylated Glycans") + 
  scale_y_continuous(expand = c(0,0)) +
  coord_cartesian(ylim = c(0, 30))
ggsave(
  filename = "Figures/GlycanBarplots/Sialylated_Glycans_barplot.png",
  width = 7,
  height = 6,
  units = "in",
  dpi = 300
)

bisecting_data <- long_data %>%
  filter(Molecule %in% bisecting) %>%
  group_by(Group, group) %>%
  summarise(value = sum(value))
create_grouped_barplot(bisecting_data, start = 0.75, step = 0.15) +
  ggprism::theme_prism(base_size = 16) + 
  scale_fill_manual(values = color_scheme) +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
  labs(x = NULL, y = "Relative Abundance (%)", title = "Bisecting Glycans") + 
  scale_y_continuous(expand = c(0,0)) +
  coord_cartesian(ylim = c(0, 1))
ggsave(
  filename = "Figures/GlycanBarplots/Bisecting_Glycans_barplot.png",
  width = 7,
  height = 6,
  units = "in",
  dpi = 300
)

galactosylated_data <- long_data %>%
  filter(Molecule %in% galactosylated) %>%
  group_by(Group, group) %>%
  summarise(value = sum(value))
create_grouped_barplot(galactosylated_data, start = 0.7, step = 0.2) +
  ggprism::theme_prism(base_size = 16) + 
  scale_fill_manual(values = color_scheme) +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
  labs(x = NULL, y = "Relative Abundance (%)", title = "Galactosylated Glycans") + 
  scale_y_continuous(expand = c(0,0)) +
  coord_cartesian(ylim = c(0, 80))
ggsave(
  filename = "Figures/GlycanBarplots/Galactosylated_Glycans_barplot.png",
  width = 7,
  height = 6,
  units = "in",
  dpi = 300
)

# ----- Save Statistical Results ----- #
library(openxlsx)
wb <- createWorkbook()
addWorksheet(wb, "NT_vs_Avonex")
writeData(wb, "NT_vs_Avonex", nt_avonex)
addWorksheet(wb, "NT_vs_Gilenya")
writeData(wb, "NT_vs_Gilenya", nt_gilenya)
addWorksheet(wb, "NT_vs_Rebif")
writeData(wb, "NT_vs_Rebif", nt_rebif)
addWorksheet(wb, "NT_vs_Tysabri")
writeData(wb, "NT_vs_Tysabri", nt_tysabri)
addWorksheet(wb, "NT_vs_Cellcept")
writeData(wb, "NT_vs_Cellcept", nt_cellcept)
saveWorkbook(wb, "Data/Glycan_Statistical_Results.xlsx", overwrite = TRUE)

# ----- Core Fucose Analysis ----- #

data <- read_excel("Data/Fucose_subclass.xlsx") |> 
  select(!contains(c("Mabthera", "Endoxan")))
normalized_data <- data %>%
  group_by(IgG) %>%
  mutate(across(where(is.numeric), ~ .x / sum(.x) * 100)) %>%
  ungroup()

nt_fucose <- normalized_data %>%
  select(contains("Non-Treated"))
avonex_fucose <- normalized_data %>%
  select(contains("Avonex"))
gilenya_fucose <- normalized_data %>%
  select(contains("Gilenya"))
rebif_fucose <- normalized_data %>%
  select(contains("Rebif"))
tysabri_fucose <- normalized_data %>%
  select(contains("Tysabri"))
cellcept_fucose <- normalized_data %>%
  select(contains("Cellcept"))

cbind(nt_fucose, avonex_fucose, gilenya_fucose, rebif_fucose, tysabri_fucose, cellcept_fucose) %>%
  performPCA(sample = c(rep("Non-Treated", ncol(nt_fucose)), rep("Avonex", ncol(avonex_fucose)), rep("Gilenya", ncol(gilenya_fucose)), rep("Rebif", ncol(rebif_fucose)), rep("Tysabri", ncol(tysabri_fucose)), rep("Cellcept", ncol(cellcept_fucose)))) %>%
  plotPCA() +
  scale_fill_manual(values = color_scheme) +
  stat_ellipse(geom = "polygon", alpha = 0.2, linetype = 0) +
  labs(title = "PCA: Fucosylation") +
  scale_y_continuous(limits = c(-10, 10)) +
  scale_x_continuous(limits = c(-15, 10))
ggsave(
  filename = "Figures/FucosePCA/PCA_Fucosylation.png",
  width = 7,
  height = 7,
  units = "in",
  dpi = 300
)

nt_avonex_fucose <- performTTest(nt_fucose, avonex_fucose)%>%
  mutate(Molecule = normalized_data$Molecule)
nt_gilenya_fucose <- performTTest(nt_fucose, gilenya_fucose)%>%
  mutate(Molecule = normalized_data$Molecule)
nt_rebif_fucose <- performTTest(nt_fucose, rebif_fucose)%>%
  mutate(Molecule = normalized_data$Molecule)
nt_tysabri_fucose <- performTTest(nt_fucose, tysabri_fucose)%>%
  mutate(Molecule = normalized_data$Molecule)
nt_cellcept_fucose <- performTTest(nt_fucose, cellcept_fucose)%>%
  mutate(Molecule = normalized_data$Molecule)

long_fucose <- normalized_data %>%
  pivot_longer(cols = -c(Molecule, IgG), names_to = "Group", values_to = "value") %>%
  mutate(group = case_when(
    str_detect(Group, "Non-Treated") ~ "Non-Treated",
    str_detect(Group, "Avonex") ~ "Avonex",
    str_detect(Group, "Gilenya") ~ "Gilenya",
    str_detect(Group, "Rebif") ~ "Rebif",
    str_detect(Group, "Tysabri") ~ "Tysabri",
    str_detect(Group, "Cellcept") ~ "Cellcept"
  )) %>%
  mutate(group = factor(
    group,
    levels = c("Non-Treated", "Avonex", "Gilenya", "Rebif", "Tysabri", "Cellcept")
  ))

for (molecule in normalized_data$Molecule) {
  plot_data <- long_fucose %>%
    filter(Molecule == molecule)
  p <- create_grouped_boxplot(plot_data) + 
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
    scale_fill_manual(values = color_scheme) +
    labs(x = NULL, y = "Relative Abundance (%)", title = molecule)
  ggsave(
    filename = paste0("Figures/FucoseBoxplots/", molecule, "_boxplot.png"),
    plot = p,
    width = 7,
    height = 5,
    units = "in",
    dpi = 300
  )
}

igg1_fucosylated <- long_fucose %>%
  filter(IgG == "IgG1") %>%
  filter(str_detect(Molecule, "Fuc")) %>%
  group_by(Group, group) %>%
  summarise(value = sum(value))
create_grouped_barplot(igg1_fucosylated, start = 1) +
  theme_prism(base_size = 16) +
  scale_fill_manual(values = color_scheme) +
  labs(y = "Relative Abundance (%)", x = NULL, title = "IgG 1 Fucosylation") +
  scale_y_continuous(expand = c(0,0)) +
  coord_cartesian(ylim = c(0,100)) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
ggsave(
  filename = "Figures/FucoseBarplots/IgG1_fucose.png",
  width = 7,
  height = 7,
  units = "in",
  dpi = 300
)

igg1_afuc <- long_fucose %>%
  filter(IgG == "IgG1") %>%
  filter(!str_detect(Molecule, "Fuc")) %>%
  group_by(Group, group) %>%
  summarise(value = sum(value))
create_grouped_barplot(igg1_afuc, start = 0.9) +
  theme_prism(base_size = 16) +
  scale_fill_manual(values = color_scheme) +
  labs(y = "Relative Abundance (%)", x = NULL, title = "IgG 1 Afucosylation") +
  scale_y_continuous(expand = c(0,0)) +
  coord_cartesian(ylim = c(0,30)) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
ggsave(
  filename = "Figures/FucoseBarplots/IgG1_afucose.png",
  width = 7,
  height = 7,
  units = "in",
  dpi = 300
)

igg2_fucosylated <- long_fucose %>%
  filter(IgG == "IgG2") %>%
  filter(str_detect(Molecule, "Fuc")) %>%
  group_by(Group, group) %>%
  summarise(value = sum(value))
create_grouped_barplot(igg2_fucosylated, start = 0.94, step = 0.05) +
  theme_prism(base_size = 16) +
  scale_fill_manual(values = color_scheme) +
  labs(y = "Relative Abundance (%)", x = NULL, title = "IgG 2 Fucosylation") +
  scale_y_continuous(expand = c(0,0)) +
  coord_cartesian(ylim = c(0,110)) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
ggsave(
  filename = "Figures/FucoseBarplots/IgG2_fucose.png",
  width = 7,
  height = 7,
  units = "in",
  dpi = 300
)

igg2_afuc <- long_fucose %>%
  filter(IgG == "IgG2") %>%
  filter(!str_detect(Molecule, "Fuc")) %>%
  group_by(Group, group) %>%
  summarise(value = sum(value))
create_grouped_barplot(igg2_afuc, start = 0.6, step = 0.07) +
  theme_prism(base_size = 16) +
    scale_fill_manual(values = color_scheme) +
  labs(y = "Relative Abundance (%)", x = NULL, title = "IgG 2 Afucosylation") +
  scale_y_continuous(expand = c(0,0)) +
  coord_cartesian(ylim = c(0,50)) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
ggsave(
  filename = "Figures/FucoseBarplots/IgG2_afucose.png",
  width = 7,
  height = 7,
  units = "in",
  dpi = 300
)

igg3_fucosylated <- long_fucose %>%
  filter(IgG == "IgG3") %>%
  filter(str_detect(Molecule, "Fuc")) %>%
  group_by(Group, group) %>%
  summarise(value = sum(value))
create_grouped_barplot(igg3_fucosylated, start = 0.9) +
  theme_prism(base_size = 16) +
    scale_fill_manual(values = color_scheme) +
  labs(y = "Relative Abundance (%)", x = NULL, title = "IgG 3 Fucosylation") +
  scale_y_continuous(expand = c(0,0)) +
  coord_cartesian(ylim = c(0,100)) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
ggsave(
  filename = "Figures/FucoseBarplots/IgG3_fucose.png",
  width = 7,
  height = 7,
  units = "in",
  dpi = 300
)

igg3_afuc <- long_fucose %>%
  filter(IgG == "IgG3") %>%
  filter(!str_detect(Molecule, "Fuc")) %>%
  group_by(Group, group) %>%
  summarise(value = sum(value))
create_grouped_barplot(igg3_afuc, start = 0.7) +
  theme_prism(base_size = 16) +
  scale_fill_manual(values = color_scheme) +
  labs(y = "Relative Abundance (%)", x = NULL, title = "IgG 3 Afucosylation") +
  scale_y_continuous(expand = c(0 ,0)) +
  coord_cartesian(ylim = c(0,100)) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
ggsave(
  filename = "Figures/FucoseBarplots/IgG3_afucose.png",
  width = 7,
  height = 7,
  units = "in",
  dpi = 300
)

igg4_fucosylated <- long_fucose %>%
  filter(IgG == "IgG4") %>%
  filter(str_detect(Molecule, "Fuc")) %>%
  group_by(Group, group) %>%
  summarise(value = sum(value))
create_grouped_barplot(igg4_fucosylated, start = 0.9, step = 0.07) +
  theme_prism(base_size = 16) +
  scale_fill_manual(values = color_scheme) +
  labs(y = "Relative Abundance (%)", x = NULL, title = "IgG 4 Fucosylation") +
  scale_y_continuous(expand = c(0,0)) +
  coord_cartesian(ylim = c(0,100)) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
ggsave(
  filename = "Figures/FucoseBarplots/IgG4_fucose.png",
  width = 7,
  height = 7,
  units = "in",
  dpi = 300
)

igg4_afuc <- long_fucose %>%
  filter(IgG == "IgG4") %>%
  filter(!str_detect(Molecule, "Fuc")) %>%
  group_by(Group, group) %>%
  summarise(value = sum(value))
create_grouped_barplot(igg4_afuc, start = 0.7, step = 0.07) +
  theme_prism(base_size = 16) +
  scale_fill_manual(values = color_scheme) +
  labs(y = "Relative Abundance (%)", x = NULL, title = "IgG 4 Afucosylation") +
  scale_y_continuous(expand = c(0,0)) +
  coord_cartesian(ylim = c(0,100)) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
ggsave(
  filename = "Figures/FucoseBarplots/IgG4_afucose.png",
  width = 7,
  height = 7,
  units = "in",
  dpi = 300
)

makePCA <- function(df, groups) {
  group1 <- groups[1]
  group2 <- groups[2]
  group1_count <- ncol(df %>% select(contains(group1)))
  group2_count <- ncol(df %>% select(contains(group2)))
  group1_data <- df %>%
    select(contains(group1)) %>%
    as.data.frame()
  group2_data <- df %>%
    select(contains(group2)) %>%
    as.data.frame()
  combined_data <- cbind(group1_data, group2_data)
  pca <- combined_data %>%
    performPCA(sample = c(rep(group1, group1_count), rep(group2, group2_count))) %>%
    plotPCA() +
    scale_fill_manual(values = color_scheme) +
    stat_ellipse(geom = "polygon", alpha = 0.2, linetype = 0)
}

makePCA(normalized_data, c("Non-Treated", "Avonex")) +
  labs(title = "PCA: Non-Treated vs Avonex") +
  scale_y_continuous(limits = c(-10, 10)) +
  scale_x_continuous(limits = c(-10, 10))
ggsave(
  filename = "Figures/FucosePCA/PCA_NT_vs_Avonex.png",
  width = 7,
  height = 7,
  units = "in",
  dpi = 300
)

makePCA(normalized_data, c("Non-Treated", "Gilenya")) +
  labs(title = "PCA: Non-Treated vs Gilenya") +
  scale_y_continuous(limits = c(-10, 10)) +
  scale_x_continuous(limits = c(-10, 10))
ggsave(
  filename = "Figures/FucosePCA/PCA_NT_vs_Gilenya.png",
  width = 7,
  height = 7,
  units = "in",
  dpi = 300
)

makePCA(normalized_data, c("Non-Treated", "Rebif")) +
  labs(title = "PCA: Non-Treated vs Rebif") +
  scale_y_continuous(limits = c(-10, 10)) +
  scale_x_continuous(limits = c(-10, 10))
ggsave(
  filename = "Figures/FucosePCA/PCA_NT_vs_Rebif.png",
  width = 7,
  height = 7,
  units = "in",
  dpi = 300
)

makePCA(normalized_data, c("Non-Treated", "Tysabri")) +
  labs(title = "PCA: Non-Treated vs Tysabri") +
  scale_y_continuous(limits = c(-10, 10)) +
  scale_x_continuous(limits = c(-10, 10))
ggsave(
  filename = "Figures/FucosePCA/PCA_NT_vs_Tysabri.png",
  width = 7,
  height = 7,
  units = "in",
  dpi = 300
)

makePCA(normalized_data, c("Non-Treated", "Cellcept")) +
  labs(title = "PCA: Non-Treated vs Cellcept") +
  scale_y_continuous(limits = c(-10, 10)) +
  scale_x_continuous(limits = c(-10, 10))
ggsave(
  filename = "Figures/FucosePCA/PCA_NT_vs_Cellcept.png",
  width = 7,
  height = 7,
  units = "in",
  dpi = 300
)

