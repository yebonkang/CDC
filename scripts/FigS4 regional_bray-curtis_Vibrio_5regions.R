rm(list=ls())
library(ggplot2)
library(readxl)
library(dplyr)
library(tidyverse)
library(vegan)
library(cowplot)
library(dendextend)
#######################################################################
######################### 1) Regional pattern #########################
#######################################################################
####### 1.1A. Regional pattern using Bray-curtis #######################
#######################################################################

### State by state
file="data/List of clinical cholerae isolates.xlsx"
df_clinical<-read_excel(file)

df_clinical<- df_clinical %>% 
  add_count(Phylogroup, name = "n") %>% 
  arrange(desc(n)) %>% 
  select(NCBI_id,Location,`Full Name`,Year,ST,Phylogroup,n)
df_clinical_NOVC<- df_clinical %>% 
  filter(!Phylogroup %in% c("PG El Tor", "PG Classical"))
# Load state info
file="data/state_info_with_cdc_regions.xlsx"
state_info <- read_excel(file)
df_state <- df_clinical_NOVC %>% 
  left_join(state_info, by = c("Location" = "Code", "Full Name" = "Full Name"))
df_state <-df_state %>% 
  filter(!is.na(Vibrio_Region_5)) %>% 
  filter(!Vibrio_Region_5=="Others")
addmargins(table(df_state$Vibrio_Region_5,useNA="ifany"))

#Clade info
file="Table S6 ST clades.xlsx"
clade_info<-read_excel(file)

df_group<-df_state %>% 
  left_join(select(clade_info,`Main clade`,Phylogroup),by="Phylogroup") %>% 
  mutate(Main_clade=case_when(
    is.na(`Main clade`)~Phylogroup,
    TRUE ~ `Main clade`
  )) %>% 
  select(-`Main clade`) %>% 
  add_count(Main_clade,name="Clade_count") %>% 
  rename(Phylogroup_couunt=n) %>% 
  arrange(desc(Clade_count))

df_group<-df_group %>% 
  mutate(Main_clade2=case_when(
    Clade_count>5 ~ Main_clade,
    TRUE ~ "Others"
  )) %>% 
  relocate(Main_clade2,.after = Main_clade) %>%
  select(-Main_clade) %>% 
  rename(Main_clade=Main_clade2)
df_group %>% 
  filter(Clade_count>5) %>% 
  distinct(Main_clade)

#Only include main clade with count >6
df_clade<-df_group %>% 
  filter(Clade_count>6)

clade_levels <- df_clade %>%
  distinct(Main_clade, Clade_count) %>%
  arrange(desc(Clade_count)) %>%
  pull(Main_clade)

df_clade <- df_clade %>%
  mutate(Main_clade = factor(Main_clade, levels = clade_levels))

# Build count and proportion matrices
region_lookup <- df_state %>% 
  distinct(Vibrio_Region_5,Vibrio_Division)

count_tbl <- df_clade %>%
  count(Vibrio_Region_5, Main_clade, name = "Count") 

region_totals <- count_tbl %>%
  group_by(Vibrio_Region_5) %>%
  summarise(cases = sum(Count), .groups = "drop") %>% 
  left_join(region_lookup,by="Vibrio_Region_5")

prop_tbl <- count_tbl %>%
  left_join(region_totals, by = "Vibrio_Region_5") %>%
  mutate(Proportion = ifelse(cases > 0, Count / cases, 0)) %>% 
  mutate(
    Main_clade = factor(Main_clade)
  )

mat <- prop_tbl %>%
  select(Vibrio_Region_5,Main_clade, Proportion) %>%
  pivot_wider(names_from = Main_clade, values_from = Proportion, values_fill = 0) %>%
  as.data.frame()
rownames(mat) <- mat$Vibrio_Region_5
mat$Vibrio_Region_5 <- NULL

# Bray-Curtis + clustering
d <- vegdist(as.matrix(mat), method = "bray")
hc <- hclust(d, method = "average")
plot(hc)
region_order <- rownames(mat)[hc$order]


# Color mapping from annotation_data
annot<-df_clade %>% 
  filter(Clade_count>6) %>% 
  distinct(Main_clade)
annot_cols<-paletteer::paletteer_d("ggthemes::manyeys")[1:nrow(annot)]
annot_cols<-as.data.frame(annot_cols) %>% 
  rename(Color=x)
annot<-cbind(annot,annot_cols)
annot_cols <- annot %>%
  transmute(Main_clade = trimws(as.character(Main_clade)), palette = as.character(Color))

# #4Regions
# region4_colors<-c(
#   Midwest = "#43B284FF",
#   Northeast = "#0F7BA2FF",
#   South = "#DD5129FF",
#   West = "#FAB255FF"
# )

#5Regions
region5_colors<-c(
  `Non-coastal` = "#888888",
  `North Atlantic` = "#0F7BA2FF",
  South = "#DD5129FF",
  Pacific = "#FAB255FF"
)
plot_groups <- colnames(mat)
col_map <- setNames(rep("#888888", length(plot_groups)), plot_groups)
for (pg in plot_groups) {
  hit <- annot_cols$palette[match(pg, annot_cols$Phylogroup)]
  if (!is.na(hit)) col_map[pg] <- hit
}

region_labels <- setNames(region_totals$Vibrio_Region_5, as.character(region_totals$Vibrio_Division))

#Relevel region for plotting
prop_tbl<-prop_tbl %>%
    mutate(Vibrio_Region_5 = factor(Vibrio_Region_5, levels = region_order))


####Tree plot
gg_dend <- as.ggdend(as.dendrogram(hc))
tree_plot <- ggplot() +
  geom_segment(
    data = gg_dend$segments,
    aes(x = y, y = x, xend = yend, yend = xend),
    linewidth = 0.4,
    lineend = "square"
  ) +
  scale_x_reverse(expand = expansion(mult = c(0.2, 0.1))) + 
  # geom_text(
  #   data = gg_dend$labels, 
  #   aes(x = 0, y = x, label = label), 
  #   hjust = 0,          
  #   vjust = 0.5,        
  #   size = 4
  # ) +
  theme_void() +
  theme(
    plot.margin = margin(10, 2, 10, 10)
  )
tree_plot

###bar plot
labels <- paste0(
    region_order,
    " (n= ",
    region_totals$cases[match(region_order, region_totals$Vibrio_Region_5)],
    ")"
  )

bar_plot <- ggplot(prop_tbl, aes(x = Proportion, y = Vibrio_Region_5, fill = Main_clade)) +
  geom_col(width = 0.6, color = "black",position = position_stack(reverse = TRUE)) +
  scale_fill_manual(
    values = setNames(annot_cols$palette, annot_cols$Main_clade),
    drop = FALSE
  )+  
  scale_x_continuous(
    limits = c(0, 1),
    expand = c(0, 0),
    breaks = seq(0, 1, 0.25)
  ) +
  scale_y_discrete(
    labels = labels,
    expand = expansion(add = c(0.15, 0.15))
  ) +
  labs(x = "Infection proportion", y = NULL, fill = "Main clade") +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(size=11,hjust=0,color="black"),
    axis.text.x = element_text(color = "black"),
    legend.position = "bottom",
    plot.margin = margin(10, 10, 10, 2)
  )
bar_plot

phylogroup_legend <- get_legend(
  bar_plot +
    guides(fill = guide_legend(nrow = 4, byrow = FALSE)) +
    theme(legend.position = "bottom",legend.title= element_blank(),
          legend.text = element_text(size = 10))
)

plot(phylogroup_legend)

region_legend_plot <- ggplot(
  data.frame(Vibrio_Region_5 = names(region5_colors)),
  aes(x = Vibrio_Region_5, y = 1, color = Vibrio_Region_5)
) +
  geom_point(size = 5) +
  scale_color_manual(values = region5_colors) +
  guides(color = guide_legend(title = "Geographic region", nrow = 1)) +
  theme_void() +
  theme(
  legend.position = "bottom",
  legend.text = element_text(size = 10))

region_legend <- get_legend(region_legend_plot)
plot(region_legend)

main_plot <- plot_grid(
  tree_plot,
  bar_plot + theme(legend.position = "none"),
  nrow = 1,
  rel_widths = c(1, 4),
  align = "h",
  axis = "tb"
)
main_plot


legend_plot <- plot_grid(
  phylogroup_legend,
  region_legend,
  ncol = 1,
  rel_heights = c(1, 0.5)
)
legend_plot

combined_plot <- plot_grid(
  main_plot+  theme(plot.margin = margin(3, 5, 5, 5)),
  legend_plot+  theme(plot.margin = margin(5, 5, 2, 5)),
  ncol = 1,
  rel_heights = c(1, 0.4)
)

print(combined_plot)

ggsave(
  filename = "regional_bray-curtis_Vibrio_5regions.svg",
  plot = combined_plot,
  width = 13,
  height = 7.5,
  dpi = 300
)


########## 1.1B. Map onto the US map ##########################
#####Step 1. Get state coordinates 
library(usmap)
library(sf)
state_coords <- us_map(regions = "states")
state_map <- state_coords %>%
  left_join(
    select(state_info,Code,Vibrio_Region_5,Vibrio_Division),
    by = c("abbr" = "Code")
  ) %>% 
  filter(abbr != "AK" & abbr!="PR")

#####Step 2. plot!
region5_colors<-c(
  `Non-coastal` = "#888888",
  `North Atlantic` = "#0F7BA2FF",
  `South Atlantic` = "#DD5129FF",
  `Gulf Coast` = "#43B284FF",
  Pacific = "#FAB255FF"
)

#labels
region_labels <- state_map %>%
  group_by(Vibrio_Region_5) %>%
  summarise(.groups = "drop") %>%
  st_centroid()

region_labels <- region_labels %>%
  mutate(
    x = st_coordinates(.)[, 1],
    y = st_coordinates(.)[, 2]
  )

region_labels<-region_labels %>%
  mutate(x_plt=case_when(
    Vibrio_Region_5 == "Pacific" ~ x - 700000,
    Vibrio_Region_5 == "South Atlantic"   ~ x + 540000,
    Vibrio_Region_5 == "North Atlantic"   ~ x-500000,
    Vibrio_Region_5 == "Gulf Coast"   ~ x+ 500000,
    TRUE ~ x),
    y_plt=case_when(
      Vibrio_Region_5 == "Non-coastal" ~y + 1000000,
      Vibrio_Region_5 == "Gulf Coast"   ~ y- 350000,
      Vibrio_Region_5 == "South Atlantic"   ~ y - 350000,
      Vibrio_Region_5 == "North Atlantic"   ~ y+240000,
      TRUE ~ y))

USmap_plt<-ggplot() +
  geom_sf(
    data = state_map,
    aes(fill = Vibrio_Region_5),
    color="black",
    linewidth =0.3
  ) +
  scale_fill_manual(values = region5_colors,name="Region")+
  theme_void()+
  guides(fill = guide_legend(nrow = 1, byrow = FALSE)) +
  theme(legend.position="bottom",legend.title= element_text(face="bold"))+
  geom_text(
  data = region_labels,
  aes(
    x = x_plt,
    y = y_plt,
    label = Vibrio_Region_5,
    colour = Vibrio_Region_5
  ),
  show.legend = FALSE,
  fontface = "bold",
  size = 3.3
) +
  scale_colour_manual(values = region5_colors)
USmap_plt

#Tweak main figure
plt_A<-plot_grid(
  main_plot,
  phylogroup_legend,
  ncol = 1,
  rel_heights = c(1, 0.3)
)
plt_A

plt_B<-USmap_plt+
  theme(legend.position = "none",
        plot.margin = margin(10, 2, 2, 2)) 
plt_B
plot_all<-plot_grid(
  plt_A,
  plt_B,
  ncol = 1,
  rel_heights = c(1, 0.8)
)
plot_all  
ggsave(
  filename = "regional_bray-curtis_Vibrio_5regions_v2.svg",
  plot = plot_all  ,
  width = 13,
  height = 7.5,
  dpi = 300
)
