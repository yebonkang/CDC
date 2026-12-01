rm(list=ls())
library(tidyverse)
library(usmap)
library(sf)
library(scatterpie)
library(readxl)
library(ggnewscale)
library(cowplot)
######## Version 1) Include all USA clinical isolates from whole database
######## Step 1. Prepare count table ##########
file="data/Table S6 ST clades.xlsx"
df<-read_excel(file,sheet=2)
#Filter out non-clinical isolates and those without phylogroup information
df_clinical<- df %>%
  filter(Source == "Clinical" & !is.na(Phylogroup) & Location!="ND") %>% 
  filter(Location=="USA") %>% 
  select(Strain_ID,Location,Year,Source,Phylogroup)
table(df_clinical$Location,useNA="ifany") # Checking 

df_clinical<- df_clinical %>% 
  add_count(Phylogroup, name = "Phylogroup_count") %>% 
  arrange(desc(Phylogroup_count)) %>% 
  select(Strain_ID,,Location,Year,Source,Phylogroup,Phylogroup_count)
df_clinical_NOVC<- df_clinical %>% 
  filter(!Phylogroup %in% c("PG El Tor", "PG Classical")) 


########## Step2. Extract only recurrent phlyogroups ###############
file="data/Table S7 clinical recurrence"
sig<-read_excel(file) %>% pull(Phylogroup)
df_clinical_NOVC_sig<-df_clinical_NOVC %>% 
  filter(Phylogroup %in% sig) 

########## Step4. Count table ###############
table(df_clinical_NOVC_sig$Year,useNA="ifany")
count_tbl <- df_clinical_NOVC_sig %>%
  filter(!is.na(Year) & Year !="ND" & Year != "2025") %>% 
  # exclude 2025 as well
  count(Year, Phylogroup, name = "Count")
phylogroup_order<-count_tbl %>% 
  select(-Year) %>% 
  group_by(Phylogroup) %>% 
  mutate(total=sum(Count)) %>% 
  distinct(Phylogroup,total) %>% 
  arrange(desc(total)) %>% 
  pull(Phylogroup)
year_tbl <- count_tbl %>%
  mutate(Phylogroup = factor(Phylogroup, levels = phylogroup_order)) 


######### Step 3. Plot map with pie charts ###############
# Load color palette for clades
file="color_pal.xlsx"
col_phylo<-read_excel(file) %>% 
  filter(!Phylogroup=="Others") %>% 
  select(Phylogroup,palette) 
all_phylo<-sig
setdiff(all_phylo,col_phylo$Phylogroup) # check missing columns (no!)

line_df <- year_tbl %>%
  filter(Count > 0) %>%
  group_by(Phylogroup) %>%
  summarise(
    x = min(Year),
    xend = max(Year),
    y = first(Phylogroup),
    yend = first(Phylogroup),
    .groups = "drop"
  )

phylo_labels <- setNames(
  paste0(
    "<span style='color:",
    col_phylo$palette,
    "'>",
    col_phylo$Phylogroup,
    "</span>"
  ),
  col_phylo$Phylogroup
)

#year_tbl$Year<-as.numeric(year_tbl$Year)

## Add line for COVIS history (1989, 1996, 2017)
x_levels <- levels(factor(year_tbl$Year))
which(x_levels %in% c("2017")) # Check if the specified years are in the levels))
interval=1/(2008-1986)
3+interval*(1989-1986)
3+interval*(1996-1986)
idx<- c(3.136364,3.454545,7)

year_plt<-ggplot(year_tbl, aes(x = Year, y = Phylogroup)) +
  geom_vline(xintercept = idx, color = "grey60", linetype = "dotted",linewidth =0.8)+
  geom_segment(
    data = line_df,
    aes(x = x, xend = xend, y = y, yend = yend, color = Phylogroup),
    linewidth = 0.5,
    alpha = 0.8
  ) +
  geom_point(
    aes(size = Count, fill = Phylogroup,color=Phylogroup),
    shape = 21) +
  scale_fill_manual(
    values = setNames(col_phylo$palette, col_phylo$Phylogroup),
    drop = FALSE
  ) +
  scale_y_discrete(labels = phylo_labels)  +
  scale_color_manual(
    values = setNames(col_phylo$palette, col_phylo$Phylogroup),
    drop = FALSE) +
  scale_size_area(
    name = "No. of occurrences",
    breaks = c(1, 5,10),
    max_size = 10
  )+
  labs(x = "Year", y = "", fill = "Phylogroup") +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.line.x.bottom = element_line(color = "black"),
    axis.line.y.left = element_line(color = "black"),
    axis.text.y = ggtext::element_markdown(size = 12),
    axis.text.x=element_text(size=11,angle=45,hjust=1,vjust=1),
    legend.position = "right",
    legend.text = element_text(size = 12)
  )+
  guides(
    size = guide_legend(override.aes = list(fill = "grey70",stroke=0.1)),
    fill = "none",
    color="none"
  )
year_plt

##Year graph at the bottom?
file<-"data/Table S1 This study.xlsx"
year_levels=levels(as.factor(year_tbl$Year))
year_df<-read_excel(file,sheet=2) %>% 
  filter(!Year=="Unknown") %>% 
  mutate(Year = factor(as.character(Year), levels =year_levels))
count_plt <- ggplot(year_df, aes(x = Year, y = `No. of isolates`)) +
  geom_vline(xintercept = idx, color = "grey60", linetype = "dotted",linewidth =0.8)+
  geom_col(width = 1, fill = "black") +
  labs(x = "Year", y = "Isolates") +
  theme_bw(base_size = 11) +
  scale_x_discrete(drop = FALSE, limits = year_levels)+
  theme(
    panel.grid.major.y=element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text.x=element_text(size=12),
    axis.text.y=element_text(size=12),
    legend.text = element_text(size = 12,hjust=1)
  )
count_plt

combined_plt <- plot_grid(
  year_plt+
    theme(
    axis.line.x.bottom = element_blank(),
    axis.text.x=element_blank(),
    axis.title.x=element_blank(),
    axis.ticks.x=element_blank(),
    plot.margin = margin(t = 5.5, r = 5.5, b = 0, l = 5.5)
  ),
  count_plt+
    theme(
      plot.margin = margin(t = 0, r = 5.5, b = 5.5, l = 5.5),
      axis.text.x=element_text(size=12)
    ),
  ncol = 1,
  align = "v",
  axis = "lr",
  rel_heights = c(3.6, 1.2)
)
combined_plt

ggsave(
  filename = "yearly_pattern_combined.svg",
  plot = combined_plt,
  width = 12,
  height = 6.5,
  dpi = 300
)

