rm(list=ls())
library(tidyverse)
library(usmap)
library(sf)
library(scatterpie)
library(readxl)
library(cowplot)
######## Version 1) All phylogroups ###############
######## Step 1. Prepare count table ##########
file="data/Table S6 ST clades.xlsx"
df<-read_excel(file,sheet=2)
#Filter out those without phylogroup information
table(df$Overseas_destination)
df_all<- df %>%
  filter(!is.na(Phylogroup) & Location!="ND") %>% 
  mutate(Country=case_when(
    is.na(Overseas_destination) | Overseas_destination =="Unknown" | Overseas_destination =="Cruise"~ Location,
    Overseas_destination=="Patient from American Samoa" ~ "USA",
    TRUE ~ Overseas_destination
  )) %>% 
  select(Strain_ID,Country,Year,Source,Phylogroup)
table(df_all$Country,useNA="ifany") # Checking 

df_all<- df_all %>% 
  add_count(Phylogroup, name = "Phylogroup_count") %>% 
  arrange(desc(Phylogroup_count)) %>% 
  select(Strain_ID,,Country,Year,Source,Phylogroup,Phylogroup_count)
df_all_NOVC<- df_all %>% 
  filter(!Phylogroup %in% c("PG El Tor", "PG Classical")) 


########## Step2. Extract only significant phlyogroups ###############
file="data/Table S7 clinical recurrence.xlsx"
sig<-read_excel(file) %>% 
  mutate(Phylogroup=trimws(Phylogroup,which="both")) %>% 
  pull(Phylogroup)
df_all_NOVC_sig<-df_all_NOVC %>% 
  mutate(Phylogroup=trimws(Phylogroup,which="both")) %>% 
  filter(Phylogroup %in% sig) 

########## Step3. Count table ###############
count_tbl <- df_all_NOVC_sig %>%
  count(Country, Phylogroup, name = "Count")

####Follow previous order of phylogroups from yearly pattern
get_phylogroup_order<-function(){
  file="data/Table S6 ST clades.xlsx"
  df_phylo<-read_excel(file,sheet=2)
  #Filter out non-clinical isolates and those without phylogroup information
  df_phylo<- df_phylo %>%
    filter(Source == "Clinical" & !is.na(Phylogroup) & Location!="ND") %>% 
    filter(Location=="USA") %>% 
    select(Strain_ID,Location,Year,Source,Phylogroup)
  table(df_phylo$Location,useNA="ifany") # Checking 
  
  df_phylo<- df_phylo %>% 
    add_count(Phylogroup, name = "Phylogroup_count") %>% 
    arrange(desc(Phylogroup_count)) %>% 
    select(Strain_ID,,Location,Year,Source,Phylogroup,Phylogroup_count)
  df_phylo_NOVC<- df_phylo %>% 
    filter(!Phylogroup %in% c("PG El Tor", "PG Classical")) 
  
  
  ########## Step2. Extract only significant phlyogroups ###############
  file="data/Table S7 clinical recurrence.xlsx"
  sig<-read_excel(file) %>% pull(Phylogroup)
  df_phylo_NOVC_sig<-df_phylo_NOVC %>% 
    filter(Phylogroup %in% sig) 
  
  ########## Step4. Count table ###############
  table(df_phylo_NOVC_sig$Year,useNA="ifany")
  count_tbl <- df_phylo_NOVC_sig %>%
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
}
phylogroup_order<-get_phylogroup_order()

# phylogroup_order<-count_tbl %>% 
#   select(-Country) %>% 
#   group_by(Phylogroup) %>% 
#   mutate(total=sum(Count)) %>% 
#   distinct(Phylogroup,total) %>% 
#   arrange(desc(total)) %>% 
#   pull(Phylogroup)
count_tbl <- count_tbl %>%
  mutate(Phylogroup = factor(Phylogroup, levels = phylogroup_order))

#Add continent info 
file="data/country_continent_mapping.tsv"
continent_info<- read.table(file,header=TRUE, sep = "\t", stringsAsFactors = FALSE) %>% 
  select(Country,Continent)

continent_order<-c("Africa","Asia","Europe","Americas","Oceania")
continent_info<-continent_info %>% 
  mutate(Continent=factor(Continent,levels=continent_order)) %>% 
  arrange(Continent,Country)
country_order<-continent_info$Country  

all(count_tbl$Country %in% country_order) 
all(country_order %in% count_tbl$Country) 
count_tbl <- count_tbl %>%
  mutate(Country = factor(Country, levels = country_order))

######### Step 4. Plot map with pie charts ###############
# Load color palette for clades
file="data/color_pal.xlsx"
col_phylo<-read_excel(file) %>% 
  filter(!Phylogroup=="Others") %>% 
  select(Phylogroup,palette) 
all_phylo<-sig
setdiff(all_phylo,col_phylo$Phylogroup) # check missing columns (no!)

count_tbl <- count_tbl %>%
  mutate(Count_scaled = sqrt(Count))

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

#Continent labels
continent_labs <- continent_info %>%
  mutate(x = row_number()) %>%
  group_by(Continent) %>%
  summarise(
    x = mean(x),
    .groups = "drop"
  ) %>%
  mutate(
    y=0   # temporary y anchor,
    # color=case_when(
    #   Continent=="Africa" ~ "#1b9e77",
    #   Continent=="Asia" ~ "#d95f02",
    #   Continent=="Europe" ~ "#7570b3",
    #   Continent=="North America" ~ "#e7298a",
    #   Continent=="South America" ~ "#66a61e",
    #   Continent=="Oceania" ~ "#e6ab02",
    #   TRUE ~ "black"
    )

count_plt<-ggplot(count_tbl, aes(x = Country, y = Phylogroup)) +
  geom_point(
    aes(size = Count_scaled, fill = Phylogroup,color=Phylogroup),
    shape = 21,
    stroke=0.1) +
  scale_fill_manual(
    values = setNames(col_phylo$palette, col_phylo$Phylogroup),
    drop = FALSE
  ) +
  scale_color_manual(
    values = setNames(col_phylo$palette, col_phylo$Phylogroup),
    drop = FALSE
  ) +
  scale_y_discrete(labels = phylo_labels)  +
  scale_size_area(
    name = "No. of occurrences",
    breaks = sqrt(c(1, 10, 25)),
    labels = c(1, 10, 25),
    max_size = 11
  )+
  labs(x = "Country", y = NULL, fill = "Phylogroup") +
  coord_cartesian(clip = "off") +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.line.x.bottom = element_line(color = "black"),
    axis.line.y.left = element_line(color = "black"),
    axis.text.y = ggtext::element_markdown(size = 11),
    axis.text.x=element_text(angle=45,vjust=1,hjust=1,size=11),
    axis.title.x=element_blank(),
    legend.position = "right",
    legend.text = element_text(size = 10),
    plot.margin = margin(5.5, 5.5, 0, 5.5)  # extra bottom space
  )+
  guides(
    size = guide_legend(override.aes = list(fill = "grey70",stroke=0.1)),
    fill = "none",
    color="none"
  )
count_plt

continent_strip <- ggplot(continent_labs, aes(x = x, y = 1, label = Continent)) +
  geom_text(
    aes(
    fontface = "bold"
    #color = Continent
    ), size = 10 / .pt,
    color="grey30") +
  #scale_color_manual(values = setNames(continent_labs$color, continent_labs$Continent)) +
  scale_x_continuous(limits = c(1, length(country_order))) +
  theme_void() +
  theme(
    legend.position = "none",
    plot.margin = margin(0, 100, 0, 250)
  )
continent_strip

final_plot <- plot_grid(count_plt, continent_strip,ncol=1,
                        rel_heights = c(1, 0.1))
final_plot


ggsave(
  filename = "International pattern_all_travel_v4.svg",
  plot = final_plot,
  width = 13,
  height = 5,
  dpi = 300
)




######## Version 2) Focusing on El Tor sister ###############
rm(list=ls())
######## Step 1. Prepare count table ##########"C:/Users/Deborah/Desktop/phd/PROJECTS/CDC_cholerae/1.2ISOLATE DATA/color_pal.xlsx"
file="data/Table S6 ST clades.xlsx"
df<-read_excel(file,sheet=2)
#Filter out those without phylogroup information
table(df$Overseas_destination)
df_sister<- df %>%
  filter(Phylogroup=="El Tor sister") %>% 
  mutate(Country=case_when(
    is.na(Overseas_destination) | Overseas_destination =="Unknown" | Overseas_destination =="Cruise"~ Location,
    Overseas_destination=="Patient from American Samoa" ~ "USA",
    TRUE ~ Overseas_destination
  )) %>% 
  select(Strain_ID,Country,Year,Source,Phylogroup)
table(df_sister$Country,useNA="ifany") # Checking 

########## Step2. Append subclade info ###############
file="data/Table S5 Trees.xlsx"
subclade_info<-read_excel(file,sheet=3) %>% 
  select(Strain_ID,`Clade at Wang et al 2020`) %>% 
  rename(Subclade=`Clade at Wang et al 2020`)

df_sister<- df_sister %>% 
  left_join(subclade_info,by="Strain_ID") 
table(df_sister$Subclade,useNA="ifany")

df_sister<-df_sister %>% 
  filter(!is.na(Subclade)) %>%
  mutate(Subclade2=case_when(
    str_detect(Subclade,"L3b.1") ~ "L3b.1",
    str_detect(Subclade,"L3b.2") ~ "L3b.2",
    str_detect(Subclade,"L3b.3") ~ "L3b.3",
    str_detect(Subclade,"L3b.4") ~ "L3b.4",
    TRUE ~ "L3"
  )) %>%
  select(-Subclade) %>% 
  rename(Subclade=Subclade2)
table(df_sister$Subclade,useNA="ifany")

df_sister<- df_sister %>% 
  add_count(Subclade, name = "Subclade_count") %>% 
  arrange(desc(Subclade_count)) 

########## Step3. Count table ###############
count_tbl <- df_sister %>%
  count(Country, Subclade, name = "Count")
subclade_order<-count_tbl %>% 
  select(-Country) %>% 
  group_by(Subclade) %>% 
  mutate(total=sum(Count)) %>% 
  distinct(Subclade,total) %>% 
  arrange(desc(total)) %>% 
  pull(Subclade)
count_tbl <- count_tbl %>%
  mutate(Subclade = factor(Subclade))
str(count_tbl$Subclade)

count_tbl$Country[count_tbl$Country=="ND"]<-"Unknown"
country_level=count_tbl$Country %>% unique() %>% sort()
country_level<-c(setdiff(country_level,"Unknown"),"Unknown")
count_tbl<-count_tbl %>% 
  mutate(Country=factor(Country,levels=country_level)) 

#Add continent info 
file="./country_continent_mapping.tsv"
continent_info<- read.table(file,header=TRUE, sep = "\t", stringsAsFactors = FALSE) %>% 
  select(Country,Continent)

continent_order<-c("Africa","Asia","Europe","Americas","Oceania")
continent_info<-continent_info %>% 
  mutate(Continent=factor(Continent,levels=continent_order)) %>% 
  arrange(Continent,Country)
country_order<-c(continent_info$Country,"Unknown")

all(count_tbl$Country %in% country_order) 
all(country_order %in% count_tbl$Country) 
country_order<-country_order[which(country_order %in% count_tbl$Country)]

count_tbl <- count_tbl %>%
  mutate(Country = factor(Country, levels = country_order))

################# Step 4. Plotting ######################
# Color palette
pal<-c("#573B88", "#834BA0", "#AD5FAD", "#CE78B3", "#E597B9")

col_clade<-data.frame(
  Subclade=c("L3","L3b.1","L3b.2","L3b.3","L3b.4"),
  palette=pal
)

count_tbl <- count_tbl %>%
  mutate(Count_scaled = sqrt(Count))

subclade_labels <- setNames(
  paste0(
    "<span style='color:",
    col_clade$palette,
    "'>",
    col_clade$Subclade,
    "</span>"
  ),
  col_clade$Subclade
)

#Continent labels
continent_labs <- continent_info %>%
  filter(Country %in% country_order) %>%
  mutate(x = row_number()) %>%
  group_by(Continent) %>%
  summarise(
    x = mean(x),
    .groups = "drop"
  ) %>%
  mutate(
    y=0)

count_plt<-ggplot(count_tbl, aes(x = Country, y = Subclade)) +
  geom_point(
    aes(size = Count_scaled, fill = Subclade,color=Subclade),
    shape = 21) +
  scale_fill_manual(
    values = setNames(col_clade$palette, col_clade$Subclade),
    drop = FALSE
  ) +
  scale_color_manual(
    values = setNames(col_clade$palette, col_clade$Subclade),
    drop = FALSE
  ) +
  scale_y_discrete(labels = subclade_labels)  +
  scale_size_area(
    name = "No. of occurences",
    breaks = sqrt(c(1, 10, 25)),
    labels = c(1, 10, 25),
    max_size = 11
  )+
  labs(x = "Country", y = NULL, fill = "Phylogroup") +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.line.x.bottom = element_line(color = "black"),
    axis.line.y.left = element_line(color = "black"),
    axis.text.y = ggtext::element_markdown(size = 10,face="bold"),
    axis.text.x=element_text(angle=45,vjust=1,hjust=1,size=9.5),
    legend.position = "right",
    legend.text = element_text(size = 10),
    axis.title.x=element_blank()
  )+
  guides(
    size = guide_legend(override.aes = list(fill = "grey70",stroke=0.1)),
    fill = "none",
    color="none"
  )
count_plt
continent_strip <- ggplot(continent_labs, aes(x = x, y = 1, label = Continent)) +
  geom_text(
    aes(
      fontface = "bold"
      #color = Continent
    ), size = 9 / .pt,
    color="grey30") +
  #scale_color_manual(values = setNames(continent_labs$color, continent_labs$Continent)) +
  scale_x_continuous(limits = c(1, length(country_order))) +
  theme_void() +
  theme(
    legend.position = "none",
    plot.margin = margin(0, 100, 0, 10)
  )
continent_strip


final_plot <- plot_grid(count_plt, continent_strip,ncol=1,
                        rel_heights = c(1, 0.1))
final_plot

ggsave(
  filename = "International pattern_ElTorsister.svg",
  plot = final_plot,
  width = 10,
  height = 6,
  dpi = 300
)

