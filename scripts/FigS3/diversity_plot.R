library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(cols4all)

df <- read_excel("data/Table S6 ST clades.xlsx", sheet = "Recombination calculation") %>%
  mutate(
    branch_diversity = `Mean pairwise branch distance`,
    ani_diversity = 100 - `Mean pairwise ANI`,
    recomb_rate = recomb_mut_ratio
  ) %>%
  select(`ST group`, Main_clade, branch_diversity, ani_diversity, recomb_rate)


#############Question1: Association between different diversity metrics vs. recombination rate#################
plot_df <- df %>%
  pivot_longer(
    cols = c(branch_diversity, ani_diversity),
    names_to = "diversity_metric",
    values_to = "diversity_value"
  ) %>%
  mutate(
    diversity_metric = recode(
      diversity_metric,
      branch_diversity = "Phylogenetic diversity",
      ani_diversity = "Nucleotide divergence"
    )
  )

####### test whether higher diversity is associated with higher recombination rate
#Which one to use: pearson or spearman?: Spearman
shapiro.test(df$recomb_rate) #0.5072
shapiro.test(df$ani_diversity) #p=0.01031
shapiro.test(df$branch_diversity)#p<0.001

spearman_result1=cor.test(df$recomb_rate,df$ani_diversity, method = "spearman",exact=FALSE)
ani_diversity.p<-spearman_result1$p.value
ani_diversity.r<-spearman_result1$estimate
spearman_result2=cor.test(df$recomb_rate,df$branch_diversity, method = "spearman",exact=FALSE)
branch_diversity.p<-spearman_result2$p.value
branch_diversity.r<-spearman_result2$estimate

stats_df <- plot_df %>%
  group_by(diversity_metric) %>%
  summarise(
    spearman_r = cor(diversity_value, recomb_rate, method = "spearman"),
    spearman_p = cor.test(diversity_value, recomb_rate, method = "spearman", exact = FALSE)$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    label = sprintf(
      "Spearman r = %.2f, p = %.2g",
      spearman_r, spearman_p
    )
  )

p_1<-ggplot(plot_df, aes(x = diversity_value, y = recomb_rate)) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 2, color = "#CCCCCC", alpha = 0.5)+
  geom_point(size = 3, alpha = 0.85, color = "#4288BD")+
  facet_wrap(~ diversity_metric, scales = "free_x") +
  geom_text(
    data = stats_df,
    aes(x = -Inf, y = Inf, label = label),
    hjust = -0.05,
    vjust = 1.3,
    size = 6,
    color="grey20",
    inherit.aes = FALSE
  ) +
  ggrepel::geom_text_repel(
    aes(label = gsub("_", "",gsub("group","",`ST group`))),
    size =6,
    max.overlaps = Inf,
    box.padding = 0.2,
    point.padding = 0.2,
    show.legend = FALSE
  )+
  labs(
    x = "Diversity",
    y = "Recombination / mutation rate (r/m)",
    title = "Relationship between diversity metrics and recombination rate"
  ) +
  theme_classic(base_size = 20)
p_1

ggsave(
  "Plot1-Association.svg",
  plot = p_1,
  width = 16,
  height = 9,
  dpi = 250
)



#############Question2: Classification of clades using diversity & recombination metrics#################
branch_median <- median(df$branch_diversity)
branch_mad <- mad(df$branch_diversity)
recomb_median <- median(df$recomb_rate)
recomb_mad <- mad(df$recomb_rate)

z_cutoff <- 1.645
class_df <- df %>%
  mutate(
    branch_robust_z = (branch_diversity - branch_median) / branch_mad,
    recomb_robust_z = (recomb_rate - recomb_median) / recomb_mad,
    class = case_when(
      branch_robust_z > z_cutoff & recomb_robust_z > z_cutoff ~ "High diversity + high recombination",
      branch_robust_z > z_cutoff ~ "High diversity",
      recomb_robust_z > z_cutoff ~ "High recombination",
      TRUE ~ "Others"
    ),
    label_clade = if_else(class == "Others", NA, paste0(Main_clade,"\n (",`ST group`,")"))
  )

branch_cutoff <- branch_median + z_cutoff * branch_mad
recomb_cutoff <- recomb_median + z_cutoff * recomb_mad

p_2<-ggplot(class_df, aes(x = branch_diversity, y = recomb_rate)) +
  geom_vline(
    xintercept = branch_cutoff,
    linetype = "dashed",
    color = "grey",
    linewidth = 1
  ) +
  geom_hline(
    yintercept = recomb_cutoff,
    linetype = "dashed",
    color = "grey",
    linewidth = 1
  ) +
  geom_point(aes(color = class), size = 3.5, alpha = 0.9) +
  scale_color_manual(
    values = c(
      "Background" = "grey",
      "High diversity" = "#377EB8",
      "High recombination" = "#E41A1C",
      "High diversity + high recombination" = "#4DAF4A"
    )
  ) +
  labs(
    x = "Phylogenetic diversity",
    y = "Recombination / Mutation rate (r/m)",
    color = NA) +
  theme_classic(base_size = 15)+
  ggrepel::geom_text_repel(
    aes(label = label_clade,color=class),
    size = 5.5,
    max.overlaps = Inf,
    box.padding = 0.3,
    point.padding = 0.2,
    show.legend = FALSE
  )+
  theme(legend.title=element_blank())+
  guides(color = guide_legend(override.aes = list(size = 4)))
p_2
ggsave(
  "Plot2-Classification.svg",
  plot = p_2,
  width = 10,
  height = 6,
  dpi = 150
)
