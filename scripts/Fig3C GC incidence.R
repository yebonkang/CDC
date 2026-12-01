library(tidyverse)
library(readxl)
library(ggplot2)
library(slider)
library(scales)

rm(list=ls())


file="Table S5 Trees.xlsx"
df <- read_excel(file,sheet=2)

GulfCoast1<- df[grepl("^O141 Gulf Coast", df$Phylogroup),]
GulfCoast1 <- GulfCoast1 %>% 
  filter(Year != "ND") 

count_df <- GulfCoast1 %>% 
  count(Year,Phylogroup,sort=TRUE)

count_df$Year <- as.numeric(count_df$Year)

df_empty <- data.frame(
  Year=rep(1984:2024,2),
  Phylogroup=c(rep("O141 Gulf Coast 1",41),rep("O141 Gulf Coast 2",41))
)

total_count <- df_empty %>% 
  left_join(count_df,by=c("Year","Phylogroup"))

total_count[is.na(total_count)] <- 0

#Sliding window=3
total_count<-total_count %>% 
  group_by(Phylogroup) %>% 
  mutate(sliding_3  = slide_dbl(n, sum,  .before = 1, .after = 1))

#Smooth line using cubic regression
smooth_df <- total_count %>%
  group_by(Phylogroup) %>%
  group_modify(~{
    total_count <- .x
    if(nrow(total_count) < 3) return(tibble(Year = total_count$Year, n_smooth = total_count$sliding_3))  # too few points
    xs  <- seq(min(total_count$Year), max(total_count$Year), by = 0.1)
    fit <- smooth.spline(total_count$Year, total_count$sliding_3, spar = 0.55)  
    tibble(Year = xs, n_smooth = pmax(predict(fit, xs)$y, 0))
  }) %>%
  ungroup()



ggplot(total_count) +
  #geom_line(aes(x=Year,y=sliding_3,group=Phylogroup,colour=Phylogroup),linewidth=1)+
  geom_point(aes(x=Year,y=n,group=Phylogroup,colour=Phylogroup),alpha=0.5,size=1.5, show.legend = FALSE)+
  geom_line(data=smooth_df,aes(x=Year,y=n_smooth,colour=Phylogroup),linewidth=1.5)+
  scale_y_continuous(labels = label_number(accuracy = 1))+
  scale_x_continuous(breaks = breaks_extended(n = 10))+
  theme_minimal()+
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),            
    axis.title.x = element_text(margin = margin(t = 6)),
    axis.title.y = element_text(margin = margin(r = 8)),
    legend.position = c(.22, .7),
    legend.background = element_rect(fill = "white", color = "grey"),
    legend.title=element_text(size=12,face="bold"),
    legend.text=element_text(size=10),
    #legend.key.width = unit(20, "pt"),
    plot.margin = margin(6, 12, 6, 6)
  ) +
  labs(y="Number",colour="O141 Gulf Coast")+
  scale_color_manual(values=c("#3883ce","#0F07AD"),labels=c("O141 Gulf Coast 1","O141 Gulf Coast 2 (emerging)"))



#Difference between two clades
ribbon_df <- smooth_df %>%
  select(Year, Phylogroup, n_smooth) %>%
  pivot_wider(names_from = Phylogroup, values_from = n_smooth) %>%
  drop_na()
ribbon_df<-ribbon_df %>% 
  mutate(winner= ifelse(.data[["O141 Gulf Coast 1"]]> .data[["O141 Gulf Coast 2"]],
                            "O141 Gulf Coast 1",
                            "O141 Gulf Coast 2"
                            )
           ) %>% 
  mutate(loser= ifelse(.data[["O141 Gulf Coast 1"]]< .data[["O141 Gulf Coast 2"]],
                        "O141 Gulf Coast 1",
                        "O141 Gulf Coast 2"
  ))
  
ggplot() +
  geom_ribbon(data=ribbon_df,aes(x=Year,
                            ymin = pmin(.data[["O141 Gulf Coast 1"]], .data[["O141 Gulf Coast 2"]]),
                            ymax=pmax(.data[["O141 Gulf Coast 1"]], .data[["O141 Gulf Coast 2"]]),
                            fill=winner),
                            alpha=0.15,
              show.legend=FALSE
                              )+
  geom_ribbon(data=ribbon_df,aes(x=Year,
                                 ymin = 0,
                                 ymax=pmin(.data[["O141 Gulf Coast 1"]], .data[["O141 Gulf Coast 2"]]),
                                 fill=loser),
              alpha=0.3,
              show.legend=FALSE
  )+

  geom_point(data=total_count,aes(x=Year,y=n,group=Phylogroup,colour=Phylogroup),
             alpha=0.5,size=1.5, show.legend = FALSE)+
  geom_line(data=smooth_df,aes(x=Year,y=n_smooth,colour=Phylogroup),linewidth=2, lineend = "round")+
  scale_y_continuous(labels = label_number(accuracy = 1))+
  scale_x_continuous(breaks = breaks_extended(n = 10))+
  theme_minimal()+
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),            
    axis.title.x = element_text(size=12,face="bold",margin = margin(t = 6)),
    axis.title.y = element_text(size=12,face="bold",margin = margin(r = 8)),
    axis.text=element_text(size=12),
    legend.position = c(.22, .83),
    legend.background = element_rect(fill = "white", color = "grey"),
    legend.title=element_text(size=11,face="bold"),
    legend.text=element_text(size=11),
    #legend.key.width = unit(20, "pt"),
    plot.margin = margin(6, 12, 6, 6)
  ) +
  labs(y="Occurrence",colour="O141 Gulf Coast")+
  scale_color_manual(values=c("#77aadd","#0F07AD"),labels=c("O141 Gulf Coast 1","O141 Gulf Coast 2 (emerging)"))+
  scale_fill_manual(values=c("#77aadd","#0F07AD"))
  


