library(readxl)
library(tidyverse)
library(broom)
library(kableExtra)
library(DHARMa)
library(xlsx)

set.seed(111) 

# import xlsx file
data1 <- read_excel("data/Recurrence/nonPG_genome_list.xlsx") # Genome list

data2 <- read_excel("data/Recurrence/nonPG_group_counts.xlsx",sheet = 2) # Group count list 

# Build a summary of the filtering & test
summary_df <- tibble(
  Metric = c(
    "Total Isolates",
    "Total Phylogroups",
    "Total States"),
  Value = c(
    nrow(data1),
    n_distinct(data1$Phylogroup),
    n_distinct(data1$`Full Name`,na.rm =TRUE))
)


# Display results
summary_df %>%
  kable("html") %>%
  kable_styling("striped", full_width = F)


##### Test to determine if ST proportions differ from uniform, adjusting for state sample size
##Global test
counts <- data2 %>% 
  mutate(Phylogroup = factor(Phylogroup))
contrasts(counts$Phylogroup) <- contr.sum(nlevels(counts$Phylogroup))
colnames(counts)[2]<-"n"

B = 100000

k <- nrow(counts) # no. of Phylogroups    
chisq1 <- chisq.test(counts$n,
                     p = rep(1/k, k),                 # uniform probabilities
                     simulate.p.value = TRUE, B = B)  # Monte-Carlo p-value
chisq1


counts2 <- counts %>% 
  mutate(mu_hat = mean(n),
         pearson   = (n - mu_hat) / sqrt(mu_hat),
         fold_change = n / mu_hat, # 1 + (pearson / sqrt(mu_hat))
         p_two     = 2 * pnorm(-abs(pearson)),
         adj.pvalue       = p.adjust(p_two, method = "BH")) %>% 
  arrange(adj.pvalue)



# anything with fdr < 0.05 stands out
coefs <- counts2 %>% 
  filter(adj.pvalue < 0.10) %>% 
  #mutate(adj.pvalue = pvalue(adj.pvalue)) %>%
  dplyr::select(Phylogroup, n, mu_hat, fold_change, adj.pvalue) 

coefs %>%
  kable("html", digits = 4, col.names = c("Phylogroup","n","mean(n)","fold-change over mean","adj p-value (BH)")) %>%
  kable_styling("striped", full_width = F) %>%
  scroll_box(width = "100%", height = "400px")

## save the result
write.xlsx(as.data.frame(coefs),"Stat_result_all.xlsx",row.names = FALSE,showNA=FALSE)

counts3 <- counts %>%
  mutate(N = sum(n), k = n(), mu_hat = N / k,
         fold_change = n / mu_hat,
         p_bio = pbinom(n - 1, N, 1 / k, lower.tail = FALSE),  # P(X >= n), one-sided
         adj.pvalue = p.adjust(p_bio, method = "BH")) %>%
  arrange(adj.pvalue)

coefs <- counts3 %>% 
  filter(adj.pvalue < 0.10) %>% 
  dplyr::select(Phylogroup, n, mu_hat, fold_change, adj.pvalue) 

coefs %>%
  kable("html", digits = 4, col.names = c("Phylogroup","n","mean(n)","fold-change over mean","adj p-value (BH)")) %>%
  kable_styling("striped", full_width = F) %>%
  scroll_box(width = "100%", height = "400px")

## save the result
write.xlsx(as.data.frame(coefs),"Stat_result.xlsx",sheet="bionomial",row.names = FALSE,showNA=FALSE,append=TRUE)

### Tests to determine if an association exists between which state an isolate came from and which ST it belongs to
#Global testing
tbl <- table(data1$Location, data1$Phylogroup) 

# remove rows where sum of rows and sums of columns are 0
tbl <- tbl[rowSums(tbl) > 0, colSums(tbl) > 0]

# Classic Pearson χ²;  use Monte-Carlo because of many small cells
g_test <- chisq.test(tbl, simulate.p.value = TRUE, B = B) 
g_test

filtered_counts <- data1 %>%
  count(Phylogroup, Location, name = "n") %>%
  filter(n >= 3, !is.na(Location)) 

cont_df <- filtered_counts %>%
  pivot_wider(
    names_from  = Phylogroup,
    values_from = n,
    values_fill = list(n = 0)
  )

cont_mat <- cont_df %>%
  column_to_rownames("Location") %>%
  as.matrix()

# Run the global chi-square test (asymptotic) and compute Pearson residuals
chisq_res  <- chisq.test(cont_mat, simulate.p.value = TRUE, B = B)
expected   <- chisq_res$expected
residuals  <- (chisq_res$observed - expected) / sqrt(expected)

# Flatten the residuals to long form and compute p-values & FDR adjustment
res_df <- residuals %>%
  as.data.frame() %>%
  rownames_to_column("Location") %>%
  pivot_longer(
    cols       = -Location,
    names_to   = "Phylogroup",
    values_to  = "residual"
  )

obs_df <- chisq_res$observed %>%
  as.data.frame() %>%
  rownames_to_column("Location") %>%
  pivot_longer(-Location, names_to = "Phylogroup", values_to = "observed")

exp_df <- expected %>%
  as.data.frame() %>%
  rownames_to_column("Location") %>%
  pivot_longer(-Location, names_to = "Phylogroup", values_to = "expected")

res_df <- res_df %>%
  left_join(obs_df, by = c("Location", "Phylogroup")) %>%
  left_join(exp_df, by = c("Location", "Phylogroup")) %>%
  mutate(
    p_value = 2 * (1 - pnorm(abs(residual))),
    p_adj   = p.adjust(p_value, method = "BH")
  ) %>%
  arrange(p_adj)

# Identify significant State×ST cells (FDR < 0.10)
significant <- res_df %>%
  filter(p_adj < 0.10) %>%
  arrange(p_adj) %>%
  dplyr::select(-p_value) %>%
  relocate(residual, .after = "expected") 
#mutate(p_adj = pvalue(p_adj))

significant %>%
  kable("html",  digits = 3, col.names = c("Location","Phylogroup","Observed","Expected","Residual","p-value (BH)")) %>%
  kable_styling("striped", full_width = F) %>%
  scroll_box(width = "100%", height = "400px")

