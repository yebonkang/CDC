rm(list = ls())

library(dplyr)
library(readxl)
library(stringr)
library(xlsx)

##### Load files #####
anno_file <- "pangenome_annotation.xlsx"
cog_file <- "C:/Users/bigye/OneDrive/바탕 화면/tool_scripts & database/KEGG_db/COG_category.csv"
out_file <- "Summary_table.xlsx"

anno <- read_excel(anno_file)
cog_map <- read.csv(cog_file)

##### Helpers #####
is_blank <- function(x) {
  is.na(x) | str_trim(as.character(x)) == "" | str_trim(as.character(x)) == "-"
}

is_valid_cog <- function(x) {
  !is_blank(x) & str_trim(as.character(x)) != "-"
}

#"Hypothetical protein" if Annotation starts or end with "hypothetical protein"
is_hypothetical_only <- function(x) {
  txt <- tolower(str_trim(as.character(x)))
  txt[is.na(txt)] <- ""
  txt <- gsub("\\s+", " ", txt)
  txt != "" & str_detect(txt, "hypothetical protein")
}

first_non_blank <- function(...) {
  vals <- list(...)
  out <- vals[[1]]
  for (i in seq_along(vals)) {
    cur <- vals[[i]]
    out <- ifelse(is_blank(out) & !is_blank(cur), as.character(cur), as.character(out))
  }
  out
}
# 
# ############ Dummy code for testing ############################
# test<-anno %>% 
#   mutate(.nonuniq_split = str_split_fixed(as.character(`Non-unique Gene name`), ";", 2),
#          .nonuniq_first = str_trim(ifelse(str_trim(.nonuniq_split[, 1]) == "", gsub(";.*","",.nonuniq_split[, 2]), .nonuniq_split[, 1]))) %>% 
#   relocate(.nonuniq_first,.after=`Non-unique Gene name`) %>% 
#   filter(str_detect(`Non-unique Gene name`,";"))

##### Primary label and source #####
summary_tbl <- anno %>%
  mutate(
    .vf_present = !is_blank(VFcategory),
    .mob_present = !is_blank(Major.mobileOG.Category),
    .cog_present = is_valid_cog(COG_category),
    .hypo_only = is_hypothetical_only(Annotation),
    .has_phage_nonuniq = str_detect(tolower(Annotation), "phage"),
    .has_transposase_nonuniq = str_detect(tolower(Annotation), "transposase"),
    # Gene name fix 
    .nonuniq_split = str_split_fixed(as.character(`Non-unique Gene name`), ";", 2),
    .nonuniq_first = str_trim(ifelse(str_trim(.nonuniq_split[, 1]) == "", gsub(";.*","",.nonuniq_split[, 2]), .nonuniq_split[, 1])),
    ###Primary label
    Primary_label = case_when(
      .vf_present ~ as.character(VFcategory),
      .mob_present ~ as.character(Major.mobileOG.Category),
      .cog_present ~ as.character(COG_category),
      .has_phage_nonuniq ~ "phage",
      .has_transposase_nonuniq ~ "integration/excision",
      .hypo_only ~ "Hypothetical",
      TRUE ~ "Others"
    ),
    label_source = case_when(
      .vf_present ~ "VFDB",
      .mob_present ~ "MobileOG",
      .cog_present ~ "Eggnog",
      .has_phage_nonuniq | .has_transposase_nonuniq ~ "MobileOG",
      TRUE ~ "Prokka"
    ),
    Gene_name = case_when(
      .vf_present ~ as.character(gene_symbol),
      is_blank(VFcategory) & !is_blank(.nonuniq_first) ~ .nonuniq_first,
      TRUE ~ as.character(Gene)
    ),
    Description = first_non_blank(Function, Description, Annotation)
  ) %>%
  relocate(c(Primary_label,label_source,Gene_name,Description),.after=Gene)

##### Append VFDB prefix in Primary_label #####
summary_tbl <- summary_tbl %>%
  mutate(
    Primary_label = case_when(
      label_source == "VFDB" ~ paste0("Virulence: ", Primary_label),
      TRUE ~ Primary_label
    )
  )

########## For Gene=="group_*", if Gene_name matches Gene from other annotation results, use the 
##### Rescue Panaroo Others/Hypothetical with Non-unique Gene name -> Gene match #####
gene_lookup <- summary_tbl %>%
  filter(!is_blank(Gene_name), !(label_source == "Prokka" & Primary_label %in% c("Hypothetical", "Others"))) %>% 
  mutate(.Gene_key = str_trim(as.character(Gene_name))) %>%
  group_by(.Gene_key) %>%
  summarise(
    .lookup_primary = first(Primary_label),
    .lookup_source = first(label_source),
    .lookup_description=first(Description),
    .groups = "drop"
  )

summary_tbl <- summary_tbl %>%
  left_join(gene_lookup, by = c(".nonuniq_first" = ".Gene_key")) %>%
  mutate(
    .is_anno_unknown = label_source == "Prokka" & Primary_label %in% c("Hypothetical", "Others"),
    Primary_label = case_when(
      .is_anno_unknown & !is_blank(.lookup_primary) ~ .lookup_primary,
      TRUE ~ Primary_label
    ),
    label_source = case_when(
      .is_anno_unknown & !is_blank(.lookup_source) ~ .lookup_source,
      TRUE ~ label_source
    ),
    Description = case_when(
      .is_anno_unknown & !is_blank(.lookup_description) ~ .lookup_description,
      TRUE ~ Description
    ),
  ) %>% 
  select(-starts_with(".")) 
  


##### Add COG class mapping #####
cog_ref <- cog_map %>%
  mutate(
    .id = toupper(str_trim(as.character(COG_id))),
    .desc = str_trim(as.character(Description)),
    .class = str_trim(as.character(`COG.Class`))
  ) %>%
  filter(!is_blank(.id)) %>%
  distinct() %>%
  select(.id, .desc, .class)

make_cog_meta <- function(cog_key, ref_tbl) {
  key <- toupper(str_trim(as.character(cog_key)))
  if (is_blank(key) || key == "-") return(NA_character_)
  
  chars <- str_split(key, "", simplify = TRUE)
  chars <- chars[chars != ""]
  chars <- chars[str_detect(chars, "^[A-Z]$")]
  chars <- unique(chars)
  if (length(chars) == 0) return(NA_character_)
  
  class_vec <- ref_tbl %>%
    filter(.id %in% chars, !is_blank(.class)) %>%
    pull(.class) %>%
    unique()
 
  meta_vec <- sort(unique(class_vec)) # Append the COG Class alphabetically 
  paste(meta_vec, collapse = "/")
}
       
summary_tbl2 <- summary_tbl %>%
  rowwise() %>%
  mutate(.cog_meta = if (label_source == "Eggnog") make_cog_meta(Primary_label, cog_ref) else NA_character_) %>%
  ungroup() %>%
  mutate(
    Plot_class = case_when(
      label_source == "VFDB" ~ "Virulence",
      label_source == "Eggnog" & !is_blank(.cog_meta) ~ .cog_meta,
      label_source == "MobileOG" & str_detect(tolower(Primary_label), "phage") ~ "Phage",
      label_source == "MobileOG" & str_detect(tolower(Primary_label), "integration/excision|integration|excision|transfer") ~ "MGE",
      label_source == "MobileOG" & str_detect(tolower(Primary_label), "replication/recombination/repair") ~ "Replication/Recombination",
      label_source == "MobileOG" & str_detect(tolower(Primary_label), "stability/transfer/defense") ~ "Stability/Transfer/Defense",
      TRUE ~ "Hypothetical/Unknown"
    )
  ) %>%
  select(-starts_with(".")) %>% 
  relocate(Plot_class,.after=Gene)


#Check
summary_tbl2 %>% 
  filter(label_source=="Eggnog") %>% 
  filter(str_detect(Plot_class,"/")) %>% 
  filter(nchar(Primary_label)>1) %>% 
  pull(Plot_class) %>% 
  unique()
  

##### Write output #####
write.xlsx(as.data.frame(summary_tbl2),"summary_table.xlsx",showNA=FALSE,row.names=FALSE)
