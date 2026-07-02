#-------------------------
#   01 GEO download data
#-------------------------

library(GEOquery)
library(tidyverse)
library(dplyr)

# gse collect
gse_id <- c("GSE182740","GSE120721","GSE32924","GSE27887")

# gse_list
gse_list <- lapply(gse_id, function(id){
  
  message("Downloading ", id, "......")
  getGEO(id, destdir = ".", AnnotGPL = TRUE, getGPL = TRUE)
})
names(gse_list) <- gse_id

# expert select
exprset<- lapply(gse_list, function(i){
  exprs(i[[1]])%>%
    as.data.frame()
})

# Phenotype information
pdata <- lapply(gse_list, function(i){
  pData(i[[1]])
})

# Feature information
fdata <- lapply(gse_list,function(i){
  fData(i[[1]])
})

# select Gene and ID
GPL <- lapply(fdata, function(i){
  dplyr::select(i,"ID", "Gene symbol" )
})

#-------------------------
#   02 GEO Count data
#-------------------------

# export gene ID
exprset_ID <- lapply(exprset, function(i){
  i$ID <-rownames(i)
  return(i)
})

# Gene Alignment
count <- Map(function(expr,gpl){
  left_join(expr,gpl,by='ID')},exprset_ID,GPL
)

# Keep first gene symbol
count_clean <- lapply(count, function(i){
  i$`Gene symbol`<-sapply(i$`Gene symbol`, function(x){
    strsplit(x,"///")[[1]][1]
  })
  return(i)
})

# NA and select max
count_end <-lapply(count_clean, function(i){
  i <- i %>%
    group_by(`Gene symbol`)%>%
    summarise(across(where(is.numeric), ~ max(., na.rm = TRUE)),
              across(!where(is.numeric), ~ first(.)))%>%
    ungroup()%>%
    select(-ID)
})

#-------------------------
#   03 GEO Count Coldata
#-------------------------

# GSE182740
pdata_GSE182740 <- pdata[["GSE182740"]]%>%
  dplyr::select("title","geo_accession","disease" = "characteristics_ch1.1",
                "score" = "scoring atopic dermatitis (scorad):ch1",
                "group" = "lesional (ls) vs. nonlesional (nl) vs. normal:ch1")%>%
  mutate('batch'='batch1')%>%
  dplyr::filter(disease %in% c("disease: Atopic_dermatitis", "disease: Normal_skin"))

# GSE120721
pdata_GSE120721 <- pdata[["GSE120721"]]%>%
  dplyr::select("title","geo_accession",
                "part" = "characteristics_ch1.4",
                "group" = "tissue:ch1")%>%
  mutate('batch'='batch2')%>%
  dplyr::filter(part == "region: whole_tissue")

# GSE32924
pdata_GSE32924 <- pdata[['GSE32924']]%>%
  dplyr::select("title","geo_accession",
                "group" = "source_name_ch1",
                "score" = "eczema severity:ch1")%>%
  mutate('batch'='batch3')

# GSE27887
pdata_GSE27887 <- pdata[['GSE27887']]%>%
  dplyr::select("title","geo_accession",
                "time" = "characteristics_ch1.2",
                "group" = "tissue:ch1")%>%
  dplyr::filter(time == "time: pre-treatment")%>%
  mutate('batch'='batch4')

# coldata
coldata <- pdata_GSE182740 %>%
  dplyr::select("geo_accession", type = "group",batch)%>%
  bind_rows(pdata_GSE120721 %>%
              dplyr::select("geo_accession", type = "group",batch))%>%
  bind_rows(pdata_GSE32924 %>%
              dplyr::select("geo_accession", type = "group",batch))%>%
  bind_rows(pdata_GSE27887%>%
              dplyr::select("geo_accession", type = "group",batch))%>%
  dplyr::filter(!geo_accession %in% c("GSM5535871", "GSM5535883", "GSM5535913","GSM5535914","GSM3409209","GSM815458","GSM688755"))

# countdata
countdata <- reduce(count_end, full_join, by = "Gene symbol")%>%
  as.data.frame()%>%
  dplyr::filter(!is.na(`Gene symbol`))%>%
  column_to_rownames(var = "Gene symbol")%>%
  dplyr::select(coldata$geo_accession)
