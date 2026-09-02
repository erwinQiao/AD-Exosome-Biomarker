#=============================================================================
# 01 - Download and preprocess GEO bulk transcriptomic datasets
#=============================================================================
# Purpose:
#   Download four atopic dermatitis (AD) microarray datasets from GEO,
#   map probe IDs to gene symbols, assemble sample metadata across studies,
#   and build the merged expression matrix `countdata` plus sample metadata
#   `coldata` used by all downstream bulk analyses (scripts 02-06).
#
# Inputs:
#   - GEO series: GSE182740, GSE120721, GSE32924, GSE27887
#
# Outputs:
#   - countdata : genes x samples expression matrix (gene symbols as
#                 rownames), checkpointed to data/countdata.qs
#   - coldata   : sample metadata (geo_accession, type, batch), kept in
#                 memory for script 02
#
# Sample groups (target labels): AL = acute lesional skin,
#   ANL = non-acute lesional skin, Normal = healthy control skin.
#   Each dataset is treated as one batch (batch1-batch4) for ComBat batch
#   correction in script 02.
#=============================================================================

library(GEOquery)
library(tidyverse)
library(dplyr)
library(qs)

# Create the download/cache directory for GEO SOFT and GPL files
dir.create("./data/GEO", recursive = TRUE)

# GEO series accessions to integrate
gse_id <- c("GSE182740","GSE120721","GSE32924","GSE27887")

# Download each series (expression + GPL annotation) via getGEO;
# files are cached under data/GEO/ and reused on subsequent runs
gse_list <- lapply(gse_id, function(id){

  message("Downloading ", id, "......")
  getGEO(id, destdir = "./data/GEO", AnnotGPL = TRUE, getGPL = TRUE)
})
names(gse_list) <- gse_id

# Expression matrices (probes x samples, one per dataset)
exprset<- lapply(gse_list, function(i){
  exprs(i[[1]])%>%
    as.data.frame()
})

# Phenotype data (sample metadata, one row per GSM sample)
pdata <- lapply(gse_list, function(i){
  pData(i[[1]])
})

# Feature data (probe annotation from the GPL platform)
fdata <- lapply(gse_list,function(i){
  fData(i[[1]])
})

# Keep probe ID and gene symbol columns from the platform annotation
GPL <- lapply(fdata, function(i){
  dplyr::select(i,"ID", "Gene symbol" )
})

#------------------------------------------------------------------------
#                          02 Map probes to gene symbols
#------------------------------------------------------------------------

# Attach probe ID as an explicit column to each expression matrix
exprset_ID <- lapply(exprset, function(i){
  i$ID <-rownames(i)
  return(i)
})

# Left-join each expression matrix with its platform annotation by probe ID
count <- Map(function(expr,gpl){
  left_join(expr,gpl,by='ID')},exprset_ID,GPL
)

# Probes annotated with multiple genes ("GENE1///GENE2///..."):
# keep the first gene symbol only
count_clean <- lapply(count, function(i){
  i$`Gene symbol`<-sapply(i$`Gene symbol`, function(x){
    strsplit(x,"///")[[1]][1]
  })
  return(i)
})

# Collapse multiple probes mapping to the same gene symbol:
# keep the maximum expression value per gene; drop probes with no symbol
count_end <-lapply(count_clean, function(i){
  i <- i %>%
    group_by(`Gene symbol`)%>%
    summarise(across(where(is.numeric), ~ max(., na.rm = TRUE)),
              across(!where(is.numeric), ~ first(.)))%>%
    ungroup()%>%
    select(-ID)
})

#------------------------------------------------------------------------
#                  03 Build sample metadata (coldata)
#------------------------------------------------------------------------

# For each study, extract the group label and study-specific covariates,
# and tag the dataset as a batch for ComBat correction in script 02.
# NOTE: group labels are NOT yet harmonised across studies; each dataset
# keeps its original label vocabulary.

# GSE182740 (batch1): AD, psoriasis and normal skin biopsies.
#   Keep only atopic dermatitis and normal skin samples
#   (psoriasis and mixed-disease samples are excluded).
#   Group label uses original values: LS / NL / Normal.
pdata_GSE182740 <- pdata[["GSE182740"]]%>%
  dplyr::select("title","geo_accession","disease" = "characteristics_ch1.1",
                "score" = "scoring atopic dermatitis (scorad):ch1",
                "group" = "lesional (ls) vs. nonlesional (nl) vs. normal:ch1")%>%
  mutate('batch'='batch1')%>%
  dplyr::filter(disease %in% c("disease: Atopic_dermatitis", "disease: Normal_skin"))

# GSE120721 (batch2): laser-capture microdissected AD skin.
#   Keep only whole-tissue biopsies (LCM epidermis/dermis fractions excluded).
#   Group label uses original values: LS / NL / NN.
pdata_GSE120721 <- pdata[["GSE120721"]]%>%
  dplyr::select("title","geo_accession",
                "part" = "characteristics_ch1.4",
                "group" = "tissue:ch1")%>%
  mutate('batch'='batch2')%>%
  dplyr::filter(part == "region: whole_tissue")

# GSE32924 (batch3): AD lesional, non-lesional and normal skin.
#   Group label (source_name) already uses AL / ANL / Normal.
pdata_GSE32924 <- pdata[['GSE32924']]%>%
  dplyr::select("title","geo_accession",
                "group" = "source_name_ch1",
                "score" = "eczema severity:ch1")%>%
  mutate('batch'='batch3')

# GSE27887 (batch4): NB-UVB phototherapy study with paired pre/post biopsies.
#   Keep only baseline (pre-treatment) biopsies; post-treatment excluded.
#   Group label uses original values: lesional skin / non-lesional skin.
pdata_GSE27887 <- pdata[['GSE27887']]%>%
  dplyr::select("title","geo_accession",
                "time" = "characteristics_ch1.2",
                "group" = "tissue:ch1")%>%
  dplyr::filter(time == "time: pre-treatment")%>%
  mutate('batch'='batch4')

# Combine metadata across the four studies.
# Exclude seven low-quality arrays identified by sample-level QC
# (pre-specified exclusion, applied before any differential analysis).
coldata <- pdata_GSE182740 %>%
  dplyr::select("geo_accession", type = "group",batch)%>%
  bind_rows(pdata_GSE120721 %>%
              dplyr::select("geo_accession", type = "group",batch))%>%
  bind_rows(pdata_GSE32924 %>%
              dplyr::select("geo_accession", type = "group",batch))%>%
  bind_rows(pdata_GSE27887%>%
              dplyr::select("geo_accession", type = "group",batch))%>%
  dplyr::filter(!geo_accession %in% c("GSM5535871", "GSM5535883", "GSM5535913","GSM5535914","GSM3409209","GSM815458","GSM688755"))

# raw labels (LS/NL/Normal, LS/NL/NN, AL/ANL/Normal, lesional skin/
# non-lesional skin). Script 02 requires unified labels "AL"/"ANL"/"Normal".
# Recode before proceeding, e.g.:
#   LS / "lesional skin"      -> "AL"
#   NL / "non-lesional skin"  -> "ANL"
#   NN / Normal               -> "Normal"

# Merge expression matrices across studies by gene symbol (full outer join),
# drop rows without a gene symbol, and order columns to match coldata
countdata <- reduce(count_end, full_join, by = "Gene symbol")%>%
  as.data.frame()%>%
  dplyr::filter(!is.na(`Gene symbol`))%>%
  column_to_rownames(var = "Gene symbol")%>%
  dplyr::select(coldata$geo_accession)

# Checkpoint: save the merged expression matrix for reproducibility
qsave(countdata,file = "./data/countdata.qs")
qsave(coldata, file = "./data/coldata.qs")
