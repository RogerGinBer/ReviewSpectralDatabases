library(arrow)
library(dplyr)

#DIANA library (only detected compounds)

diana_lib <- read.csv("../data/MSnLib/combined_detected_compounds.csv")

#Rest of MSnLib (only detected)

msnlib_rest <- arrow::read_parquet("../data/MSnLib/20250828_9libraries_only_detected_cleaned.parquet")
#writeLines(msnlib_rest$canonical_smiles, "../data/MSnLib/smiles_9libraries.smi")

#Use OpenBabelGUI to convert the smiles to Inchikey
source("utils.R")
msnlib_rest$inchikey <- chunked_analysis(msnlib_rest$canonical_smiles)

#msnlib_rest$inchikey <- readLines("../data/MSnLib/9libraries.inchikey")

common_cols <- intersect(colnames(diana_lib), colnames(msnlib_rest))
msnlib_all <- rbind(diana_lib[,common_cols], msnlib_rest[,common_cols])
write.csv(msnlib_all, "../data/MSnLib/merged_library.csv")


#Getting spectral metadata of what we have (Zenodo submission v8)

library(Spectra)
library(MsBackendMgf)
fs <- list.files("../data/MSnLib/Zenodo_v8/", "mgf$", full.names = T)
sp <- Spectra(backendInitialize(MsBackendMgf(), fs)) #Takes a while

saveRDS(sp, "../data/MSnLib/Zenodo_v8/spectra_object.rds")

sp_meta <- spectraData(sp) |>
    as.data.frame() |>
    select(MSLEVEL, precursorMz, INCHIAUX, ADDUCT, SPECTYPE, COLLISION_ENERGY, USI) |>
    mutate(polarity = ifelse(grepl("\\+$", ADDUCT), 1, -1))|>
    dplyr::rename(inchikey = INCHIAUX, adduct = ADDUCT, msLevel = MSLEVEL)
write.csv(sp_meta, "../data/MSnLib/Zenodo_v8/spectra_metadata.csv")
