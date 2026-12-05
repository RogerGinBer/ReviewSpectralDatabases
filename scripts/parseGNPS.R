library(Spectra)
library(MsBackendMgf)
library(webchem)
library(rcdk)
library(stringr)
library(dplyr)
source("utils.R")

fs <- list.files("../data/GNPS/files/", pattern = "mgf$", full.names = T)
be <- backendInitialize(MsBackendMgf(), fs)
sp <- Spectra(be)

sp$INCHIKEY <- NA
smiles_valid_idx <- toupper(sp$SMILES) != "N/A" & !grepl("unknown|ambiguous|n/a|^ |^H", sp$SMILES) & sp$SPECTRUMID != "CCMSLIB00000478055"
sp$INCHIKEY[smiles_valid_idx] <- chunked_analysis(sp$SMILES[smiles_valid_idx])

inchi_valid_idx <- is.na(sp$INCHIKEY) & toupper(sp$INCHI) != "N/A" & !grepl("unknown|ambiguous|n/a|^ $| Da$", sp$INCHI)
sp$INCHIKEY[inchi_valid_idx] <- chunked_analysis(sp$INCHI[inchi_valid_idx], FUN = inchi_to_inchikey)

#writeLines(sp@backend@spectraData@listData[["SMILES"]], con = "../data/GNPS/inputsmiles.smi")
sp$INCHIKEY[!is.na(sp$INCHIKEY)] |> unique() |> unlist() |> writeLines(con="../data/GNPS/unique_inchikey.txt")

adduct <- str_extract(
    sp$NAME,
    "\\[(?:\\d+)?M(?:[+-][A-Za-z0-9]+)+\\][+-]?|(?:\\d+)?M(?:[+-][A-Za-z0-9]+)+$"
)
adduct <- str_remove_all(adduct, "^\\[|\\][+-]?$") 
sp$ADDUCT <- adduct

spectra_data <- sp|>spectraData()|>as.data.frame()|>select(MSLEVEL, INCHIKEY, IONMODE, ADDUCT, precursorMz)
spectra_data$INCHIKEY <- unlist(spectra_data$INCHIKEY)
saveRDS(sp, "../data/GNPS/spectraObject_GNPS.rds")
write.csv(spectra_data, "../data/GNPS/spectra_data.csv")


structure_data <- sp|>spectraData()|>as.data.frame()|>
    select(INCHIKEY, SMILES) |> distinct(INCHIKEY, .keep_all = TRUE)
structure_data$INCHIKEY <- unlist(structure_data$INCHIKEY)
write.csv(structure_data, "../data/GNPS/structure_data.csv")


#### Synthetic  sub-libraries ####

fs_synth <- list.files("../data/GNPS_Synthesis/files/", pattern = "mgf$", full.names = T)
be_synth <- backendInitialize(MsBackendMgf(), fs_synth)
sp_synth <- Spectra(be_synth)
#writeLines(sp_synth@backend@spectraData@listData[["SMILES"]], con = "../data/GNPS/inputsmiles_synth.smi")

sp_synth$INCHIKEY <- NA
smiles_valid_idx <- toupper(sp_synth$SMILES) != "N/A" & !grepl("unknown|ambiguous|n/a|^ |^H", sp_synth$SMILES) 
sp_synth$INCHIKEY[smiles_valid_idx] <- chunked_analysis(sp_synth$SMILES[smiles_valid_idx])

# | Da$ filters inchis defined as (structure +- x Da) which to us is not a unequivocal structural assignment 
inchi_valid_idx <- is.na(sp_synth$INCHIKEY) & toupper(sp_synth$INCHI) != "N/A" & !grepl("unknown|ambiguous|n/a|^ $| Da$", sp_synth$INCHI)
sp_synth$INCHIKEY[inchi_valid_idx] <- chunked_analysis(sp_synth$INCHI[inchi_valid_idx], FUN = inchi_to_inchikey)


adduct <- str_extract(
    sp_synth$NAME,
    "\\[(?:\\d+)?M(?:[+-][A-Za-z0-9]+)+\\][+-]?|(?:\\d+)?M(?:[+-][A-Za-z0-9]+)+$"
)
adduct <- str_remove_all(adduct, "^\\[|\\][+-]?$") 
sp_synth$ADDUCT <- adduct

saveRDS(sp_synth, "../data/GNPS_Synthesis/spectraObject_GNPSsynth.rds")

sp_synth$INCHIKEY[!is.na(sp_synth$INCHIKEY)] |> unique() |> unlist() |> writeLines(con="../data/GNPS_Synthesis/unique_inchikey.txt")

spectra_data <- sp_synth|>spectraData()|>as.data.frame()|>select(MSLEVEL, INCHIKEY, IONMODE, ADDUCT, precursorMz)
spectra_data$INCHIKEY <- unlist(spectra_data$INCHIKEY)
write.csv(spectra_data, "../data/GNPS_Synthesis/spectra_data.csv")

structure_data <- sp_synth|>spectraData()|>as.data.frame()|>
    select(INCHIKEY, SMILES) |> distinct(INCHIKEY, .keep_all = TRUE)
structure_data$INCHIKEY <- unlist(structure_data$INCHIKEY)
write.csv(structure_data, "../data/GNPS_Synthesis/structure_data.csv")
