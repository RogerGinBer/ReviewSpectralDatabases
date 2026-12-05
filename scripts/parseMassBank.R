library(MsBackendMsp)
library(Spectra)
library(tidyr)
source("utils.R")

sp <- Spectra(backendInitialize(MsBackendMsp(), file = "../data/MassBank/MassBank_NISTformat.msp"))
spd <- spectraData(sp)

#Try to fill in missing inchikeys where smiles information is there and it's valid
incomplete_idx <-is.na(spd$InChIKey) & !grepl("\\*",spd$smiles) & spd$smiles != "N/A"
incomplete_rows <- spd$smiles[incomplete_idx] #853

missing_ik <- chunked_analysis(incomplete_rows)|>unlist()
spd$InChIKey[incomplete_idx] <- missing_ik

spd$Instrument_type |> table() |> sort(decreasing = T)

idx <- !grepl(pattern = "GC|EI", spd$Instrument_type)
ik <- spd$InChIKey[idx] #124858

metadata_idx <- idx & (!is.na(spd$InChIKey))
meta <- dplyr::select(as.data.frame(spd)[metadata_idx,], Spectrum_type, InChIKey, Ion_mode, Precursor_type, PrecursorMZ) |>
    dplyr::mutate(Ion_mode = ifelse(Ion_mode == "POSITIVE", 1, -1)) |>
    dplyr::rename(polarity = Ion_mode,
                  precursorMz = PrecursorMZ,
                  msLevel = Spectrum_type, 
                  adduct = Precursor_type)
write.csv(meta,"../data/MassBank/spectra_metadata.csv",row.names = F)

saveRDS(sp[metadata_idx], "../data/MassBank/spectra_object.rds")

ik <- ik[!is.na(ik)] #124343
cmp_df <- data.frame(Name = spd$Name[metadata_idx], InChIKey = ik, SMILES = spd$smiles[metadata_idx]) |>
    distinct(InChIKey, .keep_all = T)
write.csv(cmp_df,"../data/MassBank/compound_metadata.csv",row.names = F)

writeLines(ik, "../data/MassBank/inchikey.txt")
