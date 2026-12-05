# library(jsonlite)
# 
# db_json <- read_json(path = "../data/MONA/MoNA-export-Experimental_Spectra.json")
# 
# subset_json <- db_json[1:1000]
# 
# is_esi <- sapply(db_json, function(x){
#     metadata <- x$metaData
#     method_idx <- sapply(metadata, function(m){m$name == "instrument type"})
#     if(!any(method_idx)) return(FALSE)
#     method <- metadata[method_idx][[1]]
#     return(grepl("ESI", method$value)[1])
# })
# 
# 
# 
# db_msp_strings <- readLines("../data/MONA/MoNA-export-Experimental_Spectra.msp")
# subset <- db_msp_strings[1:10000]
# grep("^[0-9]{1,9} NA", subset)

library(Spectra)
library(MsBackendMsp)
library(dplyr)

sp <- Spectra(backendInitialize(MsBackendMsp(), "../data/MONA/26062026/MoNA-export-LC-MS-MS_Spectra.msp"))
idx <- !grepl(pattern = "GC|EI", sp$Instrument_type) #sum(!idx) = 0
sp <- sp[idx]
ik <- sp@backend@spectraData@listData[["InChIKey"]]
writeLines(ik, "../data/MONA/inchikey.txt")
saveRDS(sp, "../data/MONA/26062026/spectra_object.rds")

spd <- spectraData(sp) |>
     as.data.frame()

library(stringr)
spd$SMILES <- coalesce(
    str_match(spd$Comments, '"SMILES=([^"]+)"')[, 2],
    str_match(spd$Comments, '"computed SMILES=([^"]+)"')[, 2]
)

spd_filt <- spd |>
     dplyr::select(InChIKey, Ion_mode, Precursor_type, PrecursorMZ, msLevel)|>
     dplyr::mutate(polarity = ifelse(Ion_mode == "P", 1, -1),
            adduct =  str_remove_all(Precursor_type, "^\\[|\\]\\d*[+-]?$") )|>
     dplyr::rename(precursorMz = PrecursorMZ)

write.csv(spd_filt, "../data/MONA/MONA_spectradata.csv")

struct_metadata <- spd |>
    dplyr::select(InChIKey, SMILES) |>
    dplyr::distinct(InChIKey, .keep_all=TRUE)

write.csv(struct_metadata, "../data/MONA/MONA_structuredata.csv", row.names = F)



# old_spec_txt <- readLines("../data/MONA/bad/MoNA-export-LC-MS-MS_Spectra.msp")
# old_ik_full <- grep("^InChIKey", old_spec_txt, value = T)
# old_ik_14chr <- substring(old_ik_full, 11, 24)
# old_ik_14chr |> unique() |> length()


# spec_txt <- readLines("../data/MONA/MoNA-export-Experimental_Spectra.msp")
# sp_type <- grep("^Spectrum_type", spec_txt, value = T)
# ik_full <- grep("^InChIKey", spec_txt, value = T)
# num_peaks <- grep("^Num Peaks", spec_txt, value = T)
# names <- grep("^Name", spec_txt, value = T)
# 
# ik_14chr <- substring(ik_full, 11, 24)
# ik_14chr |> unique() |> length()
# 
# 
# starts <- which(grepl("^Name", spec_txt))
# 
# sp <- Spectra(backendInitialize(MsBackendMsp(), "../data/MONA/debug.txt"))

