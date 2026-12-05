library(jsonlite)
library(dplyr)
library(Spectra)
load("../../IvanArchive/faizan_model/metlin.RData")

iks <- sapply(metlin, function(x){
    if (any(x[["spectra"]]$type == "experimental")){
        return(x[["InChIKEY"]])
    } else
        return(NULL)
}) |> unlist()
writeLines(iks, "../data/METLIN/inchikeys_experimental.txt")


clean_smiles <- function(s) {
    s <- iconv(s, from = "latin1", to = "UTF-8", sub = "")
    s <- sub("\t.*", "", s)   # keep only the part before the first tab
    s <- trimws(s)             # strip any remaining whitespace / newlines
    ifelse(s == "", NA_character_, s)
}

result <- do.call(rbind, lapply(metlin, function(x) {
    if (any(x[["spectra"]]$type == "experimental")) {
        data.frame(
            molid = x[["molid"]],
            InChIKey  = x[["InChIKEY"]],
            name = x[["name"]],
            SMILES = clean_smiles(if (!is.null(x[["smilefile"]])) x[["smilefile"]] else ""),
            stringsAsFactors = FALSE
        )
    }
}))
write.csv(result, "../data/METLIN/structure_metadata.csv")


spec_data <- do.call(rbind, lapply(metlin, function(x) {
    x[["spectra"]]
})) |> filter(type == "experimental") |> left_join(result, by = "molid")
table(spec_data$Inst)


library(rcdk)

smiles_to_mw <- function(smiles) {
    if (is.na(smiles)) return(NA_real_)
    mol <- tryCatch(parse.smiles(smiles)[[1]], error = function(e) NULL)
    if (is.null(mol)) return(NA_real_)
    get.exact.mass(mol)   # monoisotopic mass using most abundant isotope per element
}

examples_id <- which(!duplicated(spec_data$adductkey))
mw <- sapply(spec_data$SMILES, smiles_to_mw)
spec_data$delta_m <- spec_data$precursor - mw
tapply(spec_data$delta_m, spec_data$adductkey, function(x){median(x, na.rm=TRUE)})

ad_dict <- c("M+H", "M-H", "M+Na", "M+Cl", "M+H-H2O", "M+") #Deduced manually using precursor delta_m as the adductkey code translation was nowhere to be found. This covers >99.7% of all spectra 
spec_data$adduct <- ad_dict[spec_data$adductkey]
write.csv(spec_data, "../data/METLIN/spectra_metadata.csv")



load("../../IvanArchive/faizan_model/metlin_msms.RData")

metlin.msms_list <- lapply(metlin.msms,function(x){data.frame(id=x[["specid"]], mz=I(list(x[["mz"]])), intensity=I(list(x[["int"]])))})
metlin_ms2_df <- do.call(rbind,metlin.msms_list)
metlin_ms2_df <- metlin_ms2_df[metlin_ms2_df$id %in% spec_data$specid,]

spec_data <- left_join(spec_data, metlin_ms2_df, c("specid"="id"))
spec_data$mz_order <- lapply(spec_data$mz, function(x){order(x)})
spec_data$intensity <- lapply(seq(nrow(spec_data)), function(i){
    spec_data$intensity[[i]][spec_data$mz_order[[i]]]
})
spec_data$mz <- lapply(spec_data$mz, function(x){sort(x)})
sp <- Spectra(backendInitialize(MsBackendDataFrame(), spec_data))
saveRDS(sp, "../IvanArchive/faizan_model/spectra_object.rds")
