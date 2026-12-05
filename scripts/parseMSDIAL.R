library(Spectra)
library(MsBackendMsp)


be <- backendInitialize(MsBackendMsp(),
                  c("../data/MSDIAL/MSMS-Public_experimentspectra-pos-VS19.msp",
                    "../data/MSDIAL/MSMS-Public_experimentspectra-neg-VS19.msp"))
sp <- Spectra(be)
saveRDS(sp, "../data/MSDIAL/spectra_object.rds")
# df <- data.frame(ID = sp$name, inchikey = sp$inchikey, row.names = NULL)
# write.csv(df, "../data/MSDIAL/inchikey.csv")

df_spectra <- spectraData(sp) |> as.data.frame() |>
    select(name, inchikey, smiles, adduct, precursorMz, msLevel, polarity)

df_compound <- df_spectra |> select(name, inchikey, smiles) |> 
    distinct(inchikey, .keep_all = TRUE)


write.csv(df_compound, "../data/MSDIAL/compound_metadata.csv")
write.csv(df_spectra, "../data/MSDIAL/spectra_metadata.csv")
