library(Spectra)
library(MsBackendMsp)

sp <- Spectra(backendInitialize(MsBackendMsp(), "../data/Enveda/MoNA-export-Enveda-180.msp"))
saveRDS(sp, "../data/Enveda/spectra_object.rds")