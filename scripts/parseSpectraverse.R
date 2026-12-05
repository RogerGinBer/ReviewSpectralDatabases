library(Spectra)
library(MsBackendMgf)

sp <- Spectra(backendInitialize(MsBackendMgf(),file="../data/Spectraverse/spectraverse-1.0.2.mgf"))

saveRDS(sp, "../data/Spectraverse/spectra_object.rds")

