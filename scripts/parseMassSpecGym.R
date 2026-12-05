library(Spectra)

msg_data <- read.csv("../data/MassSpecGym/MassSpecGym_all_data.csv")

# msg_data$intensity <- lapply(msg_data$intensities, function(x){strsplit(x, ",")[[1]]|>as.numeric()})
# msg_data$mz <- lapply(msg_data$mzs, function(x){strsplit(x, ",")[[1]]|>as.numeric()})
# 
# 
# sp <- Spectra(backendInitialize(MsBackendDataFrame(), msg_data))

fs <- "../data/MassSpecGym/MassSpecGym1.5.mgf"
be <- backendInitialize(MsBackendMgf(), fs)
sp <- Spectra(be)

saveRDS(sp, "../data/MassSpecGym/spectra_object.rds")
