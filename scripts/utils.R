chunked_analysis <- function(lst, FUN = smiles_to_inchikey){
    remaining <- seq_along(lst)
    out <- vector("list", length(lst))
    while(length(remaining)){
        print(length(remaining))
        idx <- 1:min(1000, length(remaining))
        smiles <- FUN(lst[remaining[idx]])
        if (length(smiles) == length(idx)){
            out[remaining[idx]] <- smiles
            remaining <- remaining[-idx]
            next
        }
        idx <- 1:min(100, length(remaining))
        smiles <- FUN(lst[remaining[idx]])
        if (length(smiles) == length(idx)){
            out[remaining[idx]] <- smiles
            remaining <- remaining[-idx]
            next
        }
        idx <- 1:min(10, length(remaining))
        smiles <- FUN(lst[remaining[idx]])
        if (length(smiles) == length(idx)){
            out[remaining[idx]] <- smiles
            remaining <- remaining[-idx]
            next
        }
        idx <- 1
        smiles <- FUN(lst[remaining[idx]])
        if (length(smiles) == length(idx)){
            out[remaining[idx]] <- smiles
            remaining <- remaining[-idx]
            next
        }
    }
    return(out)
}


smiles_to_inchikey <- function(smiles, keep_temp = FALSE){
    writeLines(smiles, "temp_smiles.txt")
    shell("obabel -e -i smi temp_smiles.txt -o inchikey -O temp_inchikey.txt",)
    inchikeys <- readLines("temp_inchikey.txt")     
    if (!keep_temp) file.remove(c("temp_smiles.txt", "temp_inchikey.txt"))
    if(!length(inchikeys)) return(NA)
    return(inchikeys)
}

inchi_to_inchikey <- function(inchi, keep_temp = FALSE){
    writeLines(inchi, "temp_inchi.txt")
    shell("obabel -i inchi temp_inchi.txt -o inchikey -O temp_inchikey.txt",)
    inchikeys <- readLines("temp_inchikey.txt")
    if (!keep_temp) file.remove(c("temp_inchi.txt", "temp_inchikey.txt"))
    if(!length(inchikeys)) return(NA)
    return(inchikeys)
}
