fs <- list.files("../data/HMDB/hmdb_experimental_msms_spectra/")

ids <- substring(fs, 1, 11) |> unique()

db <- read.csv("../data/HMDB/compound_data.csv")

which(!ids %in% db$original_id) 
ik <- sapply(ids, function(x){db$inchikey[db$original_id == x]}) |> unlist()
writeLines(ik, "../data/HMDB/msms_inchikey.txt")


suppressPackageStartupMessages(library(xml2))

# ------------------------------------------------------------------------------
# Field name -> XML tag mapping. Edit here to add/rename columns or repoint a
# column at a different tag. Values are tag names of DIRECT children of the root.
# ------------------------------------------------------------------------------
.field_map <- c(
    adduct      = "adduct",
    charge      = "charge-type",
    adduct_mass = "adduct-mass",
    database_id = "database-id"
)

# ------------------------------------------------------------------------------
# Extract the text of a single direct-child tag of the document root.
# Returns a length-1 character, or NA_character_ when missing / nil / empty.
# ------------------------------------------------------------------------------
.extract_field <- function(doc, tag) {
    # "/*/<tag>" = element named <tag> that is a direct child of the root element,
    # regardless of the root's name. This deliberately excludes any deeper nested
    # tag of the same name (e.g. the <database-id> inside <references>).
    node <- xml_find_first(doc, sprintf("/*/%s", tag))
    
    # xml_find_first returns an xml_missing node when nothing matches.
    if (inherits(node, "xml_missing")) return(NA_character_)
    
    # Treat nil="true" (case-insensitive) as an explicit missing value.
    nil_attr <- xml_attr(node, "nil")
    if (!is.na(nil_attr) && tolower(nil_attr) == "true") return(NA_character_)
    
    txt <- xml_text(node)
    if (is.na(txt) || !nzchar(trimws(txt))) return(NA_character_)
    
    trimws(txt)
}

# ------------------------------------------------------------------------------
# Parse ONE file. Always returns a one-row data.frame with the same columns,
# even if the file is unreadable or malformed (values become NA in that case).
# ------------------------------------------------------------------------------
parse_msms_file <- function(path, field_map = .field_map) {
    print(path)
    cols <- names(field_map)
    
    na_row <- function() {
        row <- as.list(rep(NA_character_, length(cols)))
        names(row) <- cols
        out <- data.frame(file = path, stringsAsFactors = FALSE)
        out[cols] <- row
        out
    }
    
    doc <- tryCatch(
        read_xml(path),
        error = function(e) {
            warning(sprintf("Could not read '%s': %s", path, conditionMessage(e)),
                    call. = FALSE)
            NULL
        }
    )
    if (is.null(doc)) return(na_row())
    
    values <- vapply(field_map, function(tag) .extract_field(doc, tag),
                     character(1))
    
    out <- data.frame(file = path, stringsAsFactors = FALSE)
    out[cols] <- as.list(values)
    
    # adduct_mass is numeric if that column exists; non-numeric text -> NA.
    if ("adduct_mass" %in% cols) {
        out$adduct_mass <- suppressWarnings(as.numeric(out$adduct_mass))
    }
    
    out
}

# ------------------------------------------------------------------------------
# Parse a VECTOR of file paths and return a single combined data.frame,
# one row per file.
# ------------------------------------------------------------------------------
parse_msms_files <- function(paths, field_map = .field_map) {
    if (length(paths) == 0) {
        stop("No files supplied to parse_msms_files().", call. = FALSE)
    }
    rows <- lapply(paths, parse_msms_file, field_map = field_map)
    do.call(rbind, rows)
}
fs <- list.files("../data/HMDB/hmdb_experimental_msms_spectra/",full.names = T)
metadata <- parse_msms_files(fs)
metadata_sp <- left_join(metadata, db, c("database_id"= "original_id"))
write.csv(metadata_sp[,-1], file = "../data/HMDB/spectra_metadata.csv")

metadata_cmp <- db[db$original_id %in% metadata$database_id,]
write.csv(metadata_cmp, "../data/HMDB/spectra_compound_metadata.csv")
