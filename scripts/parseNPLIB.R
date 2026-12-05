
fs <- list.files("../data/NPLIB1/canopus_train_export/spec_files/", pattern = "ms$", full.names = T)
inchikeys <- sapply(fs, function(f){
    spec <- readLines(f)
    ik <- spec[grepl("^>InChIKey.*", spec)]
    strsplit(ik, " ")[[1]][2]
})
ik_df <- data.frame(id = fs |> tools::file_path_sans_ext() |> basename(),
                   inchikey = inchikeys, row.names = NULL)
write.csv(ik_df, "../data/NPLIB1/inchikey.csv")



extract_metadata <- function(file_path) {
    lines <- readLines(file_path, warn = FALSE)
    
    
    ik_line <- grep("^>InChIKey\\s", lines, value = TRUE)
    inchikey <- if (length(ik_line) > 0) sub("^>InChIKey\\s+", "", ik_line[1]) else NA_character_
    
    sm_line <- grep("^#smiles\\s", lines, value = TRUE)
    smiles <- if (length(sm_line) > 0) sub("^#smiles\\s+", "", sm_line[1]) else NA_character_
    
    ad_line <- grep("^>ionization\\s", lines, value = TRUE)
    adduct <- if (length(ad_line) > 0) sub("^>ionization\\s+", "", ad_line[1]) else NA_character_
    
    pm_line <- grep("^>parentmass\\s", lines, value = TRUE)
    precursor_mz <- if (length(pm_line) > 0) {
        as.numeric(sub("^>parentmass\\s+", "", pm_line[1]))
    } else {
        pm2_line <- grep("^#precursor_mz\\s", lines, value = TRUE)
        if (length(pm2_line) > 0) as.numeric(sub("^#precursor_mz\\s+", "", pm2_line[1])) else NA_real_
    }
    
    
    data.frame(file = basename(file_path), inchikey = inchikey, smiles = smiles,
               adduct = adduct, precursor_mz = precursor_mz, stringsAsFactors = FALSE)
}

sp_meta <- do.call(rbind, lapply(fs, extract_metadata))
table(sp_meta$adduct)
# [M - H2O + H]+ [M - H4O2 + H]+        [M + H]+  [M + H3N + H]+        [M + K]+       [M + Na]+            [M]+ 
#     707             189            8030             718              20             998              47 

sp_meta$polarity <- 1
sp_meta$msLevel <- 2

write.csv(sp_meta, "../data/NPLIB1/spectra_meta.csv")

str_meta <- sp_meta |>
    dplyr::select(inchikey, smiles) |>
    dplyr::distinct(inchikey, .keep_all = TRUE)
write.csv(str_meta, "../data/NPLIB1/structure_meta.csv")




suppressPackageStartupMessages({
    library(Spectra)
    library(S4Vectors)
})

# --- Configuration ------------------------------------------------------------

# Values treated as missing.
.ms_placeholders <- c("", "na", "n/a", "none", "null", "nan", "-")

# Curated header fields. Names are Spectra variables; values are the normalised
# file keys to try, in priority order (libraries spell the same field
# differently). Edit this list to keep or drop metadata. Everything not listed
# here is discarded and reported in attr(qc, "unused_keys").
.ms_keep <- list(
    compound             = c("compound"),
    formula              = c("formula"),
    exactmass            = c("exactmass"),
    inchikey             = c("inchikey"),
    inchi                = c("inchi", "originchi", "inchi_aux"),
    smiles               = c("smiles"),
    cas_number           = c("cas_number"),
    instrument           = c("instrument", "instrumentation"),
    ion_source           = c("ion_source"),
    ionization           = c("ionization"),
    libraryname          = c("libraryname"),
    library_class        = c("library_class"),
    libraryqualitystring = c("libraryqualitystring", "libraryquality"),
    organism             = c("organism"),
    compound_source      = c("compound_source"),
    pubmed_id            = c("pubmed_id", "pubmed"),
    data_collector       = c("data_collector", "datacollector"),
    pi                   = c("pi")
)

# --- Low-level helpers --------------------------------------------------------

# Read a file as UTF-8 lines, stripping BOM and CRLF.
.read_ms_lines <- function(path) {
    con <- file(path, open = "r", encoding = "UTF-8")
    on.exit(close(con), add = TRUE)
    x <- readLines(con, warn = FALSE)
    if (!length(x)) return(character())
    x[1L] <- sub("^\ufeff", "", x[1L])
    x <- sub("\r$", "", x)
    if (any(!validUTF8(x))) x <- iconv(x, "latin1", "UTF-8", sub = "?")
    x
}

# Normalise a header key: strip ">"/"#", stray quotes, case and punctuation.
.norm_key <- function(x) {
    x <- sub("^[>#]+\\s*", "", x)
    x <- sub("['\"]+$", "", x)          # smiles' -> smiles
    x <- tolower(x)
    x <- gsub("[^a-z0-9]+", "_", x)
    gsub("^_+|_+$", "", x)              # _FILE -> file
}

.clean_val <- function(x) {
    x <- trimws(x)
    x[tolower(x) %in% .ms_placeholders] <- NA_character_
    x
}

# Split ">key value", "#key value" or "#key: value" into a key/value pair.
.split_header <- function(line) {
    c(
        key   = .norm_key(sub("^([>#][^ \t:]*).*$", "\\1", line)),
        value = .clean_val(sub("^[>#]+\\s*[^ \t:]+[ \t:]*", "", line))
    )
}

# msLevel implied by a block marker, NA if the key is not a block marker.
.block_level <- function(key) {
    if (key == "collision") return(2L)
    m <- regmatches(key, regexec("^ms([0-9]+)(peaks|merged)$", key))[[1]]
    if (length(m)) as.integer(m[2L]) else NA_integer_
}

# First number in a string: "40 eV" -> 40.
.first_number <- function(x) {
    x <- sub("^[^0-9.]+", "", x)
    x <- sub("[^0-9.]+.*$", "", x)
    suppressWarnings(as.numeric(x))
}

# Retention time in seconds: strips a unit suffix ("1078.541016s") and converts
# values given in minutes.
.parse_rtime <- function(x) {
    out <- .first_number(x)
    is_min <- !is.na(x) & grepl("min", x, ignore.case = TRUE)
    out[is_min] <- out[is_min] * 60
    out
}

# Precursor charge implied by an adduct string:
#   "[M + H]+" -> 1, "[M + 2H]2+" -> 2, "[M - H]-" -> -1, "[M]+" -> 1
.charge_from_adduct <- function(x) {
    out <- rep(NA_integer_, length(x))
    ok <- !is.na(x) & grepl("^\\[.*\\][0-9]*[+-]$", x)
    if (!any(ok)) return(out)
    tok <- regmatches(x[ok], regexpr("[0-9]*[+-]$", x[ok]))
    sign <- ifelse(substring(tok, nchar(tok)) == "-", -1L, 1L)
    mag <- suppressWarnings(as.integer(sub("[+-]$", "", tok)))
    mag[is.na(mag) | mag == 0L] <- 1L
    out[ok] <- sign * mag
    out
}

# Resolve duplicated keys: the first non-missing value wins. This is what makes
# ">InChi None" + "#InChI InChI=1S/..." resolve to the real InChI.
.merge_meta <- function(m) {
    if (!length(m)) return(m)
    keys <- unique(names(m))
    out <- vapply(keys, function(k) {
        v <- m[names(m) == k]
        v <- v[!is.na(v)]
        if (length(v)) v[[1L]] else NA_character_
    }, character(1))
    stats::setNames(out, keys)
}

# Parse peak lines: first two whitespace-separated columns, sorted by m/z.
# Lines with more than two columns are counted in `n_extra` (the extra columns,
# e.g. a relative intensity, are ignored).
.parse_peak_lines <- function(lines) {
    if (!length(lines)) {
        return(list(mz = numeric(), intensity = numeric(), n_bad = 0L, n_extra = 0L))
    }
    f <- strsplit(trimws(lines), "[ \t]+")
    nf <- lengths(f)
    ok <- nf >= 2L
    mz <- int <- rep(NA_real_, length(f))
    if (any(ok)) {
        mz[ok]  <- suppressWarnings(as.numeric(vapply(f[ok], `[[`, "", 1L)))
        int[ok] <- suppressWarnings(as.numeric(vapply(f[ok], `[[`, "", 2L)))
    }
    keep <- is.finite(mz) & is.finite(int)
    o <- order(mz[keep])
    list(mz = mz[keep][o], intensity = int[keep][o],
         n_bad = sum(!keep), n_extra = sum(nf > 2L))
}

# --- Single-file parser -------------------------------------------------------

# Returns a list of blocks: list(meta, msLevel, mz, intensity).
#
# Two passes: locate the header lines, then slice the peak lines of each block
# in one vectorised subset. No per-line buffering, so cost is linear in lines.
.parse_ms_file <- function(path) {
    lines <- .read_ms_lines(path)
    if (!length(lines)) {
        return(structure(list(), warnings = "empty file"))
    }
    
    trimmed <- trimws(lines)
    is_peak <- grepl("^[0-9]", trimmed)
    hdr <- which(startsWith(trimmed, ">") | startsWith(trimmed, "#"))
    
    blocks <- list()
    compound <- character()   # compound-level metadata, shared by all blocks
    block <- NULL             # current block: list(meta, msLevel)
    start <- 1L               # first line index that may hold peaks
    warn <- character()
    
    flush_peaks <- function(end) {
        if (end < start) return(invisible(NULL))
        rng <- start:end
        pk_idx <- rng[is_peak[rng]]
        if (!length(pk_idx) && is.null(block)) return(invisible(NULL))
        if (is.null(block)) block <<- list(meta = character(), msLevel = 2L)
        p <- .parse_peak_lines(lines[pk_idx])
        if (p$n_bad) warn <<- c(warn, sprintf("%d invalid peak line(s)", p$n_bad))
        if (p$n_extra) warn <<- c(warn, sprintf("%d peak line(s) with >2 columns, extra columns ignored", p$n_extra))
        blocks[[length(blocks) + 1L]] <<- list(
            meta      = .merge_meta(c(compound, block$meta)),
            msLevel   = block$msLevel,
            mz        = p$mz,
            intensity = p$intensity
        )
        block <<- NULL
    }
    
    for (h in hdr) {
        ln <- trimmed[[h]]
        x <- .split_header(ln)
        key <- x[["key"]]
        val <- x[["value"]]
        
        if (key == "compound") {
            flush_peaks(h - 1L)
            compound <- stats::setNames(val, key)
            start <- h + 1L
            next
        }
        
        lvl <- .block_level(key)
        if (!is.na(lvl)) {
            flush_peaks(h - 1L)
            bm <- if (key == "collision") stats::setNames(val, "collisionenergy") else character()
            block <- list(meta = bm, msLevel = lvl)
            start <- h + 1L
            next
        }
        
        if (startsWith(ln, "#")) {
            if (is.null(block)) compound <- c(compound, stats::setNames(val, key))
            next                                  # comment inside a block: ignore
        }
        
        # Ordinary ">" header: belongs to the compound metadata.
        if (!is.null(block)) {
            flush_peaks(h - 1L)
            start <- h + 1L
        }
        compound <- c(compound, stats::setNames(val, key))
    }
    flush_peaks(length(lines))
    
    attr(blocks, "warnings") <- warn
    blocks
}

# --- Main entry point ---------------------------------------------------------

# Import one or more ".ms" files into a Spectra object.
#
# paths    character vector of file paths.
# msLevel  ms levels to keep (default 2L, i.e. MS2 only). NULL keeps every block,
#          including the auxiliary ">ms1peaks"/">ms1merged" ones.
# deriveCharge  when "#charge" is missing, derive precursorCharge from the
#          adduct in ">ionization" (e.g. "[M + H]+" -> 1, "[M - H]-" -> -1).
# verbose  logical; print progress.
#
# Returns list(spectra = Spectra, qc = data.frame). The QC table has one row per
# file (file, n_blocks, n_spectra, n_peaks, status, message). Spectra variables
# include `spectrum_id` (the identifier as written in the file, unchanged) and
# `block` (1-based index of the spectrum block within that file, which
# disambiguates files that hold several spectra). Attributes:
#   "unused_keys"    header keys present in the files but not in .ms_keep
#   "duplicated_ids" identifiers occurring in more than one spectrum
#   "derived_charge" number of precursor charges derived from the adduct
read_ms_files <- function(paths, msLevel = 2L, deriveCharge = TRUE, verbose = TRUE) {
    paths <- as.character(paths)
    if (!length(paths)) stop("`paths` is empty", call. = FALSE)
    paths <- normalizePath(paths, winslash = "/", mustWork = FALSE)
    
    per_file <- vector("list", length(paths))
    qc <- vector("list", length(paths))
    
    for (i in seq_along(paths)) {
        if (!file.exists(paths[[i]])) {
            qc[[i]] <- data.frame(file = paths[[i]], n_blocks = 0L, n_spectra = 0L,
                                  n_peaks = 0L, status = "failed",
                                  message = "file not found", stringsAsFactors = FALSE)
            next
        }
        
        b <- tryCatch(.parse_ms_file(paths[[i]]), error = function(e) e)
        if (inherits(b, "error")) {
            qc[[i]] <- data.frame(file = paths[[i]], n_blocks = 0L, n_spectra = 0L,
                                  n_peaks = 0L, status = "failed",
                                  message = conditionMessage(b), stringsAsFactors = FALSE)
            next
        }
        
        warn <- attr(b, "warnings")
        idx <- seq_along(b)
        if (!is.null(msLevel)) {
            idx <- idx[vapply(b, function(x) x$msLevel %in% msLevel, logical(1))]
        }
        
        keep <- lapply(idx, function(j) {
            rec <- b[[j]]
            rec$file <- paths[[i]]
            rec$block <- j
            rec
        })
        per_file[[i]] <- keep
        
        qc[[i]] <- data.frame(
            file      = paths[[i]],
            n_blocks  = length(b),
            n_spectra = length(keep),
            n_peaks   = sum(vapply(keep, function(x) length(x$mz), 0L)),
            status    = if (length(warn)) "warning" else "ok",
            message   = if (length(warn)) paste(unique(warn), collapse = "; ") else NA_character_,
            stringsAsFactors = FALSE
        )
        
        if (verbose) {
            message(sprintf("[%d/%d] %s: %d block(s), %d kept", i, length(paths),
                            basename(paths[[i]]), length(b), length(keep)))
        }
    }
    
    qc <- do.call(rbind, qc)
    recs <- unlist(per_file, recursive = FALSE)
    n <- length(recs)
    if (!n) stop("no spectra parsed; check res$qc", call. = FALSE)
    
    # First non-missing value among candidate keys.
    get_meta <- function(i, keys) {
        m <- recs[[i]]$meta
        for (k in keys) {
            j <- match(k, names(m))
            if (!is.na(j) && !is.na(m[[j]])) return(m[[j]])
        }
        NA_character_
    }
    chr_col <- function(keys) {
        vapply(seq_len(n), get_meta, character(1), keys = keys, USE.NAMES = FALSE)
    }
    
    # --- identifiers: the file's own identifier, unchanged. Files with several
    # spectra therefore repeat it; `block` disambiguates them.
    file_vec  <- vapply(recs, `[[`, character(1), "file", USE.NAMES = FALSE)
    block_vec <- vapply(recs, `[[`, integer(1), "block", USE.NAMES = FALSE)
    ids <- vapply(seq_len(n), function(i) {
        id <- get_meta(i, c("spectrumid", "file", "filename", "internalfilename"))
        if (is.na(id)) tools::file_path_sans_ext(basename(file_vec[[i]])) else id
    }, character(1), USE.NAMES = FALSE)
    
    # --- core variables
    precursor_mz <- suppressWarnings(as.numeric(
        chr_col(c("precursor_mz", "specmz", "parentmass"))))
    
    charge <- suppressWarnings(as.integer(chr_col("charge")))
    charge[!is.na(charge) & charge == 0L] <- NA_integer_
    n_derived_charge <- 0L
    if (deriveCharge) {
        miss <- is.na(charge)
        if (any(miss)) {
            derived <- .charge_from_adduct(chr_col("ionization")[miss])
            charge[miss] <- derived
            n_derived_charge <- sum(!is.na(derived))
        }
    }
    
    polarity <- vapply(seq_len(n), function(i) {
        io <- tolower(get_meta(i, "ionmode"))
        if (!is.na(io)) {
            return(if (grepl("^neg", io)) -1L else if (grepl("^pos", io)) 1L else NA_integer_)
        }
        ion <- get_meta(i, "ionization")
        if (is.na(ion)) return(NA_integer_)
        if (grepl("\\+", ion)) 1L else if (grepl("-", ion)) -1L else NA_integer_
    }, integer(1), USE.NAMES = FALSE)
    
    rtime <- .parse_rtime(chr_col(c("rtinseconds", "rt")))
    rtime[!is.na(rtime) & rtime < 0] <- NA_real_
    
    collision <- .first_number(chr_col(c("collisionenergy", "collision_energy", "ce")))
    
    # --- curated metadata
    meta <- as.data.frame(
        stats::setNames(lapply(.ms_keep, chr_col), names(.ms_keep)),
        stringsAsFactors = FALSE
    )
    meta$exactmass <- suppressWarnings(as.numeric(meta$exactmass))
    
    cols <- c(
        list(
            msLevel         = vapply(recs, `[[`, integer(1), "msLevel", USE.NAMES = FALSE),
            rtime           = rtime,
            polarity        = polarity,
            precursorMz     = precursor_mz,
            precursorCharge = charge,
            collisionEnergy = collision,
            dataOrigin      = file_vec,
            spectrum_id     = ids,
            block           = block_vec
        ),
        as.list(meta)
    )
    cols <- cols[!duplicated(names(cols))]
    
    df <- DataFrame(cols)
    df$mz        <- IRanges::NumericList(lapply(recs, `[[`, "mz"))
    df$intensity <- IRanges::NumericList(lapply(recs, `[[`, "intensity"))
    
    sps <- Spectra(df, backend = MsBackendMemory())
    # spectraNames are stored as row names, so they must be unique. The raw
    # identifiers stay untouched in `spectrum_id`.
    spectraNames(sps) <- make.unique(ids)
    
    seen <- unique(unlist(lapply(recs, function(r) names(r$meta)), use.names = FALSE))
    attr(qc, "seen_keys") <- seen
    attr(qc, "unused_keys") <- setdiff(seen, c(
        unlist(.ms_keep, use.names = FALSE),
        "spectrumid", "file", "filename", "internalfilename", "precursor_mz",
        "specmz", "parentmass", "charge", "ionmode", "ionization", "rtinseconds",
        "rt", "collisionenergy", "collision_energy", "ce"
    ))
    attr(qc, "duplicated_ids") <- unique(ids[duplicated(ids)])
    attr(qc, "derived_charge") <- n_derived_charge
    
    list(spectra = sps, qc = qc)
}


sp_lst <- read_ms_files(fs)
saveRDS(sp_lst[["spectra"]], "../data/NPLIB1/spectra_object.rds")
