#!/usr/bin/env Rscript
## prepare_validation_data.R
##
## Fetches the measured inputs of the replicate concordance benchmark, each
## from its study's repository at a fixed commit, and checks every file
## against the checksum recorded in
## inst/scripts/real_data/validation_inputs_md5.csv.
##
## 1. Dilution controls of Farjo et al. (2024): thirty iVar tables. RNA of
##    an Alpha (B.1.1.7) sample was spiked into a second sample at 50%,
##    10%, 5%, 2% and 1%, at three template levels (Ct 23.6, 26 and 28),
##    and every mixture was sequenced twice (replicates A and B). They go to
##    inst/scripts/real_data/dilution_controls/, with design.csv saying
##    which file is which mixture.
##    Source: https://github.com/BROOKELAB/SARS-CoV-2-within-host-evolution
##    (MIT licence), directory ivar_snpeff_outputs/dilution_output_tables.
##
## 2. Two metadata tables of Bendall et al. (2023), which the calls in
##    all_variants_filtered.tsv were never filtered on: ct_values.csv (N
##    gene Ct of each sample) and Nextclade_hhid.csv (clade and household).
##    Source: https://github.com/lauringlab/SARS-CoV-2_VOC_transmission_bottleneck
##    (no licence stated), directories Processed_data and Results.
##
## The assignment of files to mixtures is the one the study's own
## R_scripts/dilutioncontrol.R makes: it lists the directory in alphabetical
## order and names the ten files of each template level 50%A, 10%A, 5%A,
## 2%A, 1%A, 50%B, 10%B, 5%B, 2%B, 1%B. This script checks that assignment
## against the data before it writes design.csv.
##
## Run from the package root of a clone. Needs network access. The files it
## writes are kept out of the built package by .Rbuildignore.

if (!file.exists("DESCRIPTION") ||
    read.dcf("DESCRIPTION", fields = "Package")[1, 1] !=
        "WithinHostExperiment")
    stop("Run this script from the WithinHostExperiment package root.")

brooke_commit <- "fe34c8f5a8b08adeed102a0a854c5123258458eb"
lauring_commit <- "23fbd7e257a1eeebe5c3da88e9b0f3320cfb8dab"
brooke_base <- paste0("https://raw.githubusercontent.com/BROOKELAB/",
                      "SARS-CoV-2-within-host-evolution/", brooke_commit,
                      "/ivar_snpeff_outputs/dilution_output_tables/")
lauring_base <- paste0("https://raw.githubusercontent.com/lauringlab/",
                       "SARS-CoV-2_VOC_transmission_bottleneck/",
                       lauring_commit, "/")

DATA <- file.path("inst", "scripts", "real_data")
DIL <- file.path(DATA, "dilution_controls")
md5_file <- file.path(DATA, "validation_inputs_md5.csv")
dir.create(DIL, showWarnings = FALSE, recursive = TRUE)

## ---- What to fetch --------------------------------------------------------

ids <- c(paste0("2472122_", 2453182:2453191), as.character(44:63))
design <- data.frame(
    file = paste0(ids, ".ivar.tsv"),
    ct = rep(c(23.6, 26, 28), each = 10L),
    spike_in = rep(c(0.50, 0.10, 0.05, 0.02, 0.01), times = 6L),
    replicate = rep(rep(c("A", "B"), each = 5L), times = 3L),
    stringsAsFactors = FALSE
)

inputs <- rbind(
    data.frame(file = file.path(DIL, design$file),
               url = paste0(brooke_base, design$file),
               stringsAsFactors = FALSE),
    data.frame(file = file.path(DATA, c("ct_values.csv",
                                        "Nextclade_hhid.csv")),
               url = paste0(lauring_base, c("Processed_data/ct_values.csv",
                                            "Results/Nextclade_hhid.csv")),
               stringsAsFactors = FALSE)
)
inputs$file <- gsub("\\\\", "/", inputs$file)

## ---- Fetch ----------------------------------------------------------------

## The checksum of a text file is taken with carriage returns removed, as
## reproduce_all.R takes it, so that it is the checksum of the committed
## file on any platform.
md5_text <- function(files) {
    vapply(files, function(f) {
        b <- readBin(f, "raw", file.size(f))
        tf <- tempfile()
        on.exit(unlink(tf))
        writeBin(b[b != as.raw(13L)], tf)
        unname(tools::md5sum(tf))
    }, character(1), USE.NAMES = FALSE)
}

for (i in seq_len(nrow(inputs))) {
    tmp <- tempfile()
    utils::download.file(inputs$url[i], tmp, mode = "wb", quiet = TRUE)
    if (!file.copy(tmp, inputs$file[i], overwrite = TRUE))
        stop("Could not write ", inputs$file[i], ".")
    unlink(tmp)
}
inputs$md5 <- md5_text(inputs$file)

## ---- Check against the recorded checksums ---------------------------------

if (file.exists(md5_file)) {
    recorded <- utils::read.csv(md5_file, stringsAsFactors = FALSE)
    m <- match(inputs$file, recorded$file)
    if (anyNA(m))
        stop("No recorded checksum for: ",
             paste(inputs$file[is.na(m)], collapse = ", "))
    differs <- inputs$md5 != recorded$md5[m]
    if (any(differs))
        stop("Checksum differs from the recorded one for: ",
             paste(inputs$file[differs], collapse = ", "))
    message("All ", nrow(inputs), " files match ", md5_file, ".")
} else {
    utils::write.csv(inputs[, c("file", "url", "md5")], md5_file,
                     row.names = FALSE)
    message("First download: recorded ", nrow(inputs), " checksums in ",
            md5_file, ".")
}

## ---- Check the design against the data, then write it ----------------------

## The sixteen single-nucleotide markers of the spiked-in Alpha sample that
## dilutioncontrol.R follows (its three deletion markers are left out here)
markers <- c("C3267T", "C5388A", "T6954C", "A23063T", "C23271A", "C23604A",
             "C23709T", "T24506G", "G24914C", "C27972T", "G28048T",
             "A28111G", "G28280C", "A28281T", "T28282A", "C28977T")

marker_median <- vapply(design$file, function(f) {
    tab <- utils::read.delim(file.path(DIL, f), stringsAsFactors = FALSE)
    tab <- tab[!duplicated(paste0(tab$REF, tab$POS, tab$ALT)), ]
    freq <- tab$ALT_FREQ[match(markers, paste0(tab$REF, tab$POS, tab$ALT))]
    freq[is.na(freq)] <- 0
    stats::median(freq)
}, numeric(1))
design$marker_median_freq <- round(unname(marker_median), 4)

## Within each template level and replicate the marker frequency must fall
## as the spike-in falls from 50% to 1%
ordered_ok <- tapply(seq_len(nrow(design)),
                     paste(design$ct, design$replicate), function(i) {
    all(diff(design$marker_median_freq[i]) <= 0)
})
if (!all(ordered_ok))
    stop("The marker frequencies do not follow the spike-in order in: ",
         paste(names(ordered_ok)[!ordered_ok], collapse = ", "))

utils::write.csv(design, file.path(DIL, "design.csv"), row.names = FALSE)
message("Wrote ", file.path(DIL, "design.csv"))
print(design, row.names = FALSE)
