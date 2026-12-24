################################################################################
## Human KRAS signatures of Klomp et al., Science 2024, converted to mouse gene
## sets (doi:10.1126/science.adk0775)
##
## UP = KRAS-dependent genes (expression goes DOWN when KRAS is suppressed)
## DN = KRAS-inhibited genes (expression goes UP when KRAS is suppressed)
##
## Signatures
##   PDAC_KRAS       8 human PDAC cell lines, KRAS siRNA 24 h (Data S1):
##                   FDR < 0.05, |log2FC| > 0.5, then the top 200 UP and DN.
##                   The paper does not say how the top 200 were ranked;
##                   log2FC is used here.
##   PDAC_KRAS_ERK   changed by both KRAS siRNA and ERK inhibitor (Data S4)
##   MEDRANK_KRAS_ERK  top 200 by median rank of log2FC in KRAS siRNA, ERK
##                   inhibitor and KRAS inhibitor experiments (Data S4)
##   PDAC_KRAS_IKRAS  changed by KRAS siRNA, KRAS inhibitor and Kras switch-off
##                   in the mouse iKras tumors (Data S4)
##
## Human to mouse: babelgene, best-supported ortholog of each human gene, looked
## up by human Ensembl ID, then by symbol when the ID is not found. Mouse
## Ensembl IDs are converted to the symbols of the MSigDB mouse chip. Use
## the chip version of the MSigDB gene sets and GSEA analysis they will go with.
##
## Run from the repository folder:
##   Rscript code/make_human_KRAS_signatures_mouse_gmt.R [chip version]
## The chip version is optional (default 2026.2), for example:
##   Rscript code/make_human_KRAS_signatures_mouse_gmt.R 2025.1
## In RStudio, change defaultChipVersion below instead.
##
## Input (data/): see README.md for where to download the two Science files
##   science.adk0775_data_s1.csv
##   science.adk0775_data_s4.xlsx
##   Mouse_Ensembl_Gene_ID_MSigDB.v<version>.Mm.chip
##
## Output (results/)
##   Klomp2024_human_KRAS_signatures.v<version>.Mm.symbols.gmt
##                                          mouse genes, for GSEA
##   Klomp2024_human_KRAS_signatures.Hs.symbols.gmt
##                                          original human genes (no chip used)
##   human_to_mouse_genes.v<version>.Mm.csv    every gene and its ortholog
##   human_to_mouse_summary.v<version>.Mm.csv  number of genes kept
################################################################################

defaultChipVersion <- "2026.2"

library(readxl)
library(babelgene)

## Repository folder: found from the script location with Rscript, otherwise
## from the working directory (the repository folder or code/)
scriptArg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
repoDir <- if (length(scriptArg) == 1) {
    dirname(dirname(normalizePath(sub("^--file=", "", scriptArg))))
} else if (dir.exists("data")) "." else ".."

dataDir    <- file.path(repoDir, "data")
resultsDir <- file.path(repoDir, "results")
dir.create(resultsDir, showWarnings = FALSE, recursive = TRUE)

## ---- Chip version -----------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1) {
    stop("Give only one chip version, for example 2026.2", call. = FALSE)
}
chipVersion <- if (length(args) == 1) args else defaultChipVersion
chipVersion <- sub("^v", "", chipVersion)
if (!grepl("^[0-9]{4}\\.[0-9]+$", chipVersion)) {
    stop("'", chipVersion, "' is not a chip version. Expected year.number, ",
         "for example 2026.2", call. = FALSE)
}
chipName <- paste0("Mouse_Ensembl_Gene_ID_MSigDB.v", chipVersion, ".Mm.chip")
chipUrl  <- paste0("https://data.broadinstitute.org/gsea-msigdb/msigdb/",
                   "annotations/mouse/", chipName)
message("MSigDB chip version: ", chipVersion, ".Mm")

## ---- Check the input files --------------------------------------------------
## MD5 of the files used originally. Other chip versions are not checked.
inputMd5 <- c(
    "science.adk0775_data_s1.csv"                  = "8dba49191257a6a8a61268d7b12f5bc8",
    "science.adk0775_data_s4.xlsx"                 = "b991b43804ceae3a23e80f779befcfd3",
    "Mouse_Ensembl_Gene_ID_MSigDB.v2026.2.Mm.chip" = "8fa367c1f9920cb763327a32029f125f")
inputNames <- c("science.adk0775_data_s1.csv", "science.adk0775_data_s4.xlsx",
                chipName)
inputFiles <- file.path(dataDir, inputNames)
absent <- !file.exists(inputFiles)
if (any(absent)) {
    stop("Missing in data/: ", paste(inputNames[absent], collapse = ", "),
         ". See 'Get the input files' in README.md.",
         if (absent[3]) paste0("\nIf this chip version exists, it is at ", chipUrl),
         call. = FALSE)
}
expected <- inputMd5[inputNames]
changed <- !is.na(expected) & unname(tools::md5sum(inputFiles)) != expected
if (any(changed)) {
    warning("Not the same file as the one used originally, so results may ",
            "differ: ", paste(inputNames[changed], collapse = ", "),
            call. = FALSE, immediate. = TRUE)
}

## ---- Human signatures -------------------------------------------------------
s1 <- read.csv(file.path(dataDir, "science.adk0775_data_s1.csv"),
               check.names = FALSE, na.strings = c("", "NA"))
names(s1)[1] <- "id"
up <- s1[s1$FDR < 0.05 & s1$logFC < -0.5, ]
dn <- s1[s1$FDR < 0.05 & s1$logFC >  0.5, ]
stopifnot(nrow(up) == 677, nrow(dn) == 1051)   # numbers given in the paper
up <- head(up[order(up$logFC), ], 200)
dn <- head(dn[order(-dn$logFC), ], 200)

readS4 <- function(sheet) {
    x <- suppressMessages(as.data.frame(
        read_excel(file.path(dataDir, "science.adk0775_data_s4.xlsx"),
                   sheet = sheet)))
    names(x)[1] <- "id"
    x
}

signatures <- list(
    KLOMP_HUMAN_PDAC_KRAS_UP        = up,
    KLOMP_HUMAN_PDAC_KRAS_DN        = dn,
    KLOMP_HUMAN_PDAC_KRAS_ERK_UP    = readS4("PDAC_siKRAS_ERKi_UP"),
    KLOMP_HUMAN_PDAC_KRAS_ERK_DN    = readS4("PDAC_siKRAS_ERKi_DN"),
    KLOMP_HUMAN_MEDRANK_KRAS_ERK_UP = readS4("med_rank_siKRAS_ERKi_KRASi_UP"),
    KLOMP_HUMAN_MEDRANK_KRAS_ERK_DN = readS4("med_rank_siKRAS_ERKi_KRASi_DN"),
    KLOMP_HUMAN_PDAC_KRAS_IKRAS_UP  = readS4("PDAC_siKRAS_KRASi_iKras_UP"),
    KLOMP_HUMAN_PDAC_KRAS_IKRAS_DN  = readS4("PDAC_siKRAS_KRASi_iKras_DN"))

genes <- do.call(rbind, lapply(names(signatures), function(n) {
    x <- signatures[[n]]
    data.frame(signature = n, human_ensembl = sub("\\..*$", "", x$id),
               human_symbol = x$external_gene_name)
}))

## ---- Human to mouse ---------------------------------------------------------
byId  <- orthologs(unique(genes$human_ensembl), species = "mouse")
found <- match(genes$human_ensembl, byId$human_ensembl)
genes$mouse_symbol  <- byId$symbol[found]
genes$mouse_ensembl <- byId$ensembl[found]
genes$support_n     <- byId$support_n[found]
genes$matched_by    <- ifelse(is.na(found), NA, "Ensembl ID")

todo <- is.na(found) & !is.na(genes$human_symbol)
if (any(todo)) {
    bySym <- orthologs(unique(genes$human_symbol[todo]), species = "mouse")
    m <- match(genes$human_symbol[todo], bySym$human_symbol)
    genes$mouse_symbol[todo]  <- bySym$symbol[m]
    genes$mouse_ensembl[todo] <- bySym$ensembl[m]
    genes$support_n[todo]     <- bySym$support_n[m]
    genes$matched_by[todo]    <- ifelse(is.na(m), NA, "symbol")
}

chip <- read.delim(file.path(dataDir, chipName), check.names = FALSE, quote = "")
if (!all(c("Probe Set ID", "Gene Symbol") %in% names(chip))) {
    stop(chipName, " does not have the columns 'Probe Set ID' and 'Gene Symbol'",
         call. = FALSE)
}
chipSymbol <- chip[["Gene Symbol"]][match(genes$mouse_ensembl,
                                          chip[["Probe Set ID"]])]
notInChip <- unique(genes$mouse_symbol[is.na(chipSymbol) &
                                       !is.na(genes$mouse_symbol)])
genes$mouse_symbol <- ifelse(is.na(chipSymbol), genes$mouse_symbol, chipSymbol)

## ---- Write ------------------------------------------------------------------
writeGmt <- function(column, desc, file) {
    writeLines(vapply(names(signatures), function(n) {
        g <- genes[genes$signature == n, column]
        paste(c(n, desc, unique(g[!is.na(g)])), collapse = "\t")
    }, ""), file.path(resultsDir, file))
}
writeGmt("mouse_symbol", "Klomp_2024_Science_human_signature_mouse_orthologs",
         paste0("Klomp2024_human_KRAS_signatures.v", chipVersion,
                ".Mm.symbols.gmt"))
writeGmt("human_symbol", "Klomp_2024_Science_human_signature",
         "Klomp2024_human_KRAS_signatures.Hs.symbols.gmt")

summaryTable <- do.call(rbind, lapply(names(signatures), function(n) {
    x <- genes[genes$signature == n, ]
    data.frame(signature = n, human_genes = nrow(x),
               without_mouse_ortholog = sum(is.na(x$mouse_symbol)),
               mouse_genes = length(unique(na.omit(x$mouse_symbol))))
}))
csvEnd <- paste0(".v", chipVersion, ".Mm.csv")
write.csv(genes,
          file.path(resultsDir, paste0("human_to_mouse_genes", csvEnd)),
          row.names = FALSE, na = "")
write.csv(summaryTable,
          file.path(resultsDir, paste0("human_to_mouse_summary", csvEnd)),
          row.names = FALSE)
print(summaryTable)
message("babelgene ", packageVersion("babelgene"))
message("Mouse genes not in the chip (babelgene symbol kept): ",
        if (length(notInChip)) paste(notInChip, collapse = ", ") else "none")
