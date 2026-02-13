## header ---------------------------------------------------------------------

### This one searches for a PGGB decomposed VCF file in "dock-dat".  
### It plots the density of SNPs within
### the sliding windows (set by winSize and winStep) 
### of the candidate introgressed strains (set in "dtCands") and prints 
### the corresponding dot in red if also the paradoxus outgroup strain 
### (donorName) bears the same allele of the candidate 
### in at least one SNP within the window.

options(scipen = 999)
options(stringsAsFactors = F)
rm(list = ls())
library(data.table)
library(this.path)
library(scriptName)
library(stringr)
library(ggplot2)

## function(s) ----------------------------------------------------------------

GetVcfMeta <- function(pathVcf) {
  ### find the header line "#CHROM" and extract sample names
  con <- if (grepl("\\.gz$", pathVcf)) {
    gzfile(pathVcf, "rt")
  } else {
    file(pathVcf, "rt")
  }
  on.exit(close(con))
  
  i <- 0L
  lnChrom <- NA_integer_
  hdr <- NULL
  
  repeat {
    x <- readLines(con, n = 1)
    if (length(x) == 0) break
    i <- i + 1L
    if (startsWith(x, "#CHROM")) {
      lnChrom <- i
      hdr <- strsplit(sub("^#", "", x), "\t", fixed = F)[[1]]
      break
    }
  }
  
  if (is.na(lnChrom) || is.null(hdr)) {
    ### stop prints "Error: " by default
    stop("could not find #CHROM header line in VCF.")
  }
    
  
  vtFix <- c("CHROM", "POS", "ID", "REF", "ALT",
             "QUAL", "FILTER", "INFO", "FORMAT")
  if (!all(vtFix %in% hdr)) {
    ### stop prints "Error: " by default
    stop("VCF header is missing expected fixed fields.")
  }
  
  vtSmp <- hdr[(match("FORMAT", hdr) + 1L):length(hdr)]
  
  return(list(lnChrom = lnChrom, hdr = hdr, vtSmp = vtSmp))
}

ReadVcfDT <- function(pathVcf, lnChrom) {
  ### fread starting at "#CHROM" line
  if (grepl("\\.gz$", pathVcf)) {
    dtV <- fread(cmd = paste("zcat", shQuote(pathVcf)),
                 skip = lnChrom - 1L, sep = "\t", header = T, data.table = T)
  } else {
    dtV <- fread(pathVcf, skip = lnChrom - 1L, sep = "\t",
                 header = T, data.table = T)
  }
  
  ### standardise the column name if fread keeps "#CHROM"
  if ("#CHROM" %in% names(dtV)) setnames(dtV, "#CHROM", "CHROM")
  
  return(dtV)
}

IsBiallelicSnp <- function(dt) {
  ### biallelic SNP: REF and ALT are single nucleotides, no multi-ALT
  bon <- nchar(dt$REF) == 1 &
    nchar(dt$ALT) == 1 &
    !grepl(",", dt$ALT, fixed = F) &
    dt$REF %in% c("A", "C", "G", "T") &
    dt$ALT %in% c("A", "C", "G", "T")
  
  return(bon)
}

GetValidGT <- function(v) {
  ### take "GT" from sample field, normalise phased to unphased
  ### keep partial-missing (e.g. "./1", "1/.") as callable
  gt <- sub(":.*$", "", v)
  gt <- gsub("\\|", "/", gt, perl = T)

  gt[is.na(gt) | gt == ""] <- "."

  ### normalise fully-missing genotypes to "." (works for any ploidy)
  ### e.g. ".", "./.", ".|.", "././.", etc.
  gtNoSep <- gsub("/", "", gt, fixed = T)
  gt[gtNoSep != "" & grepl("^\\.+$", gtNoSep, perl = T)] <- "."

  return(gt)
}

MakeWindows <- function(dtPos, winSize = 500L, winStep = 100L) {
  ### dtPos must have CHROM, POS
  dtWinzoz <- dtPos[, .(minPos = min(POS), maxPos = max(POS)), by = CHROM]
  dtInter <- rbindlist(lapply(seq(1:nrow(dtWinzoz)), function(i) {
    chr <- dtWinzoz$CHROM[i]
    p1 <- dtWinzoz$minPos[i]
    p2 <- dtWinzoz$maxPos[i]
    ### ensure at least one window
    if (p2 < p1) return(NULL)
    
    vtStart <- seq(from = p1, to = max(p1, p2 - winSize + 1L), by = winStep)
    if (length(vtStart) == 0) vtStart <- p1
    
    data.table(Chrom_id = chr,
               Win_start = vtStart,
               Win_end = vtStart + winSize - 1L)
  }), fill = T)
  
  dtInter[, Win_mid := (Win_start + Win_end) / 2]
  setkey(dtInter, Chrom_id, Win_start, Win_end)
  return(dtInter)
}

CountSnpInWindows <- function(dtSnp, dtWin, colAcc, colDon) {
  ### dtSnp must have CHROM, POS, and the sample genotype column
  ### define "SNPs in the sample" as biallelic SNP records 
  ### where sample GT != 0/0 and not missing
  dtT <- dtSnp[, .(Chrom_id = CHROM, POS,
                   Sample_gt = get(colAcc),
                   Donor_gt = get(colDon))]
  
  dtT[, Sample_gt := GetValidGT(Sample_gt)]
  dtT[, Donor_gt := GetValidGT(Donor_gt)]
  
  ### keep only callable genotypes
  dtT <- dtT[Sample_gt != "."]
  
  ### ALT presence (biallelic loci): allele index '1'
  dtT[, isVarS := grepl("1", Sample_gt, fixed = T)]
  dtT[, isVarD := Donor_gt != "." & grepl("1", Donor_gt, fixed = T)]
  dtT[, isShared := Sample_gt != "." & Donor_gt != "." & isVarS & isVarD]
  
  ### point-intervals for foverlaps
  dtT[, `:=`(Snp_start = POS, Snp_end = POS)]
  setkey(dtT, Chrom_id, Snp_start, Snp_end)
  
  ### overlaps and count sample ALT calls per window
  dtOvlS <- foverlaps(dtT[isVarS == T, .(Chrom_id, Snp_start, Snp_end)],
                      dtWin,
                      by.x = c("Chrom_id", "Snp_start", "Snp_end"),
                      by.y = c("Chrom_id", "Win_start", "Win_end"),
                      type = "within", nomatch = 0L)
  dtCntS <- dtOvlS[, .N, by = .(Chrom_id, Win_start, Win_end, Win_mid)]
  setnames(dtCntS, "N", "nSnp")
  
  ### overlaps and count shared ALT calls (sample and donor both carry ALT)
  dtOvlSh <- foverlaps(dtT[isShared == T, .(Chrom_id, Snp_start, Snp_end)],
                       dtWin,
                       by.x = c("Chrom_id", "Snp_start", "Snp_end"),
                       by.y = c("Chrom_id", "Win_start", "Win_end"),
                       type = "within", nomatch = 0L)
  dtCntSh <- dtOvlSh[, .N, by = .(Chrom_id, Win_start, Win_end, Win_mid)]
  setnames(dtCntSh, "N", "nShared")
  
  ### include windows without SNPs (sample ALT) and without shared ALT
  dtOut <- merge(dtWin, dtCntS,
                 by = c("Chrom_id", "Win_start", "Win_end", "Win_mid"),
                 all.x = T)
  dtOut <- merge(dtOut, dtCntSh,
                 by = c("Chrom_id", "Win_start", "Win_end", "Win_mid"),
                 all.x = T)

  dtOut[is.na(nSnp), nSnp := 0L]
  dtOut[is.na(nShared), nShared := 0L]
  dtOut[, Snp_density := nSnp / (Win_end - Win_start + 1)]
  dtOut[, Shared_win := nShared > 0L]
  dtOut[, Sample_id := colAcc]
  dtOut[, Donor_id := colDon]
  
  return(dtOut)
}

GetSharedRuns <- function(dtSnp, colAcc, colDon, minRun = 6L) {
  ### consecutive shared SNPs in VCF order (by Chrom_id, POS)
  ### shared = callable in both + both contain allele '1'
  dtR <- dtSnp[, .(Chrom_id = CHROM, POS,
                   Sample_gt = get(colAcc),
                   Donor_gt  = get(colDon))]
  dtR[, Sample_gt := GetValidGT(Sample_gt)]
  dtR[, Donor_gt  := GetValidGT(Donor_gt)]

  ### callable in both (treat partial-missing as callable; fully-missing is '.')
  dtR <- dtR[Sample_gt != "." & Donor_gt != "."]

  ### ALT presence at biallelic loci
  dtR[, isVarS := grepl("1", Sample_gt, fixed = T)]
  dtR[, isVarD := grepl("1", Donor_gt, fixed = T)]
  dtR[, isShared := isVarS & isVarD]

  setorder(dtR, Chrom_id, POS)

  ### run id over shared/non-shared blocks within each chromosome
  dtR[, Run_id := rleid(isShared), by = Chrom_id]

  ### summarise runs and keep only shared runs longer than threshold
  dtRuns <- dtR[, .(Run_len = .N,
                    Run_start = min(POS),
                    Run_end = max(POS)),
                by = .(Chrom_id, Run_id, isShared)]

  dtRuns <- dtRuns[isShared == T & Run_len >= minRun]
  dtRuns[, `:=`(Sample_id = colAcc,
                Donor_id  = colDon)]

  setcolorder(dtRuns, c("Sample_id", "Donor_id", "Chrom_id",
                       "Run_len", "Run_start", "Run_end"))

  return(dtRuns)
}

## input ----------------------------------------------------------------------

### paths
dirBase <- dirname(this.dir())

### input VCF
dirIn <- file.path(dirBase, "dock-dat")
pathVcf <- list.files(dirIn, pattern = "SGDref.decomposed.vcf$",
                      full.names = T)
if (length(pathVcf) != 1L) {
  ### stop prints "Error: " by default
  stop(paste0("expected exactly 1 VCF file in input folder, found: ",
              length(pathVcf)))
}
pathVcf <- pathVcf[1]

### candidate introgressed strains
dtCands <- data.table(Sample_id = c("CPG_1a", "AHL", "AVB", "AIE", "ADI"),
                      Ind_col = c(45L, 17L, 24L, 18L, 21L))

### donor
donorName <- "CBS432"
donorIndCol <- 38L

### window parameters
winSize <- 500L
winStep <- 100L

### output
dirOutPlot <- file.path(dirBase, "snp-density",
                    paste0("win", winSize, "-step", winStep))
dir.create(dirOutPlot, recursive = T)

dirOutTab <- file.path(dirBase, "tab",
                       paste0("win", winSize, "-step", winStep))
dir.create(dirOutTab, recursive = T)
pathTabOut <- file.path(dirOutTab, "intro-blocks.txt")

## clmnt ----------------------------------------------------------------------

myName <- current_filename()
cat("[", myName, "] ",
    "Rough introgression scan via SNP-density in sliding windows. ",
    "\n", sep = "")

### read VCF meta
lsMeta <- GetVcfMeta(pathVcf)
vtSmp <- lsMeta$vtSmp

### donor column name
if (donorName %in% vtSmp) {
  colDon <- donorName
} else {
  if (donorIndCol < 1L || donorIndCol > length(vtSmp)) {
    ### stop prints "Error: " by default
    stop("donorIndCol out of range for VCF sample columns")
  }
  colDon <- vtSmp[donorIndCol]
  cat("[", myName, "] ",
      "donorName not found in VCF; using donorIndCol -> ", colDon, "\n",
      sep = "")
}

### read VCF body
dtVcf <- ReadVcfDT(pathVcf, lsMeta$lnChrom)

### keep only SNPs
bonSnp <- IsBiallelicSnp(dtVcf)
vtKeep <- c("CHROM", "POS", "REF", "ALT", "FORMAT", colDon, dtCands$Sample_id)
### safety check
vtKeep <- vtKeep[vtKeep %in% names(dtVcf)]
dtSnp <- dtVcf[bonSnp == T, ..vtKeep]

### build windows per chromosome
dtWin <- MakeWindows(dtSnp[, .(CHROM, POS)],
                     winSize = winSize, winStep = winStep)

### initialise introgression block output file
if (file.exists(pathTabOut)) file.remove(pathTabOut)

for (indS in dtCands$Sample_id) {
  dtRuns <- GetSharedRuns(dtSnp, colAcc = indS, colDon = colDon, minRun = 6L)
  if (nrow(dtRuns) > 0) {
    fwrite(dtRuns, file = pathTabOut, sep = "\t",
           append = file.exists(pathTabOut))
  }
  
  dtS <- CountSnpInWindows(dtSnp, dtWin, colAcc = indS, colDon = colDon)
  
  for (indC in unique(dtS$Chrom_id)) {
    dtP <- dtS[Chrom_id == indC]
    if (nrow(dtP) == 0) next
    
    smpFn <- gsub("[^A-Za-z0-9._-]", "_", indS, perl = T)
    chrFn <- sub("^.*#", "", indC)
    
    pathPdf <- file.path(dirOutPlot,
                         paste0("snp-d-", smpFn, "-", chrFn,
                                ".pdf"))
    pdf(pathPdf, width = 12, height = 4)
    p <- ggplot(dtP, aes(x = Win_mid / 1000,
                         y = Snp_density, color = Shared_win)) +
      geom_point(alpha = 0.2, shape = 16, size = 2) +
      scale_color_manual(values = c(`FALSE` = "black", `TRUE` = "red"),
                         na.value = "black") +
      labs(x = paste0("Genomic position (", chrFn, ")", " [kbp]"),
           y = "SNP density [N/bp]") +
      theme_bw() +
      theme(legend.position = "none",
            axis.title = element_text(size = 16, color = "black"),
            axis.text  = element_text(size = 14, color = "black"))
    print(p)
    dev.off()
    
    pathPdfFix <- file.path(dirOutPlot,
                            paste0("snp-d-fix-", smpFn, "-", chrFn,
                                   ".pdf"))
    pdf(pathPdfFix, width = 12, height = 4)
    p <- ggplot(dtP, aes(x = Win_mid / 1000,
                         y = Snp_density, color = Shared_win)) +
      geom_point(alpha = 0.2, shape = 16, size = 2) +
      scale_color_manual(values = c(`FALSE` = "black", `TRUE` = "red"),
                         na.value = "black") +
      labs(x = paste0("Genomic position (", chrFn, ")", " [kbp]"),
           y = "SNP density [N/bp]") +
      coord_cartesian(ylim = c(0, 0.2)) +
      theme_bw() +
      theme(legend.position = "none",
            axis.title = element_text(size = 16, color = "black"),
            axis.text  = element_text(size = 14, color = "black"))
    print(p)
    dev.off()
  }
}

cat("[", myName, "] ",
    "Done. Output PDFs in: ", pathTabOut, "\n", sep = "")
