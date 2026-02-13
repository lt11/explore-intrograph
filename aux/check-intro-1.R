## header ---------------------------------------------------------------------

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
    dt <- fread(cmd = paste("zcat", shQuote(pathVcf)),
                skip = lnChrom - 1L, sep = "\t", header = T, data.table = T)
  } else {
    dt <- fread(pathVcf, skip = lnChrom - 1L, sep = "\t",
                header = T, data.table = T)
  }
  
  ### standardise the column name if fread keeps "#CHROM"
  if ("#CHROM" %in% names(dt)) setnames(dt, "#CHROM", "CHROM")
  
  return(dt)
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

CountSnpInWindows <- function(dtSnp, dtWin, colAcc, nmAcc) {
  ### dtSnp must have CHROM, POS, and the sample genotype column
  ### define "SNPs in the sample" as biallelic SNP records 
  ### where sample GT != 0/0 and not missing
  dt <- dtSnp[, .(Chrom_id = CHROM, POS,
                  GTacc = get(colAcc))]
  
  dt[, GTacc := GetValidGT(GTacc)]
  
  ### keep only callable genotypes: QUI, si leva?
  dt <- dt[GTacc != "."]
  
  ### a variant call is any non-reference genotype (contains allele '1')
  ### (VCF already filtered to biallelic SNPs)
  dt[, isVar := grepl("(^|/|\\\\|)1($|/|\\\\|)", GTacc, perl = T)]
  
  ### point-intervals for foverlaps
  dt[, `:=`(Start = POS, End = POS)]
  setkey(dt, Chrom_id, Start, End)
  
  ### overlaps and count variants
  dtOvl <- foverlaps(dt[isVar == T, .(Chrom_id, Start, End)],
                     dtWin, by.x = c("Chrom_id", "Start", "End"),
                     by.y = c("Chrom_id", "Win_start", "Win_end"),
                     type = "within", nomatch = 0L)
  
  dtCnt <- dtOvl[, .N, by = .(Chrom_id, Win_start, Win_end, Win_mid)]
  setnames(dtCnt, "N", "nSnp")
  
  ### include zero windows
  dtOut <- merge(dtWin, dtCnt, by = c("Chrom_id", "Win_start",
                                      "Win_end", "Win_mid"),
                 all.x = T)
  ### keep sample label for *all* windows (including zero-SNP windows)
  dtOut[, Sample_id := nmAcc]
  dtOut[is.na(nSnp), nSnp := 0L]
  dtOut[, Density := nSnp / (Win_end - Win_start + 1)]
  dtOut[, AccCol := colAcc]
  
  return(dtOut[])
}

## input ----------------------------------------------------------------------

### paths
dirBase <- dirname(this.dir())

### input VCF
dirIn <- file.path(dirBase, "dock-dat")
pathVcf <- list.files(dirIn, pattern = "SGDref.decomposed.vcf$",
                      full.names = T)

### candidate introgressed strains
### columns refer to the *sample columns* (i.e. after FORMAT), but we will
### also try matching by name for safety.
dtCands <- data.table(Sample_id = c("CPG_1a", "AHL", "AVB", "AIE", "ADI"),
                      Ind_col = c(45L, 17L, 24L, 18L, 21L))

### donor (not used for SNP-density-in-sample; kept for convenience)
donorName <- "CBS432"
donorIndCol <- 38L

### window parameters
winSize <- 500L
winStep <- 100L

### output
dirOut <- file.path(dirBase, "snp-density")
unlink(dirOut, recursive = T)
dir.create(dirOut, recursive = T)

dirPdf <- file.path(dirOut, paste0("win", winSize, "-step", winStep))
dir.create(dirPdf, recursive = T)

## clmnt ----------------------------------------------------------------------

myName <- current_filename()
cat("[", myName, "] ",
    "Rough introgression scan via SNP-density in sliding windows. ",
    "\n", sep = "")

### read VCF meta
lsMeta <- GetVcfMeta(pathVcf)
vtSmp <- lsMeta$vtSmp

### donor column (not used downstream)
colDon <- NA_character_

### map candidates
dtCands[, Col_name := fifelse(Sample_id %in% vtSmp,
                             Sample_id,
                             fifelse(Ind_col >= 1L & Ind_col <= length(vtSmp),
                                     vtSmp[Ind_col],
                                     NA_character_))]

if (any(is.na(dtCands$Col_name))) {
  cat("[", myName, "] ",
      "Some candidates could not be mapped:\n",
      paste(dtCands[is.na(Col_name), Sample_id], collapse = ", "),
      "\n", sep = "")
  dtCands <- dtCands[!is.na(Col_name)]
}
if (nrow(dtCands) == 0) {
  ### stop prints "Error: " by default
  stop("no candidate columns mapped. Check names/indices.")
}

### read VCF body
dtVcf <- ReadVcfDT(pathVcf, lsMeta$lnChrom)

### keep only SNPs
bonSnp <- IsBiallelicSnp(dtVcf)
vtKeep <- c("CHROM", "POS", "REF", "ALT", "FORMAT", dtCands$Col_name)
### safety check
vtKeep <- vtKeep[vtKeep %in% names(dtVcf)]
dtSnp <- dtVcf[bonSnp == T, ..vtKeep]

### build windows per chromosome
dtWin <- MakeWindows(dtSnp[, .(CHROM, POS)],
                     winSize = winSize, winStep = winStep)

### compute SNP densities per candidate sample
dtAll <- rbindlist(lapply(seq(1:nrow(dtCands)), function(i) {
  nm <- dtCands$Sample_id[i]
  colAcc <- dtCands$Col_name[i]
  CountSnpInWindows(dtSnp, dtWin, colAcc = colAcc, nmAcc = nm)
}), fill = T)

### plot: one PDF per candidate sample, chromosome
vtSmpPlot <- unique(dtAll$Sample_id)
vtChrPlot <- unique(dtAll$Chrom_id)

for (indS in vtSmpPlot) {
  dtS <- dtAll[Sample_id == indS]
  
  for (indC in vtChrPlot) {
    dtP <- dtS[Chrom_id == indC]
    if (nrow(dtP) == 0) next
    
    smpFn <- gsub("[^A-Za-z0-9._-]", "_", indS, perl = T)
    chrFn <- sub("^.*#", "", indC)
    
    pathPdf <- file.path(dirPdf,
                         paste0("snp-d-", smpFn, "-", chrFn,
                                ".pdf"))
    pdf(pathPdf, width = 12, height = 4)
    p <- ggplot(dtP, aes(x = Win_mid, y = Density)) +
      geom_line(linewidth = 0.6) +
      labs(x = paste0("Genomic position (", chrFn, ")", "[bp]"),
           y = "SNP density [N/bp]") +
      theme_bw() +
      theme(legend.position = "none")
    print(p)
    dev.off()
    
    pathPdfFix <- file.path(dirPdf,
                            paste0("snp-d-fix-", smpFn, "-", chrFn,
                                   ".pdf"))
    pdf(pathPdfFix, width = 12, height = 4)
    p <- ggplot(dtP, aes(x = Win_mid, y = Density)) +
      geom_line(linewidth = 0.6) +
      labs(x = paste0("Genomic position (", chrFn, ")", "[bp]"),
           y = "SNP density [N/bp]") +
      coord_cartesian(ylim = c(0, 0.2)) +
      theme_bw() +
      theme(legend.position = "none")
    print(p)
    dev.off()
  }
}

cat("[", myName, "] ",
    "Done. Output PDFs in: ", dirPdf, "\n", sep = "")
