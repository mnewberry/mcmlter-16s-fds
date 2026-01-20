## infer_reads.R - convert raw reads to inferred, labeled ASVs by trimming,
## filtering low-quality reads, and identifying taxonomy.
##
## Input:
##   fastq-format reads from NCBI
##
## Output:
##   out/seqtab-EMP.rds
##   out/taxa-EMP.rds
##
## Run dada2 on all raw fastq files, dropping singletons (but see Note).
## Blanks and low quality samples will be removed in the next step. Fastq files
## must be processed separated by sequencing run since each sequencing run has
## its own errors, hence years are run separately. Each sequencing run table is
## made and saved individually. Once each sequence table is made, we merge them
## together and remove chimeras.
## 
## Taxonomy is then assined using Silva v138.1, which is downloadable from
## https://www.arb-silva.de and must be done in order to remove non-bacterial
## or archaeal reads. The sequence table is saved as `out/seqtab-EMP.rds` and
## the taxonomy table is saved as `out/taxa-EMP.rds`
## more information at https://benjjneb.github.io/dada2/bigdata.html

library(dada2)
library(Biostrings)
library(ggplot2)
set.seed(100)

### Preprocessing ###

path = "inp/seq"
taxdb = "inp/silva_nr99_v138.1_train_set.fa.gz"
outp = "out"
years = c("1314","1415","1516","1718","1819","1920","2122","2223","2324")
ncpus = 56

write.tsv = function (df, fn, ...) write.table(df, fn,
  sep="\t", row.names=FALSE, quote=FALSE, ...)

loginfo = function(year, str) {
  cat(format(Sys.time()), " ", year, " ", str, "\n") }

##############################################################################
##  DADA 2

infer_reads = function(path,year,pool=FALSE) {
  loginfo(year, "started...")
  dir = paste(path,year,sep="/")
  # list.files(dir)

  threadct = floor(ncpus / length(years))
  
  # Forward and reverse fastq filenames have format:
  #   SAMPLENAME_R1_001.fastq
  #   SAMPLENAME_R2_001.fastq
  fwd.fq <- sort(list.files(dir, pattern="_R1_001.fastq", full.names = TRUE))
  rev.fq <- sort(list.files(dir, pattern="_R2_001.fastq", full.names = TRUE))

  # Extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
  sample.names <- sapply(strsplit(basename(fwd.fq), "_"), `[`, 1)

  #plotQualityProfile(Limno_forward1314[1:2])
  #plotQualityProfile(Limno_reverse1314[1:2])

  # Place filtered files in filtered/ subdirectory
  fwd.fq.filt <- file.path(outp, year, "filtered", 
    paste0(sample.names, "_F_filt.fastq.gz"))
  rev.fq.filt <- file.path(outp, year, "filtered", 
    paste0(sample.names, "_R_filt.fastq.gz"))
  names(fwd.fq.filt) <- sample.names
  names(rev.fq.filt) <- sample.names
  loginfo(year, "finished paths...")

  # truncLen trims the low quality ends of the read off. 
  # trimLeft trims the primers off 
  filter.summary <- filterAndTrim(
    fwd.fq, fwd.fq.filt,
    rev.fq, rev.fq.filt,
    truncLen=c(250,200), maxN=0, maxEE=c(2,2), truncQ=3, rm.phix=TRUE,
    compress=TRUE, multithread=threadct,trimLeft = c(30, 30)) 
  write.tsv(filter.summary, paste(outp,year,"filtered/filter.summary",sep="/"))
  loginfo(year, "finished filter...")

  errF <- learnErrors(fwd.fq.filt, multithread=threadct)
  errR <- learnErrors(rev.fq.filt, multithread=threadct)
  #plotErrors(Limno_errF1314, nominalQ=TRUE)
  loginfo(year, "finished errors...")

  #denoising step
  if (is.character(pool)) {
    fwd.dada <- dada(fwd.fq.filt, err=errF, multithread=threadct, priors=pool)
    rev.dada <- dada(rev.fq.filt, err=errR, multithread=threadct, priors=pool) }
  else {
    fwd.dada <- dada(fwd.fq.filt, err=errF, multithread=threadct, pool=pool)
    rev.dada <- dada(rev.fq.filt, err=errR, multithread=threadct, pool=pool) }
  #Limno_dadaForward[[1]]
  loginfo(year, "finished dada...")

  mergers <- mergePairs(
    fwd.dada, fwd.fq.filt,
    rev.dada, rev.fq.filt, 
    verbose=TRUE)
  # Inspect the merger data.frame from the first sample
  #head(Limno_mergers[[1]])
  loginfo(year, "finished merge...")

  seqtab <- makeSequenceTable(mergers)
  dim(seqtab)
  table(nchar(getSequences(seqtab)))

  saveRDS(seqtab, paste(outp, "/seqtab-",year,".rds",sep=""))
  loginfo(year, "finished.")
  return(seqtab)}

library(doParallel)
registerDoParallel(ncpus)
system("date")

# Run the computation in parallel
stlist = foreach(year = years) %dopar% { infer_reads(path, year) }

#############################################################################
## Merging sequencing runs 

## Save seqtab for each run, read them in, remove chimeras, then assign
## taxonomy with Silva v138.1

st.merged <- mergeSequenceTables(tables=stlist)

# Remove chimeras. 
st.nochim <- removeBimeraDenovo(st.merged,
  method="consensus", multithread=TRUE)

# Assign taxonomy
taxa <- assignTaxonomy(st.nochim, taxdb, multithread=TRUE)
taxa.print <- taxa # Removing sequence row names for display only
rownames(taxa.print) <- NULL
head(taxa.print)
# Write to disk
saveRDS(st.nochim, paste(outp, "/seqtab-EMP.rds", sep=""))
saveRDS(taxa, paste(outp, "/taxa-EMP.rds", sep=""))



#############################################################################
## Detecting singletons 

## Note on singletons and pooling. Detecting singletons is typically not
## desired, as singletons cannot be reliably distinguished from read or PCR
## errors. Removing singletons, however, drastically biases coverage and
## completeness statistics. It is possible to conservatively estimate
## singletons using "pseudo-pooling", retaining reads that may be singletons in
## one sample but are common in at least two others.
##   https://benjjneb.github.io/dada2/pseudo.html
## Note also that "pool" in dada2 has nothing to do with sample pooling 
## elsewhere in the pipeline.
## This step is non-standard and takes *more* than twice as long as ordinary
## dada2, hence we include it here only as a comment.
# 
# saveRDS(st.nochim, paste(outp, "/seqtab-EMP.unpooled.rds", sep=""))
# 
# setDadaOpt(DETECT_SINGLETONS = TRUE) 
# dopts = getDadaOpt()
# # Prepare priors in the same manner as dada2 does in dada.R
# seq.prior = colnames(st.nochim)[
#   colSums(st.nochim>0) >= dopts$PSEUDO_PREVALENCE |
#   colSums(st.nochim) >= dopts$PSEUDO_ABUNDANCE]
# stlist.pooled = foreach(years = runs) %dopar% {
#   infer_reads(path, years, pool=seq.prior) }
# st.pooled <- mergeSequenceTables(tables=stlist.pooled)
# st.pooled <- removeBimeraDenovo(st.pooled,
#                method="consensus", multithread=TRUE)
# taxa <- assignTaxonomy(st.pooled, taxdb, multithread=TRUE)
#
## BE AWARE that the following lines will REPLACE the seqtab and taxa rds files
## with their pseudo-pooled counterparts and use pseudo-pooled data for the
## subsequent analysis.
#
# saveRDS(st.pooled, paste(outp, "/seqtab-EMP-singletons.rds", sep=""))
# saveRDS(taxa, paste(outp, "/taxa-EMP-singletons.rds", sep=""))
