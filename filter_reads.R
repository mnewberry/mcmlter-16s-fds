## filter_reads.R - filter out irrelevant lake, taxa and organellar reads
##
## Input:
##   inp/AllLakes_Meta.csv
##   out/seqtab-EMP.rds
##   out/taxa-EMP.rds
##
## Output:
##   out/Tax_full.tsv
##   out/ASV_wide.tsv
##   out/ASV_full.tsv
##   out/SampleGroups.tsv
##
## Read out/seqtab-EMP.rds and out/taxa-EMP.rds files created by infer_reads.R
## Sample metadata is available from NCBI, attatched to fastq files, which
## indicate the lake, depth, year, elevation and ice thickness for each sample.
##
## Datafiles are combined into a phyloseq object (1). Sequences are re-named to
## numeric ASV identifiers using BioStrings (2). We remove blanks, mitochondrial
## DNA, chloroplasts, unknown phylum, and eukaryotes (3). We retain only East
## Lobe Bonney, West Lobe Bonney, and Fryxell, removing Hoare and Miers. We
## remove some samples which are outliers and samples with less than 1000 reads
## (4). We remove ASVs with zero abundance across all remaining samples (5). We
## extract dataframes from the phyloseq and saved as .tsv files (6), which can
## be merged back into a phyloseq object later (7).

library(phyloseq)
library(Biostrings)
library(dplyr)
library(microViz)
library(reshape2)
set.seed(100)

path = "inp"
outp = "out"


write.tsv = function (df, fn, ...) write.table(df, fn,
            sep="\t", row.names=FALSE, quote=FALSE, ...)

# metadata table from NCBI
#
# Physiochemical data was recorded for the sequenced samples, and manually put
# together based on date, lake, and depth. This data is all available on
# https://mcm.lternet.edu/


#############################################################################
# (1) Phyloseq object

meta <- read.csv(paste(path, "/AllLakes_Meta.csv", sep=""))
seqtab <- readRDS(paste(outp, "/seqtab-EMP.rds", sep=""))
taxa <- readRDS(paste(outp, "/taxa-EMP.rds", sep=""))

meta <- meta %>% select(SampleID, Project, DescriptiveName, Season, Lake, 
  SampleDate, Month,  Limno, Depth, Elevation, Lake.Level, z_water_m, 
  IceThickness,  Transect, Sequence.run, Sequencer, experiment, Blank)

row.names(meta) <- meta$SampleID

ps <- phyloseq(otu_table(seqtab, taxa_are_rows=FALSE),
  sample_data(meta),tax_table(taxa))

#############################################################################
# (2) Assigning ASV identifiers

asv_seqs <- Biostrings::DNAStringSet(taxa_names(ps))
names(asv_seqs) <- taxa_names(ps)
ps <- merge_phyloseq(ps, asv_seqs)
# Generate ASV numbers with leading zeros
asv_numbers <- sprintf("%05d", seq(ntaxa(ps)))
taxa_names(ps) <- paste0("ASV", asv_numbers)


#############################################################################
# (3) get rid of chloroplasts, mitochondria, and unassigned phylum, controls. 
# Extra lakes (Hoare and Miers) need to be removed.

ps <- ps %>%
  subset_taxa(Family  != "Mitochondria" &
              Order   != "Chloroplast" &
              Phylum != "Unassigned")  %>%
  subset_taxa(Kingdom == "Bacteria" |
              Kingdom == "Archaea") %>%
  subset_samples(Blank != "YES")%>%
  subset_samples(Lake == "BonneyEast" |
                 Lake == "BonneyWest"|
                 Lake == "Fryxell")

# Incomplete and bogus samples to prune out
ps <- ps %>%
  subset_samples(DescriptiveName != "1516_?_BonneyWest_15m" &
                 DescriptiveName != "1516_L1_BonneyWest_11m" &
                 DescriptiveName != "1516_L1_Fryxell_25m")

# Transform values 
sample_data(ps) = transform(sample_data(ps),
  Elevation    = as.numeric(Elevation),
  Depth        = as.numeric(Depth),
  z_water_m    = as.numeric(z_water_m),
  IceThickness = as.numeric(IceThickness),
  GroupsPooled = paste(Season, Lake, Transect, sep="_"),
  pool2        = paste(Lake, Transect, sep="_"),
  bottomice    = Lake.Level+as.numeric(z_water_m),
  topice       = Lake.Level+as.numeric(z_water_m)+as.numeric(IceThickness))

sample_data(ps)$Sample_Sums <- sample_sums(ps)

#############################################################################
# (4) get rid of samples with low abundance sequencing
ps <- prune_samples(sample_sums(ps) > 1000, ps)
#sample_sums(ps)

#############################################################################
# (5) remove taxa that are no longer in samples.  ASVs that may have been in
# Lake Hoare, for example, but not in the remaining lakes
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

#############################################################################
# (6) Extract dataframes as tsv
asvs <- as.data.frame(otu_table(ps))
asvs <- data.frame(SampleID = row.names(asvs), asvs)
rownames(asvs) <- NULL
asvs.melt <- melt(asvs, variable.name = "ASV", value.name = "Abundance")
asvs.melt <- asvs.melt[asvs.melt$Abundance != 0,]
write.tsv(asvs.melt, paste(outp,"/ASV_full.tsv",sep=""))
write.tsv(asvs, paste(outp,"/ASV_wide.tsv",sep=""))

tax <- as.data.frame(tax_table(ps))
tax$ASV <- rownames(tax)
tax <- tax[,c(7,1:6)]
refseq <- as.data.frame(refseq(ps))
refseq$ASV <- rownames(refseq)
tax <- left_join(refseq, tax, by=join_by(ASV==ASV))
names(tax)[names(tax) == 'x'] <- 'sequence'
tax <- tax[,c(2:8, 1)]
write.tsv(tax, paste(outp,"/Tax_full.tsv",sep=""))

samplegroups <- as.data.frame(sample_data(ps))
samplegroups <- samplegroups[,c("DescriptiveName", "Season", "Lake", 
  "SampleDate", "Month", "Depth", "Elevation", "Lake.Level", "z_water_m",
  "IceThickness","bottomice", "topice",  "Transect", "GroupsPooled", "pool2",
  "Sample_Sums" )]   
samplegroups <- data.frame(SampleID = row.names(samplegroups), samplegroups)
rownames(samplegroups) <- NULL
write.tsv(samplegroups, paste(outp, "/SampleGroups.tsv",sep=""))




#############################################################################
### (7) dataframes need to be merged into a ps again, you may check here to 
### see if it still works. 
#
# asv_df <- read.delim(paste(outp, "/ASV_wide.tsv",sep=""))
# row.names(asv_df) <- asv_df$SampleID
# asv_df <- asv_df[,-1]
# 
# tax_df <- read.delim(paste(outp, "/Tax_full.tsv",sep=""))
# row.names(tax_df) <- tax_df$ASV
# tax_df <- tax_df[,-1]
# tax_df <- as.matrix(tax_df)
# 
# sample_df <- read.delim(paste(outp, "/SampleGroups.tsv",sep=""))
# row.names(sample_df) <- sample_df$SampleID
# sample_df <- sample_df[,-1]
# 
# Limno_psTEST <- phyloseq(otu_table(asv_df, taxa_are_rows=FALSE), 
#                         sample_data(sample_df), 
#                         tax_table(tax_df))
