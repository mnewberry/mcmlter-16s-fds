library(phyloseq)
library(dplyr)
library(tidyr)

#source("filter_reads.R")
source("ts_md.R")

outp = "out"

write.tsv = function (df, fn, ...) write.table(df, fn,
            sep="\t", row.names=FALSE, quote=FALSE, ...)


###############################################################
#### make phyloseq object by importing files 

asvs <- read.delim(paste(outp, "/ASV_wide.tsv",sep=""))
 row.names(asvs) <- asvs$SampleID
 asvs <- asvs[,-1]
 
 tax <- read.delim(paste(outp, "/Tax_full.tsv",sep=""))
 row.names(tax) <- tax$ASV
 tax <- tax[,-1]
 tax <- as.matrix(tax)
 
 samplegroups <- read.delim(paste(outp, "/SampleGroups.tsv",sep=""))
 samplegroups <- merge(samplegroups, ts_md, by=c("Lake", "Transect"))
 row.names(samplegroups) <- samplegroups$SampleID
 samplegroups$SampleID <- NULL

 
 ps <- phyloseq(otu_table(asvs, taxa_are_rows=FALSE), 
                         sample_data(samplegroups), 
                         tax_table(tax))





###############################################################
### create pooled phyloseq 
#https://joey711.github.io/phyloseq/merge.html
 
ps.pooled <- merge_samples(ps, "GroupsPooled")
sample_data(ps.pooled)$SampleSums <- sample_sums(ps.pooled)

#remake dataframe for pooled data 
df.pool <- as(sample_data(ps.pooled), "data.frame")
df.pool <- df.pool[c("Season", "Lake", "Transect", "SampleSums")]
df.pool$Type <- "pooled"
#Separate names back into columns 
df.pool$GroupsPooled <- row.names(df.pool)
#use the separate from tidyr to make three different columns 
df.pool <- df.pool%>%
  separate(GroupsPooled, c('Season', 'Lake', 'Transect'))
df.pool$GroupsPooled <- row.names(df.pool)
df.pool <- merge(df.pool, ts_md, by=c("Lake", "Transect"))
row.names(df.pool) <- df.pool$GroupsPooled
df.pool <- df.pool[c("Lake", "Season", "Transect", "Type",
                     "zone", "tag", "ln")]

#replace the merged sample data
sample_data(ps.pooled) <- df.pool


### modify individual sample phyloseq 
df.sample <- as(sample_data(ps), "data.frame")
df.sample$Type <- "sample"
df.sample <- df.sample[c("Lake", "Season", "Transect", "Type",
                         "zone", "tag", "ln")]


### combine togethere 
df.joined <- merge(df.pool, df.sample, by=c("row.names","Lake", "Season", "Transect", "Type","zone", "tag"), all = TRUE)
rownames(df.joined) <- df.joined$Row.names

#merge the pooled samples and the regular samples together 
ps.joined <- merge_phyloseq(ps.pooled, ps)
sample_data(ps.joined) <- df.joined


#####################################################################
### PCoA data of individual and pooled together

joined.prop <- transform_sample_counts(ps.joined, function(otu) otu/sum(otu))

ord.nmds.bray.joined <- ordinate(joined.prop, method="PCoA", weighted=TRUE, distance="bray")

ordination_df <- plot_ordination(joined.prop, ord.nmds.bray.joined, color = "tag", shape = "tag", justDF = TRUE)

write.tsv(ordination_df, "out/poolord.tsv")
write.tsv(ord.nmds.bray.joined$values, "out/poolord_eig.tsv")



ord_plotdata = transform(read.delim("out/poolord.tsv"),
  tag = factor(gsub("[a-z ]","",paste(Lake, Transect,sep="_"))))
ord_plotdata = merge(ordination_df, ts_md)
ord_plotdata = ord_plotdata[order(ord_plotdata$Season),]

#ggplot(ord_plotdata,aes(x=Axis.1,y=Axis.2,group=tag)) +
#  geom_point(data=subset(ord_plotdata, Type=="pooled"), aes(color=tag,shape=tag), size = 5, alpha = 0.6) +
#  geom_path(data=subset(ord_plotdata, Type=="pooled"), aes(color=tag,linetype=tag), size = 0.7, alpha = 0.5) +
#  geom_point(data=subset(ord_plotdata, Type=="sample"), aes(color=tag, shape=tag), size = 2, alpha = 0.3) +
#  stat_ellipse(data=subset(ord_plotdata, Type=="sample"), aes(linetype=tag,color=tag)) + 
#  linetype_scale + color_scale + shape_scale 







#####################################################################
### data for pooled barplot using ps.pooled 

# clustering low abundance Phyla together for simplicity 
taxglom <- ps.pooled %>%
  tax_glom(taxrank = "Phylum") %>%
  transform_sample_counts(function(x) x/sum(x)) %>%
  psmelt() %>%
  mutate(
    Phylum = as.character(Phylum),
    Phylum = if_else(Abundance < 0.02, "< 2% abund. Phylum", Phylum), 
    ln = factor(ln, levels=c("Bonney West", "Bonney East", "Fryxell"))
  )

# without clustered Phyla 
groupglom <- ps.pooled %>%
  tax_glom(taxrank = "Phylum") %>%
  transform_sample_counts(function(x) x/sum(x)) %>%
  psmelt() %>%
  filter(Abundance > 0)


write.tsv(taxglom, "out/barplot.tsv")
write.tsv(groupglom, "out/groupglom.tsv")


