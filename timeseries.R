library(data.table)

outp = "out"

write.tsv = function (df, fn, ...) write.table(df, fn,
  sep="\t", row.names=FALSE, quote=FALSE, ...)

asvdf = read.delim(paste(outp,"/ASV_full.tsv",sep=""))
groups = read.delim(paste(outp,"/SampleGroups.tsv",sep=""))

match = function(x, pattern) regmatches(x, regexpr(pattern, x))
groups$Group = substr(match(groups$GroupsPooled, "_(Top|Middle|Bottom)"),1,2)
groups$groupID = with(groups,gsub("[a-z ]","",paste(Lake, Group)))
# fdsel basically needs sequential integer generation identifiers
groups$gen = substr(groups$Season,1,2)

# Assemble sample groups into timeseries
# Samples with the same descriptive name are considered as alternatives. The
# first two characters of SampleID or Season are interpretable as generation
# numbers.
# Note that all(substr(groups$SampleID,1,4) == groups$Season)
expand_groups = function(df) {
  #df$gen = substr(df$Season,1,2)
  paths = expand.grid(by(df, df$gen, function(df) { return(df$SampleID) }))
  # workaround for idiosyncratic behaviour in expand.grid
  if(ncol(paths) == 1) { paths = t(paths) ; colnames(paths) = unique(df$gen) }
  paths = cbind(
    data.frame(tsID = paste(df$groupID[1],seq(1,nrow(paths)),sep=".")),
    paths)
  res = rbindlist(
    by(paths, seq(1,nrow(paths)), function (row) {
      tsid = row[,1]
      sids = unlist(row[,2:ncol(row)])
      return(data.frame(tsID = tsid, SampleID = sids, gen = names(sids))) }))
  return (res) }

# reformat gen,sampleID into gen,type,count
# If one gen corresponds to multiple sampleIDs, the samples are pooled to form
# that generation.
mktimeseries = function(sampleids)
  rbindlist(by(sampleids, sampleids$gen,
    function (gen) {
      tcs = subset(asvdf, SampleID %in% unique(gen$SampleID))
      if(nrow(tcs) == 0) {
        cat(paste("timeseries ", gen$tsID, " gen ", gen$gen,
          " has no samples in the ASVs database.\n"))
        return(data.frame()) }
      tcs$sum = ave(tcs$Abundance, tcs$ASV, FUN=sum)
      return(with(unique(tcs[,c("ASV","sum")]),
        data.frame(gen=unique(gen$gen), type=ASV, count=sum))) }))

# Resample complete timeseries for sampling bias control,
# from https://github.com/mnewberry/fdsel-analysis/blob/master/common.R
make_samples_control = function (ts) {
  ts = transform(ts, 
   typesum = ave(count, type, FUN=sum),
   ps = ave(count, gen, FUN=sum))
  dist = unique(ts[,c("type","typesum")])
  dist = transform(dist, freq = typesum / sum(typesum))
  
  acc = expand.grid(type=dist$type, gen=unique(ts$gen))
  acc = merge(acc, unique(ts[,c("gen","ps")]))
  
  alltcs = by(acc, acc$gen, function (df) {
    df$count = rmultinom(1, unique(df$ps), prob=dist$freq)
    return(df) })
  acc = subset(rbindlist(alltcs), count > 0)
  return(acc[,c("gen","type","count")]) }

ts = mktimeseries(subset(groups,groupID == "BE_B"))
write.tsv(ts, paste(outp,"/timeseries.tsv",sep=""))
ts_sc = make_samples_control(ts)
write.tsv(ts_sc, paste(outp,"/timeseries-samples.tsv",sep=""))

# Write pooled timeseries for groups
for (gid in unique(groups$groupID)) {
  ts = mktimeseries(subset(groups,groupID == gid))
  write.tsv(ts, sprintf("%s/timeseries-%s.tsv",outp,gid))
  ts_sc = make_samples_control(ts)
  write.tsv(ts_sc, sprintf("%s/timeseries-%ssamples.tsv",outp,gid))
}
