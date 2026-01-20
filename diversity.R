## diversity.R - compute diversity metrics from time series
##
## Input:
##   out/timeseries-*.tsv
##
## Use iNEXT to compute annual and cumulative rarefied species richness at 99%
## coverage to compare species richness between samples from time series data.

outp = "out"

args <- commandArgs(trailingOnly = TRUE)
divisor = as.numeric(args[1])

agg_t = function(df, divisor) {
  df = transform(df, count = ave(count, type, FUN=sum))
  df = unique(df[,c("type","count")])
  df$count = round(df$count/divisor)
  return(subset(df, count > 0)) }

agg_t_raw = function(df) {
  df = transform(df, count = ave(count, type, FUN=sum))
  return(unique(df[,c("type","count")])) }

# Note that this overwrites name if it exists.
add_sample = function(acc, samp, name) {
  acc$type = row.names(acc)
  samp[,name] = samp$count
  samp = samp[,c("type",name)]
  acc = merge(acc, samp, by="type", all=TRUE)
  row.names(acc) = acc$type
  acc[is.na(acc)] = 0
  return(acc[,setdiff(names(acc),"type")]) }

add_ts = function(acc, tag) {
  ts = read.delim(sprintf("%s/timeseries-%s.tsv", outp, tag))
  for (year in unique(ts$gen)) {
    acc = add_sample(acc, subset(ts, gen == year),
      sprintf("%s_%s", tag, year)) }
  ts = agg_t_raw(ts)
  acc = add_sample(acc, ts, sprintf("%s_all", tag))
  return(acc) }

#* the #*'d lines are necessary to create a dataframe
# in the appropriate format for add_ts to merge.
ts = read.delim(paste(outp,"/timeseries-BE_B.tsv",sep=""))
acc = agg_t_raw(ts) #*
acc = data.frame(BE_B = acc$count, row.names=acc$type) #*
acc = add_ts(acc, "BE_B") 
acc = acc[,setdiff(names(acc),"BE_B")] #*
acc = add_ts(acc, "BE_M")
acc = add_ts(acc, "BE_T")
acc = add_ts(acc, "BW_B")
acc = add_ts(acc, "BW_M")
acc = add_ts(acc, "BW_T")
acc = add_ts(acc, "F_B")
acc = add_ts(acc, "F_M")
acc = add_ts(acc, "F_T")

library(iNEXT)
set.seed(100)

write.tsv = function (df, fn, ...) write.table(df, fn,
  sep="\t", row.names=FALSE, quote=FALSE, ...)

system("date")
rich99 = estimateD(acc,q=0,base="coverage",level=0.99)
richnames = names(rich99)
richnames[1] = "id"
names(rich99) = richnames
system("date")

write.tsv(rich99, paste(outp,"/chaorichness.cov99.tsv",sep=""))
