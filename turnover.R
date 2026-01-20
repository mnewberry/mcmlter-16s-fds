library(data.table)
library(foreach)
library(ggplot2)
source("ts_md.R")
source("files.R")

write.tsv = function (df, fn, ...) write.table(df, fn,
  sep="\t", row.names=FALSE, quote=FALSE, ...)

tss = rbindlist(foreach(tag = ts_md$tag) %do% {
  transform(read_ts(tag),
    tag = tag,
    ps = ave(count, gen, FUN=sum),
    accnsp = ave(count, gen, FUN=length)) })

gens = sort(unique(tss$gen))
ngens = length(gens)

turnover = data.frame()
for (tstag in ts_md$tag) {
  ts = subset(tss,tag==tstag)
  fdminfreq = read_breaks(tstag)[1]
  for (i in 1:(ngens-1)) { j = i+1
    geni = subset(ts, gen == gens[i])
    genj = subset(ts, gen == gens[j])
    top25i = head(geni[order(-geni$count),],n=25)$type
    top25j = head(genj[order(-genj$count),],n=25)$type

    res = data.frame(tag=tstag,genfrom=gens[i],gento=gens[j],
      intv = gens[j] - gens[i],
      top25 = length(setdiff(top25i,top25j)))
    turnover = rbind(turnover,res) } }

turnover = merge(turnover,ts_md[,c("tag","lake","depth")],by="tag")

rsds = rbindlist(foreach(tag = ts_md$tag) %do% {
  transform(read_res(tag),
    tag = tag) })

accnsp = function(df, thetag, thegen) {
  return(length(unique(subset(df, 
    as.character(tag) == thetag & gen <= thegen)$type))) }

infspts = unique(rsds[,c("gen","tag")])
infspts$accsp = 0
infspts$nsp = 0
for(i in 1:nrow(infspts)) {
  infspts[i,"nsp"] = nrow(subset(rsds,
    tag == infspts$tag[i] & gen == infspts$gen[i])) 
  infspts[i,"accsp"] = accnsp(rsds,
    as.character(infspts$tag[i]),
    as.numeric(infspts$gen[i])) }

tsspts = unique(tss[,c("gen","tag")])
tsspts$accsp = 0
tsspts$nsp = 0
for(i in 1:nrow(tsspts)) {
  tsspts[i,"nsp"] = nrow(subset(tss,
    tag == tsspts$tag[i] & gen == tsspts$gen[i])) 
  tsspts[i,"accsp"] = accnsp(tss,
    as.character(tsspts$tag[i]),
    as.numeric(tsspts$gen[i])) }

accrates = transform(
  expand.grid(gen = c(13,14, 17,18, 21,22), tag=unique(ts_md$tag)),
  period = ifelse(gen < 17, 1, ifelse(gen < 21, 2, 3)),
  tsinc = 0, tsrate = 0, infinc = 0, infrate = 0)

for(i in rownames(accrates)) { row = accrates[i,]
  tsi = subset(tsspts, gen == row$gen & tag == row$tag)
  tsj = subset(tsspts, gen == row$gen + 1 & tag == row$tag)
  tsinc = tsj$accsp - tsi$accsp
  tsrate = tsj$accsp / tsi$accsp

  infi = subset(infspts, gen == row$gen & tag == row$tag)
  infj = subset(infspts, gen == row$gen + 1 & tag == row$tag)
  infinc = if (nrow(infj) > 0) { infj$accsp - infi$accsp } else { NA }
  infrate = if (nrow(infj) > 0) { infj$accsp/infi$accsp } else { NA }
  accrates[i,"tsinc"] = tsinc
  accrates[i,"tsrate"] = tsrate
  accrates[i,"infinc"] = infinc 
  accrates[i,"infrate"] = infrate }

# Note don't use this if x could contain NA values.
se = function (x) { return(sd(x)/sqrt(length(x))) }

means = rbindlist(by(turnover, turnover$tag, function (df) with(df, data.frame(
  avgtop25 = mean(top25/sqrt(intv)),
  setop25 = se(top25/sqrt(intv)),
  tag = unique(tag)))))

write.tsv(turnover, "out/turnover.tsv")
write.tsv(tsspts, "out/spacc-ts.tsv")
write.tsv(infspts, "out/spacc-inf.tsv")
write.tsv(accrates, "out/turnover-accrates.tsv")
write.tsv(means, "out/turnover-means.tsv")
