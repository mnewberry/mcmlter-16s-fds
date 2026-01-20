# load_results.R - auxiliary file for presentation code

# Data frame of timeseries metadata with plot colors
source("ts_md.R")

source("files.R")

# Plotting convenience functions (also loads ggplot2)
source("plotting.R")

library(data.table) # for rbindlist
library(foreach) # for foreach

groups = read.delim("out/SampleGroups.tsv")

match = function(x, pattern) regmatches(x, regexpr(pattern, x))
groups$Group = substr(match(groups$GroupsPooled, "_(Top|Middle|Bottom)"),1,2)
groups$tag = factor(with(groups,gsub("[a-z ]","",paste(Lake, Group))))
groups$gen = substr(groups$Season,1,2)
groups=merge(groups[,c("Elevation","Depth","SampleID","SampleDate","bottomice","topice","gen","tag")],ts_md)
groups$SampleDate <- as.Date(groups$SampleDate, format= "%m/%d/%y")


asvdf = read.delim("out/ASV_full.tsv")

allabund = unique(transform(asvdf, 
  count = ave(Abundance, ASV, FUN=sum))[,c("ASV","count")])
allabund$freq = with(allabund, count/sum(count))

allts = rbindlist(foreach(tag = ts_md$tag) %do% {
  transform(read_ts(tag),
    tag = tag,
    ps = ave(count, gen, FUN=sum),
    nsp = ave(count, gen, FUN=length)) })

allrsd = rbindlist(foreach(tag = ts_md$tag) %do% {
  transform(read_res(tag),
    tag = tag) })

# Chao rarefied species richness using iNEXT, rarefied to sample coverage 
rich99.p = merge(read.delim("out/chaorichness.cov99.tsv"),gen_md)

richaov = with(merge(merge(rich99.p,ts_md),seq_md),
  aov(qD ~ factor(batch) / factor(gen) + lake * depth))

fdsel_inf_comparison = function(basefns,omitbin0=FALSE,md=ts_md,...) {
  nplots=length(basefns)

  # Assume comparison is happening over comparable units
  dx = gen_interval(read_pops(basefns[1]))
  ypt = growth_units(dx)

  # plot accumulator, initially mostly blank
  pl = ggplot() +
    geom_hline(yintercept=0,linetype="11",color="#000000",alpha=0.5)

  sps = data.frame()
  for (ix in 1:nplots) {
    basefn = basefns[ix]
    params = read_params(basefn)
    breaks = read_breaks(basefn)
    midbins = make_params_logmidbins(params, breaks)
    thissp = merge(cbind(merge(make_s_of_ind(params),midbins),fn=basefn),
        md, by.x="fn", by.y="tag")
 
    # Add bootstrap rectangles to the plot if the bootstrap exists
    if(exists_bootstrap(basefn)) {
      bs = read_bootstrap(basefn)
      if(length(get_param(params, "swt")) > 0) {
        bs$ind = bs$ind - 1
        bs$ind[bs$ind == -1] = NA }
      maxind = max(subset(params, !is.nan(val) & !is.na(ind))$ind)
      bs$ind[bs$ind > maxind] = NA 
      bscis = make_bootstrap_cis(bs)
      bssp = cbind(merge(bscis,midbins),fn=basefn)
      names(bscis) = c("ind","bsval","bssd","bslci","bsuci")
      thissp = merge(thissp,bscis)
      bssp = merge(bssp, md, by.x="fn", by.y="tag") # bring in timeseries metadata
      if (omitbin0) { bssp = subset(bssp, ind != 0) }
      pl = pl + 
        gg_params_rect(bssp,aes_prect(ypt,fill=fn,group=fn),
          alpha=4/nplots, color=NA) }

    if (omitbin0) { thissp = subset(thissp, ind != 0) }
    sps = rbind(sps, thissp) }

  # Add the s(p)s to the plot
  pl = pl +
    #gg_params_ribbon(sps,aes_pr(ypt,fill=fn),alpha=4/nplots,...) +
    gg_params_line(sps,aes_pl(ypt,color=fn,linetype=fn),alpha=20/nplots,...) +
    #gg_params_point(sps,aes_pl(ypt,color=fn),alpha=2/nplots,...) +
    ylab("% per timeseries unit") +
    xlab("Frequency range midpoint")

  return(list(plot=pl,sps=sps,units=ypt)) }

fdsel = fdsel_inf_comparison(ts_md$tag,omitbin0=TRUE)

# The SVD is an instantaneous computation given the fdsel output.
source("svd.R")

turnover = read.delim("out/turnover.tsv")
turnover.means = read.delim("out/turnover-means.tsv")
turnover.accrates = read.delim("out/turnover-accrates.tsv")
spacc.ts = merge(read.delim("out/spacc-ts.tsv"),ts_md)
spacc.inf = merge(read.delim("out/spacc-inf.tsv"),ts_md)

taov = summary(with(turnover, aov(top25/sqrt(intv) ~ depth + lake)))

phyColors <- c( "< 2% abund. Phylum" = "grey0",
                Actinobacteriota="plum4",
                Bacteroidota="thistle3", 
                Bdellovibrionota = "darkslategray",
                Cloacimonadota = "darkorange4",
                Cyanobacteria = "aquamarine4", 
                Desulfobacterota = "darkorange",
                Fermentibacterota = "orangered4",
                Firmicutes = "tomato3",
                Halobacterota = "darkgoldenrod3",
                Halanaerobiaeota ="goldenrod1",
                Iainarchaeota = "gray31",
                Nanoarchaeota = "burlywood4",
                Planctomycetota =  "#86C8BE", 
                Proteobacteria = "steelblue4",
                Verrucomicrobiota = "steelblue1"
)

groupglom = read.delim("out/groupglom.tsv")
