library(ggplot2)

source("files.R")

################################################################################
ppi = function(x) { 
  if(x == "TODO") { return("TODO") }
  return(sprintf("%d",round(x))) }
pcti = function(x) { 
  if(x == "TODO") { return("TODO") }
  return(sprintf("%d",round(x*100))) }
pct1 = function(x) {
  if(x == "TODO") { return("TODO") }
  return(sprintf("%0.1f", x*100)) }
pct2 = function(x) {
  if(x == "TODO") { return("TODO") }
  return(sprintf("%0.2f", x*100)) }
pct3 = function(x) {
  if(x == "TODO") { return("TODO") }
  return(sprintf("%0.3f", x*100)) }
pct4 = function(x) {
  if(x == "TODO") { return("TODO") }
  return(sprintf("%0.4f", x*100)) }
ppd = function (x) { return(prettyNum(x,big.mark=",")) }
ppd1 = function (x) {
  return(formatC(signif(x,digits=1),format="fg",big.mark=",")) }
ppd2 = function (x) {
  return(formatC(signif(x,digits=2),format="fg",big.mark=",")) }
ppd3 = function (x) {
  return(formatC(signif(x,digits=3),format="fg",big.mark=",")) }
pp1 = function (x) { return(sprintf("%0.1f",x)) }
pp2 = function (x) { return(sprintf("%0.2f",x)) }
pp3 = function (x) { return(sprintf("%0.3f",x)) }
pp4 = function (x) { return(sprintf("%0.4f",x)) }
pppval = function (x) {
  if(x < 0.001) { return("<0.001") }
  if(x < 0.01) { return("<0.01") }
  return(paste("=",pp2(x),sep="")) }

cjoin = function(x) {
  if(length(x) >= 3) {
    return(paste(
      paste(x[1:length(x)-1],collapse=", "),
      "and",
      x[length(x)]))
  } else if (length(x) == 2) {
    return(paste(x[1], "and", x[2]))
  } else { return(x) } }



dbg = function (...) cat(file=stderr(),...)

# make_discrete_cdf - create data frame with points for the top and bottom of
# discontinuities in a discrete cumulative distribution function
make_discrete_cdf = function(xs, ys) {
  return(data.frame(
    x=rep(xs,each=2)[1:(2*length(xs)-1)],
    y=c(1,rep(ys[1:(length(ys)-1)],each=2)))) }

# make_ecdf_df - create a dataframe in the same form as make_discrete_cdf for
# the cdf of an empirical sample
make_ecdf_df = function(vs) {
  ecd = ecdf(vs)
  xs = environment(ecd)$x
  ys = environment(ecd)$y
  return(make_discrete_cdf(xs, 1-ys)) }

# Filter non-positive values out from a vector
onlypos = function (x) {
  return(x[x>0]) }

# Get generation time from time series or population size series
gen_interval = function (pops) {
  gens = sort(unique(pops$gen))
  return(gens[2] - gens[1]) }

growth_units = function (time_units_per_timestep)
  Vectorize(function(x) { return((exp(x/time_units_per_timestep) - 1)*100) })

vquantile = function (q) function (x) quantile(x, q, na.rm=TRUE)

write.tsv = function (df, fn, ...) write.table(df, fn,
  sep="\t", row.names=FALSE, quote=FALSE, ...)

make_logmidbins = function(minf,maxf,breaks) {
  breaks = c(minf, breaks, maxf)
  return(data.frame(
    ind=seq(0,length(breaks)-2),
    midbin=sqrt(breaks[2:length(breaks)]*breaks[1:length(breaks) - 1]),
    lbb=breaks[1:(length(breaks)-1)],
    ubb=breaks[2:(length(breaks))])) }
make_params_logmidbins = function(params,breaks) {
  minf = ifelse(length(get_param(params, "minf")) == 0,
    get_param(params, "dminf"),
    get_param(params, "minf"))
  minf = ifelse(minf == min(breaks), 0.5*minf, minf)
  return(make_logmidbins( minf, get_param(params, "maxf"), breaks)) }
make_s_of_ind = function (params) {
  srep = get_param(params, "srep")
  return(transform(subset(params, !is.na(ind)),
         val = val - srep,
         uci = uci - srep,
         lci = lci - srep)) }
make_bootstrap_cis = function (bootstrap,FUN=mean) {
  # Subtract each run's replacement fitness.
  bootstrap = transform(merge(
      subset(bootstrap, !is.na(ind)),
      subset(bootstrap, param=="srep")[,c("run","val")],
      by = "run"),
    val = val.x - val.y)
  # set uci and lci based on quantiles
  bootstrap = transform(bootstrap,
    lci = ave(val, param, FUN=vquantile(0.025)),
    uci = ave(val, param, FUN=vquantile(0.975)),
    sd = ave(val, param, FUN=sd),
    val = ave(val, param, FUN=FUN))
  bootstrap = unique(bootstrap[,c("ind","val","sd","lci","uci")])
  return(bootstrap[order(bootstrap$ind),]) }

mmperpt = 1/72 * 25.4
pt = mmperpt
margin_none = margin(t = 0, r = 0, b = 0, l = 0, unit = "pt")

default_theme = theme(
  text = element_text(size=7,margin=margin_none),
  panel.grid.minor = element_blank(),
  panel.grid.major = element_line(linewidth=0.75*pt,color="#808080",linetype="13"),
  axis.ticks = element_line(linewidth=1*pt),
  axis.ticks.length = unit(1.5,"pt"),
  axis.title.y.right=element_text(margin=margin_none),
  axis.title.y.left=element_text(margin=margin_none),
  axis.title.x.top=element_text(margin=margin_none),
  axis.title.x.bottom=element_text(margin=margin_none),
  title=element_text(size=7,margin=margin_none),
  #plot.margin=unit(c(0,0.1,0,0),c("cm","cm","cm","cm")),
  plot.margin=margin_none,
  panel.spacing=unit(1,"mm"),
  plot.title=element_text(margin=margin(t=0,b=0.5,r=0,l=0,unit="mm")),
  axis.text = element_text(color="#000000",size=7,margin=margin_none),
  strip.background=element_rect(color=NA,fill=NA),
  strip.text.x=element_text(size=7,margin=margin_none),
    #margin=margin(t=unit(3,"mm"),r=0,b=unit(1,"mm"),l=0)),
  panel.background = element_rect(
    fill="transparent", colour = "#000000",linewidth=1*pt),
  plot.background = element_rect(
    fill="transparent", colour = NA),
  legend.box=element_blank(),
  legend.key=element_blank(),
  legend.key.size=unit(3,"mm"),
  legend.margin=margin_none,
  legend.spacing.x=unit(0,"mm"))

# ggplot redundancy minimizer functions
aes_prect = function (yunits, ...) aes(
  xmin=lbb, xmax=ubb,
  ymin=yunits(lci), ymax=yunits(uci), ...)
gg_params_rect = function(sp,aesp, ...) geom_rect(data=sp,aesp,...)
aes_pr = function (yunits, ...) aes(x=midbin,
  ymin=yunits(lci), ymax=yunits(uci), ...)
aes_pr_raw = function (...) aes(x=midbin, ymin=lci, ymax=uci, ...)
gg_params_ribbon = function(sp,aesp, ...) geom_ribbon(data=sp,aesp, ...)
aes_pl = function (yunits, ...) aes(x=midbin, y=yunits(val), ...)
aes_pl_raw = function (...) aes(x=midbin, y=val, ...)
gg_params_line = function(sp,aesp, ...) geom_line(data=sp,aesp, ...)
gg_params_point = function(sp,aesp, ...) geom_point(data=sp,aesp, ...)

minilog10x = scale_x_log10(
  breaks=c(1,0.1,0.01,0.001,0.0001,0.00001,0.000001,0.0000001,0.00000001),
  labels=c(expression(paste(phantom(1^1), 1, phantom(1^1))),
  expression(10^-1),
  expression(10^-2),
  expression(10^-3),
  expression(10^-4),
  expression(10^-5),
  expression(10^-6),
  expression(10^-7),
  expression(10^-8)))

minilog10y = scale_y_log10(
  breaks=c(1,0.1,0.01,0.001,0.0001,0.00001,0.000001,0.0000001,0.00000001),
  labels=c(expression(paste(phantom(1^1), 1, phantom(1^1))),
  expression(10^-1),
  expression(10^-2),
  expression(10^-3),
  expression(10^-4),
  expression(10^-5),
  expression(10^-6),
  expression(10^-7),
  expression(10^-8)))
