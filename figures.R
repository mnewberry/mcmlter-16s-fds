pdf("out/figures.pdf")

source("load_results.R")

library(data.table) # for rbindlist
library(cowplot)
library(patchwork)
library(ggpubr)

###############################################################
###       LAKE PROFILES  (Figure 1B)
###############################################################

source("longterm.R")

summary_All = merge(summary_All, location_md)
# Fix NA from too small sample size by extrapolating from no data.
summary_All = transform(summary_All,
                        xminF = ifelse(is.na(xminF),0,xminF),
                        xmaxF = ifelse(is.na(xmaxF),2*mean_F,xmaxF))
summary_All = summary_All[order(summary_All$midbin),]


nobox = theme(axis.line=element_blank(), panel.background = element_blank())

nolegend = theme(legend.position = "none")

noylabel = theme(axis.line.y=element_blank(),
                 axis.text.y=element_blank(),
                 axis.ticks.y=element_blank(),
                 axis.title.y=element_blank())

xaxiscolor = function (col) theme(
  axis.ticks.x=element_line(color=col),
  axis.line.x=element_line(linewidth=1*pt,color=col),
  axis.text.x=element_text(color=col),
  axis.title.x=element_text(color=col))

yscale = scale_y_continuous(lim=c(25,70))

nomargin = theme(plot.margin = unit(c(0, 0, 0, 0), "cm"))

plot_lake = function(lk, title) {
  yscale = scale_y_continuous(lim=c(25,68))
  condrange = c(-1,120) ; temprange = c(-5,6) ; fluorange= c(-1,25)
  daterange = c(as.Date("2013-06-01"),as.Date("2024-06-01"))
  if (lk == "F") { 
    yscale = scale_y_continuous(lim=c(-3,20)) 
    fluorange = c(-1,25) ; condrange = c(-1,11) ; temprange= c(-5,6) }
  data = subset(summary_All, lake==lk)
  md = subset(ts_md,lake==lk)
  depth_ribbons = function (range) geom_rect(data=md,
                                             aes(ymin=dmin,ymax=dmax,fill=tag,xmin=range[1],xmax=range[2]),alpha=0.25)
  depth_lines = function (range) geom_hline(data=md,
                                            aes(yintercept=dmin,color=tag)) 
  
  cond = ggplot(data) + depth_ribbons(condrange) + depth_lines(condrange) +
    geom_path(aes(y=midbin, x=mean_conductivity), color="#0892d0") + 
    geom_ribbon( aes(y=midbin,xmin=xminC, xmax=xmaxC),
                 orientation="y",fill="#0892d0",alpha=0.5) + 
    labs(y="",  x=expression(paste("Conductivity (", mu, "S/cm)"))) +
    scale_x_continuous(sec.axis = dup_axis(), lim=condrange, breaks=if(lk=="F") { c(-1,5,10) } else { c(0,50,100) }) + 
    theme(axis.text.x.top=element_text(colour="transparent"), 
          axis.title.x.top=element_text(colour="transparent"), 
          axis.ticks.x.top=element_line(colour="transparent"),
          axis.line.x.top=element_line(colour="transparent")) +
    coord_cartesian(expand=FALSE) +
    nomargin + nolegend + fill_scale + color_scale +
    yscale + noylabel + default_theme + nobox + xaxiscolor("#0892d0")  + 
    theme(axis.line.y.right=element_line(linewidth=1*pt,color="#000000"),
          panel.grid.major.x = element_line(linewidth=0.75*pt,color="#0892d0"))
  
  temp = ggplot(data) +   #depth_ribbons(temprange) + depth_lines(temprange) +
    geom_path(aes(y=midbin, x=mean_temp),color="#c80815") +
    geom_ribbon(aes(y=midbin, xmin=xminT, xmax=xmaxT),
                orientation="y",fill="#c80815",alpha=0.5) + 
    labs(y="",x="Temperature (°C)") + 
    scale_x_continuous(sec.axis = dup_axis(), lim=temprange,breaks=c(-5,0,5)) + 
    theme(axis.text.x.bottom=element_text(colour="transparent"), 
          axis.title.x.bottom=element_text(colour="transparent"),
          axis.ticks.x.bottom=element_line(colour="transparent"),
          axis.line.x.bottom=element_line(colour="transparent"))+
    coord_cartesian(expand=FALSE) +
    nomargin + nolegend + fill_scale + color_scale +
    yscale + noylabel + default_theme + nobox + xaxiscolor("#c80815") +
    theme(axis.line.y.right=element_line(linewidth=1*pt,color="#000000"),
          panel.grid.major.x= element_line(linewidth=0.75*pt,color="#c80815")) 
  
  fluo = ggplot(data) +   #depth_ribbons(fluorange) + depth_lines(fluorange) +
    geom_path(aes(y=midbin,x=mean_F),color="#013220") +
    geom_ribbon(aes(y=midbin,xmin=pmax(0,xminF), xmax=xmaxF),
                orientation="y",fill="#013220",alpha=0.5) +  
    labs(y="",x=expression(paste("Fluorescence (", mu, "g Chl-a/L)")))+
    scale_x_continuous(sec.axis = dup_axis(), lim=fluorange,breaks=c(0,10,20)) + 
    theme(axis.text.x.bottom=element_text(colour="transparent"), 
          axis.title.x.bottom=element_text(colour="transparent"),
          axis.ticks.x.bottom=element_line(colour="transparent"),
          axis.line.x.bottom=element_line(colour="transparent"))+
    coord_cartesian(expand=FALSE) +
    nomargin + nolegend + fill_scale + color_scale +
    yscale + noylabel + default_theme + nobox + xaxiscolor("#013220") +
    theme(axis.line.y.right=element_line(linewidth=1*pt,color="#000000"),
          panel.grid.major.x= element_line(linewidth=0.75*pt,color="#013220")) 
  
  samples = ggplot() + depth_ribbons(daterange) + depth_lines(daterange) +
    geom_ribbon(data=subset(groups,lake==lk),
                aes(x=SampleDate,ymin=bottomice,ymax=topice),
                fill="gray80",alpha=0.7) + 
    geom_point(data=subset(groups,lake==lk),
               aes(x=SampleDate, y=Elevation, color=tag,shape=tag),size=2,alpha=0.5) + 
    scale_x_date(sec.axis = dup_axis(), lim=daterange,date_labels="%y") + 
    theme(axis.text.x.top=element_text(colour="transparent"), 
          axis.title.x.top=element_text(colour="transparent"), 
          axis.ticks.x.top=element_line(colour="transparent"),
          axis.line.x.top=element_line(colour="transparent")) +
    coord_cartesian(xlim=range(groups$SampleDate)) + 
    coord_cartesian(expand=FALSE) + 
    labs(y="Elevation (masl)",x="Sample Date")+
    #facet_wrap(ln ~ .,strip.position="right") +
    theme(
      axis.text.y=element_blank(),
      axis.line.y.left=element_line(linewidth=1*pt,color="#000000"),
      axis.ticks=element_line(linewidth=1*pt,color="#000000")) +
    nomargin + nolegend + fill_scale + color_scale +
    yscale + default_theme  +  nobox + shape_scale  +  xaxiscolor("#000000") 
  
  profile <-  ggdraw() +
    draw_plot(cond) +
    draw_plot(temp) +
    draw_plot(fluo) 
  
  return(plot_grid(samples, profile, rel_widths = c(1, 2)) +
           plot_annotation(title=unique(md$ln)))
  } 

lakeplot = plot_grid(plot_lake("BW"),plot_lake("BE"),plot_lake("F"),nrow=1)
lakeplot


###############################################################
###       PCOA ORDINATION (Figure 1C)
###############################################################
ord_plotdata = transform(read.delim("out/poolord.tsv"),
  tag = factor(gsub("[a-z ]","",paste(Lake, Transect,sep="_"))))
ord_plotdata = merge(ord_plotdata, ts_md)
ord_plotdata = ord_plotdata[order(ord_plotdata$Season),]

ord_eig = read.delim("out/poolord_eig.tsv")$Eigenvalue
axis1_eig = ord_eig[1]/sum(ord_eig)
axis2_eig = ord_eig[2]/sum(ord_eig)

poolord <- ggplot(ord_plotdata,aes(x=Axis.1,y=Axis.2,group=tag)) + coord_fixed() +
   geom_point(data=subset(ord_plotdata, Type=="sample"), aes(color=tag, shape=tag), size = 1, alpha = 0.3) +
   geom_path(data=subset(ord_plotdata, Type=="pooled"), aes(color=tag),size=0.7*pt,
     arrow = arrow(angle = 15, length=unit(3,"pt"), ends = "last", type = "closed")) +
   stat_ellipse(data=subset(ord_plotdata, Type=="sample"), aes(linetype=tag,color=tag)) +  
   labs(x = sprintf("Axis 1 (%0.1f%%)",axis1_eig*100), y = sprintf("Axis 2 (%0.1f%%)",axis2_eig*100), title="") +
   theme(legend.position="right")+
   linetype_scale + 
   color_scale + 
   shape_scale + 
   default_theme
poolord

 
###############################################################
###       BAR PLOT  (Figure 2A)
###############################################################
bar <- read.delim("out/barplot.tsv")
bar$ln <- factor(bar$ln, levels=c("Bonney West", "Bonney East", "Fryxell"))
bar$zone <- factor(bar$zone, levels=c("Epilimnion", "Chemocline", "Hypolimnion"))

blankyear <- expand.grid(ln = lake_names, zone=zone, Season = c(1617, 2021)) %>%
  mutate(color = NA)
bar <- bind_rows(bar, blankyear)
bar$Season <- factor(bar$Season, levels = sort(unique(bar$Season)))

barplot <-  ggplot(data=bar, aes(x= Season, y=Abundance, fill=Phylum))+
  facet_grid(zone~ln) +
   scale_fill_manual(values = phyColors,na.translate = FALSE) +
   geom_col(position = position_stack(reverse = FALSE), width=1)+
   ylab("Relative Abundance")+
  # xlab("")+
   default_theme +
   theme(axis.text.y=element_blank())+
   guides(fill = guide_legend(nrow=2, position="bottom")) +

  theme(panel.spacing = unit(1, "lines"))
barplot



###############################################################
###       RICHNESS  (Figure 2B)
###############################################################

richness <- ggplot(rich99.p, aes(x=ordered(tag,levels=ts_md$tag), y = qD)) +
  #geom_point(aes(color=tag,shape=tag), size=2, alpha=0.9, na.rm=TRUE, position = position_jitterdodge()) +
  geom_boxplot(aes(shape=tag,color=tag,fill=tag),alpha=0.60)+
  scale_x_discrete(breaks=ts_md$tag,label=ts_md$zabr) +
  scale_y_continuous(lim=c(0,500),breaks=c(0,100,200,300,400,500)) +
  labs(y="rarefied species richness", x="community") + 
  #theme(axis.text.x = element_text(angle = 90,vjust=0.5))+
  linetype_scale + color_scale + shape_scale + default_theme + fill_scale

richness 



###############################################################
###       PERSISTENCE  (Figure 2B)
###############################################################

persistence <- ggplot(rich99.p, aes(x=gen, y=qD)) + coord_cartesian(expand=F) +
  geom_point(aes(color=tag,shape=tag), alpha=0.7,
     position = position_jitterdodge()) +
  #geom_boxplot(aes(shape=tag,color=tag,fill=tag),alpha=0.60)+
  geom_smooth(method='lm',size=0.7*pt,color="black",fullrange=T) +
  scale_x_continuous(lim=c(12.25,23.75),breaks=unique(rich99.p$gen)) +
  scale_y_continuous(lim=c(-25,525),breaks=c(0,200,400)) +
  labs(y="rarefied richness", x="time") + nolegend +
        #theme(axis.text.x = element_text(angle = 90,vjust=0.5))+
   linetype_scale + color_scale + shape_scale + default_theme + fill_scale
persistence



###############################################################
###       TIME SERIES  (Figure 3A)
###############################################################


tsplot <- ggplot(merge(allrsd,ts_md[,c("tag","lake","zone")])) +
  geom_segment(aes(x=gen,xend=gen+1,y=initf,yend=obsf,color=tag),alpha=0.3) +
  scale_x_continuous(breaks=unique(allts$gen)) +
  minilog10y + default_theme + color_scale + nolegend +
  facet_grid(
    factor(zone, levels=c("Epilimnion", "Chemocline", "Hypolimnion"))~lake,
    scales="free_y") +
  theme(legend.title=element_blank(),
    plot.margin=margin(1,1,1,1,unit="mm")) +
  labs(x = "year", y="ASV frequency")
tsplot

###############################################################
###       NFDS  (Figure 3B)
###############################################################
sunits = fdsel$units
fdsel$plot + #$
  minilog10x + linetype_scale + color_scale + fill_scale + 
  geom_line(data=model,aes(x=lavgmidbin,y=sunits(fi*svf1*li*di)),
    color="black") +
  geom_errorbar(data=model,aes(x=lavgmidbin,
      ymin=sunits(fi*svf1*li*di-1.96*lsd*di),
      ymax=sunits(fi*svf1*li*di+1.96*lsd*di)),
      width=0.2,color="black") +
  #coord_cartesian(ylim=c(-10,310)) +
  default_theme +
  facet_wrap(~factor(zone,
    levels=c("Epilimnion", "Chemocline", "Hypolimnion")), scales="free_y") +
  labs(title="Effective frequency-dependent selection", 
    x="ASV frequency", y="Average relative growth rate (%/year)")

## ----sampling bias control----
ts_md.samples = rbind(
  transform(ts_md, linetype=3, tn="Raw"),
  transform(ts_md,
    linetype = 1, tn="Resampled",
    tag=paste(tag,"samples",sep=""),
    fn=sprintf("out/timeseries-%ssamples.tsv",tag)))
color_scale.samples = with(ts_md.samples, scale_color_manual(name="Source",
  values=color, breaks=tag, labels=paste(ln, zone, tn, sep=", ")))
linetype_scale.samples = with(ts_md.samples, scale_linetype_manual(name="Source",
  values=linetype, breaks=tag, labels=paste(ln, zone, tn, sep=", ")))
fill_scale.samples = with(ts_md.samples, scale_fill_manual(name="Source",
  values=color, breaks=tag, labels=paste(ln, zone, tn, sep=", ")))
shape_scale.samples = with(ts_md.samples, scale_shape_manual(name="Source",
  values=shape, breaks=tag, labels=paste(ln, zone, tn, sep=", ")))

fdsel_inf_comparison(ts_md.samples$tag,md=ts_md.samples)$plot +
  minilog10x + 
  linetype_scale.samples + color_scale.samples + fill_scale.samples +
  default_theme +
  facet_wrap(~factor(zone, levels=c("Epilimnion", "Chemocline", "Hypolimnion")),
    scales="free_y") +
  labs(title="Effective frequency-dependent selection", 
    x="ASV frequency", y="Average relative growth rate (%/year)")

###############################################################
###       CUMULATIVE SPECIES  (Figure 4)
###############################################################
taov = summary(with(turnover, aov(top25/intv ~ depth + lake)))
taov

spt = ggplot() +
  geom_line(data=spacc.ts,aes(x=gen,y=accsp,color=tag),linetype="21") +
  geom_line(data=spacc.inf,aes(x=gen+0.5,y=accsp,color=tag)) +
  default_theme + color_scale +
  scale_x_continuous(breaks=unique(spacc.ts$gen)) +
  labs(x = "year", y="cumulative observed species count")
spt

dev.off()
