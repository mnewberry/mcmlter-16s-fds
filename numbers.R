source("load_results.R")

library(phyloseq)
library(dplyr)

if (!exists("val")) {
  cat("defining val\n")
  val = function(name, desc, val) cat(desc, ":", val, "\n")
  vrange = function(name, desc, mm) cat(
    "min", desc, ":", mm[1],
    "\nmax", desc, ":", mm[2], "\n")
}

val(nmillionreads, "Total number of reads (millions)",
  round(sum(asvdf$Abundance)/1000000)) 

vrange(transectdepth, "transect depths (m below ice)",
  range(ave(groups$Depth, groups$lake, FUN=max)))

vrange(transectnpoints, "transect depths (m below ice)",
  range(ave(groups$Depth, with(groups, paste(lake,gen)), FUN=length)))

val(nspoints, "Total sample points", nrow(groups)) # metadata, cf timeseries.R

vrange(samplingday, "sampling day", (function() {
  dates = groups$SampleDate
  return(c(paste("Nov", min(mday(dates[month(dates) == 11]))),
           paste("Jan", max(mday(dates[month(dates) == 1]))))) })())

val(nphyla, "number of phyla", length(unique(groupglom [,"Phylum"]))) 

val(Pnphyla, "Number of phyla in the Photic zone",
    length(unique(subset(groupglom, Transect=="Top") [,"Phylum"])))

val(Cnphyla, "Number of phyla in the Chemocline",
    length(unique(subset(groupglom, Transect=="Middle") [,"Phylum"])))

val(Anphyla, "Number of phyla in the Anoxic zone",
    length(unique(subset(groupglom, Transect=="Bottom") [,"Phylum"])))

vrange(Pdepth, "Photic depth below water level",
  range(groups$Depth[groups$Transect == "Top"]))

vrange(Cdepth, "Chemocline depth below water level",
  range(groups$Depth[groups$Transect == "Middle"]))

vrange(Adepth, "Anoxic depth below water level", 
  range(groups$Depth[groups$Transect == "Bottom"]))

#### Photic zone 
val(Pphylum, "Photic most abundant phylum", groupglom %>%
      subset(Transect=="Top") %>%
      group_by(Phylum) %>%
      summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
      filter(TotalAbundance == max(TotalAbundance)) %>%
      slice(1) %>%
      pull(Phylum))


vrange(Pabund, "Photic commonest phylum abundance", 
  range(groupglom$Abundance[groupglom$Transect == "Top" & 
                                groupglom$Phylum == (groupglom %>%
              subset(Transect=="Top") %>%
              group_by(Phylum) %>%
              summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
              filter(TotalAbundance == max(TotalAbundance)) %>%
              slice(1) %>%
              pull(Phylum))]))

val(Pphylum5, "Photic next 4 most abundant phylum", groupglom %>%
      subset(Transect=="Top") %>%
      group_by( Phylum) %>%
      summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
      arrange(desc(TotalAbundance)) %>%
      slice(2:5)%>%
      reframe(TopPhyla = Phylum) %>%
      pull(TopPhyla))

## Chemocline 
val(Cphylum, "Chemoclinic most abundant phylum", groupglom %>%
      subset(Transect=="Middle") %>%
      group_by(Phylum) %>%
      summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
      filter(TotalAbundance == max(TotalAbundance)) %>%
      slice(1) %>%
      pull(Phylum)) # taxonomy

vrange(Cabund, "Chemocline commonest phylum abundance", 
  range(groupglom$Abundance[groupglom$Transect == "Middle" & 
                              groupglom$Phylum == (groupglom %>%
               subset(Transect=="Middle") %>%
               group_by(Phylum) %>%
               summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
               filter(TotalAbundance == max(TotalAbundance)) %>%
               slice(1) %>%
               pull(Phylum))]))

val(Cphylum5, "Chemocline next 4 most abundant phylum", groupglom %>%
      subset(Transect=="Middle") %>%
      group_by( Phylum) %>%
      summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
      arrange(desc(TotalAbundance)) %>%
      slice(2:5)%>%
      reframe(TopPhyla = Phylum) %>%
      pull(TopPhyla))

## Anoxic 
val(Aphylum, "Anoxic most abundant phylum", groupglom %>%
      subset(Transect=="Bottom") %>%
      group_by(Phylum) %>%
      summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
      filter(TotalAbundance == max(TotalAbundance)) %>%
      slice(1) %>%
      pull(Phylum)) # taxonomy

vrange(Aabund, "Anoxic commonest phylum abundance",
  range(groupglom$Abundance[groupglom$Transect == "Bottom" & 
                              groupglom$Phylum == (groupglom %>%
              subset(Transect=="Bottom") %>%
              group_by(Phylum) %>%
              summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
              filter(TotalAbundance == max(TotalAbundance)) %>%
              slice(1) %>%
              pull(Phylum))]))

val(Aphylum5, "Anoxic next 4 most abundant phylum", groupglom %>%
      subset(Transect=="Bottom") %>%
      group_by( Phylum) %>%
      summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
      arrange(desc(TotalAbundance)) %>%
      slice(2:5)%>%
      reframe(TopPhyla = Phylum) %>%
      pull(TopPhyla))

# Anoxic per lake BW
val(ABWphylum, "Anoxic BW most abundant phylum", groupglom %>%
      subset(Transect=="Bottom" & Lake =="BonneyWest") %>%
      group_by(Phylum) %>%
      summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
      filter(TotalAbundance == max(TotalAbundance)) %>%
      slice(1) %>%
      pull(Phylum)) # taxonomy

vrange(ABWabund, "Anoxic BW commonest phylum abundance",
       range(groupglom$Abundance[groupglom$Transect == "Bottom" & 
                                   groupglom$Lake =="BonneyWest" & 
                                   groupglom$Phylum == (groupglom %>%
       subset(Transect=="Bottom" & Lake =="BonneyWest") %>%
       group_by(Phylum) %>%
       summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
       filter(TotalAbundance == max(TotalAbundance)) %>%
       slice(1) %>%
       pull(Phylum))]))


val(ABWphylum3, "Anoxic BW next 3 most abundant phylum", groupglom %>%
      subset(Transect=="Bottom"& Lake =="BonneyWest") %>%
      group_by( Phylum) %>%
      summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
      arrange(desc(TotalAbundance)) %>%
      slice(2:4)%>%
      reframe(TopPhyla = Phylum) %>%
      pull(TopPhyla))

# Anoxic per lake BE
val(ABEphylum, "Anoxic BE most abundant phylum", groupglom %>%
      subset(Transect=="Bottom" & Lake =="BonneyEast") %>%
      group_by(Phylum) %>%
      summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
      filter(TotalAbundance == max(TotalAbundance)) %>%
      slice(1) %>%
      pull(Phylum)) # taxonomy

vrange(ABEabund, "Anoxic BE commonest phylum abundance",
       range(groupglom$Abundance[groupglom$Transect == "Bottom" & 
                                   groupglom$Lake =="BonneyEast" & 
                                   groupglom$Phylum == (groupglom %>%
             subset(Transect=="Bottom" & Lake =="BonneyEast") %>%
             group_by(Phylum) %>%
             summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
             filter(TotalAbundance == max(TotalAbundance)) %>%
             slice(1) %>%
             pull(Phylum))]))

val(Aphylum3, "Anoxic BE next 3 most abundant phylum", groupglom %>%
      subset(Transect=="Bottom" & Lake =="BonneyEast") %>%
      group_by( Phylum) %>%
      summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
      arrange(desc(TotalAbundance)) %>%
      slice(2:4)%>%
      reframe(TopPhyla = Phylum) %>%
      pull(TopPhyla))

# Anoxic per lake BOTH Bonney
val(ABONphylum, "Anoxic both Bonney most abundant phylum", groupglom %>%
      subset(Transect=="Bottom" & Lake !="Fryxell") %>%
      group_by(Phylum) %>%
      summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
      filter(TotalAbundance == max(TotalAbundance)) %>%
      slice(1) %>%
      pull(Phylum)) # taxonomy

vrange(ABONabund, "Anoxic both Bonney commonest phylum abundance",
       range(groupglom$Abundance[groupglom$Transect == "Bottom" & 
       groupglom$Lake !="Fryxell" & 
       groupglom$Phylum == (groupglom %>%
       subset(Transect=="Bottom" & Lake !="Fryxell") %>%
       group_by(Phylum) %>%
       summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
       filter(TotalAbundance == max(TotalAbundance)) %>%
       slice(1) %>%
       pull(Phylum))]))


val(ABONphylum2, "Anoxic BE second most abundant phylum", groupglom %>%
      subset(Transect=="Bottom"& Lake !="Fryxell") %>%
      group_by( Phylum) %>%
      summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
      arrange(desc(TotalAbundance)) %>%
      slice(2)%>%
      reframe(TopPhyla = Phylum) %>%
      pull(TopPhyla))

vrange(ABONabund2, "Anoxic BE second most abundant phylum abundance",
       range(groupglom$Abundance[groupglom$Transect == "Bottom" & 
       groupglom$Lake !="Fryxell" & 
       groupglom$Phylum == (groupglom %>%
       subset(Transect=="Bottom"& Lake !="Fryxell") %>%
       group_by( Phylum) %>%
       summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
       arrange(desc(TotalAbundance)) %>%
       slice(2)%>%
       reframe(TopPhyla = Phylum) %>%
       pull(TopPhyla))]))

# Anoxic per lake F
val(AFphylum, "Anoxic F most abundant phylum", groupglom %>%
      subset(Transect=="Bottom" & Lake =="Fryxell") %>%
      group_by(Phylum) %>%
      summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
      filter(TotalAbundance == max(TotalAbundance)) %>%
      slice(1) %>%
      pull(Phylum)) # taxonomy

vrange(AFabund, "Anoxic F commonest phylum abundance",
       range(groupglom$Abundance[groupglom$Transect == "Bottom" & 
                                   groupglom$Lake =="Fryxell" & 
                                   groupglom$Phylum == (groupglom %>%
              subset(Transect=="Bottom" & Lake =="Fryxell") %>%
              group_by(Phylum) %>%
              summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
              filter(TotalAbundance == max(TotalAbundance)) %>%
              slice(1) %>%
              pull(Phylum))]))

val(AFphylum3, "Anoxic F next 3 most abundant phylum", groupglom %>%
      subset(Transect=="Bottom"& Lake =="Fryxell") %>%
      group_by( Phylum) %>%
      summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
      arrange(desc(TotalAbundance)) %>%
      slice(2:4)%>%
      reframe(TopPhyla = Phylum) %>%
      pull(TopPhyla))

val(AFArchphylum, "Anoxic F Archaea", groupglom %>%
      subset(Transect=="Bottom" & Lake =="Fryxell" & Kingdom =="Archaea") %>%
      group_by( Phylum) %>%
      summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
      arrange(desc(TotalAbundance)) %>%
      slice(1:2)%>%
      reframe(TopPhyla = Phylum) %>%
      pull(TopPhyla))

vrange(AFArchabund1, "Anoxic F first most abundant Archaeal abundance",
       range(groupglom$Abundance[groupglom$Transect == "Bottom" & 
       groupglom$Lake =="Fryxell" & 
       groupglom$Phylum == (groupglom %>%
       subset(Transect=="Bottom" & Lake =="Fryxell" & Kingdom =="Archaea") %>%
       group_by(Phylum) %>%
       summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
       filter(TotalAbundance == max(TotalAbundance)) %>%
       slice(1) %>%
       pull(Phylum))]))

vrange(AFArchabund2, "Anoxic F second most abundant Archaeal abundance",
       range(groupglom$Abundance[groupglom$Transect == "Bottom" & 
       groupglom$Lake =="Fryxell" & 
       groupglom$Phylum == (groupglom %>%
       subset(Transect=="Bottom"& Lake =="Fryxell"& Kingdom =="Archaea") %>%
       group_by( Phylum) %>%
       summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
       arrange(desc(TotalAbundance)) %>%
       slice(2)%>%
       reframe(TopPhyla = Phylum) %>%
       pull(TopPhyla))]))

# Chemocline per lake F
val(CFphylum, "Chemocline F most abundant phylum", groupglom %>%
      subset(Transect=="Middle" & Lake =="Fryxell") %>%
      group_by(Phylum) %>%
      summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
      filter(TotalAbundance == max(TotalAbundance)) %>%
      slice(1) %>%
      pull(Phylum)) # taxonomy

vrange(CFabund, "Chemocline F commonest phylum abundance",
       range(groupglom$Abundance[groupglom$Transect == "Middle" & 
       groupglom$Lake =="Fryxell" & 
       groupglom$Phylum == (groupglom %>%
       subset(Transect=="Middle" & Lake =="Fryxell") %>%
       group_by(Phylum) %>%
       summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
       filter(TotalAbundance == max(TotalAbundance)) %>%
       slice(1) %>%
       pull(Phylum))]))

val(CFphylum3, "Chemocline F next 3 most abundant phylum", groupglom %>%
      subset(Transect=="Middle"& Lake =="Fryxell") %>%
      group_by( Phylum) %>%
      summarise(TotalAbundance = sum(Abundance, na.rm = TRUE)) %>%
      arrange(desc(TotalAbundance)) %>%
      slice(2:4)%>%
      reframe(TopPhyla = Phylum) %>%
      pull(TopPhyla))

# Diversity

val(nspecies, "total ribotypes",
  length(unique(subset(asvdf, Abundance > 0)$ASV)))

vrange(meanrich, "mean species richness over time in asvdf", (function () {
  alltime = merge(asvdf,groups[,c("SampleID","tag","gen")])
  range(c(by(alltime, alltime$tag, function (bytag) {
    return(mean(c(by(bytag, bytag$gen, function (bytaggen) {
      return(length(unique(bytaggen$ASV))) })))) }))) })())

vrange(meanrich_alt, "mean species richness over time in ts", (function () {
  allnsp = unique(allts[,c("tag","gen","nsp")])
  return(range(with(allnsp, ave(nsp, tag, FUN=mean)))) })())

vrange(pctrare, "percent of species at <1% freq", (function () {
  allrare = transform(subset(allts, count/ps < 0.01),
    nrare = ave(nsp, paste(tag, gen), FUN=length))
  return(range(with(allrare,nrare/nsp))) })())
vrange(pctrare.1, "percent of species at <.1% freq", (function () {
  allrare = transform(subset(allts, count/ps < 0.001),
    nrare = ave(nsp, paste(tag, gen), FUN=length))
  return(range(with(allrare,nrare/nsp))) })())
vrange(pctrare.01, "percent of species at <.01% freq", (function () {
  allrare = transform(subset(allts, count/ps < 0.0001),
    nrare = ave(nsp, paste(tag, gen), FUN=length))
  return(range(with(allrare,nrare/nsp))) })())

commonsp = Reduce(intersect,
  by(allts, with(allts, paste(gen,tag)), function (df) {
    return(df$type) }))

val(ncommon, "number of ubiquitous species", length(commonsp))
vrange(pctcommon, "percent ubiquitous species individuals",
  (function () {
    commoncts = subset(allts, type %in% commonsp)
    return(range(by(commoncts, with(commoncts, paste(gen,tag)),
      function (gt) { return(sum(gt$count)/gt$ps) } ))) })() )

# Based on Chao coverage-based rarefaction
richpscor = with(merge(
      transform(unique(allts[,c("tag","gen","ps")]),
        id = paste(tag,gen,sep="_")),
      rich99.p), cor.test(ps,qD))

val(richpscor.p, "cor(qD,ps) p-value", richpscor$p.value)
val(richpscor.rho, "cor(qD,ps) rho", richpscor$estimate)

richgencor = with(merge(
      transform(unique(allts[,c("tag","gen","ps")]),
        id = paste(tag,gen,sep="_")),
      rich99.p), cor.test(gen,qD))

val(richgencor.p, "cor(qD,gen) p-value", richgencor$p.value)
val(richgencor.rho, "cor(qD,gen) rho", richgencor$estimate)

val(richfold, "richness range factor",
  with(transform(merge(rich99.p,ts_md),
         cm = ave(qD,tag,FUN=mean)),
    max(cm)/min(cm)))

val(richaov.nlakepwsignif, "number of pairwise Tukey qD p<0.01",
  sum(TukeyHSD(richaov)$`lake:depth`[,"p adj"] < 0.01))
val(richaov.nlakepw, "number of pairwise Tukey qD tests",
  length(TukeyHSD(richaov)$`lake:depth`[,"p adj"]))

# Frequency-dependent selection

val(fdminfreq, "min range of valid inference", 
  median(subset(fdsel$sps, ind==1)$lbb))
val(fdnspec, "number of species in inference",
  length(unique(subset(allrsd, ind > 0)$type)))
vrange(fdtsnspec, "number of species in inferred range in a timeseries",
  range(with(subset(allrsd, ind > 0),
    ave(init_ps, paste(tag,gen), FUN=length))))
fdmeannspec = mean(with(subset(allrsd, ind > 0),
    ave(init_ps, paste(tag,gen), FUN=length)))
val(fdmeannspec, "number of species in inferred range in a timeseries",
  fdmeannspec)
val(fdnspec_est, "number of species in inference", 
  # Naive estimate:
  # count species from time series whose frequency is higher than the lower
  # bound of the lowest bin
  length(unique(subset(
      merge(subset(sps, ind==1),allts, by.x="fn",by.y="tag"),
    count/ps > lbb)$type)))
vrange(fdcommonfreq, "frequency of common species",
  range(with(subset(sps, ind==3), c(lbb,ubb))))
vrange(fdcommonsel, "selection on common species (%/year)",
  range(with(subset(sps, ind==3), fdsel$units(val))))
vrange(fdrarefreq, "frequency of common species",
  range(with(subset(sps, ind %in% c(1,2)), c(lbb,ubb))))
vrange(fdraresel, "selection on common species (%/year)",
  range(with(subset(sps, ind %in% c(1,2)), fdsel$units(val))))

val(svdskr2, "sk adjusted r^2", ar2(avgdi(avgli(sps)),3))
val(svdskdir2, "sk*depth adjusted r^2", ar2(avgli(sps),7))
val(svdskdiljr2, "sk*depth*lake adjusted r^2", ar2(sps,9))
val(svddifactor, "proportional range of depth coefficients",
  max(dis)/min(dis))

# Turnover
vrange(earlyaccts, "first 1/3rd new species obs rate in time series (/year)",
  range(subset(turnover.accrates, period == 1)$tsrate - 1))
vrange(lateaccts, "last 1/3rd new species obs rate in time series (/year)",
  range(subset(turnover.accrates, period == 3)$tsrate - 1))
vrange(earlyaccinf, "first 1/3rd new species obs rate in inference (/year)",
  range(subset(turnover.accrates, period == 1 & !is.na(infrate))$infrate - 1))
vrange(lateaccinf, "last 1/3rd new species obs rate in inference (/year)",
  range(subset(turnover.accrates, period == 3 & !is.na(infrate))$infrate - 1))

vrange(earlyaccnts, "first 1/3rd new species obs in time series (/year)",
  range(subset(turnover.accrates, period == 1)$tsinc))
vrange(lateaccnts, "last 1/3rd new species obs in time series (/1)",
  range(subset(turnover.accrates, period == 3)$tsinc))
vrange(earlyaccninf, "first 1/3rd new species obs in inference (/1)",
  range(subset(turnover.accrates, period == 1 & !is.na(infinc))$infinc))
vrange(lateaccninf, "last 1/3rd new species obs in inference (/1)",
  range(subset(turnover.accrates, period == 3 & !is.na(infinc))$infinc))

val(accts.aovp, "aov(new species in time series ~ period) p-value",
  summary(with(subset(turnover.accrates, period != 2),
    aov(tsinc ~ period)))[[1]]$`Pr(>F)`)

val(accinf.aovp, "aov(new species in inference ~ period) p-value",
  summary(with(subset(turnover.accrates, period != 2),
    aov(infinc ~ period)))[[1]]$`Pr(>F)`)

val(pcttop25, "25 is what pct of species", 25/fdmeannspec)
vrange(top25turn, "turnover rare in top 25", range(turnover.means$avgtop25))
val(top25depthp, "anova p-value for depth effect", taov[[1]]$`Pr(>F)`[1])
val(top25lakep, "anova p-value for lake effect", taov[[1]]$`Pr(>F)`[2])
vrange(top25shallowturn, "turnover rare for shallow communities top 25",
  range(subset(merge(turnover.means,ts_md), depth %in% c("T","M"))$avgtop25))
val(meantop25Tturn, "turnover rare for shallow communities top 25",
  mean(subset(merge(turnover.means,ts_md), depth == "T")$avgtop25))
vrange(top25deepturn, "turnover rare for shallow communities top 25",
  range(subset(merge(turnover.means,ts_md), depth =="B")$avgtop25))
val(meantop25Bturn, "turnover rare for shallow communities top 25",
  mean(subset(merge(turnover.means,ts_md), depth == "B")$avgtop25))

