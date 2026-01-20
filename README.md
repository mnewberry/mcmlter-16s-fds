# Pipeline for frequency-dependent selection in MCM-LTER lakes 16S ribotypes

The `run.sh` script in this repository will download data and metadata from
NCBI and other public sources, run the analysis, and produce figures and
numerical outputs for "Rare species advantage in Antarctic lakes" by Emily
Reynebeau, Cristina Takacs-Vesbach, Davorka Gulisija, and Mitchell Newberry.

# Embargo notice

Raw sequence data in `data/seq` are embargoed until publication. These files
are not included in this repository, but will be made public and automatically
downloaded by these scripts upon publication.

# Installation requirements

Install system packages, including:

```
  (Homebrew) cairo parallel cmake fontconfig
  (debian) libssl-dev libfontconfig1-dev pkg-config parallel cmake
```

Install fdsel from https://github.com/mnewberry/fdsel .
fdsel dependencies include (debian) `libpcre2-dev` and `libgsl-dev`

Install R dependencies:
```
install.packages(c("doParallel","dplyr","iNEXT","patchwork","ggplot2","ggpubr","sqldf","cowplot","data.table","reshape2","foreach","tidyr","tensorA"))
```
Use BioConductor to install dada2 and phyloseq which may be as simple as
running
```
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("dada2","phyloseq","microbiome", "ComplexHeatmap"))
```
Install microViz from 
```
install.packages(
  "microViz",
  repos = c(davidbarnett = "https://david-barnett.r-universe.dev", getOption("repos")))
```

# Running

`run.sh` will do read inference, run fdsel, and generate all figures and
numbers used in the analysis.

This process requires 8GB of free disk space in addition to the size of the
input files. Note that the filtered fastq files `*_filt.fastq.gz` can be safely
removed after the first run, as they are no longer used in any downstream
analysis.

# Data redistribution

Public data from [https://mcm.lternet.edu/](https://mcm.lternet.edu/) are
included in this repository under CC-BY 4.0 license terms. Provenance metadata
are included in `LICENSE`.

We are grateful to Rachael M. Morgan-Kiss, Miami University, Cristina D.
Takacs-Vesbach, University of New Mexico, Peter T. Doran, Louisiana State
University, John Priscu, and Michael N. Gooseff, University of Colorado Boulder
for providing this data.

Morgan-Kiss, R.M., C.D. Takacs-Vesbach, P.T. Doran, and J.C. Priscu. 2025. Spectral algal concentrations measured with a bbe Moldaenke FluoroProbe in discrete water column samples from lakes in the McMurdo Dry Valleys, Antarctica (2004–2023, ongoing) ver 1. Environmental Data Initiative. https://doi.org/10.6073/pasta/19d2d4d306e97782a43951be78822aa2

Takacs-Vesbach, C. and J. Priscu. 2025. Conductivity, temperature, and depth (CTD) vertical profiles collected from lakes in the McMurdo Dry Valleys, Antarctica (1993-2025, ongoing) ver 19. Environmental Data Initiative. https://doi.org/10.6073/pasta/92d06937855a37329bec519c7dd3cbd5

Doran, P.T. and M.N. Gooseff. 2025. Lake level surveys in the McMurdo Dry Valleys, Antarctica (1968-2025, ongoing) ver 14. Environmental Data Initiative. https://doi.org/10.6073/pasta/649e1e54f663e8077f6ca96352e703ba





