#!/bin/bash

# Directory for unversioned input files
if [[ ! -e inp ]] ; then mkdir inp ; fi

# POST-EMBARGO:
#   download FASTQ files from NCBI/Genbank.
#   wget or curl the URL with DOI
#   unpack in appropriate directory as necessary
#   checksum

# EMBARGO:
if [[ ! -e inp/seq ]] ; then ln -s ../data/seq/ inp/seq ; fi

# Download taxonomy database for dada2
if [[ ! -e inp/silva_nr99_v138.1_train_set.fa.gz ]]
then wget "https://zenodo.org/records/4587955/files/silva_nr99_v138.1_train_set.fa.gz?download=1" \
  -O inp/silva_nr99_v138.1_train_set.fa.gz
fi

# Check that we are using the original training set
echo "ffd4c12efdbef448ab410abe4287c25165dd282006a235fe5fdb0234dfda046a  inp/silva_nr99_v138.1_train_set.fa.gz" \
  | shasum -a 256 -c || exit 1

# Directory for output files
if [[ ! -e out ]] ; then mkdir out ; fi

# Keep a copy of this source for forensic purposes
if [[ ! -e out/source ]] ; then mkdir out/source ; fi
cp *.R *.sh out/source

# Running dada2 takes about 10 hours on 50 CPUs.
Rscript infer_reads.R | tee -a out/log-infer_reads.log || exit 1

ln -s ../data/AllLakes_Meta.csv inp/

# Filtering reads takes less than 5 minutes on a reasonably modern single CPU.
Rscript filter_reads.R | tee -a out/log-filter_reads.log || exit 1

# === Convert data to "gen\ttype\tcount" timeseries formats ===
# This script creates out/timeseries.tsv and out/timeseries-*.tsv
# No other script should write to files matching out/timeseries-*.tsv
Rscript timeseries.R | tee -a out/log-timeseries.log || exit 1

# === Conduct inferences ===
# Takes less than 5 minutes on a reasonably modern single CPU.
echo "Inferring raw timeseries..."
fdsel infer -i out/timeseries.tsv -q 10 -t 1 \
  -p out/inf.pop_sizes.tsv \
  -S out/inf.bootstrap.tsv \
  -b out/inf.breaks.tsv -o out/inf.params.tsv \
  -R out/inf.residuals.tsv \
  -P out/inf.update_residuals.tsv \
  | tee -a out/log-fdsel.log || exit 1

# The "series" is named according to the substring following "-" in the name of
# the timeseries. 
# The "inference" is named according to the concatenation of the series, which
# binning scheme is used (q for quantile and l for logarithmic) and the
# 0-padded number of bins.
# The raw timeseries and the resulting "default" inference have no name.

function infer {
FLAGS=$1
BINNING=$2
NBINS=$3
TAG=$FLAGS$BINNING$NBINS
cmd="fdsel infer -i out/timeseries-$FLAGS.tsv -$BINNING $NBINS \
  -p out/inf-$TAG.pop_sizes.tsv \
  -S out/inf-$TAG.bootstrap.tsv \
  -b out/inf-$TAG.breaks.tsv \
  -o out/inf-$TAG.params.tsv \
  -R out/inf-$TAG.residuals.tsv \
  -P out/inf-$TAG.update_residuals.tsv \
  -U -t 1"
echo $cmd
  sh -c "$cmd" | tee -a out/log-fdsel-timeseries-$TAG.log
}

export -f infer

## Infer all series 
## Takes less than 15 minutes with 4-8 CPUs
#
echo "Inferring timeseries-* timeseries-*samples..."
FLAGS=""
for FI in `ls out/timeseries-*.tsv` 
do FLAGS="$FLAGS `basename -s .tsv $FI | sed -e s/.*-//`" ; done
parallel infer {1} {2} {3} ::: $FLAGS ::: q ::: 04 || exit 1

## Compute Chao completeness and coverage statistics
## Certain Chao statistics are not valid if singletons have been removed from the
## analysis. See comments in infer_reads.R for how to retain singletons.
Rscript diversity.R | tee -a out/log-diversity.log || exit 1
ls out/timeseries-*.tsv | grep -v C5.tsv | grep -v C5samples.tsv
## Compute turnover statistics
Rscript turnover.R | tee -a out/log-turnover.log || exit 1

## Compute ordination results
Rscript ordination.R | tee -a out/log-ordination.log || exit 1

# Download lake metadata from McMurdo LTER.
ln -s ../data/mcmlter-lake-ctd-20250218.csv inp/
ln -s ../data/mcmlter-lake-fluoroprobe-20251214.csv inp/
ln -s ../data/mcmlter-lake-levels-20250421.csv inp/

## Reporting
Rscript figures.R | tee out/log-figures.log || exit 1
Rscript numbers.R || exit 1
