# convenience functions for file naming conventions

read_ts = function(tag) read.delim(sprintf("out/timeseries-%s.tsv", tag))
read_res = function(tag) read.delim(sprintf("out/inf-%sq04.update_residuals.tsv", tag))
read_pops = function(tag) read.delim(sprintf("out/inf-%sq04.pop_sizes.tsv", tag))
read_params = function (tag) read.delim(sprintf("out/inf-%sq04.params.tsv", tag))
read_breaks = function (tag) { # convert one-column table to vector
  return(read.delim(sprintf("out/inf-%sq04.breaks.tsv", tag),
    header=FALSE)$V1) }
exists_bootstrap = function(bn) file.exists(sprintf("out/inf-%sq04.bootstrap.tsv", bn))
read_bootstrap = function(bn) read.delim(sprintf("out/inf-%sq04.bootstrap.tsv", bn))
get_param = function (params,name) { return(subset(params,param==name)$val) }
