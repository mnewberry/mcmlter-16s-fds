library(tensorA, warn.conflicts=FALSE)

sps = fdsel$sps
tdata = to.tensor(fdsel$sps$val, c(ind=3,d=3,lake=3))
tsvdf = svd.tensor(tdata,c("l","d"),c("ind"))
fis = -c(tsvdf$v[,1])
svf1 = c(tsvdf$d[1])
tsvdld = svd(tsvdf$u[,,1])
dis = c(tsvdld$v[,1])
lis = -c(tsvdld$u[,1])
li = exp(mean(log(lis)))
svld1 = c(tsvdld$d[1])
sps = cbind(sps,expand.grid(fi=fis,di=dis,li=lis))
sps = transform(sps,
  lavgmidbin = ave(midbin,paste(zone,ind),FUN=function(x) exp(mean(log(x)))),
  lsd = ave(val/di, ind, FUN=sd)/sqrt(9))
model=unique(sps[,c("ind","zone","dn","linetype","fi","di","lavgmidbin","lsd")])
model = merge(model,head(ts_md,n=3)[,c("linetype","tag")])

ar2 = function(coeffs,nparams) {
  coeffs$pred = with(coeffs, svld1*svf1*fi*di*li)
  coeffs$err = with(coeffs, val - pred)
  return((1-(var(coeffs$err)/var(coeffs$val))*
             ((nrow(coeffs)-1)/(nrow(coeffs)-nparams-1)))) }

avgli = function(coeffs) transform(coeffs,li=exp(mean(log(li))))
avgdi = function(coeffs) transform(coeffs,di=exp(mean(log(di))))
avgfi = function(coeffs) transform(coeffs,fi=mean(fi))
