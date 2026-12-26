here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
src <- file.path(here,"../lib/01_preprocessing")
stopifnot("within-group RT integration missing"=any(grepl("within_rt.R",readLines(file.path(src,"00_run_alignment_pipeline.R")),fixed=TRUE)))
source(file.path(src,"within_rt.R"))
library(ncdf4)
path <- tempfile(fileext=".cdf")
time <- 180+cumsum(rep(c(.42,.39,.41,.40),12))
write_clock <- function(t,units="seconds"){
  d<-ncdim_def("scan_number","",seq_along(t),create_dimvar=FALSE)
  nc<-nc_create(path,ncvar_def("scan_acquisition_time",units,d,prec="double"))
  ncvar_put(nc,"scan_acquisition_time",t)
  nc_close(nc)
}
write_clock(time)
grid <- time[1]+seq_along(time)*(time[11]-time[10])
peak <- data.frame(ID=7,RT=round(grid[25]/60,4),Area="1800",Spectra="81,80 90,50",
                   Profile=paste(grid[24:26]/60,c(.1,1,.3),sep=",",collapse=" "))
z<-rt_clock(peak,path,TRUE)
stopifnot(z$status=="cdf_grid",z$scan==25,abs(z$df$RT-time[25]/60)<1e-8,identical(z$df$Area,peak$Area),
          rt_clock(peak,path,FALSE)$status=="unsupported",
          rt_clock(transform(peak,RT=RT+.002),path,TRUE)$status=="off_grid",
          rt_clock(transform(peak,Profile="1,1"),path,TRUE)$status=="profile_grid")
write_clock(rev(time))
stopifnot(rt_clock(peak,path,TRUE)$status=="invalid_clock")
write_clock(time,"minutes")
stopifnot(rt_clock(peak,path,TRUE)$status=="invalid_clock")
write_clock(time)
fl <- list(One=peak,Two=peak)
cf <- file.path(dirname(path),paste0(names(fl),".cdf"))
# Separate directory prevents file collisions during concurrent test runs.
folder<-tempfile();dir.create(folder);cf<-file.path(folder,basename(cf))
stopifnot(all(file.copy(path,cf)))
res<-within_rt_prepare(fl,rev(cf),40:100,25,.9,"auto")
stopifnot(res$window==25,all(res$audit$clock=="cdf_grid"),res$method=="review_sparse_block")
bad<-fl;bad$Two$RT<-bad$Two$RT+.002
res<-within_rt_prepare(bad,cf,40:100,25,.9,"auto")
stopifnot(identical(bad,res$fl),res$window==25,res$method=="review_clock")
stopifnot(identical(fl,within_rt_prepare(fl,cf,40:100,25,.90,"off")$fl))
stopifnot(!rt_merge_allowed(matrix(c(TRUE,FALSE,TRUE,TRUE),nrow=2),1:2),
          rt_merge_allowed(diag(3)>0,1:3))
set.seed(312)
mz <- 40:300
make_test <- function(amplitude=0,ramp=FALSE,n=8L,k=30L) {
  pos <- seq(200,2800,length.out=k)
  specs <- vapply(seq_len(k),function(j) paste(paste(sample(mz,6),c(1000,730,440,370,200,125),sep=","),collapse=" "),character(1))
  pos <- c(pos,pos[k%/%2]+11)
  specs <- c(specs,specs[k%/%2])
  shifts <- seq(-amplitude,amplitude,length.out=n)
  fl <- lapply(seq_len(n),function(i) {
    obs <- pos+shifts[i]*(if(ramp) pos/max(pos) else 1)
    obs <- obs+rnorm(length(pos),0,.20)
    data.frame(ID=seq_along(obs),RT=obs/60,Area=sample(1000:20000,length(obs)),
               Spectra=specs,Profile="1.00,0.2 1.01,1 1.02,0.4")
  })
  names(fl) <- paste0("sample_",seq_len(n))
  fl
}
report <- list()
for (kind in c("stable","shift","ramp")) {
  fl <- make_test(if(kind=="stable")0 else 10,kind=="ramp")
  f <- rt_adapt(fl,mz,30)
  stopifnot(all(f$meta$status[f$meta$peak %in% c(15,31)]=="same_sample_competitor"))
  w <- rt_apply(fl,f)
  rt <- do.call(cbind,lapply(w,function(z) z$RT*60))
  spread <- apply(rt,1,function(z)diff(range(z)))
  report[[kind]] <- data.frame(kind=kind,chosen=f$status,window=f$window,
    pairwise_max=max(spread),order_preserved=all(rt[31,]>rt[15,]))
  stopifnot(f$window<11,all(rt[31,]>rt[15,]),median(spread)<2)
  shuffled <- fl[sample(seq_along(fl))]
  f2 <- rt_adapt(shuffled,mz,30)
  w2 <- rt_apply(shuffled,f2)[names(fl)]
  stopifnot(abs(f2$window-f$window)<1e-6, max(abs(rt-do.call(cbind,lapply(w2,function(z)z$RT*60))))<1e-5)
}
sparse <- make_test(k=4)
stopifnot(startsWith(rt_adapt(sparse,mz,30)$status,"review"))
missing <- make_test()
for(i in seq_along(missing)) missing[[i]]$Profile <- NA_character_
stopifnot(rt_adapt(missing,mz,30)$status=="review_scan_unavailable")
isolated <- make_test(amplitude=8)
isolated[[1]] <- isolated[[1]][1:2,]
f <- rt_adapt(isolated,mz,30)
stopifnot(!f$samples$supported[1],f$samples$shift_sec[1]==0)
report <- do.call(rbind,report)
print(report)

source(file.path(src,"03_global_peak_alignment_across_sample_groups.R"))
source(list.files(src,"singleton_merge_core.R$",full.names=TRUE)[1])
toy <- data.frame(block_feature_id=c("weak","target","better"),rt_block=c("A","B","A"),
  corrected_tmean=c(5,5.1,5.11),tmean_raw=c(5,5.1,5.11),BaseMz=60,
  Spectra=c("60,100 70,15","60,100 70,45","60,100 70,45"),FoundIn=3,median_nonzero_area=20)
g <- stable_two_pass_global_clusters(toy,list(rt_competition=TRUE))$assignments
stopifnot("later closer and spectrally stronger candidate lost"=
          g$GlobalFeatureID[2]==g$GlobalFeatureID[3],g$GlobalFeatureID[1]!=g$GlobalFeatureID[2])
a <- data.frame(sample=rep(letters[1:3],each=2),measured_min=rep(c(2,2.15),3))
f <- list(meta=data.frame(family=rep(1:2,3),status="candidate"),scan=.3)
score <- function(id) rt_trial_score(a,id,f)
u <- score(c(1,2,1,2,0,2))
best <- score(c(1,2,1,2,1,2))
mixed <- score(c(1,2,1,2,2,1))
stopifnot(rt_prefer_trial(u,best),!rt_prefer_trial(best,u),!rt_prefer_trial(u,mixed),
          mixed$reversals>0,mixed$mixed>0)
# Two alternatives inside RT calibration uncertainty. The stronger match is
# processed later and should not be displaced by the first eligible one.
toy$corrected_tmean <- c(5.02,5.03,5.07)
toy$FoundIn <- c(2,8,8)
g <- stable_two_pass_global_clusters(toy,list(rt_competition=TRUE),c(A=0,B=3))$assignments
stopifnot(g$GlobalFeatureID[2]==g$GlobalFeatureID[3])
toy$corrected_tmean[3] <- 5.4
g <- stable_two_pass_global_clusters(toy,list(rt_competition=TRUE),c(A=0,B=3))$assignments
stopifnot(g$GlobalFeatureID[1]==g$GlobalFeatureID[2])
sparse_profile <- transform(peak, Profile=paste(grid[c(22,24,25)]/60,c(.1,.3,1),sep=",",collapse=" "))
stopifnot(rt_clock(sparse_profile,path,TRUE)$status=="cdf_grid")
