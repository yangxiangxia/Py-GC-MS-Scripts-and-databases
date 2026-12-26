# Read-only E audit. Measurements use source scans, never the fitted matching clock.
# Inputs: a local ion matrix, its CDF times in seconds, two relative EI spectra.
tail_shape <- function(raw, time, x, y, mz, a, b) {
  bg <- apply(raw, 2, quantile, probs=.10, names=FALSE)
  net <- sweep(raw, 2, bg)
  net[net < 0] <- 0
  region <- max(1,x-2):min(nrow(raw),y+2)
  local <- net[region,,drop=FALSE]
  heights <- apply(local,2,max)
  noise <- apply(net,2,function(v) median(abs(diff(v))))
  strong <- heights >= pmax(150,6*noise)
  ref <- net[,1]
  low <- min(ref[x],ref[y])
  valley <- if(low>0) min(ref[x:y])/low else NA_real_
  eligible <- y-x>=3 && x>=3 && y+2<=length(ref) && strong[1] &&
    low>=.15*heights[1] && min(a[1],b[1])>=.10
  center <- x-1L+which.max(ref[x:y])
  half <- ref[center]/2
  lo <- hi <- center
  while(lo>1 && ref[lo-1]>=half) lo <- lo-1
  while(hi<length(ref) && ref[hi+1]>=half) hi <- hi+1
  width <- NA_real_
  if(lo>1 && hi<length(ref) && half>0) {
    crossing <- function(k) approx(ref[k],time[k],xout=half)$y
    width <- crossing(hi:(hi+1))-crossing((lo-1):lo)
  }
  common <- strong & pmin(a,b)>=.10
  curves <- sweep(local,2,pmax(1,heights),"/")
  err <- apply(abs(curves-curves[,1]),2,max)
  cosine <- colSums(local*local[,1])/pmax(1,sqrt(colSums(local^2)*sum(local[,1]^2)))
  conflict <- strong & (err>.25 | cosine<.97)
  conflicts <- function(cut) paste(mz[conflict & pmax(a,b)>=cut],collapse=";")
  ratio <- (time[y]-time[x])/width
  shallow <- eligible && valley>=.80
  flag <- shallow && sum(common)>=2 && is.finite(ratio) && ratio<=1 && !nzchar(conflicts(.10))
  segment <- ref[x:min(length(ref),y+2)]
  falling <- low>0 && ref[y]<=.80*ref[x] &&
    max(rev(cummax(rev(segment)))-segment)<=.10*ref[x]
  data.frame(primary_mz=mz[1],valley_ratio=valley,fwhm_s=width,relative_gap=ratio,
    shared_ions=sum(common),conflict_mz_10=conflicts(.10),conflict_mz_08=conflicts(.08),
    evaluable=eligible,shallow=shallow,review_E=flag,falling_segment=falling,
    decision=if(flag) "review_keep_both" else "keep_both")
}

tail_sample <- function(z,path,masses) {
  z <- z[order(z$scan,z$peak_id),]
  if(nrow(z)<2) return(NULL)
  spec <- vapply(z$Spectra,rt_spectrum,numeric(length(masses)),mz=masses)
  spec <- sweep(spec,2,pmax(1,apply(spec,2,max)),"/")
  norm <- sqrt(colSums(spec^2))
  cosine <- crossprod(sweep(spec,2,pmax(1,norm),"/"))
  base <- masses[max.col(t(spec),ties.method="first")]
  dt <- outer(z$cdf_min,z$cdf_min,function(u,v) 60*(v-u))
  pairs <- which(dt>0 & dt<=60 & cosine>=.90 & abs(outer(base,base,"-"))<=1,arr.ind=TRUE)
  if(!nrow(pairs)) return(NULL)
  nc <- ncdf4::nc_open(path)
  on.exit(ncdf4::nc_close(nc))
  getvar <- function(k) as.numeric(ncdf4::ncvar_get(nc,k))
  time <- getvar("scan_acquisition_time")
  starts <- getvar("scan_index")+1
  counts <- getvar("point_count")
  stopifnot(all(abs(time[z$scan]-60*z$cdf_min)<1e-5))
  do.call(rbind,lapply(seq_len(nrow(pairs)),function(k) {
    i <- pairs[k,1]; j <- pairs[k,2]
    a <- spec[,i]; b <- spec[,j]
    use <- which(pmax(a,b)>=.05)
    use <- use[order(-pmin(a,b)[use],masses[use])]
    mz <- masses[use]
    scans <- max(1,z$scan[i]-24):min(length(time),z$scan[j]+32)
    n <- sum(counts[scans])
    read_chunk <- function(key) as.numeric(ncdf4::ncvar_get(nc,key,start=starts[scans[1]],count=n))
    ion <- match(round(read_chunk("mass_values")),mz)
    row <- rep(seq_along(scans),counts[scans])
    ok <- !is.na(ion)
    raw <- matrix(0,length(scans),length(mz))
    if(any(ok)) {
      cell <- row[ok]+(ion[ok]-1)*length(scans)
      sums <- rowsum(read_chunk("intensity_values")[ok],cell,reorder=FALSE)
      raw[unique(cell)] <- sums[,1]
    }
    metrics <- tail_shape(raw,time[scans],match(z$scan[i],scans),match(z$scan[j],scans),mz,a[use],b[use])
    data.frame(sample=z$sample[i],peak_1=z$peak_id[i],peak_2=z$peak_id[j],
      scan_1=z$scan[i],scan_2=z$scan[j],feature_1=z$gf[i],feature_2=z$gf[j],
      area_1=z$area[i],area_2=z$area[j],gap_s=dt[i,j],spectral_cosine=cosine[i,j],metrics)
  }))
}

run_tail_review <- function(folder) {
  load_table <- function(path) read.csv(path,colClasses=c(sample="character"),check.names=FALSE)
  samples <- load_table(file.path(folder,"00_internal_standard_rt_by_sample.csv"))
  map <- read.csv(file.path(folder,"02_block_feature_to_global_feature_map.csv"))
  masses <- seq.int(as.integer(Sys.getenv("MZ_MIN","46")),as.integer(Sys.getenv("MZ_MAX","650")))
  results <- list()
  status <- list()
  for(block in unique(map$rt_block)) {
    path <- file.path(folder,block)
    peaks <- file.path(path,"within_rt_peaks.csv")
    if(!file.exists(peaks)) stop("Missing peak audit: ",peaks)
    z <- load_table(peaks)
    dec <- load_table(file.path(path,paste0("deconvolved_peaks_",block,".csv")))
    z$gf <- map$GlobalFeatureID[match(z$block_feature_id,map$block_feature_id)]
    z$Spectra <- dec$Spectra[match(paste(z$sample,z$peak_id),paste(dec$sample,dec$ID))]
    stopifnot(!anyNA(z$gf),!anyNA(z$Spectra))
    for(s in samples$sample[samples$rt_block==block]) {
      p <- z[z$sample==s,]
      reason <- if(!nrow(p)) "no_peaks" else if(any(p$clock!="cdf_grid")) "clock_unverified" else "checked"
      if(reason=="checked") {
        file <- samples$cdf_file[match(s,samples$sample)]
        results[[s]] <- tail_sample(p,file,masses)
      }
      status[[s]] <- data.frame(sample=s,block=block,peaks=nrow(p),status=reason)
    }
  }
  pairs <- do.call(rbind,results)
  if(is.null(pairs)) {
    empty <- tail_shape(matrix(0,6,1),1:6,2,4,46,1,1)[0,]
    pairs <- data.frame(sample=character(),peak_1=integer(),peak_2=integer(),scan_1=integer(),
      scan_2=integer(),feature_1=character(),feature_2=character(),area_1=numeric(),area_2=numeric(),
      gap_s=numeric(),spectral_cosine=numeric(),empty)
  }
  write.csv(do.call(rbind,status),file.path(folder,"tail_review_samples.csv"),row.names=FALSE)
  write.csv(pairs,file.path(folder,"tail_review_pairs.csv"),row.names=FALSE)
  write.csv(pairs[pairs$review_E,,drop=FALSE],file.path(folder,"tail_review_candidates.csv"),row.names=FALSE)
  message("Peak shape review: ",sum(pairs$review_E)," pairs flagged. All areas retained.")
}
