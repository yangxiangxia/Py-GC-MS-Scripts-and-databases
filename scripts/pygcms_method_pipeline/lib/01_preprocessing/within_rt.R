# Recover scan times only for an explicitly verified, non-resampled eRah grid.
# All changes are made to a copy. Profile and RT are transformed together.
rt_clock <- function(z, path, native_grid=FALSE) {
  refuse <- function(reason) list(df=z, status=reason, scan=rep(NA_integer_,nrow(z)), period=NA_real_)
  if(!isTRUE(native_grid) || length(path)!=1L || is.na(path) || !file.exists(path) || !grepl("\\.cdf$",path,ignore.case=TRUE) ||
     !requireNamespace("ncdf4",quietly=TRUE)) return(refuse("unsupported"))
  if(!nrow(z) || is.null(z$Profile) || !is.numeric(z$RT)) return(refuse("no_profile"))
  time <- tryCatch({
    nc <- ncdf4::nc_open(path)
    on.exit(ncdf4::nc_close(nc),add=TRUE)
    unit <- ncdf4::ncatt_get(nc,"scan_acquisition_time","units")
    if(unit$hasatt && !grepl("^s(ec(ond)?s?)?$",tolower(trimws(unit$value)))) NULL else
      as.numeric(ncdf4::ncvar_get(nc,"scan_acquisition_time"))
  },error=function(e) NULL)
  if(length(time)<11 || any(!is.finite(time)) || any(diff(time)<=0)) return(refuse("invalid_clock"))
  period <- time[11]-time[10]
  pos <- (60*z$RT-time[1])/period
  ix <- round(pos)
  if(any(!is.finite(pos)|ix<1|ix>length(time)|abs(pos-ix)*period>min(.0031,.49*period))) return(refuse("off_grid"))
  tok <- strsplit(trimws(as.character(z$Profile)),"[[:space:]]+")
  parts <- unlist(tok,use.names=FALSE)
  if(anyNA(parts) || any(!grepl("^[^,]+,[^,]+$",parts))) return(refuse("profile_grid"))
  t <- suppressWarnings(as.numeric(sub(",.*","",parts)))
  y <- suppressWarnings(as.numeric(sub("^[^,]*,","",parts)))
  p <- (60*t-time[1])/period
  j <- round(p)
  if(!length(p)||any(!is.finite(p)|!is.finite(y)|j<1|j>length(time)|abs(p-j)>.001)) return(refuse("profile_grid"))
  gp <- factor(rep(seq_along(tok),lengths(tok)),levels=seq_along(tok))
  # eRah omits low-intensity profile points. Gaps are valid, but a
  # resampled series without any native neighboring scans is unsupported.
  steps <- diff(j)[diff(as.integer(gp))==0]
  if(any(steps<=0) || !any(steps==1)) return(refuse("profile_grid"))
  has <- tapply(j==ix[as.integer(gp)] & y>=.999,gp,any)
  if(anyNA(has)||!all(has)) return(refuse("apex_index"))
  v <- z
  v$RT <- time[ix]/60
  v$Profile <- unname(vapply(split(paste(time[j]/60,y,sep=","),gp),paste,collapse=" ",FUN.VALUE=character(1)))
  list(df=v,scan=ix,status="cdf_grid",period=median(diff(time)))
}
# Input: eRah FactorList with RT in minutes. All model quantities below use seconds.
# Pure read-only estimator. igraph is also a dependency of eRah.
rt_components <- function(n,e) {
  if (!nrow(e)) return(seq_len(n))
  g <- igraph::make_empty_graph(n,directed=FALSE)
  igraph::components(igraph::add_edges(g,as.vector(t(e))))$membership
}
rt_spectrum <- function(z,mz) {
  v <- numeric(length(mz))
  if (length(z)!=1L || is.na(z) || !nzchar(trimws(z))) return(v)
  tok <- strsplit(trimws(z),"[[:space:]]+")[[1]]
  k <- suppressWarnings(match(as.numeric(sub("[,:].*$","",tok)),mz))
  a <- suppressWarnings(as.numeric(sub("^.*[,:]","",tok)))
  take <- !is.na(k)&is.finite(a)&a>0&grepl("[,:]",tok)
  if(any(take)) v[k[take]] <- a[take]
  v
}
rt_scan <- function(profiles) {
  d <- unlist(lapply(profiles,function(z) {
    if(is.na(z)) return(NULL)
    t <- suppressWarnings(as.numeric(sub(",.*$","",strsplit(trimws(z),"[[:space:]]+")[[1]])))
    diff(t)*60
  }))
  if (!length(d)) return(NA_real_)
  median(d[is.finite(d)&d>0])
}
rt_landmarks <- function(fl,mz,search_sec,seed_cor,compete_cor,min_samples,ion_rel) {
  n <- length(fl)
  nr <- vapply(fl,nrow,integer(1))
  idx <- split(seq_len(sum(nr)),factor(rep(seq_len(n),nr),levels=seq_len(n)))
  meta <- do.call(rbind,lapply(seq_len(n),function(i) {
    z <- fl[[i]]
    data.frame(i=rep(i,nrow(z)),sample=rep(names(fl)[i],nrow(z)),peak=z$ID,sec=z$RT*60,
               area=as.numeric(z$Area))
  }))
  scan <- median(vapply(fl,function(z) rt_scan(z$Profile),numeric(1)),na.rm=TRUE)
  raw <- vapply(unlist(lapply(fl,function(z) as.character(z$Spectra)),use.names=FALSE),
                rt_spectrum,numeric(length(mz)),mz=mz,USE.NAMES=FALSE)
  top <- apply(raw,2,max)
  rich <- top>0 & colSums(sweep(raw,2,top*ion_rel,">="))>=2 & is.finite(meta$area)&meta$area>0
  X <- sweep(raw,2,colMeans(raw),"-")
  X <- sweep(X,2,pmax(sqrt(colSums(X^2)),1e-12),"/")
  near <- logical(nrow(meta))
  for (a in idx) if(length(a)>1L) {
    dup <- abs(outer(meta$sec[a],meta$sec[a],"-"))<=search_sec &
           crossprod(X[,a,drop=FALSE])>=compete_cor
    diag(dup) <- FALSE
    near[a] <- rowSums(dup)>0
  }
  ok <- rich & !near
  edges <- list()
  for(i in seq_len(n-1)) for(j in (i+1):n) {
    a <- idx[[i]]; b <- idx[[j]]
    if(!length(a)||!length(b)) next
    sim <- crossprod(X[,a,drop=FALSE],X[,b,drop=FALSE])
    pool <- sim>=compete_cor & abs(outer(meta$sec[a],meta$sec[b],"-"))<=search_sec
    keep <- pool & sim>=seed_cor & outer(rowSums(pool)==1 & ok[a],colSums(pool)==1 & ok[b],"&")
    ij <- which(keep,arr.ind=TRUE)
    if(nrow(ij)) edges[[length(edges)+1L]] <- cbind(a[ij[,1]],b[ij[,2]])
  }
  graph <- if(length(edges)) do.call(rbind,edges) else matrix(integer(),ncol=2,nrow=0)
  fam <- rt_components(nrow(meta),graph)
  meta$status <- ifelse(!rich,"weak_or_single_ion",ifelse(near,"same_sample_competitor","no_unique_match"))
  meta$family <- NA_integer_
  for(u in split(which(ok),fam[ok])) {
    if(length(u)<min_samples) next
    reason <- if(anyDuplicated(meta$i[u])) "repeated_sample" else if(diff(range(meta$sec[u]))>search_sec) "excess_span" else if(min(crossprod(X[,u,drop=FALSE]))<compete_cor) "spectral_chain" else "candidate"
    meta$status[u] <- reason
    if(reason=="candidate") meta$family[u] <- fam[u[1]]
  }
  list(meta=meta,scan=scan)
}

# A shared peak contributes one time difference for each sample pair.
# Estimate offsets from robust pair medians. Never extrapolate across disconnected components.
rt_fit <- function(a,n,min_links,scan) {
  model <- list(shift=numeric(n),valid=rep(FALSE,n))
  if(!nrow(a)) return(model)
  m <- matrix(NA_real_,n,length(unique(a$family)))
  m[cbind(a$i,match(a$family,unique(a$family)))] <- a$sec
  pairs <- combn(seq_len(n),2)
  d <- m[pairs[1,],,drop=FALSE]-m[pairs[2,],,drop=FALSE]
  usable <- rowSums(is.finite(d))>=min_links
  if(!any(usable)) return(model)
  e <- t(pairs[,usable,drop=FALSE])
  comp <- rt_components(n,e)
  sizes <- table(comp)
  if(sum(sizes==max(sizes))>1L) return(model)
  r <- which(comp==as.integer(names(which.max(sizes))))
  inside <- e[,1] %in% r
  e <- e[inside,,drop=FALSE]
  d <- d[usable,,drop=FALSE][inside,,drop=FALSE]
  mid <- apply(d,1,median,na.rm=TRUE)
  spread <- apply(d,1,mad,na.rm=TRUE)
  weights <- rowSums(is.finite(d))/(scan^2+spread^2)
  A <- (diag(n)[e[,1],,drop=FALSE]-diag(n)[e[,2],,drop=FALSE])[,r[-1],drop=FALSE]
  for(iter in 1:4) {
    fit <- lm.wfit(A,mid,weights)
    weights <- weights*pmin(1,3*max(scan,mad(fit$residuals))/pmax(abs(fit$residuals),1e-9))
  }
  shifts <- c(0,fit$coefficients)
  model$shift[r] <- shifts-median(shifts)
  model$valid[r] <- TRUE
  model
}
# Robust sample-wise slope relative to the aligned consensus. Clamp at training
# extremes so every map remains monotone, with no slope extrapolation.
rt_line <- function(a,fit,search_sec,scan) {
  n <- length(fit$shift)
  tab <- data.frame(intercept=fit$shift,slope=numeric(n),lo=numeric(n),hi=numeric(n))
  domain <- diff(range(a$sec))
  if(!any(fit$valid) || domain<=0) return(tab)
  a <- a[fit$valid[a$i],]
  for(iter in 1:3) {
    target <- ave(a$sec-rt_predict(tab,a$i,a$sec),a$family,FUN=median)
    for(i in which(fit$valid)) {
      r <- which(a$i==i); t <- a$sec[r]; y <- t-target[r]
      if(length(t)<6L || diff(range(t))<.5*domain) next
      dt <- outer(t,t,"-"); dy <- outer(y,y,"-")
      long <- dt>domain/4
      if(sum(long)<3L) next
      slope <- median(dy[long]/dt[long])
      intercept <- median(y-slope*t)
      if(abs(slope)>=1 || max(abs(intercept+slope*range(t)))>search_sec) next
      tab[i,] <- c(intercept,slope,range(t))
    }
  }
  tab
}
rt_predict <- function(tab,i,t) {
  tab$intercept[i]+tab$slope[i]*pmax(tab$lo[i],pmin(t,tab$hi[i]))
}
# Check a family's RT differences against other families for the same pair.
# All comparisons are within the training portion only. Keep held-out errors intact.
rt_screen <- function(a,n,scan) {
  fam <- unique(a$family)
  tm <- matrix(NA_real_,n,length(fam))
  tm[cbind(a$i,match(a$family,fam))] <- a$sec
  center <- apply(tm,2,median,na.rm=TRUE)
  pairs <- combn(n,2)
  dif <- tm[pairs[1,],,drop=FALSE]-tm[pairs[2,],,drop=FALSE]
  reject <- support <- numeric(length(fam))
  for(row in seq_len(nrow(dif))) {
    w <- which(is.finite(dif[row,]))
    if(length(w)<5) next
    for(j in w) {
      others <- setdiff(w,j)
      near <- head(others[order(abs(center[others]-center[j]))],6)
      delta <- dif[row,near]
      support[j] <- support[j]+1
      if(abs(dif[row,j]-median(delta))>4*max(scan,mad(delta))) reject[j] <- reject[j]+1
    }
  }
  excluded <- fam[support>=2 & reject>support/2]
  a[!a$family %in% excluded,]
}
# Equal total mass per RT band, equal mass per pair within each band.
rt_balanced <- function(v,band,p) {
  weights <- 1/ave(rep(1,length(v)),band,FUN=sum)
  k <- order(v)
  v[k[which(cumsum(weights[k])>=p*sum(weights))[1]]]
}
rt_q <- function(x,p=.95) unname(quantile(x,p,na.rm=TRUE,type=8))
rt_adapt <- function(fl,mz,search_sec,seed_cor=.96,compete_cor=.90,min_samples=3L,
                     ion_rel=.05,min_links=3L,min_families=10L,folds=5L,
                     tail=.95,scan_sec=NULL,coverage=.5) {
  n <- length(fl)
  stopifnot(n>=2L,!is.null(names(fl)),!anyDuplicated(names(fl)),length(mz)>1L,
            !anyDuplicated(mz),seed_cor>=compete_cor,seed_cor<=1,compete_cor>0,
            is.finite(search_sec),search_sec>0,folds>=2L,min_families>=folds,
            all(vapply(fl,function(z) all(is.finite(z$RT))&&!anyDuplicated(z$ID),logical(1))))
  fallback <- function(reason,meta=data.frame(),scan=NA_real_,cv=data.frame()) {
    list(status=reason,window=search_sec,scan=scan,meta=meta,cv=cv,
         samples=data.frame(sample=names(fl),shift_sec=numeric(n),supported=FALSE))
  }
  if(n<min_samples || sum(vapply(fl,nrow,integer(1)))<min_samples*min_families)
    return(fallback("review_sparse_block"))
  lmks <- rt_landmarks(fl,mz,search_sec,seed_cor,compete_cor,min_samples,ion_rel)
  meta <- lmks$meta
  scan <- if(is.null(scan_sec)) lmks$scan else scan_sec
  if(!is.finite(scan)||scan<=0) return(fallback("review_scan_unavailable",meta))
  a <- meta[!is.na(meta$family),]
  if(length(unique(a$family))<min_families) return(fallback("review_few_landmarks",meta,scan))
  centers <- sort(tapply(a$sec,a$family,median))
  span <- diff(quantile(meta$sec,c(.05,.95)))
  if(span<=0 || diff(range(centers))<coverage*span)
    return(fallback("review_localized_landmarks",meta,scan))
  # Entire landmark families are held together, in contiguous RT bands.
  band <- cut(seq_along(centers),breaks=folds,labels=FALSE)
  a$band <- band[match(a$family,names(centers))]
  cv <- do.call(rbind,lapply(seq_len(folds),function(k) {
    train <- rt_screen(a[a$band!=k,],n,scan)
    test <- a[a$band==k,]
    if(!nrow(train)) return(NULL)
    fit <- rt_fit(train,n,min_links,scan)
    line <- rt_line(train,fit,search_sec,scan)
    do.call(rbind,lapply(split(test,test$family),function(z) {
      ij <- combn(seq_len(nrow(z)),2); l <- ij[1,]; r <- ij[2,]
      raw <- z$sec[l]-z$sec[r]
      valid <- fit$valid[z$i[l]] & fit$valid[z$i[r]]
      predicted <- fit$shift[z$i[l]]-fit$shift[z$i[r]]
      lin <- rt_predict(line,z$i,z$sec)
      data.frame(family=z$family[1],band=k,center_sec=median(z$sec),a=z$sample[l],b=z$sample[r],
                 supported=valid,raw=abs(raw),residual=abs(raw-predicted),linear=abs(raw-lin[l]+lin[r]))
    }))
  }))
  a <- rt_screen(a,n,scan)
  meta$status[meta$status=="candidate" & !(meta$family %in% a$family)] <- "inconsistent_local_drift"
  if(length(unique(a$family))<min_families || length(unique(cv$band))<folds ||
     diff(range(tapply(a$sec,a$family,median)))<coverage*span)
    return(fallback("review_inconsistent",meta,scan,cv))
  fit <- rt_fit(a,n,min_links,scan)
  if(mean(fit$valid)<coverage || mean(cv$supported)<coverage)
    return(fallback("review_weak_network",meta,scan,cv))
  # Accept a shift only if held-out errors improve without degrading the upper tail.
  apply_shift <- median(cv$raw)-median(cv$residual)>scan/2 &&
                 rt_q(cv$residual,tail)<=rt_q(cv$raw,tail)
  err <- if(apply_shift) cv$residual else cv$raw
  # Upper tail with a one-scan safety margin, rounded up in scans.
  use_line <- rt_q(cv$linear,tail)+scan < rt_q(err,tail) &&
              median(cv$linear)<=median(err)+scan/2
  if(use_line) err <- cv$linear
  conservative <- max(rt_q(err,tail),rt_balanced(err,cv$band,tail))
  target <- max(3,ceiling(conservative/scan)+1)*scan
  if(target>=search_sec) return(fallback("review_excess_residual",meta,scan,cv))
  samples <- data.frame(sample=names(fl),shift_sec=if(apply_shift)fit$shift else numeric(n),
                        supported=fit$valid)
  if(use_line) {
    line <- rt_line(a,fit,search_sec,scan)
    samples$shift_sec <- line$intercept
    samples <- cbind(samples,line[,c('slope','lo','hi')])
  }
  cv$chosen_error <- err
  list(status=if(use_line)"linear" else if(apply_shift)"shift" else "identity",window=target,scan=scan,
       samples=samples,meta=meta,cv=cv)
}
rt_apply <- function(fl,fit) {
  stopifnot(identical(names(fl),as.character(fit$samples$sample)))
  for(i in seq_along(fl)) {
    s <- fit$samples[i,]
    dt <- if(fit$status=="linear") s$shift_sec+s$slope*pmax(s$lo,pmin(fl[[i]]$RT*60,s$hi)) else s$shift_sec
    fl[[i]]$RT <- fl[[i]]$RT-dt/60
  }
  fl
}
# Source adaptive.R first. No compound names, ions, sample labels or peak IDs enter the fit.
# Model bounded local offsets only where multiple neighboring landmarks exist.
fit_curve <- function(train,n,scan,cap,k=5L,slope_limit=.15) {
  fit <- rt_fit(train,n,3L,scan)
  curves <- lapply(fit$shift,function(x)list(t=0,d=x))
  train <- train[fit$valid[train$i],]
  if(!nrow(train))return(curves)
  for(iter in 1:3) {
    adjusted <- train$sec
    for(i in unique(train$i)) {
      ii <- which(train$i==i)
      adjusted[ii] <- local_time(curves[[i]],train$sec[ii])
    }
    ref <- ave(adjusted,train$family,FUN=median)
    for(i in unique(train$i)) {
      ii <- which(train$i==i)
      if(length(ii)<k+1L) next
      ii <- ii[order(train$sec[ii])]
      t <- train$sec[ii]
      if(anyDuplicated(t)) next
      delta <- t-ref[ii]
      # Local median with no end extrapolation. Limit offset changes, not RT itself.
      d <- vapply(t,function(x) median(delta[head(order(abs(t-x)),k)]),numeric(1))
      d <- pmax(-cap,pmin(cap,d))
      for(j in 2:length(t)) {
        limit <- slope_limit*(t[j]-t[j-1L])
        d[j] <- d[j-1L]+max(-limit,min(limit,d[j]-d[j-1L]))
      }
      curves[[i]] <- list(t=t,d=d)
    }
  }
  curves
}
local_time <- function(curve,t) {
  if(length(curve$t)<2L) return(t-curve$d[1])
  t-approx(curve$t,curve$d,xout=t,rule=2)$y
}
local_model <- function(fit,cap,folds=5L,tail=.95) {
  if(is.null(fit$cv$chosen_error)||!length(fit$cv$chosen_error)) return(fit)
  n <- nrow(fit$samples); scan <- fit$scan
  # Include initial candidate groups rejected later by the full-data filter.
  a <- fit$meta[!is.na(fit$meta$family),]
  centers <- sort(tapply(a$sec,a$family,median))
  a$band <- cut(seq_along(centers),breaks=folds,labels=FALSE)[match(a$family,names(centers))]
  v <- fit$cv
  v$local <- NA_real_
  for(k in seq_len(folds)) {
    train <- rt_screen(a[a$band!=k,],n,scan)
    model <- fit_curve(train,n,scan,cap)
    test <- a[a$band==k,]
    for(i in unique(test$i)) {
      r <- which(test$i==i)
      test$sec[r] <- local_time(model[[i]],test$sec[r])
    }
    r <- which(v$band==k)
    t <- setNames(test$sec,paste(test$family,test$sample))
    v$local[r] <- abs(t[paste(v$family[r],v$a[r])]-t[paste(v$family[r],v$b[r])])
  }
  stopifnot(all(is.finite(v$local)))
  q <- function(x) max(rt_q(x,tail),rt_balanced(x,v$band,tail))
  worst <- function(x) max(tapply(x,v$band,rt_q,p=tail))
  v$prior <- v$chosen_error
  if(q(v$local)+scan<q(v$prior) && median(v$local)<=median(v$prior)+scan/2 &&
     worst(v$local)<=worst(v$prior)+scan) {
    fit$curves <- fit_curve(a[a$status=='candidate',],n,scan,cap)
    fit$status <- "local"
    fit$window <- min(cap,max(3,ceiling(q(v$local)/scan)+1)*scan)
    v$chosen_error <- v$local
  }
  fit$cv <- v
  fit
}
match_times <- function(fl,fit) {
  if(fit$status!="local") return(rt_apply(fl,fit))
  stopifnot(identical(names(fl),as.character(fit$samples$sample)))
  for(i in seq_along(fl)) fl[[i]]$RT <- local_time(fit$curves[[i]],fl[[i]]$RT*60)/60
  fl
}

# Require a known eRah reader and a native scan grid. The wrapper calls
# deconvolveComp with native defaults. Never mix restored and unverified clocks.
within_rt_prepare <- function(fl,files,mz,cap,cor,mode="auto") {
  mode <- tolower(trimws(mode))
  if(!mode %in% c("auto","clock","off")) stop("WITHIN_RT_MODE must be auto, clock or off.")
  stopifnot(length(fl)>0L,is.finite(cap),cap>0,!is.null(names(fl)),!anyDuplicated(names(fl)))
  keys <- tools::file_path_sans_ext(basename(files))
  native <- mode!="off" && as.character(utils::packageVersion("erah"))=="2.2.0" &&
    !anyDuplicated(keys) && setequal(keys,names(fl)) &&
    identical(formals(erah::deconvolveComp)$down.sample,FALSE) &&
    is.null(formals(erah::deconvolveComp)$virtualScansPerSecond)
  clock <- lapply(seq_along(fl),function(i)
    rt_clock(fl[[i]],files[match(names(fl)[i],keys)],native))
  reasons <- vapply(clock,`[[`,"","status")
  restored <- all(reasons=="cdf_grid")
  grid <- if(restored) setNames(lapply(clock,`[[`,"df"),names(fl)) else fl
  fit <- NULL
  method <- if(mode=="off") "off" else if(!restored) "review_clock" else "clock"
  matched <- grid
  window <- cap
  if(mode=="auto" && restored) {
    if(!requireNamespace("igraph",quietly=TRUE) || !is.finite(cor) || cor<=0 || cor>1 ||
       length(mz)<2 || length(fl)<2L) {
      method <- "review_parameters"
    } else {
      fit <- rt_adapt(grid,mz,cap,seed_cor=max(.96,cor),compete_cor=cor)
      method <- fit$status
      if(method %in% c("shift","identity","linear")) {
        if(!all(fit$samples$supported)) {
          method <- "review_disconnected"
        } else {
          fit <- local_model(fit,cap)
          tmp <- match_times(grid,fit)
          valid <- vapply(seq_along(grid),function(i) {
            a <- grid[[i]]$RT; b <- tmp[[i]]$RT
            all(is.finite(b) & b>=0 & abs(a-b)*60<=cap+1e-8) &&
              identical(order(a),order(b))
          },logical(1))
          if(all(valid)) {
            method <- fit$status
            matched <- tmp
            window <- fit$window
            # Transform profile coordinates on the same map as the apex.
            for(i in seq_along(grid)) {
              p <- strsplit(grid[[i]]$Profile," ",fixed=TRUE)
              tok <- unlist(p,use.names=FALSE)
              t <- as.numeric(sub(",.*","",tok))*60
              if(method=="linear") {
                s <- fit$samples[i,]
                t <- t-s$shift_sec-s$slope*pmax(s$lo,pmin(t,s$hi))
              } else if(method=="local") t <- local_time(fit$curves[[i]],t)
              else t <- t-fit$samples$shift_sec[i]
              vals <- paste(t/60,sub("^[^,]*,","",tok),sep=",")
              matched[[i]]$Profile <- unname(vapply(split(vals,rep(seq_along(p),lengths(p))),
                                                    paste,collapse=" ",FUN.VALUE=""))
            }
          } else method <- "review_invalid_map"
        }
      }
    }
  }
  audit <- do.call(rbind,lapply(seq_along(fl),function(i) {
    z <- fl[[i]]
    data.frame(sample=rep(names(fl)[i],nrow(z)),peak_id=z$ID,
      clock=rep(reasons[i],nrow(z)),scan=clock[[i]]$scan,original_min=z$RT,
      cdf_min=if(reasons[i]=="cdf_grid")clock[[i]]$df$RT else rep(NA_real_,nrow(z)),
      measured_min=grid[[i]]$RT,match_min=matched[[i]]$RT,area=as.numeric(z$Area))
  }))
  list(fl=matched,audit=audit,method=method,window=window,cap=cap,fit=fit,
       restored=restored,mode=mode,clocks=data.frame(sample=names(fl),status=reasons))
}

rt_merge_allowed <- function(present,idx) {
  !any(colSums(present[idx,,drop=FALSE])>1)
}

# Rebuild membership by original peak ID. Only matching uses fitted times.
# Summary RT for RI and cross-block calibration uses measured coordinates.
within_rt_finish <- function(rt,aligned,groups,repair,block,folder) {
  m <- rt$audit
  m$AlignID <- unlist(lapply(aligned,function(z) z$AlignID),use.names=FALSE)
  stopifnot(identical(as.character(m$peak_id),as.character(unlist(lapply(aligned,function(z) z$ID),use.names=FALSE))),
            identical(m$sample,rep(names(aligned),vapply(aligned,nrow,integer(1)))),
            isTRUE(all.equal(m$match_min,unlist(lapply(aligned,function(z) z$RT),use.names=FALSE))))
  m$block_feature_id <- paste(block,m$AlignID,sep="__")
  for(j in seq_len(nrow(groups))) {
    ids <- strsplit(groups$original_block_feature_ids[j],";",fixed=TRUE)[[1]]
    m$block_feature_id[m$block_feature_id %in% ids] <- groups$final_feature_id[j]
  }
  ix <- which(m$AlignID==0)
  if(length(ix)) {
    acc <- repair$accepted_membership; rem <- repair$retained_membership
    dest <- setNames(c(acc$destination_block_feature_id,rem$block_feature_id),
                     c(acc$singleton_id,rem$singleton_id))
    m$block_feature_id[ix] <- dest[paste(block,m$sample[ix],m$peak_id[ix],sep="__")]
  }
  a <- repair$area
  stopifnot(!anyNA(m$block_feature_id),setequal(m$block_feature_id,a$block_feature_id),
            identical(a$block_feature_id,repair$height$block_feature_id))
  if(rt$mode!="off") {
    stopifnot(!anyDuplicated(m[c("sample","block_feature_id")]))
    for(s in unique(m$sample)) {
      z <- m[m$sample==s,]
      expect <- numeric(nrow(a))
      expect[match(z$block_feature_id,a$block_feature_id)] <- z$area
      stopifnot(isTRUE(all.equal(expect,as.numeric(a[[s]]))))
    }
    if(rt$restored) {
      observed <- tapply(m$measured_min,m$block_feature_id,median)
      repair$height$tmean <- repair$area$tmean <- as.numeric(observed[a$block_feature_id])
    }
  }
  save_table <- function(x,name) write.csv(x,file.path(folder,paste0("within_rt_",name,".csv")),row.names=FALSE)
  save_table(m,"peaks")
  save_table(rt$clocks,"clocks")
  save_table(data.frame(mode=rt$mode,restored=rt$restored,method=rt$method,
                        cap_sec=rt$cap,window_sec=rt$window),"summary")
  save_table(rt$fit$windows %||% data.frame(),"windows")
  save_table(rt$fit$meta %||% data.frame(),"landmarks")
  save_table(rt$fit$cv %||% data.frame(),"cv")
  saveRDS(rt$fit,file.path(folder,"within_rt_fit.rds"))
  repair
}

# Compare the pooled window with the worst held-out band's requirement.
# Counts are internal consistency checks, not estimates of identification accuracy.
rt_trial_score <- function(a,id,fit) {
  stopifnot(length(id)==nrow(a),length(id)==nrow(fit$meta))
  ok <- id>0
  fam <- fit$meta$family
  fam[fit$meta$status!="candidate"] <- NA
  labeled <- ok & !is.na(fam)
  pairs <- function(x) sum(choose(as.numeric(table(x)),2))
  supported <- pairs(paste(id[labeled],fam[labeled]))
  # Keep only observed pairs rather than allocating a full feature square.
  edges <- lapply(split(which(ok),a$sample[ok]),function(idx) {
    if(length(idx)<2L) return(NULL)
    idx <- idx[order(a$measured_min[idx])]
    ij <- combn(idx,2)
    use <- (a$measured_min[ij[2,]]-a$measured_min[ij[1,]])*60>3*fit$scan
    if(!any(use)) return(NULL)
    cbind(id[ij[1,use]],id[ij[2,use]])
  })
  edges <- do.call(rbind,edges)
  reverse <- if(is.null(edges)) 0 else {
    keys <- unique(paste(edges[,1],edges[,2]))
    sum(keys %in% paste(edges[,2],edges[,1]))/2
  }
  data.frame(assigned=sum(ok),supported=supported,mixed=pairs(id[labeled])-supported,
             reversals=reverse)
}
rt_prefer_trial <- function(a,b) {
  b$assigned>=a$assigned && b$supported>a$supported &&
    b$mixed<=a$mixed && b$reversals<=a$reversals
}
rt_compare_windows <- function(rt,exp,initial,cor,mz) {
  if(!rt$method %in% c("linear","identity","shift","local"))
    return(list(rt=rt,aligned=initial))
  fit <- rt$fit
  regional <- max(tapply(fit$cv$chosen_error,fit$cv$band,rt_q))+fit$scan
  wide <- min(rt$cap,2*rt$window,regional)
  score <- function(aligned,window) {
    fl <- aligned@Data@FactorList
    id <- unlist(lapply(fl,function(x) x$AlignID),use.names=FALSE)
    data.frame(window_sec=window,rt_trial_score(rt$audit,id,fit))
  }
  metrics <- score(initial,rt$window)
  if(wide>rt$window+1e-8) {
    alt <- erah::alignComp(exp,erah::setAlPar(cor,wide,mz))
    trial <- score(alt,wide)
    if(rt_prefer_trial(metrics,trial)) {
      initial <- alt
      rt$window <- wide
    }
    metrics <- rbind(metrics,trial)
  }
  metrics$selected <- metrics$window_sec==rt$window
  rt$fit$windows <- metrics
  rt$fit$window <- rt$window
  list(rt=rt,aligned=initial)
}
