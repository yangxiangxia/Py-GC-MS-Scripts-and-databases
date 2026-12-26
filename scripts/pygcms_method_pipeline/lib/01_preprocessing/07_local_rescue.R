# Post-alignment audit only. Use measured times to check independent flanking
# peaks. The fitted axis is only a search gate. All times here are seconds.
local_rescue <- function(t,X,scan,window,cap,cos_min=.90) {
  empty <- data.frame(source=character(),target=character(),decision=character())
  stopifnot(nrow(t)==nrow(X),is.finite(scan),scan>0,window>0,window<=cap,
            is.finite(cos_min),cos_min>0,cos_min<=1,
            all(is.finite(t$sec)),all(is.finite(t$match)),all(is.finite(X)),
            !anyDuplicated(t[c("sample","peak_id")]),!anyDuplicated(t[c("sample","g")]))
  none <- list(audit=empty,evidence=data.frame())
  if(!nrow(t)) return(none)
  norm <- sqrt(rowSums(X*X))
  X <- X/pmax(norm,1e-12)
  base <- max.col(X,ties.method="first")
  rich <- norm>0 & rowSums(X>=.05*apply(X,1,max))>=2
  d <- t[c("sample","scan")]
  unique_apex <- !(duplicated(d)|duplicated(d,fromLast=TRUE)|is.na(t$scan))
  g <- split(seq_len(nrow(t)),t$g)
  center <- vapply(g,function(ii)median(t$match[ii]),0)
  counts <- lengths(g)
  # An anchor must have been selected by the upstream spectral screening AND
  # agree with the observed group assignment in each of the two runs.
  anchor <- !is.na(t$family) & unique_apex & rich & counts[t$g]>=3L
  by_sample <- split(which(anchor),t$sample[anchor])
  radius <- diff(range(t$sec))*.10
  if(!any(anchor) || radius<=3*scan) return(none)
  anchors <- function(i,j,exclude) {
    a <- by_sample[[t$sample[i]]]; b <- by_sample[[t$sample[j]]]
    a <- a[!t$g[a] %in% exclude]
    b <- b[match(t$g[a],t$g[b])]
    ok <- !is.na(b) & t$family[a]==t$family[b]
    a <- a[ok]; b <- b[ok]
    if(!length(a)) return(NULL)
    x <- t$sec[a]-t$sec[i]; y <- t$sec[b]-t$sec[j]
    dist <- pmax(abs(x),abs(y))
    ok <- dist<=radius & pmin(abs(x),abs(y))>3*scan &
      rowSums(X[a,,drop=FALSE]*X[b,,drop=FALSE])>=cos_min
    if(any(ok & x*y<0)) return(NULL)
    pick <- function(ii) head(ii[order(dist[ii],t$g[a[ii]])],2L)
    left <- pick(which(ok & x<0)); right <- pick(which(ok & x>0))
    k <- c(left,right)
    if(!length(left)||!length(right)||length(k)<3L ||
       length(unique(t$family[a[k]]))<3L) return(NULL)
    # Interpolate the signed offsets at the candidate. Require agreement
    # between the nearest bracket and the other local landmarks.
    l <- left[1]; r <- right[1]
    ratio <- -x[l]/(x[r]-x[l])
    residual <- abs(y[l]+ratio*(y[r]-y[l]))
    lag <- y[k]-x[k]
    spread <- mad(lag)
    tol <- min(window,max(3*scan,2*spread+scan),5*scan)
    data.frame(source_sample=t$sample[i],source_peak=t$peak_id[i],
      target_sample=t$sample[j],target_peak=t$peak_id[j],
      before=t$g[a[l]],after=t$g[a[r]],before_source_sec=-x[l],before_target_sec=-y[l],
      after_source_sec=x[r],after_target_sec=y[r],n_anchors=length(k),
      residual_sec=residual,tolerance_sec=tol,median_lag_sec=median(lag),
      passed=residual<=tol && abs(median(lag))<=tol && spread<=tol)
  }
  # A merge cannot introduce an order reversal even relative to a feature
  # that did not qualify as an anchor.
  conflict <- function(both,group) {
    ii <- which(t$sample %in% t$sample[both] & !group %in% group[both])
    delta <- t$sec[ii]-t$sec[both[match(t$sample[ii],t$sample[both])]]
    length(intersect(group[ii[delta>3*scan]],group[ii[delta< -3*scan]]))>0
  }
  rows <- votes <- list()
  for(u in seq_along(g)) {
    js <- which(counts>=3L & (counts>counts[u] | (counts==counts[u] & seq_along(g)>u)) &
                abs(center-center[u])<=cap)
    for(v in js) {
      a <- g[[u]]; b <- g[[v]]
      sims <- tcrossprod(X[a,,drop=FALSE],X[b,,drop=FALSE])
      if(max(sims)<cos_min) next
      both <- c(a,b)
      gap <- abs(center[u]-center[v])
      keys <- names(g)[c(u,v)]
      ij <- which(sims>=cos_min,arr.ind=TRUE)
      m <- nrow(ij)
      evidence <- list()
      # Exclude candidate families from both sides even if the upstream
      # alignment divided them between multiple feature IDs.
      overlap <- anyDuplicated(t$sample[both])>0L
      if(!overlap) for(h in seq_len(m)) {
        i <- a[ij[h,1]]; j <- b[ij[h,2]]
        if(!all(rich[c(i,j)] & unique_apex[c(i,j)]) || base[i]!=base[j]) next
        excluded <- unique(c(keys,t$g[!is.na(t$family) & t$family %in% t$family[both]]))
        z <- anchors(i,j,excluded)
        if(is.null(z)) next
        z$source <- keys[1]; z$target <- keys[2]; z$cosine <- sims[ij[h,1],ij[h,2]]
        evidence[[length(evidence)+1L]] <- z
      }
      e <- do.call(rbind,evidence)
      ok <- if(is.null(e)) integer() else which(e$passed)
      if(!is.null(e)) votes[[length(votes)+1L]] <- e
      per_source <- if(length(ok)) table(factor(e$source_sample[ok],levels=t$sample[a])) else 0
      tested <- if(is.null(e)) 0 else table(factor(e$source_sample,levels=t$sample[a]))
      reason <- if(overlap) "cooccurrence" else if(conflict(both,t$g)) "order_conflict" else
        if(gap>window || diff(range(t$match[both]))>2*window) "outside_window" else
        if(!all(unique_apex[a])) "shared_apex" else
        if(!all(rich[a]) || any(!base[a] %in% base[b])) "weak_spectrum" else
        if(min(per_source)<2L) "insufficient_votes" else
        if(any(2*per_source<=tested)) "inconsistent_neighbors" else "eligible"
      rows[[length(rows)+1L]] <- data.frame(source=keys[1],target=keys[2],n1=length(a),n2=length(b),
         gap_sec=gap,max_cos=max(sims),median_cos=median(sims),spectral_pairs=m,
         votes=length(ok),tested=sum(tested),min_votes=min(per_source),decision=reason)
    }
  }
  if(!length(rows)) return(none)
  audit <- do.call(rbind,rows)
  # Include plausible runners-up even if they lack full replication.
  possible <- audit$votes>0 & audit$gap_sec<=window & audit$decision!="cooccurrence"
  competition <- c(audit$source[possible],audit$target[possible])
  proposed <- t$g
  for(h in which(audit$decision=="eligible")) {
    pair <- c(audit$source[h],audit$target[h])
    both <- which(t$g %in% pair)
    # Inspect individual alternatives within the original RT gate too.
    competing <- any(vapply(both,function(i) {
      j <- which(t$sample==t$sample[i] & !t$g %in% pair & abs(t$sec-t$sec[i])<=window)
      length(j)>0L && any(X[j,,drop=FALSE] %*% X[i,]>=cos_min)
    },logical(1)))
    reason <- if(any(vapply(pair,function(k)sum(competition==k),0)>1)) "competing_group" else
      if(competing) "competing_peak" else if(conflict(both,proposed)) "order_conflict" else "proposed"
    audit$decision[h] <- reason
    if(reason=="proposed") proposed[both] <- pair[2]
  }
  stopifnot(!anyDuplicated(data.frame(sample=t$sample,group=proposed)))
  list(audit=audit,evidence=if(length(votes)) do.call(rbind,votes) else data.frame())
}

load_local_block <- function(folder) {
  read <- function(f) read.csv(file.path(folder,f),colClasses=c(sample="character"),check.names=FALSE)
  p <- read.csv(file.path(dirname(folder),"00_run_parameters.csv"),colClasses="character")
  params <- setNames(p$value,p$parameter)
  lim <- as.integer(strsplit(params[["mz_range"]],"-",fixed=TRUE)[[1]])
  mz <- seq(lim[1],lim[2])
  threshold <- max(as.numeric(params[c("final_feature_merge_spectral_cos","alignid0_min_spectral_cosine")]))
  a <- read("within_rt_peaks.csv")
  f <- readRDS(file.path(folder,"within_rt_fit.rds"))
  s <- read.csv(file.path(folder,"within_rt_summary.csv"))
  if(!isTRUE(s$restored) || !s$method %in% c("linear","shift","identity","local")) return(NULL)
  z <- read(paste0("deconvolved_peaks_",basename(folder),".csv"))
  keys <- paste(z$sample,z$ID)
  ii <- match(paste(a$sample,a$peak_id),keys)
  stopifnot(!anyNA(ii),!anyDuplicated(keys),all(z$Area[ii]==a$area),
    nrow(f$meta)==nrow(a),all(f$meta$sample==a$sample),all(f$meta$peak==a$peak_id))
  t <- data.frame(sample=a$sample,peak_id=a$peak_id,scan=a$scan,g=a$block_feature_id,
    match=a$match_min*60,sec=a$measured_min*60,
    family=ifelse(f$meta$status=="candidate",f$meta$family,NA_integer_))
  X <- t(vapply(z$Spectra[ii],rt_spectrum,numeric(length(mz)),mz=mz,USE.NAMES=FALSE))
  list(t=t,X=X,scan=f$scan,window=s$window_sec,cap=s$cap_sec,cos_min=threshold)
}

# Simulate only disjoint proposals. A source linked in another block needs
# independent evidence for those members and is never moved wholesale.
rescue_scenario <- function(q,map,area) {
  stopifnot(!anyDuplicated(map$block_feature_id),!anyDuplicated(area$GlobalFeatureID),
            setequal(map$GlobalFeatureID,area$GlobalFeatureID))
  ids <- setNames(as.character(map$GlobalFeatureID),map$block_feature_id)
  q$from_id <- unname(ids[q$source]); q$to_id <- unname(ids[q$target])
  stopifnot(!anyNA(q$from_id),!anyNA(q$to_id))
  x <- as.matrix(area[,setdiff(names(area),"GlobalFeatureID"),drop=FALSE])
  stopifnot(is.numeric(x),all(is.finite(x)),all(x>=0))
  rownames(x) <- area$GlobalFeatureID
  active <- which(q$decision=="proposed")
  for(i in active) {
    a <- q$from_id[i]; b <- q$to_id[i]
    if(any(x[a,]>0 & x[b,]>0)) q$decision[i] <- "global_collision"
    else if(sum(ids==a)!=1L) q$decision[i] <- "cross_block_source"
    else if(any(q$from_id[setdiff(active,i)]==b | q$to_id[setdiff(active,i)]==a))
      q$decision[i] <- "chain"
  }
  before <- colSums(x)
  remove <- character()
  for(i in which(q$decision=="proposed")) {
    a <- q$from_id[i]; b <- q$to_id[i]
    stopifnot(!a %in% remove,!b %in% remove,!any(x[a,]>0 & x[b,]>0))
    x[b,] <- x[a,]+x[b,]
    remove <- c(remove,a)
  }
  keep <- !rownames(x) %in% remove
  if(length(remove)) {
    x <- x[keep,,drop=FALSE]
    stopifnot(isTRUE(all.equal(before,colSums(x))))
    area <- data.frame(GlobalFeatureID=rownames(x),x,check.names=FALSE,row.names=NULL)
  }
  list(audit=q,area=area)
}

run_local_rescue <- function(alignment,out) {
  alignment <- normalizePath(alignment,mustWork=TRUE)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  stopifnot(normalizePath(out,mustWork=TRUE)!=alignment)
  read <- function(name) read.csv(file.path(alignment,name),check.names=FALSE)
  save <- function(x,name) write.csv(x,file.path(out,name),row.names=FALSE)
  map <- read("02_block_feature_to_global_feature_map.csv")
  area <- read("02_global_feature_area_matrix.csv")
  results <- evidence <- status <- list()
  for(block in unique(as.character(map$rt_block))) {
    d <- file.path(alignment,block)
    x <- load_local_block(d)
    state <- if(is.null(x)) "unsupported_clock_or_model" else "checked"
    status[[block]] <- data.frame(block=block,status=state)
    if(is.null(x)) next
    ans <- do.call(local_rescue,x)
    if(nrow(ans$audit)) results[[block]] <- data.frame(block=block,ans$audit)
    if(nrow(ans$evidence)) evidence[[block]] <- data.frame(block=block,ans$evidence)
  }
  q <- if(length(results)) do.call(rbind,results) else
    data.frame(block=character(),source=character(),target=character(),decision=character())
  z <- rescue_scenario(q,map,area)
  save(do.call(rbind,status),"block_status.csv")
  save(z$audit,"candidate_audit.csv")
  save(z$audit[z$audit$decision=="proposed",],"proposals.csv")
  save(if(length(evidence)) do.call(rbind,evidence) else data.frame(),"neighbor_evidence.csv")
  save(z$area,"scenario_area_only.csv")
  message("Review only: ",sum(z$audit$decision=="proposed")," proposals. Original tables unchanged.")
  invisible(z)
}

if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  if(length(args)!=2L) stop("Usage: Rscript 07_local_rescue.R ALIGNMENT_DIR REVIEW_DIR")
  script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
  source(file.path(dirname(normalizePath(script)),"within_rt.R"))
  run_local_rescue(args[1],args[2])
}
