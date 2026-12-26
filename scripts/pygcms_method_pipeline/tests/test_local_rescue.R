here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
lib <- if(file.exists(file.path(here,"07_local_rescue.R"))) here else file.path(here,"../lib/01_preprocessing")
stopifnot("Missing local spacing rescue module"=file.exists(file.path(lib,"07_local_rescue.R")))
source(file.path(lib,"07_local_rescue.R"))
# Independent toy samples. The first run has a linear time distortion.
t <- expand.grid(k=1:7,sample=LETTERS[1:5],stringsAsFactors=FALSE)
t$sec <- c(10,170,188,200,217,230,490)[t$k]
t$sec[t$sample=="A"] <- 1.02*t$sec[t$sample=="A"]+1
t$match <- t$sec
t$match[t$sample=="A"] <- t$match[t$sample=="A"]-4
t$family <- t$k
t$family[t$k==4] <- NA
t$g <- paste0("f",t$k)
t$g[4] <- "fragment"
t$scan <- round(t$sec*10)
t$peak_id <- t$k
t$sample <- as.character(t$sample)
X <- diag(14)[t$k,]+.5*diag(14)[t$k+7,]
run <- function(v=t,x=X) local_rescue(v,x,.3,6,20,.9)
has <- function(z) any(z$audit$decision=="proposed")
stopifnot(has(run()),!has(run(transform(t,family=NA_integer_))))
# Reorder rows, rename samples, and scale all time units.
o <- rev(seq_len(nrow(t)))
v <- t[o,]; v$sample <- paste0("renamed",match(v$sample,LETTERS))
stopifnot(has(run(v,X[o,])),has(local_rescue(transform(v,sec=sec*3,match=match*3),X[o,],.9,18,60,.9)))
# Disjoint but shifted by several scans relative to the flanking features.
b <- t
b$sec[4] <- b$sec[4]+4
stopifnot(!has(run(b)))
b <- t
b$sec[4] <- b$sec[5]+3
stopifnot(!has(run(b)))
b <- t
b$family[b$k>4] <- NA
stopifnot(!has(run(b)))
b <- t
b$sample[4] <- "B";b$peak_id[4] <- 99
stopifnot(!has(run(b)))
b <- t
b$scan[4] <- b$scan[3]
stopifnot(!has(run(b)))
# A second plausible match and a second source in the same sample are unsafe.
candidates <- t[t$k==4 & t$sample!="A",]; candidates$peak_id <- 8
candidates$scan <- candidates$scan+5;candidates$sec <- candidates$sec+.5
candidates$match <- candidates$match+.5;candidates$g <- "alternative"
stopifnot(!has(run(rbind(t,candidates),rbind(X,X[c(11,18,25,32),]))))
stopifnot(!has(run(t,replace(X,cbind(4,4),0))))
mat <- data.frame(GlobalFeatureID=c("a","b","c"),run1=c(5,0,9),run2=c(0,4,0))
map <- data.frame(block_feature_id=c("a1","b1","c1"),GlobalFeatureID=c("a","b","c"))
q <- data.frame(source=c("a1","c1"),target=c("b1","a1"),decision="proposed")
z <- rescue_scenario(q,map,mat)
stopifnot(identical(z$area,mat),z$audit$decision[2]=="global_collision")
z <- rescue_scenario(q[1,,drop=FALSE],map,mat)
stopifnot(nrow(z$area)==2,z$area$run1[1]==5,z$area$run2[1]==4)
stopifnot(identical(mat$run1,c(5,0,9)))
# A pair of local supporters must not overrule conflicting runs.
b <- t
b$sec[b$k==4 & b$sample %in% c("D","E")] <- 204
stopifnot(!has(run(b)))
q2 <- rbind(map,data.frame(block_feature_id="a2",GlobalFeatureID="a"))
stopifnot(rescue_scenario(q[1,,drop=FALSE],q2,mat)$audit$decision=="cross_block_source")
stopifnot(identical(rescue_scenario(q[0,,drop=FALSE],map,mat)$area,mat))
cat("Local rescue checks passed\n")
