####
## Adapted version of https://github.com/cran/fpc
####

clujaccard <- function(c1,c2,zerobyzero=NA){
  #  print(c1)
  #  print(c2)
  if (sum(c1)+sum(c2)-sum(c1 & c2)==0) out <- zerobyzero
  else
    out <- sum(c1 & c2)/(sum(c1)+sum(c2)-sum(c1 & c2))
  out
}


hclustCBI <- function(data,k,cut="number",method,scaling=TRUE,noisecut=0,...){
  if(!identical(scaling,FALSE))
    sdata <- scale(data,center=TRUE,scale=scaling)
  else
    sdata <- data
  n <- nrow(data)
  noise <- FALSE
  c1 <- hclust(dist(sdata),method=method)
  if (cut=="number")
    partition <- cutree(c1,k=k)
  else
    partition <- cutree(c1,h=k)
  cl <- list()
  nc <- max(partition)
  clsizes <- numeric(0)
  for (i in 1:nc) clsizes[i] <- sum(partition==i)
  ncn <- sum(clsizes>noisecut)
  if (ncn<nc){
    noise <- TRUE
    newcln <- (1:nc)[clsizes>noisecut]
    nc <- ncn+1
    newpart <- rep(nc,n)
    for (i in 1:ncn)
      newpart[partition==newcln[i]] <- i
    partition <- newpart
  }
  #  print(nc)
  #  print(sc1)
  for (i in 1:nc)
    cl[[i]] <- partition==i
  out <- list(result=c1,noise=noise,
              nc=nc,clusterlist=cl,partition=partition,
              clustermethod="hclust/cutree")
  out
}

claraCBI <- function(data,k,usepam=TRUE,diss=inherits(data,"dist"),...){
  if (usepam)
    c1 <- pam(data,k=k,diss=diss,...)
  else
    c1 <- clara(data,k=k,...)
  partition <- c1$clustering
  cl <- list()
  nc <- k
  #  print(nc)
  #  print(sc1)
  for (i in 1:nc)
    cl[[i]] <- partition==i

  out <- list(result=c1,nc=nc,clusterlist=cl,partition=partition,
              clustermethod="clara/pam")
  out
}

kmeansruns <- function(data,krange=2:10,criterion="ch",
                       iter.max=100,runs=100,
                       scaledata=FALSE,alpha=0.001,
                       critout=FALSE,plot=FALSE,...){
  data <- as.matrix(data)
  if (scaledata) data <- scale(data)
  if (criterion=="asw") sdata <- dist(data)
  cluster1 <- 1 %in% krange
  crit <- numeric(max(krange))
  km <- list()
  for (k in krange){
    if (k>1){
      minSS <- Inf
      kmopt <- NULL
      for (i in 1:runs){
        options(show.error.messages = FALSE)
        #numUnique = length(unique(data))
        #print(paste0("Num unique: ", numUnique))
        #print(paste0("Num NOT unique: ", length(data)))
        #repeat{
          #          cat(k," ",i,"before \n")
          kmm <- try(kmeans(data,k,iter.max=iter.max,...))
          #          str(kmm)
          if (inherits(kmm,"try-error")) {
            stop(paste0("Cannot compute for k = ", k))
          }
        #}
        options(show.error.messages = TRUE)
        swss <- sum(kmm$withinss)
        #        print(calinhara(data,kmm$cluster))
        if (swss<minSS){
          kmopt <- kmm
          minSS <- swss
        }
        if (plot){
          par(ask=TRUE)
          pairs(data,col=kmm$cluster,main=swss)
        }
      } # for i
      km[[k]] <- kmopt
      #      print(km[[k]])
      #      print(calinhara(data,km[[k]]$cluster))
      crit[k] <- switch(criterion,
                        asw=cluster.stats(sdata,km[[k]]$cluster)$avg.silwidth,
                        ch=calinhara(data,km[[k]]$cluster))
      if (critout)
        cat(k," clusters ",crit[k],"\n")
    } # if k>1
  } # for k
  if (cluster1)
    cluster1 <- dudahart2(data,km[[2]]$cluster,alpha=alpha)$cluster1
  k.best <- which.max(crit)
  if (cluster1)
    k.best <- 1
  #  print(crit)
  #  print(k.best)
  #  print(km[[k.best]])
  km[[k.best]]$crit <- crit
  km[[k.best]]$bestk <- k.best
  out <- km[[k.best]]
  out
}

# runs: random starts per k, keeping the one with the lowest within-cluster sum of
# squares. One start can settle in a poor local optimum, so the default is 25.
kmeansCBI <- function(data,krange,k=NULL,scaling=FALSE,runs=25,criterion="ch",...){
  if (!is.null(k)) krange <- k
  #print(paste0("k is ", krange))
  if(!identical(scaling,FALSE))
    sdata <- scale(data,center=TRUE,scale=scaling)
  else
    sdata <- data
  c1 <- kmeansruns(sdata,krange,runs=runs,criterion=criterion,...)
  partition <- c1$cluster
  cl <- list()
  nc <- c1$bestk
  # print("---")
  # print(nc)
  # print(c1)
  for (i in 1:nc)
    cl[[i]] <- partition==i

  out <- list(result=c1,nc=nc,clusterlist=cl,partition=partition,
              clustermethod="kmeans")
  out
}

rskcCBI <- function(data,krange,k=NULL,scaling=FALSE,alpha=0,L1=NULL,correlation=FALSE,
                    silent=TRUE,nstart = 200, ...) {


  if (ncol(data) <= 1) {
    stop("Cannot perform RSKC clustering. Input dataframe must at least provide two columns")
  }

  if (!is.null(k)) krange <- k
  if (is.null(L1)) { # Compute automatic best L1 boundry
    #print(paste0("No L1 provided. Computing best L1 boundry with 'sparcl::KMeansSparseCluster.permute'"))
    wbounds = seq(2,sqrt(ncol(data)), len=30)
    km.perm <- sparcl::KMeansSparseCluster.permute(data,K=krange,wbounds=wbounds,nperms=5,silent=TRUE)
    L1 = km.perm$bestw
    #print(paste0("Best L1 upper bound is: ", L1))
  } # Else whatever the user want

  c1 = RSKC(data, krange, alpha, L1, nstart = 200,
            silent=silent, scaling=scaling,correlation=correlation)

  partition <- c1$labels
  cl <- list()
  nc <- c1$ncl

  for (i in 1:nc)
    cl[[i]] <- partition==i

  out <- list(result=c1,nc=nc,clusterlist=cl,partition=partition,
              clustermethod="rskc")
  out
}

pamkCBI <- function (data, krange = 2:10,k=NULL,
                     criterion="asw", usepam=TRUE,
                     scaling = FALSE, diss = inherits(data,"dist"), ...)
{
  #    require(cluster)
  if (!is.null(k)) krange <- k
  c1 <- pamk(data, krange = krange, criterion=criterion, usepam=usepam,
             scaling = scaling, diss = diss,
             ...)
  partition <- c1$pamobject$clustering
  cl <- list()
  nc <- c1$nc
  #    print(nc)
  for (i in 1:nc) cl[[i]] <- partition == i

  out <- list(result = c1, nc = nc, clusterlist = cl, partition = partition,
              clustermethod = "pam/estimated k",criterion=criterion)
  out
}


# for dbscan, data called x
compare_with_gold_standard <- function(data, gold_standard, clustermethod, datatomatrix, ...) {

  if (datatomatrix) {
    data <- as.matrix(data)
  }

  c1 <- clustermethod(data, ...)
  
  #randresult <- fossil::rand.index(gold_standard, c1$partition)
  randresult <- mclust::adjustedRandIndex(gold_standard, c1$partition)

  #message("Gold standard")
  #message(gold_standard)
  #message("Partitions")
  #message(c1$partition)
  #message("Rand Index: ")
  #message(randresult)

  out <- list(result = c1, partition = c1$partition,
              nc = c1$nc, nccl = c1$nccl,
              clustermethod = c1$clustermethod,
              bootmean = randresult)

  class(out) <- "no_bootstrap"
  return(out)
}




clusterboot <- function(data,B=100,
                        distances=(inherits(data,"dist")),
                        bootmethod="boot",
                        bscompare=TRUE, multipleboot=FALSE,
                        jittertuning=0.05, noisetuning=c(0.05,4),
                        subtuning=floor(nrow(data)/2),
                        clustermethod,noisemethod=FALSE,
                        count=TRUE,
                        showplots=FALSE,dissolution=0.5,
                        recover=0.75,seed=NULL,datatomatrix=TRUE,
                        gold_standard=NULL,...){
  sumlogic <- function(x,y,relation="eq")
    switch (relation,
            eq = sum(x==y, na.rm=TRUE),
            s = sum(x<y, na.rm=TRUE),
            l = sum(x>y, na.rm=TRUE),
            se = sum(x<=y, na.rm=TRUE),
            le = sum(x>=y, na.rm=TRUE))

  # Unseeded runs draw from the caller's stream and must leave it advanced.
  if (!is.null(seed)) localSeed(seed)
  # Avoid bootstrap if gold standard classification is set
  if (!is.null(gold_standard)) {
    return(compare_with_gold_standard(data = data, gold_standard = gold_standard,
                                      clustermethod = clustermethod, datatomatrix=datatomatrix, ...))
  }

  invisible(distances)
  if (datatomatrix)
    data <- as.matrix(data)
  if (distances & showplots & datatomatrix) dpoints <- cmdscale(data)
  n <- nrow(data)
  p <- ncol(data)
  if (datatomatrix & !distances){
    cod <- cov(data)
    md <- colMeans(data)
  }
  lb <- length(bootmethod)
  if (distances) {
    c1 <- clustermethod(as.dist(data),...)
  } else {
    c1 <- clustermethod(data,...)
  }
  #  print(noisemethod)
  #  print(str(c1))
  if (noisemethod){
    if (c1$nccl==0)
      stop("No clusters, only noise estimated!")
  }
  else
    c1$nccl <- c1$nc
  bootresult <- jitterresult <- noiseresult <-
    bojitresult <- subsetresult <- matrix(0,nrow=c1$nc,ncol=B)
  if (("jitter" %in% bootmethod) | ("bojit" %in% bootmethod)){
    if (!datatomatrix | distances) stop("datatomatrix=FALSE and distances require boot or subset as bootmethod.")
    jsd <- numeric(0)
    ecd <- eigen(cod, symmetric=TRUE)
    ecd$values[ecd$values<0] <- 0
    ecd$values[is.na(ecd$values)] <- 0
    rotdata <- data %*% solve(t(ecd$vectors))
    for (i in 1:p){
      sx <- sort(rotdata[,i])
      dx <- sx[2:n]-sx[1:(n-1)]
      dx <- dx[dx>0]
      jsd[i] <- quantile(dx,jittertuning)
    }
  }
  if ("noise" %in% bootmethod){
    if (!datatomatrix | distances) stop("datatomatrix=FALSE and distances require boot or subset as bootmethod.")
    ecd <- eigen(cod, symmetric=TRUE)
    ecd$values[ecd$values<0] <- 0
  }
  if (showplots & datatomatrix){
    if (distances)
      plot(dpoints,pch=sapply(c1$partition,toString),col=c1$partition)
    else
      plot(data,pch=sapply(c1$partition,toString),col=c1$partition)
  }


  for (l in 1:lb){
    for (i in 1:B){
      if (bootmethod[l]=="boot"){
        bsamp <- sample(n,n,replace=TRUE)
        if (!multipleboot) bsamp <- unique(bsamp)
        if (distances)
          mdata <- data[bsamp,bsamp]
        else
          mdata <- data[bsamp,]
      }
      if (bootmethod[l]=="subset"){
        bsamp <- sample(n,subtuning,replace=FALSE)
        if (distances)
          mdata <- data[bsamp,bsamp]
        else
          mdata <- data[bsamp,]
      }
      if (bootmethod[l]=="jitter"){
        jnoise <- matrix(0,ncol=p,nrow=n)
        for (j in 1:p)
          jnoise[,j] <- rnorm(n,sd=jsd[j])
        jnoise <- jnoise %*% t(ecd$vectors)
        mdata <- data+jnoise
        bsamp <- 1:n
      }
      if (bootmethod[l]=="bojit"){
        bsamp <- sample(n,n,replace=TRUE)
        jnoise <- matrix(0,ncol=p,nrow=n)
        for (j in 1:p)
          jnoise[,j] <- rnorm(n,sd=jsd[j])
        jnoise <- jnoise %*% t(ecd$vectors)
        mdata <- data[bsamp,]+jnoise
      }
      if (bootmethod[l]=="noise"){
        noiseind <- as.logical(rbinom(n,1,noisetuning[1]))
        nn <- sum(noiseind)
        jnoise <- matrix(0,ncol=p,nrow=nn)
        for (j in 1:p)
          jnoise[,j] <- runif(nn,min=-noisetuning[2]*sqrt(ecd$values[j]),
                              max=noisetuning[2]*sqrt(ecd$values[j]))
        jnoise <- t(t(jnoise %*% t(ecd$vectors))+md)
        mdata <- data
        mdata[noiseind,] <- jnoise
        bsamp <- (1:n)[!noiseind]
      }
      # print(mdata)
      if ("diss" %in% names(formals(clustermethod)) & distances) {
        bc1 <- clustermethod(mdata,diss=TRUE,...)
      } else {
        bc1 <- clustermethod(mdata,...)
      }
      # print("clustermethod done")
      if (showplots & datatomatrix){
        if (distances)
          plot(dpoints[bsamp,],pch=sapply(bc1$partition,toString),
               col=bc1$partition)
        else
          plot(mdata,pch=sapply(bc1$partition,toString),col=bc1$partition)
      }
      if (noisemethod){
        effnc1 <- c1$nccl
        effnb1 <- bc1$nccl
      }
      else{
        effnc1 <- c1$nc
        effnb1 <- bc1$nc
      }
      for (j in 1:effnc1){
        maxgamma <- 0
        if (effnb1>0){
          for (k in 1:effnb1){
            if (multipleboot){
              if (bscompare) ncases <- 1:n
              else{
                ncases <- 1
                #                print(bsamp)
                #                print(str(bsamp))
                m <- 2 # for (m in 2:n)
                if (m<=n){
                  if (!(bsamp[m] %in% bsamp[1:(m-1)]))
                    ncases <- c(ncases,m)
                  m <- m+1
                }
              }
            }
            else ncases <- 1:length(bsamp)
            #          print(ncases)
            #            if (j==c1$nc){
            #          print(c1$clusterlist[[j]][bsamp][ncases])
            #          print(bc1$clusterlist[[k]][ncases])
            #        }
            #            print(bc1$nc)
            #            print(bc1$nccl)
            #            print(bc1$partition)
            #            print(str(bc1$clusterlist))
            cg <- switch(bootmethod[l],
                         boot=clujaccard(c1$clusterlist[[j]][bsamp][ncases],
                                         bc1$clusterlist[[k]][ncases],zerobyzero=0),
                         bojit=clujaccard(c1$clusterlist[[j]][bsamp][ncases],
                                          bc1$clusterlist[[k]][ncases],zerobyzero=0),
                         subset=clujaccard(c1$clusterlist[[j]][bsamp],
                                           bc1$clusterlist[[k]],zerobyzero=0),
                         jitter=clujaccard(c1$clusterlist[[j]],bc1$clusterlist[[k]],zerobyzero=0),
                         noise=clujaccard(c1$clusterlist[[j]][!noiseind],
                                          bc1$clusterlist[[k]][!noiseind],zerobyzero=0))
            if (cg>maxgamma) maxgamma <- cg
          }
        }
        if (bootmethod[l]=="boot") bootresult[j,i] <- maxgamma
        if (bootmethod[l]=="subset") subsetresult[j,i] <- maxgamma
        if (bootmethod[l]=="bojit") bojitresult[j,i] <- maxgamma
        if (bootmethod[l]=="jitter") jitterresult[j,i] <- maxgamma
        if (bootmethod[l]=="noise") noiseresult[j,i] <- maxgamma
      }
      if (noisemethod){
        if (c1$nc>c1$nccl){
          j <- c1$nc
          if (bc1$nc>bc1$nccl)
            maxgamma <- switch(bootmethod[l],
                               boot=clujaccard(c1$clusterlist[[c1$nc]][bsamp][ncases],
                                               bc1$clusterlist[[bc1$nc]][ncases],zerobyzero=0),
                               bojit=clujaccard(c1$clusterlist[[c1$nc]][bsamp][ncases],
                                                bc1$clusterlist[[bc1$nc]][ncases],zerobyzero=0),
                               subset=clujaccard(c1$clusterlist[[c1$nc]][bsamp],
                                                 bc1$clusterlist[[bc1$nc]],zerobyzero=0),
                               jitter=clujaccard(c1$clusterlist[[c1$nc]],bc1$clusterlist[[bc1$nc]],zerobyzero=0),
                               noise=clujaccard(c1$clusterlist[[c1$nc]][!noiseind],
                                                bc1$clusterlist[[bc1$nc]][!noiseind],zerobyzero=0))
          else
            maxgamma <- 0
          if (bootmethod[l]=="boot") bootresult[j,i] <- maxgamma
          if (bootmethod[l]=="subset") subsetresult[j,i] <- maxgamma
          if (bootmethod[l]=="bojit") bojitresult[j,i] <- maxgamma
          if (bootmethod[l]=="jitter") jitterresult[j,i] <- maxgamma
          if (bootmethod[l]=="noise") noiseresult[j,i] <- maxgamma
        }
      }
    }
  }

  if (!("boot" %in% bootmethod))
    bootresult <- bootmean <- bootbrd <- bootrecover <- NULL
  else{
    bootmean=apply(bootresult,1,mean, na.rm=TRUE)
    bootbrd=apply(bootresult,1,sumlogic,y=dissolution,relation="se")
    bootrecover=apply(bootresult,1,sumlogic,y=recover,relation="l")
  }
  if (!("jitter" %in% bootmethod))
    jitterresult <- jittermean <- jitterbrd <- jitterrecover <- NULL
  else{
    jittermean=apply(jitterresult,1,mean, na.rm=TRUE)
    jitterbrd=apply(jitterresult,1,sumlogic,y=dissolution,relation="se")
    jitterrecover=apply(jitterresult,1,sumlogic,y=recover,relation="l")
  }
  if (!("subset" %in% bootmethod)) subsetresult <- subsetmean <-
    subsetbrd <- subsetrecover <- NULL
  else{
    subsetmean=apply(subsetresult,1,mean, na.rm=TRUE)
    subsetbrd=apply(subsetresult,1,sumlogic,y=dissolution,relation="se")
    subsetrecover=apply(subsetresult,1,sumlogic,y=recover,relation="l")
  }
  if (!("noise" %in% bootmethod)) noiseresult <- noisemean <-
    noisebrd <- noiserecover <- NULL
  else{
    noisemean=apply(noiseresult,1,mean, na.rm=TRUE)
    noisebrd=apply(noiseresult,1,sumlogic,y=dissolution,relation="se")
    noiserecover=apply(noiseresult,1,sumlogic,y=recover,relation="l")
  }
  if (!("bojit" %in% bootmethod)) bojitresult <- bojitmean <-
    bojitbrd <- bojitrecover <- NULL
  else{
    bojitmean=apply(bojitresult,1,mean, na.rm=TRUE)
    bojitbrd=apply(bojitresult,1,sumlogic,y=dissolution,relation="se")
    bojitrecover=apply(bojitresult,1,sumlogic,y=recover,
                       relation="l")
  }
  if (showplots & datatomatrix){
    if (distances)
      plot(dpoints,pch=sapply(c1$partition,toString),col=c1$partition)
    else
      plot(data,pch=sapply(c1$partition,toString),col=c1$partition)
  }
  out <- list(result=c1,partition=c1$partition,
              nc=c1$nc, nccl=c1$nccl,
              clustermethod=c1$clustermethod,
              B=B,
              noisemethod=noisemethod,
              bootmethod=bootmethod,
              multipleboot=multipleboot,
              dissolution=dissolution,
              recover=recover,
              bootresult=bootresult,
              bootmean=bootmean,
              bootbrd=bootbrd,
              bootrecover=bootrecover,
              jitterresult=jitterresult,
              jittermean=jittermean,
              jitterbrd=jitterbrd,
              jitterrecover=jitterrecover,
              subsetresult=subsetresult,
              subsetmean=subsetmean,
              subsetbrd=subsetbrd,
              subsetrecover=subsetrecover,
              bojitresult=bojitresult,
              bojitmean=bojitmean,
              bojitbrd=bojitbrd,
              bojitrecover=bojitrecover,
              noiseresult=noiseresult,
              noisemean=noisemean,
              noisebrd=noisebrd,
              noiserecover=noiserecover)
  class(out) <- "clboot"
  out
}
