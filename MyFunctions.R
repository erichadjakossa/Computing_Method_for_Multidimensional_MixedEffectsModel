rm(list = ls())

### Data simulation
# Random effects covariance matrix
ranef.cov2 <- function(rho=0.8){ # This function produces gamma, given rho. It maintains fixed \Gamma_1 and \Gamma_2.
  RanefCov <- NULL
  for(i in 1:1000){
    cat(i,'\t')
    sd.intercept1= 5.27; sd.slop1= 6; rho1=0.5947057# rho1=rho(intercept1,slop1)
    sd.intercept2= 9.89; sd.slop2= 1.17; rho2=0.7700311# rho2=rho(intercept2,slop2)
    cov1=rho1*sd.intercept1*sd.slop1
    a11=matrix(c(sd.intercept1^2,cov1,cov1,sd.slop1^2),nrow=2,byrow=TRUE)
    cov2=rho2*sd.intercept2*sd.slop2
    a22=matrix(c(sd.intercept2^2,cov2,cov2,sd.slop2^2),nrow=2,byrow=TRUE)
    b=rho*c(sd.intercept1*sd.intercept2,sd.intercept1*sd.slop2,sd.slop1*sd.intercept2,sd.slop1*sd.slop2)
    cov12=matrix(b,nrow=2,byrow=TRUE)
    g<- round(as.matrix(rbind(cbind(a11,cov12),cbind(t(cov12),a22))),2) # covariance matrix of random effects
    res <- 1*all(eigen(g)$val>0)
    if(res==1){RanefCov <- g; break}
  }
  if(res!=1) return(warning("Negative definite Matrix"))
  return(RanefCov)
}
##########
gamma=ranef.cov2()
# Fixed effects parameters
Beta1 <- c(50.67,-4.8,14,2.7); Beta2 <- c(13.2,-2.8,27,1.7)
# Residual variance components
Sigma1= 5.8; Sigma2= 7.6
TrueParameters=list(beta1=Beta1,beta2=Beta2,sigma1=Sigma1,sigma2=Sigma2,gamma=gamma)

# Fonction generating data sets
datagen <- function(g,Nobs,Nsubj,Beta1,Beta2,Sigma1,Sigma2){
  # Informations's base of covariates
  Sex <- sample(x=c("M","F"),size=Nsubj,replace=TRUE)
  Subject <- sample(x=1:Nsubj,size=Nobs,replace=TRUE)
  Age <- round(runif(n=Nobs,min=18,max=37),2)
  nscore <- round(runif(n=Nobs,min=20,max=50),2)
  # Covariates 
  Subject <- as.factor(Subject); Sex <- Sex[Subject]
  DATA <- data.frame(subject=Subject,age=Age,sex=Sex,Nscore=nscore)
  # Weight and height simulation
  x <- cbind(1,1*(DATA$sex=='M'),DATA$Nscore,DATA$age); level <- levels(DATA$subject)
  DATA$weight <- x%*%Beta1 + rnorm(n=Nobs, mean=0,sd=Sigma1); DATA$height <- x%*%Beta2 + rnorm(n=Nobs, mean=0,sd=Sigma2)
  require(MASS)
  for(i in level){
    m <- rep(0,dim(g)[1])
    re <- mvrnorm(n=1,mu=m, Sigma=g)
    DATA$weight[DATA$subject==i] <- DATA$weight[DATA$subject==i] + as.numeric(cbind(1,DATA$Nscore[DATA$subject==i])%*%re[1:2])
    DATA$height[DATA$subject==i] <- DATA$height[DATA$subject==i] + as.numeric(cbind(1,DATA$Nscore[DATA$subject==i])%*%re[3:4])
  }
  return(DATA)
}
####################

# Model formula
formula1=formula(weight~sex+Nscore+age+(Nscore|subject))
formula2=formula(height~sex+Nscore+age+(Nscore|subject))

# Optimization function based on lme4 idea

mlme <- function(formula1,formula2,data,verbose=FALSE){ # Estimation in bivariate linear mixtes-effects model
  require(Matrix);require(stats);require(lme4)
  formula=list(formula1,formula2); Dim=length(formula)
  OptimInfo=lapply(formula, function(f) lFormula(f,data))
  grpFactors=lapply(OptimInfo, function(info) names(info$fr)[dim(info$fr)[2]])
  # X, y and Z
  X=lapply(OptimInfo, function(info) info$X); 
  y=lapply(OptimInfo, function(info) as.numeric(info$fr[,1]))
  Z=lapply(OptimInfo, function(info) t(info$reTrms$Zt))
  # Initialization of theta, Lambda_theta, beta and rho
  LambdatInit=lapply(OptimInfo, function(info) info$reTrms$Lambdat)
  thetaInit=lapply(OptimInfo, function(info) info$reTrms$theta);
  ltheta=lapply(thetaInit, function(t) length(t));thetaInit=as.numeric(unlist(thetaInit))
  thetaii=which(thetaInit==1)
  nc=lapply(OptimInfo, function(info) length(unlist(info$reTrms$cnms)))
  nl=lapply(grpFactors, function(grpf) length(levels(data[,grpf])))
  p=lapply(X, function(x) dim(x)[2]);q=lapply(LambdatInit, function(l) dim(l)[1])
  n=lapply(X, function(x) dim(x)[1]);betaInit=lapply(p, function(d) rep(1,d));
  thetasigmaInit=c(thetaInit,rep(1,Dim))
  n.rho=prod(unlist(nc));rho=runif(n=n.rho,min=-1,max=1)# min=-0.1,max=0.1
  rhothetasigmaInit=c(rho,thetasigmaInit);Iq=lapply(q, function(i) Diagonal(i))
  temp.theta=as.numeric(sapply(1:Dim, function(i) rep(i,ltheta[[i]])))
  temp.beta=as.numeric(sapply(1:Dim, function(i) rep(i,p[[i]])))
  # useful functions
  mapping <- function(theta,Lambdati,nc,nl){# produces a new Lambdat with theta vector
    rowIndices = rep(1:nc, 1:nc);colIndices = sequence(1:nc)
    LindTemplate = rowIndices+nc*(colIndices-1)-choose(colIndices,2)
    Lind <- rep(LindTemplate, nl);Lambdati@x[] <- theta[Lind]
    return(Lambdati)
  }
  deviance <- function(rhothetasigma){
    # parameters recuperation as list
    remainder=rhothetasigma
    rho=remainder[1:n.rho];rho=-1+2/(1+exp(-rho))
    remainder=remainder[-(1:n.rho)]
    theta=remainder[1:length(temp.theta)];theta[thetaii]=exp(theta[thetaii])
    theta=split(theta,temp.theta)
    sigma=remainder[-(1:length(temp.theta))];sigma=sigma^2;sigma=as.list(sigma)
    # Sigma_u calculus and Lambda_theta updating
    I12=prod(sqrt(prod(unlist(sigma))))*matrix(rho,byrow=FALSE,nrow=nc[[1]]);Iq12=.bdiag(rep(list(I12),nl[[1]]))
    Su1=as.matrix(sigma[[1]]*Iq[[1]]);Su12=as.matrix(Iq12);Su2=as.matrix(sigma[[2]]*Iq[[2]])
    SigmaU=as(rbind(cbind(as.matrix(Su1),as.matrix(Su12)),cbind(as.matrix(t(Su12)),as.matrix(Su2))),Class="sparseMatrix")
    SigmaUinv=solve(SigmaU,sparse=TRUE)# , tol = 1e-16
    L=lapply(1:Dim, function(i) as(t(mapping(theta[[i]],LambdatInit[[i]],nc[[i]],nl[[i]])),Class="sparseMatrix"))
    # Calculus of beta, u, g(beta,u) and the deviance
    sy=as.vector(sapply(1:Dim, function(i) prod(sqrt(unlist(sigma[[-i]])))*y[[i]]))
    sX=lapply(1:Dim, function(i) prod(sqrt(unlist(sigma[[-i]])))*X[[i]]);sX=.bdiag(sX)
    sZL=lapply(1:Dim, function(i) prod(sqrt(unlist(sigma[[-i]])))*crossprod(t(Z[[i]]),L[[i]]));sZL=.bdiag(sZL)
    sX2=crossprod(sX);sXZL=crossprod(sX,sZL);sZL2Sinv=crossprod(sZL)+prod(unlist(sigma))*SigmaUinv #
    Zxl2=as(rbind(cbind(as.matrix(sX2),as.matrix(sXZL)),cbind(as.matrix(t(sXZL)),as.matrix(sZL2Sinv))),Class="sparseMatrix") # t(Z_xl)%*%Z_xl
    sZLy=c(as.vector(crossprod(sX,sy)),as.vector(crossprod(sZL,sy))) # t(Z_xl)%*%Y_l
    betau=solve(Zxl2,sZLy);beta=betau[1:sum(unlist(p))];u=betau[-(1:sum(unlist(p)))]
    v=as.vector(sy-crossprod(t(sX),beta)-crossprod(t(sZL),u))
    gbetau=as.numeric(crossprod(v)+prod(unlist(sigma))*crossprod(u,crossprod(t(SigmaUinv),u)))
    nLogSig=lapply(1:Dim, function(i) n[[i]]*log(sigma[[i]]));nLogSig=sum(unlist(nLogSig))
    deviance=as.vector(gbetau/(prod(unlist(sigma)))+nLogSig-sum(unlist(q))*log(prod(unlist(sigma)))+determinant(SigmaU,log=TRUE)$mod+determinant(sZL2Sinv,log=TRUE)$mod)
    return(deviance)
  }
  parmeterMaker <- function(rhothetasigma){
    remainder=rhothetasigma
    rho=remainder[1:n.rho];rho=-1+2/(1+exp(-rho))
    remainder=remainder[-(1:n.rho)];
    theta=remainder[1:length(temp.theta)];theta[thetaii]=exp(theta[thetaii])
    theta=split(theta,temp.theta)
    sigma=remainder[-(1:length(temp.theta))];sigma=sigma^2;sigma=as.list(sigma)
    # Sigma_u calculus and Lambda_theta updating
    I12=prod(sqrt(prod(unlist(sigma))))*matrix(rho,byrow=FALSE,nrow=nc[[1]]);Iq12=.bdiag(rep(list(I12),nl[[1]]))
    Su1=as.matrix(sigma[[1]]*Iq[[1]]);Su12=as.matrix(Iq12);Su2=as.matrix(sigma[[2]]*Iq[[2]])
    SigmaU=as(rbind(cbind(as.matrix(Su1),as.matrix(Su12)),cbind(as.matrix(t(Su12)),as.matrix(Su2))),Class="sparseMatrix")
    SigmaUinv=solve(SigmaU,sparse=TRUE)# , tol = 1e-16
    L=lapply(1:Dim, function(i) as(t(mapping(theta[[i]],LambdatInit[[i]],nc[[i]],nl[[i]])),Class="sparseMatrix"))
    # Calculus of beta, u, g(beta,u) and the deviance
    sy=as.vector(sapply(1:Dim, function(i) prod(sqrt(unlist(sigma[[-i]])))*y[[i]]))
    sX=lapply(1:Dim, function(i) prod(sqrt(unlist(sigma[[-i]])))*X[[i]]);sX=.bdiag(sX)
    sZL=lapply(1:Dim, function(i) prod(sqrt(unlist(sigma[[-i]])))*crossprod(t(Z[[i]]),L[[i]]));sZL=.bdiag(sZL)
    sX2=crossprod(sX);sXZL=crossprod(sX,sZL);sZL2Sinv=crossprod(sZL)+prod(unlist(sigma))*SigmaUinv #
    Zxl2=as(rbind(cbind(as.matrix(sX2),as.matrix(sXZL)),cbind(as.matrix(t(sXZL)),as.matrix(sZL2Sinv))),Class="sparseMatrix") # t(Z_xl)%*%Z_xl
    sZLy=c(as.vector(crossprod(sX,sy)),as.vector(crossprod(sZL,sy))) # t(Z_xl)%*%Y_l
    betau=solve(Zxl2,sZLy);beta=betau[1:sum(unlist(p))];u=betau[-(1:sum(unlist(p)))];beta=split(beta,temp.beta)
    Gamma=lapply(1:Dim, function(i) sigma[[i]]*crossprod(t(L[[i]])))
    gamma=lapply(1:Dim, function(i) Gamma[[i]][1:nc[[i]],1:nc[[i]]])
    Gamma12=crossprod(t(L[[1]]),crossprod(t(Iq12),t(L[[2]])));gamma12=Gamma12[1:nc[[1]],1:nc[[2]]]
    gamma=.bdiag(gamma);gamma[1:nc[[1]],-(1:nc[[1]])]=gamma12;gamma[-(1:nc[[1]]),1:nc[[1]]]=t(gamma12);gamma=as.matrix(gamma)
    return(list(beta1=beta[[1]],beta2=beta[[2]],sigma1=sqrt(sigma[[1]]),sigma2=sqrt(sigma[[2]]),gamma=gamma))
  }
  optim.result=nlminb(start=rhothetasigmaInit,objective=deviance,control=list(iter.max=500,trace=verbose)) # Optimization
  rhothetasigmaNew=optim.result$par; Niter=optim.result$iter
  parameters=parmeterMaker(rhothetasigmaNew)
  return(list(parameters=parameters,iter=Niter))
}
##################################
### Optimization function based on lme4 idea

fmlme <- function(formula1,formula2,data,verbose=FALSE){
  require(Matrix);require(stats);require(lme4)
  formula=list(formula1,formula2); Dim=length(formula)
  OptimInfo=lapply(formula, function(f) lFormula(f,data))
  grpFactors=lapply(OptimInfo, function(info) names(info$fr)[dim(info$fr)[2]])
  # X, y and Z
  X=lapply(OptimInfo, function(info) info$X); 
  y=lapply(OptimInfo, function(info) as.numeric(info$fr[,1]))
  Z=lapply(OptimInfo, function(info) t(info$reTrms$Zt))
  # Initialization of theta, Lambda_theta, beta and rho
  LambdatInit=lapply(OptimInfo, function(info) info$reTrms$Lambdat)
  thetaInit=lapply(OptimInfo, function(info) info$reTrms$theta);
  ltheta=lapply(thetaInit, function(t) length(t));thetaInit=as.numeric(unlist(thetaInit))
  nc=lapply(OptimInfo, function(info) length(unlist(info$reTrms$cnms)))
  nl=lapply(grpFactors, function(grpf) length(levels(data[,grpf])))
  p=lapply(X, function(x) dim(x)[2]);q=lapply(LambdatInit, function(l) dim(l)[1])
  n=lapply(X, function(x) dim(x)[1]);betaInit=lapply(p, function(d) rep(1,d));
  thetasigmaInit=c(thetaInit,rep(1,Dim));
  n.rho=prod(unlist(nc));rho=runif(n=n.rho,min=-1,max=1)# min=-0.1,max=0.1
  rhothetasigmaInit=c(rho,thetasigmaInit);Iq=lapply(q, function(i) Diagonal(i))
  temp.theta=as.numeric(sapply(1:Dim, function(i) rep(i,ltheta[[i]])))
  temp.beta=as.numeric(sapply(1:Dim, function(i) rep(i,p[[i]])))
  # useful functions
  mapping <- function(theta,Lambdati,nc,nl){# produces a new Lambdat with theta vector
    rowIndices = rep(1:nc, 1:nc);colIndices = sequence(1:nc)
    LindTemplate = rowIndices+nc*(colIndices-1)-choose(colIndices,2)
    Lind <- rep(LindTemplate, nl);Lambdati@x[] <- theta[Lind]
    return(Lambdati)
  }
  deviance <- function(rhothetasigma){
    # parameters recuperation as list
    remainder=rhothetasigma
    rho=remainder[1:n.rho];remainder=remainder[-(1:n.rho)]
    theta=remainder[1:length(temp.theta)];theta=split(theta,temp.theta)
    sigma=remainder[-(1:length(temp.theta))];sigma=sigma^2;sigma=as.list(sigma)
    # Sigma_u calculus and Lambda_theta updating
    I12=matrix(rho,byrow=FALSE,nrow=nc[[1]]);Iq12=.bdiag(rep(list(I12),nl[[1]]))
    Su1=as.matrix(sigma[[1]]*Iq[[1]]);Su12=as.matrix(Iq12);Su2=as.matrix(sigma[[2]]*Iq[[2]])
    SigmaU=as(rbind(cbind(as.matrix(Su1),as.matrix(Su12)),cbind(as.matrix(t(Su12)),as.matrix(Su2))),Class="sparseMatrix")
    SigmaUinv=solve(SigmaU,sparse=TRUE)# , tol = 1e-16
    L=lapply(1:Dim, function(i) as(t(mapping(theta[[i]],LambdatInit[[i]],nc[[i]],nl[[i]])),Class="sparseMatrix"))
    # Calculus of beta, u, g(beta,u) and the deviance
    sy=as.vector(sapply(1:Dim, function(i) prod(sqrt(unlist(sigma[[-i]])))*y[[i]]))
    sX=lapply(1:Dim, function(i) prod(sqrt(unlist(sigma[[-i]])))*X[[i]]);sX=.bdiag(sX)
    sZL=lapply(1:Dim, function(i) prod(sqrt(unlist(sigma[[-i]])))*crossprod(t(Z[[i]]),L[[i]]));sZL=.bdiag(sZL)
    sX2=crossprod(sX);sXZL=crossprod(sX,sZL);sZL2Sinv=crossprod(sZL)+prod(unlist(sigma))*SigmaUinv #
    Zxl2=as(rbind(cbind(as.matrix(sX2),as.matrix(sXZL)),cbind(as.matrix(t(sXZL)),as.matrix(sZL2Sinv))),Class="sparseMatrix") # t(Z_xl)%*%Z_xl
    sZLy=c(as.vector(crossprod(sX,sy)),as.vector(crossprod(sZL,sy))) # t(Z_xl)%*%Y_l
    betau=solve(Zxl2,sZLy);beta=betau[1:sum(unlist(p))];u=betau[-(1:sum(unlist(p)))]
    v=as.vector(sy-crossprod(t(sX),beta)-crossprod(t(sZL),u))
    gbetau=as.numeric(crossprod(v)+prod(unlist(sigma))*crossprod(u,crossprod(t(SigmaUinv),u)))
    nLogSig=lapply(1:Dim, function(i) n[[i]]*log(sigma[[i]]));nLogSig=sum(unlist(nLogSig))
    deviance=as.vector(gbetau/(prod(unlist(sigma)))+nLogSig-sum(unlist(q))*log(prod(unlist(sigma)))+determinant(SigmaU,log=TRUE)$mod+determinant(sZL2Sinv,log=TRUE)$mod)
    return(deviance)
  }
  parmeterMaker <- function(rhothetasigma){
    remainder=rhothetasigma
    rho=remainder[1:n.rho];remainder=remainder[-(1:n.rho)]
    theta=remainder[1:length(temp.theta)];theta=split(theta,temp.theta)
    sigma=remainder[-(1:length(temp.theta))];sigma=sigma^2;sigma=as.list(sigma)
    # Sigma_u calculus and Lambda_theta updating
    I12=matrix(rho,byrow=FALSE,nrow=nc[[1]]);Iq12=.bdiag(rep(list(I12),nl[[1]]))
    Su1=as.matrix(sigma[[1]]*Iq[[1]]);Su12=as.matrix(Iq12);Su2=as.matrix(sigma[[2]]*Iq[[2]])
    SigmaU=as(rbind(cbind(as.matrix(Su1),as.matrix(Su12)),cbind(as.matrix(t(Su12)),as.matrix(Su2))),Class="sparseMatrix")
    SigmaUinv=solve(SigmaU,sparse=TRUE)# , tol = 1e-16
    L=lapply(1:Dim, function(i) as(t(mapping(theta[[i]],LambdatInit[[i]],nc[[i]],nl[[i]])),Class="sparseMatrix"))
    # Calculus of beta, u, g(beta,u) and the deviance
    sy=as.vector(sapply(1:Dim, function(i) prod(sqrt(unlist(sigma[[-i]])))*y[[i]]))
    sX=lapply(1:Dim, function(i) prod(sqrt(unlist(sigma[[-i]])))*X[[i]]);sX=.bdiag(sX)
    sZL=lapply(1:Dim, function(i) prod(sqrt(unlist(sigma[[-i]])))*crossprod(t(Z[[i]]),L[[i]]));sZL=.bdiag(sZL)
    sX2=crossprod(sX);sXZL=crossprod(sX,sZL);sZL2Sinv=crossprod(sZL)+prod(unlist(sigma))*SigmaUinv #
    Zxl2=as(rbind(cbind(as.matrix(sX2),as.matrix(sXZL)),cbind(as.matrix(t(sXZL)),as.matrix(sZL2Sinv))),Class="sparseMatrix") # t(Z_xl)%*%Z_xl
    sZLy=c(as.vector(crossprod(sX,sy)),as.vector(crossprod(sZL,sy))) # t(Z_xl)%*%Y_l
    betau=solve(Zxl2,sZLy);beta=betau[1:sum(unlist(p))];u=betau[-(1:sum(unlist(p)))];beta=split(beta,temp.beta)
    Gamma=lapply(1:Dim, function(i) sigma[[i]]*crossprod(t(L[[i]])))
    gamma=lapply(1:Dim, function(i) Gamma[[i]][1:nc[[i]],1:nc[[i]]])
    Gamma12=crossprod(t(L[[1]]),crossprod(t(Iq12),t(L[[2]])));gamma12=Gamma12[1:nc[[1]],1:nc[[2]]]
    gamma=.bdiag(gamma);gamma[1:nc[[1]],-(1:nc[[1]])]=gamma12;gamma[-(1:nc[[1]]),1:nc[[1]]]=t(gamma12);gamma=as.matrix(gamma)
    return(list(beta1=beta[[1]],beta2=beta[[2]],sigma1=sqrt(sigma[[1]]),sigma2=sqrt(sigma[[2]]),gamma=gamma))
  }
  optim.result=nlminb(start=rhothetasigmaInit,objective=deviance,control=list(iter.max=500,trace=verbose)) # Optimization
  rhothetasigmaNew=optim.result$par; Niter=optim.result$iter
  parameters=parmeterMaker(rhothetasigmaNew)
  return(list(parameters=parameters,iter=Niter))
}

#################################
Init <- function(data,formula1,formula2){ # This function initialize the EM estimation algorithm
  require(lme4)
  f1=lmer(formula1,data=data);X1=f1@pp$X;p1=dim(X1)[2];y1=f1@resp$y
  f2=lmer(formula2,data=data);X2=f2@pp$X;p2=dim(X2)[2];y2=f2@resp$y
  r1=as.matrix(ranef(f1)[[1]]); r2=as.matrix(ranef(f2)[[1]]); q=dim(r1)[1]
  Ranef=cbind(r1,r2); cov.ranef=(t(Ranef)%*%Ranef)/q;g12=cov.ranef[2,1];
  Levels=unique(as.vector(f1@flist[[1]]))
  grp1=names(summary(f1)$ngrps);grp2=names(summary(f2)$ngrps)
  pred1=row.names(summary(f1)$coef)[-1];rsn1=f1@cnms[[1]][2]#ranef.slop.nam1
  pred2=row.names(summary(f2)$coef)[-1];rsn2=f2@cnms[[1]][2]#ranef.slop.nam2
  ## 
  sigma1=sigma(f1);sigma2=sigma(f2);beta1=as.vector(fixef(f1)); beta2=as.vector(fixef(f2))
  Lambda1=as.matrix(t(f1@pp$Lambdat)); S1.matrix=sigma1^2*Lambda1%*%t(Lambda1)
  Lambda2=as.matrix(t(f2@pp$Lambdat)); S2.matrix=sigma2^2*Lambda2%*%t(Lambda2)
  g=matrix(c(Lambda1[1,1],g12,g12,Lambda2[1,1]),byrow=TRUE,nrow=2)
  ##
  ff=function(x){if(!is.matrix(x)) res=t(as.matrix(x)) else res=x;return(res)}
  X1i=list();X2i=list();Z1i=list();Z2i=list();y1i=list();y2i=list();yi=list();i=1
  for(k in Levels){
    X1i[[i]]=ff(X1[data[grp1]==k,]);X2i[[i]]=ff(X2[data[grp2]==k,])
    y1i[[i]]=y1[data[grp1]==k];y2i[[i]]=y2[data[grp1]==k];yi[[i]]=c(y1i[[i]],y2i[[i]])
    Z1i[[i]]=ff(cbind(1,data[rsn1][data[grp1]==k]));Z2i[[i]]=ff(cbind(1,data[rsn2][data[grp2]==k]));i=i+1
  }
  l=list(gamma=cov.ranef,beta1=beta1,beta2=beta2,sigma1=sigma1,sigma2=sigma2,q=q,g=g,p1=p1,
         p2=p2,group1=grp1,group2=grp2,predictors1=pred1,predictors2=pred2,
         rsn1=rsn1,rsn2=rsn2,Levels=Levels,x1=X1i,x2=X2i,z1=Z1i,z2=Z2i,y1=y1i,y2=y2i,y=yi)
  return(l)
}
#################################

########### EM optimization

EM2.estim <- function(data,formula1,formula2,max.iter=1000,verbose=FALSE){
  # Parameters initialization
  init=Init(data,formula1,formula2);g=init$gamma;nobs=dim(data)[1];
  beta1=init$beta1; beta2=init$beta2; dimG=dim(g)[1];q=init$q;
  sigma1=init$sigma1^2; sigma2=init$sigma2^2;p1=init$p1;p2=init$p2
  covariat1=c("(Intercept)",init$predictors1);covariat2=c("(Intercept)",init$predictors2)
  logv=-Inf;logv.old=0;iter=1; epsilon=1; epsilon.old=Inf;
  # data
  Y1=init$y1;Y2=init$y2;Y=init$y;X1=init$x1;X2=init$x2;Z1=init$z1;Z2=init$z2
  while((epsilon>1e-5)&(iter<=max.iter)){
    # Calculus
    g1 <- g[1:2,1:2];g2 <- g[3:4,3:4];g12 <- g[1:2,3:4]
    estim <- lapply(1:q, function(k){
      y1=Y1[[k]];y2=Y2[[k]];y=Y[[k]];x1=X1[[k]];x2=X2[[k]];z1=Z1[[k]];z2=Z2[[k]]
      ni=nrow(x1);I=diag(ni);Ey <- c(as.vector(x1%*%beta1),as.vector(x2%*%beta2)); L12 <- z1%*%g12%*%t(z2);yc <- y-Ey
      L1 <- z1%*%g1%*%t(z1)+sigma1*I; L2 <- z2%*%g2%*%t(z2)+sigma2*I; L <- solve(rbind(cbind(L1,L12),cbind(t(L12),L2)), sparse=TRUE ,tol = 1e-100)
      cov1 <- cbind(g1%*%t(z1),g12%*%t(z2));cov2 <- cbind(t(g12)%*%t(z1),g2%*%t(z2));cov <- rbind(cov1,cov2)
      cg1 <- cov1%*%L; cg2 <- cov2%*%L; cg <- cov%*%L; e1 <- cg1%*%yc; e2 <- cg2%*%yc; e <- cg%*%yc
      v1 <- g1-cg1%*%t(cov1); v2 <- g2-cg2%*%t(cov2); v <- g-cg%*%t(cov); B1 <- as.vector(t(x1)%*%(y1-z1%*%e1));B2 <- as.vector(t(x2)%*%(y2-z2%*%e2))
      m1 <- y1-x1%*%beta1-z1%*%e1; m2 <- y2-x2%*%beta2-z2%*%e2; G <- (1/q)*(v+e%*%t(e)); d1 <- t(x1)%*%x1; d2 <- t(x2)%*%x2
      s1 <- as.numeric(sum(diag(z1%*%v1%*%t(z1)))+t(m1)%*%m1)/nobs; s2 <- as.numeric(sum(diag(z2%*%v2%*%t(z2)))+t(m2)%*%m2)/nobs
      li <- as.numeric(-(ni/2)*log(2*pi)+.5*log(abs(det(L)))-.5*t(yc)%*%L%*%yc) # loglikelihood
      res <- list(B1=B1,B2=B2,G=G,s1=s1,s2=s2,d1=d1,d2=d2,l=li)
      return(res)
    })
    sigma1.new <- 0; sigma2.new <- 0; denom1 <- diag(0,nrow=p1); denom2 <- diag(0,nrow=p2); beta1.new <- rep(0,p1); beta2.new <- rep(0,p2); g.new <- diag(0,nrow=dimG);logv.new <- 0;
    for(i in 1:q){
      g.new <- g.new+estim[[i]]$G; beta1.new <- beta1.new+estim[[i]]$B1; beta2.new <- beta2.new+estim[[i]]$B2; logv.new <- logv.new+estim[[i]]$l
      sigma1.new <- sigma1.new+estim[[i]]$s1; sigma2.new <- sigma2.new+estim[[i]]$s2; denom1 <- denom1+estim[[i]]$d1; denom2 <- denom2+estim[[i]]$d2;
    }
    beta1.new <- as.vector(solve(denom1,beta1.new, sparse=TRUE ,tol = 1e-100)); beta2.new <- as.vector(solve(denom2,beta2.new, sparse=TRUE ,tol = 1e-100))# Fin calcul estimateurs
    param <- list(covariates1=covariat1,covariates2=covariat2,theta=list(beta1=beta1,beta2=beta2,sigma1=sqrt(sigma1),sigma2=sqrt(sigma2),gamma=g),loglik=logv.new,eps=epsilon.old,iter=iter)
    criteria <- if(iter>1) abs((logv.new-logv)/logv.new); logv <- logv.new
    if(any(c(g)==0)) eps1 <- max(abs((c(g.new)[-which(c(g)==0)]-c(g)[-which(c(g)==0)])/c(g)[-which(c(g)==0)])) else eps1 <- max(abs((c(g.new)-c(g))/c(g)))
    if(any(c(beta1)==0)) eps2 <- max(abs((c(beta1.new)[-which(c(beta1)==0)]-c(beta1)[-which(c(beta1)==0)])/c(beta1)[-which(c(beta1)==0)])) else eps2 <- max(abs((c(beta1.new)-c(beta1))/c(beta1)));
    if(any(c(beta2)==0)) eps3 <- max(abs((c(beta2.new)[-which(c(beta2)==0)]-c(beta2)[-which(c(beta2)==0)])/c(beta2)[-which(c(beta2)==0)])) else eps3 <- max(abs((c(beta2.new)-c(beta2))/c(beta2)));
    if(any(c(sigma1)==0)) eps4 <- max(abs((c(sigma1.new)[-which(c(sigma1)==0)]-c(sigma1)[-which(c(sigma1)==0)])/c(sigma1)[-which(c(sigma1)==0)])) else eps4 <- max(abs((c(sigma1.new)-c(sigma1))/c(sigma1)));
    if(any(c(sigma2)==0)) eps5 <- max(abs((c(sigma2.new)[-which(c(sigma2)==0)]-c(sigma2)[-which(c(sigma2)==0)])/c(sigma2)[-which(c(sigma2)==0)])) else eps5 <- max(abs((c(sigma2.new)-c(sigma2))/c(sigma2)));
    epsilon <- max(c(eps1,eps2,eps3,eps4,eps5));if((epsilon > epsilon.old)&(epsilon.old<0.01)&(logv > logv.old)) break;
    epsilon.old <- epsilon
    g <- g.new; beta1 <- beta1.new; beta2 <- beta2.new; sigma1 <- sigma1.new; sigma2 <- sigma2.new
    if(verbose) cat(paste('iter=',iter),'\t',paste('param.error=',epsilon),'\t',paste('loglik.error=',criteria),'\t',paste('loglik=',logv.new),'\n');  logv.old <- logv.new;
    iter <- iter + 1  
  }
  return(param)
}
##############
###################### EM estimation by setting cov(\gamma_1,\gamma_2) = 0
EM2.estimRho0 <- function(data,formula1,formula2,max.iter=1000,verbose=FALSE){
  # Parameters initialization
  init=Init(data,formula1,formula2);g=init$gamma;nobs=dim(data)[1];
  beta1=init$beta1; beta2=init$beta2; dimG=dim(g)[1];q=init$q;
  sigma1=init$sigma1^2; sigma2=init$sigma2^2;p1=init$p1;p2=init$p2
  covariat1=c("(Intercept)",init$predictors1);covariat2=c("(Intercept)",init$predictors2)
  logv=-Inf;logv.old=0;iter=1; epsilon=1; epsilon.old=Inf;
  # data
  Y1=init$y1;Y2=init$y2;Y=init$y;X1=init$x1;X2=init$x2;Z1=init$z1;Z2=init$z2
  while((epsilon>1e-5)&(iter<=max.iter)){
    # Calculus 
    g1 <- g[1:2,1:2];g2 <- g[3:4,3:4];g12 <- diag(0,nrow=2)
    estim <- lapply(1:q, function(k){
      y1=Y1[[k]];y2=Y2[[k]];y=Y[[k]];x1=X1[[k]];x2=X2[[k]];z1=Z1[[k]];z2=Z2[[k]]
      ni=nrow(x1);I=diag(ni);Ey <- c(as.vector(x1%*%beta1),as.vector(x2%*%beta2)); L12 <- z1%*%g12%*%t(z2);yc <- y-Ey
      L1 <- z1%*%g1%*%t(z1)+sigma1*I; L2 <- z2%*%g2%*%t(z2)+sigma2*I; L <- solve(rbind(cbind(L1,L12),cbind(t(L12),L2)), sparse=TRUE ,tol = 1e-100)
      cov1 <- cbind(g1%*%t(z1),g12%*%t(z2));cov2 <- cbind(t(g12)%*%t(z1),g2%*%t(z2));cov <- rbind(cov1,cov2)
      cg1 <- cov1%*%L; cg2 <- cov2%*%L; cg <- cov%*%L; e1 <- cg1%*%yc; e2 <- cg2%*%yc; e <- cg%*%yc
      v1 <- g1-cg1%*%t(cov1); v2 <- g2-cg2%*%t(cov2); v <- g-cg%*%t(cov); B1 <- as.vector(t(x1)%*%(y1-z1%*%e1));B2 <- as.vector(t(x2)%*%(y2-z2%*%e2))
      m1 <- y1-x1%*%beta1-z1%*%e1; m2 <- y2-x2%*%beta2-z2%*%e2; G <- (1/q)*(v+e%*%t(e)); d1 <- t(x1)%*%x1; d2 <- t(x2)%*%x2
      s1 <- as.numeric(sum(diag(z1%*%v1%*%t(z1)))+t(m1)%*%m1)/nobs; s2 <- as.numeric(sum(diag(z2%*%v2%*%t(z2)))+t(m2)%*%m2)/nobs
      li <- as.numeric(-(ni/2)*log(2*pi)+.5*log(abs(det(L)))-.5*t(yc)%*%L%*%yc) # loglikelihood
      res <- list(B1=B1,B2=B2,G=G,s1=s1,s2=s2,d1=d1,d2=d2,l=li)
      return(res)
    })
    sigma1.new <- 0; sigma2.new <- 0; denom1 <- diag(0,nrow=p1); denom2 <- diag(0,nrow=p2); beta1.new <- rep(0,p1); beta2.new <- rep(0,p2); g.new <- diag(0,nrow=dimG);logv.new <- 0;
    for(i in 1:q){
      g.new <- g.new+estim[[i]]$G; beta1.new <- beta1.new+estim[[i]]$B1; beta2.new <- beta2.new+estim[[i]]$B2; logv.new <- logv.new+estim[[i]]$l
      sigma1.new <- sigma1.new+estim[[i]]$s1; sigma2.new <- sigma2.new+estim[[i]]$s2; denom1 <- denom1+estim[[i]]$d1; denom2 <- denom2+estim[[i]]$d2;
    }
    beta1.new <- as.vector(solve(denom1,beta1.new, sparse=TRUE ,tol = 1e-100)); beta2.new <- as.vector(solve(denom2,beta2.new, sparse=TRUE ,tol = 1e-100))# End of estimators calculus
    param <- list(covariates1=covariat1,covariates2=covariat2,theta=list(beta1=beta1,beta2=beta2,sigma1=sqrt(sigma1),sigma2=sqrt(sigma2),gamma=g),loglik=logv.new,eps=epsilon.old,iter=iter)
    criteria <- if(iter>1) abs((logv.new-logv)/logv.new); logv <- logv.new
    if(any(c(g)==0)) eps1 <- max(abs((c(g.new)[-which(c(g)==0)]-c(g)[-which(c(g)==0)])/c(g)[-which(c(g)==0)])) else eps1 <- max(abs((c(g.new)-c(g))/c(g)))
    if(any(c(beta1)==0)) eps2 <- max(abs((c(beta1.new)[-which(c(beta1)==0)]-c(beta1)[-which(c(beta1)==0)])/c(beta1)[-which(c(beta1)==0)])) else eps2 <- max(abs((c(beta1.new)-c(beta1))/c(beta1)));
    if(any(c(beta2)==0)) eps3 <- max(abs((c(beta2.new)[-which(c(beta2)==0)]-c(beta2)[-which(c(beta2)==0)])/c(beta2)[-which(c(beta2)==0)])) else eps3 <- max(abs((c(beta2.new)-c(beta2))/c(beta2)));
    if(any(c(sigma1)==0)) eps4 <- max(abs((c(sigma1.new)[-which(c(sigma1)==0)]-c(sigma1)[-which(c(sigma1)==0)])/c(sigma1)[-which(c(sigma1)==0)])) else eps4 <- max(abs((c(sigma1.new)-c(sigma1))/c(sigma1)));
    if(any(c(sigma2)==0)) eps5 <- max(abs((c(sigma2.new)[-which(c(sigma2)==0)]-c(sigma2)[-which(c(sigma2)==0)])/c(sigma2)[-which(c(sigma2)==0)])) else eps5 <- max(abs((c(sigma2.new)-c(sigma2))/c(sigma2)));
    epsilon <- max(c(eps1,eps2,eps3,eps4,eps5));if((epsilon > epsilon.old)&(epsilon.old<0.01)&(logv.new >= logv.old)) break;
    g <- g.new; beta1 <- beta1.new; beta2 <- beta2.new; sigma1 <- sigma1.new; sigma2 <- sigma2.new; epsilon.old <- epsilon
    g[3:4,1:2] <- 0;g[1:2,3:4] <- 0
    if(verbose) cat(paste('iter=',iter),'\t',paste('param.error=',epsilon),'\t',paste('loglik=',logv.new),'\n'); logv.old <- logv.new;
    iter <- iter + 1  
  }
  return(param)
}
##########################

######## likelihood ratio statistic

test <- function(data,formula1,formula2){
  theta <- EM2.estim(data,formula1,formula2,max.iter=500); l <- theta$loglik
  theta0 <- EM2.estimRho0(data,formula1,formula2,max.iter=500); l0 <- theta0$loglik
  stat <- 2*(l-l0); res <- list(stat=stat,eps0=theta0$eps,eps=theta$eps,iter0=theta0$iter,iter=theta$iter)
  return(res)
}
###########
