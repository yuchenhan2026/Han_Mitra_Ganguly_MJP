#####################################################
##### 1 data generating ####
########## load all the needed packages #############
## install.packages("extraDistr")
library(seqinr)
library(MASS)
library(mvtnorm)
library(pscl)
library(mstate)


bq<- c(1.5,.01,-2);bl=c(.07,.6)
bc<-c(-2,0.1,-0.05,1)
b4<-c(2,0.02,-4,0,0.5)

source("0_extra_func.R")
Q1=strr("tre") # u can try 
#Q1=strr("4st")
set.seed(999)
N=100
out=simq(N=N,tm=3)
dat0=out[[1]];bt=out[[2]]
dm=dta=dat0
Z<-matrix(dat0[,"Zs"])

Zt1<-kernel3(as.matrix(dat0[duplicated(dat0[,1])==F,"Zs"]),m="Gaussian")
Ztt=Zt1[dat0[,1],]
dmt<-cbind(dat0,Ztt)
np=dim(Ztt)[2]
ks=sum(unique(dm[,"trans"])!=0)  
kk=sum(Q1!=0)


#################################################
dm=dat0
id<-rep(seq(1,dim(dm)[1],1),each=2)

Tstart<-rep(rep(0,dim(dm)[1]),each=2)
Tstop<-rep(dm$tt,each=2)
cens<-rep(ifelse(dm$s2==1,0,1),each=2)

trans<-rep(c(1,2),dim(dm)[1])
dm$s<-ifelse(dm$s2==2,1,ifelse(dm$s2==3,2,0))
status<-rep(dm$s,each=2)
status<-ifelse(trans==status,1,0)
Z1<-Z2<-rep(dm$Zs,each=2)

Z1[seq(2,length(Z1),by=2)]<-Z2[seq(1,length(Z2),by=2)]<-0

dd<-cbind(id,Tstart,Tstop,cens,trans,status,Z1,Z2)
dd[which(dd[,2]>=dd[,3]),]  ## check
cfull<-coxph(Surv(Tstart,Tstop,status)~Z1+Z2+strata(trans),
             data=as.data.frame(dd),method="breslow")
bms=summary(cfull)$coef

