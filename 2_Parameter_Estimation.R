## Frequentist approach
pr=0 
#ini=rep(-.1,np)
ini=rnorm(np*kk,0,.5)
inb=optim(par=ini,fn=evf,method="BFGS")
bt0=inb$par

########  Bayesian approach ################
############## with Mixtool ##########################
library(mixtools)
res=normalmixEM(bt0)
fp=res$posterior
wa=mean(fp[,1]>.05)
if(wa>.5) wr=(fp[,1]<.06) else wr=(fp[,1]>.06)
q=mean(wr);print(q);
v0=var(bt0[wr==0]); v1=var(bt0[wr==1])

######### without mixtools ##################
#### spike and slab ####
v0=0.4;v1=5;

a1=0.5;a0=3
q=0.2
#q=rbeta(1,a1,a0)  ## prior for q
bk=rbinom(np*kk,1,q)
n1=sum(bk==1);n0=sum(bk==0)
bt=(bk==0)*rnorm(length(bk),0, v0)+(bk==1)*rnorm(length(bk),0, v1)

## reset
pr=1;tkh=100;sp=1

bt=bt0
Mj=500
for (m in 1:Mj) {
  lc=dnorm(bt,0, v1, log=T)
  ln=dnorm(bt,0, v0, log=T)
  lg=lc-ln+rep(log(q/(1-q)),length(bt))
  ps=exp(lg)/(1+exp(lg)); 
  ds=(1-ps)/v0+ps/v1
  ah=optim(par=bt,fn=evf,method="BFGS")
  bt=ah$par
  #print(m)
  if (m >tkh) {
    bk=rbinom(length(ps),1,ps)
    n1=sum(bk==1);n0=sum(bk==0)
    q=rbeta(1,n1+a1,n0+a0)
    #nu1=var(bt[bk==1]); nu0=var(bt[bk==0])
   #  print(q)
  }
  
}


















