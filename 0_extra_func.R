#pr=1;tkh=100;sp=1

bx=1;
evx<-function(bet,bx=1) { # bet<-ini
  zp=paste(dmt[,2],dmt[,3],sep="")
  # Zt=dmt[,-c(1:6)];
  zpu=zp[which(dmt[,2]!=dmt[,3])]
  #our s1 and s2
  # J=1 ## bet=as.vector(t(beta)
  ks=length(unique(zpu))
  beta=list(ks)
  for(j in 1:ks){
    if(bx==0) beta[[j]]<-bet[( (2*j)-1):(j*2)]
    if(bx==1) {beta[[j]]<-bet[(1+(j-1)*np):(j*np)]}
  }
  lt=0
  for(tr in  unique(zp)[order(unique(zp))]){ # here go for all zp, 
    #just not zpu but we use zpu in some lines
    #for indexing beta
    #[,6] we can either use this or transition tab.
    s1=dmt[match(tr,zp)[1],2]
    s2=dmt[match(tr,zp)[1],3]
    sj=which(Q1[s1,]!=0)
    if(length(sj)!=0){
      zz=paste(rep(s1, length(sj)), sj,sep="")
      for(ts in match(zz, unique(zpu)[order(unique(zpu))]) ){
        if(bx==0) {
          lt=lt-sum(exp(cbind(1,dmt[(zp==tr),"Zs"])%*%as.vector(beta[[ts]]))*dmt[(zp==tr), "tt"])}
        if(bx==1) {
          lt=lt-sum(exp(as.matrix(dmt[(zp==tr),-c(1:6)])%*%as.vector(beta[[ts]]))*dmt[(zp==tr), "tt"])
        }
      }
    }
    if(s1!=s2){
      tri=match(tr,unique(zpu)[order(unique(zpu))])
      if(bx==0) {lt=lt+sum(cbind(1,dmt[(zp==tr),"Zs"])%*%as.vector(beta[[tri]] ))
      }
      if(bx==1) {lt=lt+sum(as.matrix(dmt[zp==tr,-c(1:6)])%*%as.vector(beta[[tri]] ))
      
      }}
  }
  # if(bx==0) { ll=lt}
  # log likelihood completes penalty begins;bx=1,only output lt--param
  # when one of the arm is nonparam; then output ll
  if(bx==1) {
    for(tri in 1:ks) {
      if(pr==0) lt=lt-.1*t(beta[[tri]])%*%as.matrix(Zt1)%*%beta[[tri]]
      if(pr==1)  {pgx<-ds;pg= pgx[(1+(tri-1)*np):(tri*np)]
      lt=lt-sum( (beta[[tri]]^2)*pg )}
    }
  }
  return(lt)
}

# Frequentist optimization with optim!
# This verifies that mle is close to true parameters
#First convert to negative log L since optim finds minimum
evf<-function(bet){## bet<-rep(-.1,2*2)
  ans= -evx(bet)
  return(ans)
}

kernel<-function(Z,m){ ##
  N=dim(Z)[1]
  Kmat<-matrix(0,ncol=N,nrow=N)
  for (i in 1:N) {
    for (j in 1:N) { ## i=1;j=2
      if(m=="Gaussian")  Kmat[i,j]<-0.3*exp(-sum((Z[i,]-Z[j,])^2)/(2*0.5^2))+
          0.3*exp(-sum((Z[i,]-Z[j,])^2)/2)+0.3*exp(-sum((Z[i,]-Z[j,])^2)/(2*1.5^2))
      if(m=="Matern") Kmat[i,j]<-exp(-abs(Z[i,]-Z[j,]))
    }
  }
  return(Kmat)
}

kernel3<-function(Z,m){ ##
  N=dim(Z)[1]
  Kmat<-matrix(0,ncol=N,nrow=N)
  for (i in 1:N) {
    for (j in 1:N) { ## i=1;j=2
      if(m=="Gaussian")  Kmat[i,j]<-0.25*exp(-sum((Z[i,]-Z[j,])^2)/(2*0.3^2))+
          0.25*exp(-sum((Z[i,]-Z[j,])^2)/(2*0.5^2))+
          0.25*exp(-sum((Z[i,]-Z[j,])^2)/(2*0.7^2))+
        0.25*exp(-sum((Z[i,]-Z[j,])^2)/(2))
      if(m=="Matern") Kmat[i,j]<-exp(-abs(Z[i,]-Z[j,]))
    }
  }
  return(Kmat)
}
qn<-function(Z,b) { ##i=1
  ##Z<-Z[i,]
  if(b=="bq") {qt<-c(1,Z,Z^2)%*%bq}
  else if(b=="bc") {qt<-c(1,Z,Z^2,Z^3)%*%bc}
  else if(b=="b4") {qt<-c(1,Z,Z^2,Z^3,Z^4)%*%b4}
  else{qt<-c(1,Z)%*%bl}
  return(qt)
}

strr<-function(si){
  if(si=="tre") {k=3
  Q1=matrix(0,k,k)
  Q1[1,2]=Q1[1,3]=1 #[1,4]=1
  }
  if(si=="4st"){
    k=4
    Q1=matrix(0,k,k)
    Q1[1,2]=Q1[1,4]=1; Q1[2,3]=1
  }
  return(Q1)
}



simc<-function(N,tm=3){ 
  k=dim(Q1)[2]
  J=1
  Z<-round(mvrnorm(N, rep(0,J), diag(1,J) ),3)
  Zm<-Z
  
  nt=sum(Q1!=0);
  YT<-list();dta=c();l=0
  for (i in 1:N){ ## i=1
    lp=0
    Q=matrix(0,k,k)
    for(kk in 1:k){##kk=1;jj=2
      for(jj in 1:k){
        if(Q1[kk,jj]!=0)
        {lp=lp+1;Q[kk,jj]=exp(qn(Z=Z[i,],b="bc"))}
      }
    }
    diag(Q)=0
    diag(Q)=-apply(Q,1,sum)
    
    ################### start simulate Y and T ###############
    
    t0<-0
    dt<-y<-c()
    
    ya<-which(apply(Q1,1,max)==0)
    y=y0=1 # same as initial y0;
    dt[1]<-t0 
    while ((t0<tm)) {
      tstar<-rexp(1,-Q[y0,y0])
      weights=Q[y0,]
      weights[y0]=0
      kk=which(Q1[y0,]!=0)
      if (length(kk)==1) {y0=kk}
      else{y0<-sample(kk,1,prob=weights[kk]/sum(weights[kk]))}
      # t0<-t0+tstar
      if (tstar>tm-t0) {l=l+1
      ft<-tm-t0;yf<-tail(y,1);} else{ft<-tstar;yf<-y0}
      t0<-t0+tstar
      s1=tail(y,1);s2=yf
      dty=c(id=i,s1,s2,ft,Z[i,])
      
      y<-c(y,yf);dt<-c(dt,ft)
      dta=rbind(dta,dty)
      if ((y0 %in% ya )|(tstar>tm-t0)) break
    }
  }
  trans=paste(dta[,2],dta[,3],sep="")
  dta=data.frame(dta,trans)
  colnames(dta)[2:6]<-c("s1","s2","tt","Zs","trans")
  beta<-c()
  beta<-c(bq,bl)
  return(list(dta,beta))
}

simq<-function(N,tm=3){ 
  k=dim(Q1)[2]
  J=1
  Z<-round(mvrnorm(N, rep(0,J), diag(1,J) ),3)
  Zm<-Z
  
  nt=sum(Q1!=0);
  YT<-list();dta=c();l=0
  for (i in 1:N){ ## i=1
    lp=0
    Q=matrix(0,k,k)
    for(kk in 1:k){##kk=1;jj=2
      for(jj in 1:k){
        if(Q1[kk,jj]!=0)
        {lp=lp+1;Q[kk,jj]=exp(qn(Z=Z[i,],b="bq"))}
      }
    }
    diag(Q)=0
    diag(Q)=-apply(Q,1,sum)
    
    ################### start simulate Y and T ###############
    
    t0<-0
    dt<-y<-c()
    
    ya<-which(apply(Q1,1,max)==0)
    y=y0=1 # same as initial y0;
    dt[1]<-t0 
    while ((t0<tm)) {
      tstar<-rexp(1,-Q[y0,y0])
      weights=Q[y0,]
      weights[y0]=0
      kk=which(Q1[y0,]!=0)
      if (length(kk)==1) {y0=kk}
      else{y0<-sample(kk,1,prob=weights[kk]/sum(weights[kk]))}
      # t0<-t0+tstar
      if (tstar>tm-t0) {l=l+1
      ft<-tm-t0;yf<-tail(y,1);} else{ft<-tstar;yf<-y0}
      t0<-t0+tstar
      s1=tail(y,1);s2=yf
      dty=c(id=i,s1,s2,ft,Z[i,])
      
      y<-c(y,yf);dt<-c(dt,ft)
      dta=rbind(dta,dty)
      if ((y0 %in% ya )|(tstar>tm-t0)) break
    }
  }
  trans=paste(dta[,2],dta[,3],sep="")
  dta=data.frame(dta,trans)
  colnames(dta)[2:6]<-c("s1","s2","tt","Zs","trans")
  beta<-c()
  beta<-c(bq,bl)
  return(list(dta,beta))
}



simqr<-function(N,tm=3){ 
  k=dim(Q1)[2]
  J=1
  Z<-round(mvrnorm(N, rep(0,J), diag(1,J) ),3)
  Zm<-Z
  
  nt=sum(Q1!=0);
  YT<-list();dta=c();l=0
  for (i in 1:N){ ## i=1
    lp=0
    Q=matrix(0,k,k)
    for(kk in 1:k){##kk=1;jj=2
      for(jj in 1:k){
        if(Q1[kk,jj]!=0)
        {lp=lp+1;Q[kk,jj]=exp(qn(Z=Z[i,],b="b4"))}
      }
    }
    diag(Q)=0
    diag(Q)=-apply(Q,1,sum)
    
    ################### start simulate Y and T ###############
    
    t0<-0
    dt<-y<-c()
    
    ya<-which(apply(Q1,1,max)==0)
    y=y0=1 # same as initial y0;
    dt[1]<-t0 
    while ((t0<tm)) {
      tstar<-rexp(1,-Q[y0,y0])
      weights=Q[y0,]
      weights[y0]=0
      kk=which(Q1[y0,]!=0)
      if (length(kk)==1) {y0=kk}
      else{y0<-sample(kk,1,prob=weights[kk]/sum(weights[kk]))}
      # t0<-t0+tstar
      if (tstar>tm-t0) {l=l+1
      ft<-tm-t0;yf<-tail(y,1);} else{ft<-tstar;yf<-y0}
      t0<-t0+tstar
      s1=tail(y,1);s2=yf
      dty=c(id=i,s1,s2,ft,Z[i,])
      
      y<-c(y,yf);dt<-c(dt,ft)
      dta=rbind(dta,dty)
      if ((y0 %in% ya )|(tstar>tm-t0)) break
    }
  }
  trans=paste(dta[,2],dta[,3],sep="")
  dta=data.frame(dta,trans)
  colnames(dta)[2:6]<-c("s1","s2","tt","Zs","trans")
  beta<-c()
  beta<-c(bq,bl)
  return(list(dta,beta))
}



















