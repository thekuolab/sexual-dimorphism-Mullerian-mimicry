color_Z_pref_auto_female_homo<-function(lambdaL_homo,lambdaL_hete,lambdaL_com1,lambdaL_com2,G,N_com1,N_com2,msys,dominance){
  
  lambdaL_homo=lambdaL_homo
  lambdaL_hete=lambdaL_hete
  lambdaL_com1=lambdaL_com1
  lambdaL_com2=lambdaL_com2
  
  alphaL_homo<-0.5+abs(lambdaL_homo-0.5)
  alphaL_hete<-0.5+abs(lambdaL_hete-0.5)
  alphaL_com1<-0.5+abs(lambdaL_com1-0.5)
  alphaL_com2<-0.5+abs(lambdaL_com2-0.5)
  
  alphaF=0.01
  
  # # Remember to change G based on the nature of dominance between a1 and a2
  # # The lower the G is, the more dissimilar a22/a2 appear from a11/a1 
  # G_a11a12=1
  # G_a11a22=G
  # G_a12a22=G
  
  N_com1=N_com1
  N_com2=N_com2
  
  K=10000
  O=2
  M=0.5
  mu=6e-5
  
  # options are "poly" (polygamy) or "lott" (lottery polygyny)
  # msys="lott"
  msys=msys
  
  # options are "co" (a1a2/b1b2 codominant), "co2" (a1 dominant, b1b2 codominant), "1" (a1b1 dominant), "2" (a1b2 dominant), or "null" (mating prob identical between all phenotypes)
  # dominance="co"
  dominance=dominance
  
  endtime<-100
  dt<-1
  
  time<-seq(0,endtime,by = dt)
  
  df<-data.frame(matrix(777,ncol=24,nrow=endtime))
  
  colnames(df)<-c("A_a11","A_a12","A_a22","A_a1","A_a2","N_a11b11","N_a11b12","N_a11b22","N_a12b11","N_a12b12",
                  "N_a12b22","N_a22b11","N_a22b12","N_a22b22","N_a1b11","N_a1b12","N_a1b22","N_a2b11","N_a2b12","N_a2b22","p_a1","p_a2","p_b1","p_b2")
  
  df[1,]<-c(rep(0.5,5),63,125,63,125,250,125,63,125,63,125,250,125,125,250,125,0.5,0.5,0.5,0.5)
  
  
  if (dominance=="co"){
    
    m_prob<-matrix(c(1,0.5,0,0.5,0.25,0,0,0,0,
                     0.5,0.25,0,1,0.5,0,0.5,0.25,0,
                     0,0,0,0.5,0.25,0,1,0.5,0,
                     0,0.5,1,0,0.25,0.5,0,0,0,
                     0,0.25,0.5,0,0.5,1,0,0.25,0.5,
                     0,0,0,0,0.25,0.5,0,0.5,1),ncol=9,byrow=TRUE)
    
  } else if (dominance=="co2"){
    
    m_prob<-matrix(c(1,(1+G)/2,G,1,(1+G)/2,G,G,G*(1+G)/2,G^2,
                     (1+G)/2,((1+G)/2)^2,G*(1+G)/2,(1+G)/2,((1+G)/2)^2,G*(1+G)/2,(1+G)/2,((1+G)/2)^2,G*(1+G)/2,
                     G,G*(1+G)/2,G^2,G,G*(1+G)/2,G^2,1,(1+G)/2,G,
                     G,(1+G)/2,1,G,(1+G)/2,1,G^2,G*(1+G)/2,G,
                     G*(1+G)/2,((1+G)/2)^2,(1+G)/2,G*(1+G)/2,((1+G)/2)^2,(1+G)/2,G*(1+G)/2,((1+G)/2)^2,(1+G)/2,
                     G^2,G*(1+G)/2,G,G^2,G*(1+G)/2,G,G,(1+G)/2,1),ncol=9,byrow=TRUE)
    
  } else if (dominance=="1") {
    
    m_prob<-matrix(c(1,1,G,1,1,rep(G,4),
                     1,1,G,1,1,G,G,G,G^2,
                     G,G,G^2,G,G,G^2,1,1,G,
                     G,G,1,G,G,G,G^2,G^2,G,
                     G^2,G^2,G,G^2,G^2,G,G,G,1,
                     rep(G,8),1),ncol=9,byrow=TRUE)
    
  } else if (dominance=="2"){
    
    m_prob<-matrix(c(1,G,G,1,G,G,G,G^2,G^2,
                     G,G^2,G^2,G,G^2,G^2,1,G,G,
                     G,G^2,G^2,G,G^2,G^2,1,G,G,
                     G,1,1,G,1,1,G^2,G,G,
                     G^2,G,G,G^2,G,G,G,1,1,
                     G^2,G,G,G^2,G,G,G,1,1),ncol=9,byrow=TRUE)
    
  } else if (dominance=="null"){
    
    m_prob<-matrix(rep(1,54),ncol=9,byrow=TRUE)
    
  }
  
  for (i in 2:endtime){
    
    N_a11<-sum(df[i-1,c(6:8)])
    N_a12<-sum(df[i-1,c(9:11)])
    N_a22<-sum(df[i-1,c(12:14)])
    N_a1<-sum(df[i-1,c(15:17)])
    N_a2<-sum(df[i-1,c(18:20)])
    
    N_b11<-sum(df[i-1,c(6,9,12,15,18)])
    N_b12<-sum(df[i-1,c(7,10,13,16,19)])
    N_b22<-sum(df[i-1,c(8,11,14,17,20)])
    
    
    Nf<-sum(df[i-1,c(6:14)])
    Nm<-sum(df[i-1,c(15:20)])
    Nfocal<-sum(df[i-1,c(6:20)])
    Ntotal<-Nfocal+N_com1+N_com2
    
    e_a11<-N_a11/Ntotal
    e_a12<-N_a12/Ntotal
    e_a22<-N_a22/Ntotal
    e_a1<-N_a1/Ntotal
    e_a2<-N_a2/Ntotal
    
    e_com1<-N_com1/Ntotal
    e_com2<-N_com2/Ntotal
    
    f_a1b11<-df[i-1,]$N_a1b11/Nm
    f_a1b12<-df[i-1,]$N_a1b12/Nm
    f_a1b22<-df[i-1,]$N_a1b22/Nm
    f_a2b11<-df[i-1,]$N_a2b11/Nm
    f_a2b12<-df[i-1,]$N_a2b12/Nm
    f_a2b22<-df[i-1,]$N_a2b22/Nm
    
    dA_a11<-((e_a11+e_a12+e_a1+e_com1)*df[i-1,]$A_a11+G*(e_a22+e_a2+e_com2)*df[i-1,]$A_a22)*(N_com1*alphaL_com1+(N_a11+N_a12)*alphaL_homo+N_a1*alphaL_hete)/(N_com1+N_a11+N_a12+N_a1)*((N_com1*lambdaL_com1+(N_a11+N_a12)*lambdaL_homo+N_a1*lambdaL_hete)/(N_com1+N_a11+N_a12+N_a1)-df[i-1,]$A_a11)+
      ((e_a11+e_a12+e_a1+e_com1)*(1-df[i-1,]$A_a11)+(1-(e_a11+e_a12+e_a1+e_com1)))*alphaF*(0.5-df[i-1,]$A_a11)
    
    # dA_a12<-(e_a12*df[i-1,]$A_a12+G_a11a12*(e_a11+e_a1+e_com)*df[i-1,]$A_a11+G_a12a22*(e_a22+e_a2)*df[i-1,]$A_a22)*alphaL_homo*(lambdaL_homo-df[i-1,]$A_a12)+
    # alphaF*(e_a12*(1-df[i-1,]$A_a12)+(1-e_a12))*(0.5-df[i-1,]$A_a12)
    
    dA_a22<-((e_a22+e_a2+e_com2)*df[i-1,]$A_a22+(1-G)*(e_a11+e_a12+e_a1+e_com1)*df[i-1,]$A_a11)*(N_com2*alphaL_com2+N_a22*alphaL_homo+N_a2*alphaL_hete)/(N_com2+N_a22+N_a2)*((N_com2*lambdaL_com2+N_a22*lambdaL_homo+N_a2*lambdaL_hete)/(N_com2+N_a22+N_a2)-df[i-1,]$A_a22)+
      ((e_com2+e_a22+e_a2)*(1-df[i-1,]$A_a22)+(1-(e_com2+e_a22+e_a2)))*alphaF*(0.5-df[i-1,]$A_a22)
    
    dA_a12<-dA_a11
    
    dA_a1<-dA_a11
    
    dA_a2<-dA_a22
    
    if (msys=="poly") {
      
      msysco<-Nm/(Nm+Nf)
      Ne<-Nm+Nf} else if (msys=="lott") {
        
        msysco<-1
        Ne<-2/3*(Nm+Nf)
        
      }
    
    
    b_a11b11<-(1-Nfocal/K)*msysco*(f_a1b11*df[i-1,]$N_a11b11*m_prob[1,1]*O*M*1+
                                     f_a1b12*df[i-1,]$N_a11b11*m_prob[2,1]*O*M*0.5+
                                     f_a1b11*df[i-1,]$N_a11b12*m_prob[1,2]*O*M*0.5+
                                     f_a1b12*df[i-1,]$N_a11b12*m_prob[2,2]*O*M*0.25+
                                     f_a1b11*df[i-1,]$N_a12b11*m_prob[1,4]*O*M*0.5+
                                     f_a1b12*df[i-1,]$N_a12b11*m_prob[2,4]*O*M*0.5*0.5+
                                     f_a1b11*df[i-1,]$N_a12b12*m_prob[1,5]*O*M*0.5*0.5+
                                     f_a1b12*df[i-1,]$N_a12b12*m_prob[2,5]*O*M*0.5*0.25)
    
    b_a11b12<-(1-Nfocal/K)*msysco*(f_a1b12*df[i-1,]$N_a11b11*m_prob[2,1]*O*M*0.5+
                                     f_a1b11*df[i-1,]$N_a11b12*m_prob[1,2]*O*M*0.5+
                                     f_a1b12*df[i-1,]$N_a11b12*m_prob[2,2]*O*M*0.5+
                                     f_a1b12*df[i-1,]$N_a12b11*m_prob[2,4]*O*M*0.5*0.5+
                                     f_a1b22*df[i-1,]$N_a12b11*m_prob[3,4]*O*M*0.5*1+
                                     f_a1b11*df[i-1,]$N_a12b12*m_prob[1,5]*O*M*0.5*0.5+
                                     f_a1b12*df[i-1,]$N_a12b12*m_prob[2,5]*O*M*0.5*0.5+
                                     f_a1b22*df[i-1,]$N_a12b12*m_prob[3,5]*O*M*0.5*0.5+
                                     f_a1b22*df[i-1,]$N_a11b11*m_prob[3,1]*O*M*1*1+
                                     f_a1b22*df[i-1,]$N_a11b12*m_prob[3,2]*O*M*0.5+
                                     f_a1b11*df[i-1,]$N_a11b22*m_prob[1,3]*O*M*1+
                                     f_a1b12*df[i-1,]$N_a11b22*m_prob[2,3]*O*M*0.5+
                                     f_a1b11*df[i-1,]$N_a12b22*m_prob[1,6]*O*M*0.5*1+
                                     f_a1b12*df[i-1,]$N_a12b22*m_prob[2,6]*O*M*0.5*0.5)
    
    b_a11b22<-(1-Nfocal/K)*msysco*(f_a1b12*df[i-1,]$N_a11b12*m_prob[2,2]*O*M*1*0.25+
                                     f_a1b22*df[i-1,]$N_a11b12*m_prob[3,2]*O*M*1*0.5+
                                     f_a1b12*df[i-1,]$N_a11b22*m_prob[2,3]*O*M*0.5+
                                     f_a1b22*df[i-1,]$N_a11b22*m_prob[3,3]*O*M*1+
                                     f_a1b12*df[i-1,]$N_a12b12*m_prob[2,5]*O*M*0.5*0.25+
                                     f_a1b22*df[i-1,]$N_a12b12*m_prob[3,5]*0.5*0.5+
                                     f_a1b12*df[i-1,]$N_a12b22*m_prob[2,6]*O*M*0.5*0.5+
                                     f_a1b22*df[i-1,]$N_a12b22*m_prob[3,6]*O*M*0.5*1)
    
    b_a12b11<-(1-Nfocal/K)*msysco*(f_a2b11*df[i-1,]$N_a11b11*m_prob[4,1]*O*M*1*1+
                                     f_a2b12*df[i-1,]$N_a11b11*m_prob[5,1]*O*M*1*0.5+
                                     f_a2b11*df[i-1,]$N_a11b12*m_prob[4,2]*O*M*1*0.5+
                                     f_a2b12*df[i-1,]$N_a11b12*m_prob[5,2]*O*M*1*0.25+
                                     f_a1b11*df[i-1,]$N_a12b11*m_prob[1,4]*O*M*0.5*1+
                                     f_a1b12*df[i-1,]$N_a12b12*m_prob[2,4]*O*M*0.5*0.25+
                                     f_a2b11*df[i-1,]$N_a12b11*m_prob[4,4]*O*M*0.5*1+
                                     f_a2b12*df[i-1,]$N_a12b11*m_prob[5,4]*O*M*0.5*0.5+
                                     f_a1b11*df[i-1,]$N_a12b12*m_prob[1,5]*O*M*0.5*0.5+
                                     f_a1b12*df[i-1,]$N_a12b12*m_prob[2,5]*O*M*0.5*0.25+
                                     f_a2b11*df[i-1,]$N_a12b12*m_prob[4,5]*O*M*0.5*0.5+
                                     f_a2b12*df[i-1,]$N_a12b12*m_prob[5,5]*O*M*0.5*0.25+
                                     f_a1b11*df[i-1,]$N_a22b11*m_prob[1,7]*O*M*1*1+
                                     f_a1b12*df[i-1,]$N_a22b11*m_prob[2,7]*O*M*1*0.5+
                                     f_a1b11*df[i-1,]$N_a22b12*m_prob[1,8]*O*M*1*0.5+
                                     f_a1b12*df[i-1,]$N_a22b12*m_prob[2,8]*O*M*1*0.25)
    
    b_a12b12<-(1-Nfocal/K)*msysco*(f_a2b12*df[i-1,]$N_a11b11*m_prob[5,1]*O*M*1*0.5+
                                     f_a2b22*df[i-1,]$N_a11b11*m_prob[6,1]*O*M*1*1+
                                     f_a2b11*df[i-1,]$N_a11b12*m_prob[4,2]*O*M*1*0.5+
                                     f_a2b12*df[i-1,]$N_a11b12*m_prob[5,2]*O*M*1*0.5+
                                     f_a2b22*df[i-1,]$N_a11b12*m_prob[6,2]*O*M*1*0.5+
                                     f_a2b11*df[i-1,]$N_a11b22*m_prob[4,3]*O*M*1*1+
                                     f_a2b12*df[i-1,]$N_a11b22*m_prob[5,3]*O*M*1*0.5+
                                     f_a1b12*df[i-1,]$N_a12b11*m_prob[2,4]*O*M*0.5*0.5+
                                     f_a1b22*df[i-1,]$N_a12b11*m_prob[3,4]*O*M*0.5*1+
                                     f_a2b12*df[i-1,]$N_a12b11*m_prob[5,4]*O*M*0.5*0.5+
                                     f_a2b22*df[i-1,]$N_a12b11*m_prob[6,4]*O*M*0.5*1+
                                     f_a1b11*df[i-1,]$N_a12b12*m_prob[1,5]*O*M*0.5*0.5+
                                     f_a1b12*df[i-1,]$N_a12b12*m_prob[2,5]*O*M*0.5*0.5+
                                     f_a1b22*df[i-1,]$N_a12b12*m_prob[3,5]*O*M*0.5*0.5+
                                     f_a2b11*df[i-1,]$N_a12b12*m_prob[4,5]*O*M*0.5*0.5+
                                     f_a2b12*df[i-1,]$N_a12b12*m_prob[5,5]*O*M*0.5*0.5+
                                     f_a2b22*df[i-1,]$N_a12b12*m_prob[6,5]*O*M*0.5*0.5+
                                     f_a1b11*df[i-1,]$N_a12b22*m_prob[1,6]*O*M*0.5*1+
                                     f_a1b12*df[i-1,]$N_a12b22*m_prob[2,6]*O*M*0.5*0.5+
                                     f_a2b11*df[i-1,]$N_a12b22*m_prob[4,6]*O*M*0.5*1+
                                     f_a2b12*df[i-1,]$N_a12b22*m_prob[5,6]*O*M*0.5*0.5+
                                     f_a1b12*df[i-1,]$N_a22b11*m_prob[2,7]*O*M*1*0.5+
                                     f_a1b22*df[i-1,]$N_a22b11*m_prob[3,7]*O*M*1*1+
                                     f_a1b11*df[i-1,]$N_a22b12*m_prob[1,8]*O*M*1*0.5+
                                     f_a1b12*df[i-1,]$N_a22b12*m_prob[2,8]*O*M*1*0.5+
                                     f_a1b22*df[i-1,]$N_a22b12*m_prob[3,8]*O*M*1*0.5+
                                     f_a1b11*df[i-1,]$N_a22b22*m_prob[1,9]*O*M*1+
                                     f_a1b12*df[i-1,]$N_a22b22*m_prob[2,9]*O*M*1*0.5)
    
    b_a12b22<-(1-Nfocal/K)*msysco*(f_a2b12*df[i-1,]$N_a11b12*m_prob[5,2]*O*M*1*0.25+
                                     f_a2b22*df[i-1,]$N_a11b12*m_prob[6,2]*O*M*1*0.5+
                                     f_a2b12*df[i-1,]$N_a11b22*m_prob[5,3]*O*M*1*0.5+
                                     f_a2b22*df[i-1,]$N_a11b22*m_prob[6,3]*O*M*1+
                                     f_a1b12*df[i-1,]$N_a12b12*m_prob[2,5]*O*M*0.5*0.25+
                                     f_a1b22*df[i-1,]$N_a12b12*m_prob[3,5]*O*M*0.5*0.5+
                                     f_a2b12*df[i-1,]$N_a12b12*m_prob[5,5]*O*M*0.5*0.25+
                                     f_a2b22*df[i-1,]$N_a12b12*m_prob[6,5]*O*M*0.5*0.5+
                                     f_a1b12*df[i-1,]$N_a12b22*m_prob[2,6]*O*M*0.5*0.5+
                                     f_a1b22*df[i-1,]$N_a12b22*m_prob[3,6]*O*M*0.5*1+
                                     f_a2b12*df[i-1,]$N_a12b22*m_prob[5,6]*O*M*0.5*0.5+
                                     f_a2b22*df[i-1,]$N_a12b22*m_prob[6,6]*O*M*0.5*1+
                                     f_a1b12*df[i-1,]$N_a22b12*m_prob[2,8]*O*M*1*0.25+
                                     f_a1b22*df[i-1,]$N_a22b12*m_prob[3,8]*O*M*1*0.5+
                                     f_a1b12*df[i-1,]$N_a22b22*m_prob[2,9]*O*M*1*0.5+
                                     f_a1b22*df[i-1,]$N_a22b22*m_prob[3,9]*O*M*1)
    
    b_a22b11<-(1-Nfocal/K)*msysco*(f_a2b11*df[i-1,]$N_a12b11*m_prob[4,4]*O*M*0.5*1+
                                     f_a2b12*df[i-1,]$N_a12b11*m_prob[5,4]*O*M*0.5*0.5+
                                     f_a2b11*df[i-1,]$N_a12b12*m_prob[4,5]*O*M*0.5*0.5+
                                     f_a2b12*df[i-1,]$N_a12b12*m_prob[5,5]*O*M*0.5*0.25+
                                     f_a2b11*df[i-1,]$N_a22b11*m_prob[4,7]*O*M*1+
                                     f_a2b12*df[i-1,]$N_a22b11*m_prob[5,7]*O*M*1*0.5+
                                     f_a2b11*df[i-1,]$N_a22b12*m_prob[4,8]*O*M*1*0.5+
                                     f_a2b12*df[i-1,]$N_a22b12*m_prob[5,8]*O*M*1*0.25)
    
    b_a22b12<-(1-Nfocal/K)*msysco*(f_a2b12*df[i-1,]$N_a12b11*m_prob[5,4]*O*M*0.5*0.5+
                                     f_a2b22*df[i-1,]$N_a12b11*m_prob[6,4]*O*M*0.5*1+
                                     f_a2b11*df[i-1,]$N_a12b12*m_prob[4,5]*O*M*0.5*0.5+
                                     f_a2b12*df[i-1,]$N_a12b12*m_prob[5,5]*O*M*0.5*0.5+
                                     f_a2b22*df[i-1,]$N_a12b12*m_prob[6,5]*O*M*0.5*0.5+
                                     f_a2b11*df[i-1,]$N_a12b22*m_prob[4,6]*O*M*0.5*1+
                                     f_a2b12*df[i-1,]$N_a12b22*m_prob[5,6]*O*M*0.5*0.5+
                                     f_a2b12*df[i-1,]$N_a22b11*m_prob[5,7]*O*M*1*0.5+
                                     f_a2b22*df[i-1,]$N_a22b11*m_prob[6,7]*O*M*1+
                                     f_a2b11*df[i-1,]$N_a22b12*m_prob[4,8]*O*M*1*0.5+
                                     f_a2b12*df[i-1,]$N_a22b12*m_prob[5,8]*O*M*1*0.5+
                                     f_a2b22*df[i-1,]$N_a22b12*m_prob[6,8]*O*M*1*0.5+
                                     f_a2b11*df[i-1,]$N_a22b22*m_prob[4,9]*O*M*1+
                                     f_a2b12*df[i-1,]$N_a22b22*m_prob[5,9]*O*M*1*0.5)
    
    b_a22b22<-(1-Nfocal/K)*msysco*(f_a2b12*df[i-1,]$N_a12b12*m_prob[5,5]*O*M*0.5*0.25+
                                     f_a2b22*df[i-1,]$N_a12b12*m_prob[6,5]*O*M*0.5*0.5+
                                     f_a2b12*df[i-1,]$N_a12b22*m_prob[5,6]*O*M*0.5*0.5+
                                     f_a2b22*df[i-1,]$N_a12b22*m_prob[6,6]*O*M*0.5+
                                     f_a2b12*df[i-1,]$N_a22b12*m_prob[5,8]*O*M*1*0.25+
                                     f_a2b22*df[i-1,]$N_a22b12*m_prob[6,8]*O*M*1*0.5+
                                     f_a2b12*df[i-1,]$N_a22b22*m_prob[5,9]*O*M*1*0.5+
                                     f_a2b22*df[i-1,]$N_a22b22*m_prob[6,9]*O*M*1)
    
    b_a1b11<-(1-Nfocal/K)*msysco*(f_a1b11*df[i-1,]$N_a11b11*m_prob[1,1]*O*(1-M)*1+
                                    f_a1b12*df[i-1,]$N_a11b11*m_prob[2,1]*O*(1-M)*0.5+
                                    f_a1b11*df[i-1,]$N_a11b12*m_prob[1,2]*O*(1-M)*0.5+
                                    f_a1b12*df[i-1,]$N_a11b12*m_prob[2,2]*O*(1-M)*0.25+
                                    f_a1b11*df[i-1,]$N_a12b11*m_prob[1,4]*O*(1-M)*0.5+
                                    f_a1b12*df[i-1,]$N_a12b11*m_prob[2,4]*O*(1-M)*0.5*0.5+
                                    f_a1b11*df[i-1,]$N_a12b12*m_prob[1,5]*O*(1-M)*0.5*0.5+
                                    f_a1b12*df[i-1,]$N_a12b12*m_prob[2,5]*O*(1-M)*0.5*0.25+
                                    f_a2b11*df[i-1,]$N_a11b11*m_prob[4,1]*O*(1-M)*1+
                                    f_a2b12*df[i-1,]$N_a11b11*m_prob[5,1]*O*(1-M)*0.5+
                                    f_a2b11*df[i-1,]$N_a11b12*m_prob[4,2]*O*(1-M)*0.5+
                                    f_a2b12*df[i-1,]$N_a11b12*m_prob[5,2]*O*(1-M)*0.25+
                                    f_a2b11*df[i-1,]$N_a12b11*m_prob[4,4]*O*(1-M)*0.5+
                                    f_a2b12*df[i-1,]$N_a12b11*m_prob[5,4]*O*(1-M)*0.5*0.5+
                                    f_a2b11*df[i-1,]$N_a12b12*m_prob[4,5]*O*(1-M)*0.5*0.5+
                                    f_a2b12*df[i-1,]$N_a12b12*m_prob[5,5]*O*(1-M)*0.5*0.25)
    
    b_a1b12<-(1-Nfocal/K)*msysco*(f_a1b12*df[i-1,]$N_a11b11*m_prob[2,1]*O*(1-M)*0.5+
                                    f_a1b11*df[i-1,]$N_a11b12*m_prob[1,2]*O*(1-M)*0.5+
                                    f_a1b12*df[i-1,]$N_a11b12*m_prob[2,2]*O*(1-M)*0.5+
                                    f_a1b12*df[i-1,]$N_a12b11*m_prob[2,4]*O*(1-M)*0.5*0.5+
                                    f_a1b22*df[i-1,]$N_a12b11*m_prob[3,4]*O*(1-M)*0.5*1+
                                    f_a1b11*df[i-1,]$N_a12b12*m_prob[1,5]*O*(1-M)*0.5*0.5+
                                    f_a1b12*df[i-1,]$N_a12b12*m_prob[2,5]*O*(1-M)*0.5*0.5+
                                    f_a1b22*df[i-1,]$N_a12b12*m_prob[3,5]*O*(1-M)*0.5*0.5+
                                    f_a1b22*df[i-1,]$N_a11b11*m_prob[3,1]*O*(1-M)*1*1+
                                    f_a1b22*df[i-1,]$N_a11b12*m_prob[3,2]*O*(1-M)*0.5+
                                    f_a1b11*df[i-1,]$N_a11b22*m_prob[1,3]*O*(1-M)*1+
                                    f_a1b12*df[i-1,]$N_a11b22*m_prob[2,3]*O*(1-M)*0.5+
                                    f_a1b11*df[i-1,]$N_a12b22*m_prob[1,6]*O*(1-M)*0.5*1+
                                    f_a1b12*df[i-1,]$N_a12b22*m_prob[2,6]*O*(1-M)*0.5*0.5+
                                    f_a2b12*df[i-1,]$N_a11b11*m_prob[5,1]*O*(1-M)*0.5+
                                    f_a2b11*df[i-1,]$N_a11b12*m_prob[4,2]*O*(1-M)*0.5+
                                    f_a2b12*df[i-1,]$N_a11b12*m_prob[5,2]*O*(1-M)*0.5+
                                    f_a2b12*df[i-1,]$N_a12b11*m_prob[5,4]*O*(1-M)*0.5*0.5+
                                    f_a2b22*df[i-1,]$N_a12b11*m_prob[6,4]*O*(1-M)*0.5*1+
                                    f_a2b11*df[i-1,]$N_a12b12*m_prob[4,5]*O*(1-M)*0.5*0.5+
                                    f_a2b12*df[i-1,]$N_a12b12*m_prob[5,5]*O*(1-M)*0.5*0.5+
                                    f_a2b22*df[i-1,]$N_a12b12*m_prob[6,5]*O*(1-M)*0.5*0.5+
                                    f_a2b22*df[i-1,]$N_a11b11*m_prob[6,1]*O*(1-M)*1*1+
                                    f_a2b22*df[i-1,]$N_a11b12*m_prob[6,2]*O*(1-M)*0.5+
                                    f_a2b11*df[i-1,]$N_a11b22*m_prob[4,3]*O*(1-M)*1+
                                    f_a2b12*df[i-1,]$N_a11b22*m_prob[5,3]*O*(1-M)*0.5+
                                    f_a2b11*df[i-1,]$N_a12b22*m_prob[4,6]*O*(1-M)*0.5*1+
                                    f_a2b12*df[i-1,]$N_a12b22*m_prob[5,6]*O*(1-M)*0.5*0.5)
    
    b_a1b22<-(1-Nfocal/K)*msysco*(f_a1b12*df[i-1,]$N_a11b12*m_prob[2,2]*O*(1-M)*1*0.25+
                                    f_a1b22*df[i-1,]$N_a11b12*m_prob[3,2]*O*(1-M)*1*0.5+
                                    f_a1b12*df[i-1,]$N_a11b22*m_prob[2,3]*O*(1-M)*0.5+
                                    f_a1b22*df[i-1,]$N_a11b22*m_prob[3,3]*O*(1-M)*1+
                                    f_a1b12*df[i-1,]$N_a12b12*m_prob[2,5]*O*(1-M)*0.5*0.25+
                                    f_a1b22*df[i-1,]$N_a12b12*m_prob[3,5]*0.5*0.5+
                                    f_a1b12*df[i-1,]$N_a12b22*m_prob[2,6]*O*(1-M)*0.5*0.5+
                                    f_a1b22*df[i-1,]$N_a12b22*m_prob[3,6]*O*(1-M)*0.5*1+
                                    f_a2b12*df[i-1,]$N_a11b12*m_prob[5,2]*O*(1-M)*1*0.25+
                                    f_a2b22*df[i-1,]$N_a11b12*m_prob[6,2]*O*(1-M)*1*0.5+
                                    f_a2b12*df[i-1,]$N_a11b22*m_prob[5,3]*O*(1-M)*0.5+
                                    f_a2b22*df[i-1,]$N_a11b22*m_prob[6,3]*O*(1-M)*1+
                                    f_a2b12*df[i-1,]$N_a12b12*m_prob[5,5]*O*(1-M)*0.5*0.25+
                                    f_a2b22*df[i-1,]$N_a12b12*m_prob[6,5]*0.5*0.5+
                                    f_a2b12*df[i-1,]$N_a12b22*m_prob[5,6]*O*(1-M)*0.5*0.5+
                                    f_a2b22*df[i-1,]$N_a12b22*m_prob[6,6]*O*(1-M)*0.5*1)
    
    b_a2b11<-(1-Nfocal/K)*msysco*(f_a2b11*df[i-1,]$N_a12b11*m_prob[4,4]*O*(1-M)*0.5*1+
                                    f_a2b12*df[i-1,]$N_a12b11*m_prob[5,4]*O*(1-M)*0.5*0.5+
                                    f_a2b11*df[i-1,]$N_a12b12*m_prob[4,5]*O*(1-M)*0.5*0.5+
                                    f_a2b12*df[i-1,]$N_a12b12*m_prob[5,5]*O*(1-M)*0.5*0.25+
                                    f_a2b11*df[i-1,]$N_a22b11*m_prob[4,7]*O*(1-M)*1+
                                    f_a2b12*df[i-1,]$N_a22b11*m_prob[5,7]*O*(1-M)*1*0.5+
                                    f_a2b11*df[i-1,]$N_a22b12*m_prob[4,8]*O*(1-M)*1*0.5+
                                    f_a2b12*df[i-1,]$N_a22b12*m_prob[5,8]*O*(1-M)*1*0.25+
                                    f_a1b11*df[i-1,]$N_a12b11*m_prob[1,4]*O*(1-M)*0.5*1+
                                    f_a1b12*df[i-1,]$N_a12b11*m_prob[2,4]*O*(1-M)*0.5*0.5+
                                    f_a1b11*df[i-1,]$N_a12b12*m_prob[1,5]*O*(1-M)*0.5*0.5+
                                    f_a1b12*df[i-1,]$N_a12b12*m_prob[2,5]*O*(1-M)*0.5*0.25+
                                    f_a1b11*df[i-1,]$N_a22b11*m_prob[1,7]*O*(1-M)*1+
                                    f_a1b12*df[i-1,]$N_a22b11*m_prob[2,7]*O*(1-M)*1*0.5+
                                    f_a1b11*df[i-1,]$N_a22b12*m_prob[1,8]*O*(1-M)*1*0.5+
                                    f_a1b12*df[i-1,]$N_a22b12*m_prob[2,8]*O*(1-M)*1*0.25)
    
    b_a2b12<-(1-Nfocal/K)*msysco*(f_a2b12*df[i-1,]$N_a12b11*m_prob[5,4]*O*(1-M)*0.5*0.5+
                                    f_a2b22*df[i-1,]$N_a12b11*m_prob[6,4]*O*(1-M)*0.5*1+
                                    f_a2b11*df[i-1,]$N_a12b12*m_prob[4,5]*O*(1-M)*0.5*0.5+
                                    f_a2b12*df[i-1,]$N_a12b12*m_prob[5,5]*O*(1-M)*0.5*0.5+
                                    f_a2b22*df[i-1,]$N_a12b12*m_prob[6,5]*O*(1-M)*0.5*0.5+
                                    f_a2b11*df[i-1,]$N_a12b22*m_prob[4,6]*O*(1-M)*0.5*1+
                                    f_a2b12*df[i-1,]$N_a12b22*m_prob[5,6]*O*(1-M)*0.5*0.5+
                                    f_a2b12*df[i-1,]$N_a22b11*m_prob[5,7]*O*(1-M)*1*0.5+
                                    f_a2b22*df[i-1,]$N_a22b11*m_prob[6,7]*O*(1-M)*1+
                                    f_a2b11*df[i-1,]$N_a22b12*m_prob[4,8]*O*(1-M)*1*0.5+
                                    f_a2b12*df[i-1,]$N_a22b12*m_prob[5,8]*O*(1-M)*1*0.5+
                                    f_a2b22*df[i-1,]$N_a22b12*m_prob[6,8]*O*(1-M)*1*0.5+
                                    f_a2b11*df[i-1,]$N_a22b22*m_prob[4,9]*O*(1-M)*1+
                                    f_a2b12*df[i-1,]$N_a22b22*m_prob[5,9]*O*(1-M)*1*0.5+
                                    f_a1b12*df[i-1,]$N_a12b11*m_prob[2,4]*O*(1-M)*0.5*0.5+
                                    f_a1b22*df[i-1,]$N_a12b11*m_prob[3,4]*O*(1-M)*0.5*1+
                                    f_a1b11*df[i-1,]$N_a12b12*m_prob[1,5]*O*(1-M)*0.5*0.5+
                                    f_a1b12*df[i-1,]$N_a12b12*m_prob[2,5]*O*(1-M)*0.5*0.5+
                                    f_a1b22*df[i-1,]$N_a12b12*m_prob[3,5]*O*(1-M)*0.5*0.5+
                                    f_a1b11*df[i-1,]$N_a12b22*m_prob[1,6]*O*(1-M)*0.5*1+
                                    f_a1b12*df[i-1,]$N_a12b22*m_prob[2,6]*O*(1-M)*0.5*0.5+
                                    f_a1b12*df[i-1,]$N_a22b11*m_prob[2,7]*O*(1-M)*1*0.5+
                                    f_a1b22*df[i-1,]$N_a22b11*m_prob[3,7]*O*(1-M)*1+
                                    f_a1b11*df[i-1,]$N_a22b12*m_prob[1,8]*O*(1-M)*1*0.5+
                                    f_a1b12*df[i-1,]$N_a22b12*m_prob[2,8]*O*(1-M)*1*0.5+
                                    f_a1b22*df[i-1,]$N_a22b12*m_prob[3,8]*O*(1-M)*1*0.5+
                                    f_a1b11*df[i-1,]$N_a22b22*m_prob[1,9]*O*(1-M)*1+
                                    f_a1b12*df[i-1,]$N_a22b22*m_prob[2,9]*O*(1-M)*1*0.5)
    
    b_a2b22<-(1-Nfocal/K)*msysco*(f_a2b12*df[i-1,]$N_a12b12*m_prob[5,5]*O*(1-M)*0.5*0.25+
                                    f_a2b22*df[i-1,]$N_a12b12*m_prob[6,5]*O*(1-M)*0.5*0.5+
                                    f_a2b12*df[i-1,]$N_a12b22*m_prob[5,6]*O*(1-M)*0.5*0.5+
                                    f_a2b22*df[i-1,]$N_a12b22*m_prob[6,6]*O*(1-M)*0.5*1+
                                    f_a2b12*df[i-1,]$N_a22b12*m_prob[5,8]*O*(1-M)*1*0.25+
                                    f_a2b22*df[i-1,]$N_a22b12*m_prob[6,8]*O*(1-M)*1*0.5+
                                    f_a2b12*df[i-1,]$N_a22b22*m_prob[5,9]*O*(1-M)*1*0.5+
                                    f_a2b22*df[i-1,]$N_a22b22*m_prob[6,9]*O*(1-M)*1*1+
                                    f_a1b12*df[i-1,]$N_a12b12*m_prob[2,5]*O*(1-M)*0.5*0.25+
                                    f_a1b22*df[i-1,]$N_a12b12*m_prob[3,5]*O*(1-M)*0.5*0.5+
                                    f_a1b12*df[i-1,]$N_a12b22*m_prob[2,6]*O*(1-M)*0.5*0.5+
                                    f_a1b22*df[i-1,]$N_a12b22*m_prob[3,6]*O*(1-M)*0.5*1+
                                    f_a1b12*df[i-1,]$N_a22b12*m_prob[2,8]*O*(1-M)*1*0.25+
                                    f_a1b22*df[i-1,]$N_a22b12*m_prob[3,8]*O*(1-M)*1*0.5+
                                    f_a1b12*df[i-1,]$N_a22b22*m_prob[2,9]*O*(1-M)*1*0.5+
                                    f_a1b22*df[i-1,]$N_a22b22*m_prob[3,9]*O*(1-M)*1*1)
    
    b_expected<-c(b_a11b11,b_a11b12,b_a11b22,b_a12b11,b_a12b12,b_a12b22,b_a22b11,b_a22b12,b_a22b22,
                  b_a1b11,b_a1b12,b_a1b22,b_a2b11,b_a2b12,b_a2b22)
    
    prob_genotypes<-b_expected/sum(b_expected)
    
    drift_sample<-rmultinom(n = 1,size = round(Ne),prob = prob_genotypes)
    
    b_drift<-drift_sample*(sum(b_expected)/round(Ne))
    
    # N_a11b11: Losses from a1->a2 (2 alleles) and b1->b2 (2 alleles)
    mut_a11b11 <- mu * df[i-1,]$N_a12b11 + mu * df[i-1,]$N_a11b12 - 4 * mu * df[i-1,]$N_a11b11
    # N_a11b12: Gains from b11 and b22; losses from a1->a2 and b12->b11/b22
    mut_a11b12 <- mu * df[i-1,]$N_a12b12 + 2 * mu * df[i-1,]$N_a11b11 + 2 * mu * df[i-1,]$N_a11b22 - 4 * mu * df[i-1,]$N_a11b12
    # N_a11b22: Gains from a12b22 and a11b12; losses from a1->a2 and b2->b1
    mut_a11b22 <- mu * df[i-1,]$N_a12b22 + mu * df[i-1,]$N_a11b12 - 4 * mu * df[i-1,]$N_a11b22
    
    # N_a12b11: Gains from a11, a22, and b12
    mut_a12b11 <- 2 * mu * df[i-1,]$N_a11b11 + 2 * mu * df[i-1,]$N_a22b11 + mu * df[i-1,]$N_a12b12 - 4 * mu * df[i-1,]$N_a12b11
    # N_a12b12: Center genotype, receives single-step mutations from 4 adjacent states
    mut_a12b12 <- 2 * mu * df[i-1,]$N_a11b12 + 2 * mu * df[i-1,]$N_a22b12 + 2 * mu * df[i-1,]$N_a12b11 + 2 * mu * df[i-1,]$N_a12b22 - 4 * mu * df[i-1,]$N_a12b12
    # N_a12b22: Gains from a11, a22, and b12
    mut_a12b22 <- 2 * mu * df[i-1,]$N_a11b22 + 2 * mu * df[i-1,]$N_a22b22 + mu * df[i-1,]$N_a12b12 - 4 * mu * df[i-1,]$N_a12b2
    
    # N_a22b11: Gains from a12b11 and a22b12
    mut_a22b11 <- mu * df[i-1,]$N_a12b11 + mu * df[i-1,]$N_a22b12 - 4 * mu * df[i-1,]$N_a22b11
    # N_a22b12: Gains from a12b12, a22b11, and a22b22
    mut_a22b12 <- mu * df[i-1,]$N_a12b12 + 2 * mu * df[i-1,]$N_a22b11 + 2 * mu * df[i-1,]$N_a22b22 - 4 * mu * df[i-1,]$N_a22b12
    # N_a22b22: Gains from a12b22 and a22b12
    mut_a22b22 <- mu * df[i-1,]$N_a12b22 + mu * df[i-1,]$N_a22b12 - 4 * mu * df[i-1,]$N_a22b22
    
    # N_a1b11: Gains from a2b11 and a1b12
    mut_a1b11 <- mu * df[i-1,]$N_a2b11 + mu * df[i-1,]$N_a1b12 - 3 * mu * df[i-1,]$N_a1b11
    # N_a1b12: Gains from a2b12, a1b11, and a1b22
    mut_a1b12 <- mu * df[i-1,]$N_a2b12 + 2 * mu * df[i-1,]$N_a1b11 + 2 * mu * df[i-1,]$N_a1b22 - 3 * mu * df[i-1,]$N_a1b12
    # N_a1b22: Gains from a2b22 and a1b12
    mut_a1b22 <- mu * df[i-1,]$N_a2b22 + mu * df[i-1,]$N_a1b12 - 3 * mu * df[i-1,]$N_a1b22
    
    # N_a2b11: Gains from a1b11 and a2b12
    mut_a2b11 <- mu * df[i-1,]$N_a1b11 + mu * df[i-1,]$N_a2b12 - 3 * mu * df[i-1,]$N_a2b11
    # N_a2b12: Gains from a1b12, a2b11, and a2b22
    mut_a2b12 <- mu * df[i-1,]$N_a1b12 + 2 * mu * df[i-1,]$N_a2b11 + 2 * mu * df[i-1,]$N_a2b22 - 3 * mu * df[i-1,]$N_a2b12
    # N_a2b22: Gains from a1b22 and a2b12
    mut_a2b22 <- mu * df[i-1,]$N_a1b22 + mu * df[i-1,]$N_a2b12 - 3 * mu * df[i-1,]$N_a2b22
    
    dN_a11b11<--df[i-1,]$N_a11b11*df[i-1,]$A_a11+
      b_drift[1]+mut_a11b11
    
    dN_a11b12<--df[i-1,]$N_a11b12*df[i-1,]$A_a11+
      b_drift[2]+mut_a11b12
    
    dN_a11b22<--df[i-1,]$N_a11b22*df[i-1,]$A_a11+
      b_drift[3]+mut_a11b22
    
    dN_a12b11<--df[i-1,]$N_a12b11*df[i-1,]$A_a12+
      b_drift[4]+mut_a12b11
    
    dN_a12b12<--df[i-1,]$N_a12b12*df[i-1,]$A_a12+
      b_drift[5]+mut_a12b12
    
    dN_a12b22<--df[i-1,]$N_a12b22*df[i-1,]$A_a12+
      b_drift[6]+mut_a12b22
    
    dN_a22b11<--df[i-1,]$N_a22b11*df[i-1,]$A_a22+
      b_drift[7]+mut_a22b11
    
    dN_a22b12<--df[i-1,]$N_a22b12*df[i-1,]$A_a22+
      b_drift[8]+mut_a22b12
    
    dN_a22b22<--df[i-1,]$N_a22b22*df[i-1,]$A_a22+
      b_drift[9]+mut_a22b22
    
    dN_a1b11<--df[i-1,]$N_a1b11*df[i-1,]$A_a1+
      b_drift[10]+mut_a1b11
    
    dN_a1b12<--df[i-1,]$N_a1b12*df[i-1,]$A_a1+
      b_drift[11]+mut_a1b12
    
    dN_a1b22<--df[i-1,]$N_a1b22*df[i-1,]$A_a1+
      b_drift[12]+mut_a1b22
    
    dN_a2b11<--df[i-1,]$N_a2b11*df[i-1,]$A_a2+
      b_drift[13]+mut_a2b11
    
    dN_a2b12<--df[i-1,]$N_a2b12*df[i-1,]$A_a2+
      b_drift[14]+mut_a2b12
    
    dN_a2b22<--df[i-1,]$N_a2b22*df[i-1,]$A_a2+
      b_drift[15]+mut_a2b22
    
    df[i,]$A_a11<-df[i-1,]$A_a11+dA_a11
    df[i,]$A_a12<-df[i-1,]$A_a12+dA_a12
    df[i,]$A_a22<-df[i-1,]$A_a22+dA_a22
    df[i,]$A_a1<-df[i-1,]$A_a1+dA_a1
    df[i,]$A_a2<-df[i-1,]$A_a2+dA_a2
    
    df[i,]$N_a11b11<-df[i-1,]$N_a11b11+dN_a11b11
    df[i,]$N_a11b12<-df[i-1,]$N_a11b12+dN_a11b12
    df[i,]$N_a11b22<-df[i-1,]$N_a11b22+dN_a11b22
    df[i,]$N_a12b11<-df[i-1,]$N_a12b11+dN_a12b11
    df[i,]$N_a12b12<-df[i-1,]$N_a12b12+dN_a12b12
    df[i,]$N_a12b22<-df[i-1,]$N_a12b22+dN_a12b22
    df[i,]$N_a22b11<-df[i-1,]$N_a22b11+dN_a22b11
    df[i,]$N_a22b12<-df[i-1,]$N_a22b12+dN_a22b12
    df[i,]$N_a22b22<-df[i-1,]$N_a22b22+dN_a22b22
    
    df[i,]$N_a1b11<-df[i-1,]$N_a1b11+dN_a1b11
    df[i,]$N_a1b12<-df[i-1,]$N_a1b12+dN_a1b12
    df[i,]$N_a1b22<-df[i-1,]$N_a1b22+dN_a1b22
    df[i,]$N_a2b11<-df[i-1,]$N_a2b11+dN_a2b11
    df[i,]$N_a2b12<-df[i-1,]$N_a2b12+dN_a2b12
    df[i,]$N_a2b22<-df[i-1,]$N_a2b22+dN_a2b22
    
    df[i,]$p_a1<-(2*(df[i-1,]$N_a11b11+df[i-1,]$N_a11b12+df[i-1,]$N_a11b22)+(df[i-1,]$N_a12b11+df[i-1,]$N_a12b12+df[i-1,]$N_a12b22+df[i-1,]$N_a1b11+df[i-1,]$N_a1b12+df[i-1,]$N_a1b22))/(2*Nm+Nf)
    df[i,]$p_a2<-(2*(df[i-1,]$N_a22b11+df[i-1,]$N_a22b12+df[i-1,]$N_a22b22)+(df[i-1,]$N_a12b11+df[i-1,]$N_a12b12+df[i-1,]$N_a12b22+df[i-1,]$N_a2b11+df[i-1,]$N_a2b12+df[i-1,]$N_a2b22))/(2*Nm+Nf)
    df[i,]$p_b1<-(2*(df[i-1,]$N_a11b11+df[i-1,]$N_a12b11+df[i-1,]$N_a22b11+df[i-1,]$N_a1b11+df[i-1,]$N_a2b11)+(df[i-1,]$N_a11b12+df[i-1,]$N_a12b12+df[i-1,]$N_a22b12+df[i-1,]$N_a1b12+df[i-1,]$N_a2b12))/(2*(Nm+Nf))
    df[i,]$p_b2<-(2*(df[i-1,]$N_a11b22+df[i-1,]$N_a12b22+df[i-1,]$N_a22b22+df[i-1,]$N_a1b22+df[i-1,]$N_a2b22)+(df[i-1,]$N_a11b12+df[i-1,]$N_a12b12+df[i-1,]$N_a22b12+df[i-1,]$N_a1b12+df[i-1,]$N_a2b12))/(2*(Nm+Nf))
    
  }
  
  # tail(df)
  
  # cv<-data.frame(matrix(777,ncol=19,nrow=1))
  # colnames(cv)<-c("N_a11b11","N_a11b12","N_a11b22","N_a12b11","N_a12b12",
  #                 "N_a12b22","N_a22b11","N_a22b12","N_a22b22","N_a1b11","N_a1b12","N_a1b22","N_a2b11","N_a2b12","N_a2b22","p_a1","p_a2","p_b1","p_b2")
  # 
  # for (j in 1:19){
  #   
  #   cv[,j]<-sd(df[c((0.8*endtime):endtime),j+5])/mean(df[c((0.8*endtime):endtime),j+5])
  #   
  # }
  # 
  # pdf(paste0(lambdaL_homo,"_",lambdaL_hete,"_",lambdaL_com1,"_",lambdaL_com2,"_",N_com1,"_",N_com2,"_",G,"_",msys,"_",dominance,".pdf"),width = 10,height = 7)
  # 
  # par(mfrow=c(2,2))
  # 
  # plot(x = c(1:endtime),y = df[c(1:endtime),]$N_a11b11,type="l",ylim = c(0,K))
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_a11b12,type="l",lty=2)
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_a11b22,type="l",lty=3)
  # 
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_a12b11,type="l",lty=1,col="blue")
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_a12b22,type="l",lty=3,col="blue")
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_a12b12,type="l",lty=2,col="blue")
  # 
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_a22b11,type="l",lty=1,col="red")
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_a22b12,type="l",lty=2,col="red")
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_a22b22,type="l",lty=3,col="red")
  # 
  # plot(x = c(1:endtime),y = df[c(1:endtime),]$N_a1b11,type="l",ylim = c(0,K))
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_a1b12,type="l",lty=2)
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_a1b22,type="l",lty=3)
  # 
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_a2b11,type="l",lty=1,col="red")
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_a2b12,type="l",lty=2,col="red")
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_a2b22,type="l",lty=3,col="red")
  # 
  # plot(x = c(1:endtime),y = df[c(1:endtime),]$p_a1,type="l",ylim=c(0,1))
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$p_a2,type="l",lty=2)
  # 
  # plot(x = c(1:endtime),y = df[c(1:endtime),]$p_b1,type="l",ylim=c(0,1))
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$p_b2,type="l",lty=2)
  # 
  # dev.off()
  
  parameters<-data.frame(matrix(c(lambdaL_homo,lambdaL_hete,lambdaL_com1,lambdaL_com2,N_com1,N_com2,G,msys,dominance),ncol=9,byrow = TRUE))
  colnames(parameters)<-c("lambdaL_homo","lambdaL_hete","lambdaL_com1","lambdaL_com2","N_com1","N_com2","G","msys","dominance")
  df2<-cbind(df,parameters)
  write_csv(df2[(80:100),],paste0(lambdaL_homo,"_",lambdaL_hete,"_",lambdaL_com1,"_",lambdaL_com2,"_",N_com1,"_",N_com2,"_",G,"_",msys,"_",dominance,".csv"))
  # write_csv(cv,paste0("cv_",lambdaL_homo,"_",lambdaL_hete,"_",lambdaL_com1,"_",lambdaL_com2,"_",N_com1,"_",N_com2,"_",G,"_",msys,"_",dominance,".csv"))
  
}
