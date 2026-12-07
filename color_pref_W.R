color_pref_W<-function(lambdaL_homo,lambdaL_hete,lambdaL_com1,lambdaL_com2,G,N_com1,N_com2,msys,dominance){
  
  lambdaL_homo=lambdaL_homo
  lambdaL_hete=lambdaL_hete
  lambdaL_com1=lambdaL_com1
  lambdaL_com2=lambdaL_com2
  
  alphaL_homo<-0.5+abs(lambdaL_homo-0.5)
  alphaL_hete<-0.5+abs(lambdaL_hete-0.5)
  alphaL_com1<-0.5+abs(lambdaL_com1-0.5)
  alphaL_com2<-0.5+abs(lambdaL_com2-0.5)
  
  alphaF=0.01
  
  # Remember to change G based on the nature of dominance between a1 and a2
  # The lower the G is, the more dissimilar a22/a2 appear from a11/a1 
  # G_a11a12=1
  # G_a11a22=0.6
  # G_a12a22=0.6
  
  G<-G
  
  N_com1=N_com1
  N_com2=N_com2
  
  K=10000
  O=2
  M=0.5
  mu=6e-5
  
  # options are "poly" (polygamy) or "lott" (lottery polygyny)
  msys=msys
  
  # options are "co2" (dominant, b1b2 codominant), "1" (b1 dominant), or "2" (b2 dominant)
  dominance=dominance
  
  endtime<-100
  dt<-1
  
  time<-seq(0,endtime,by = dt)
  
  # In this scenario, female-limited deviation from the mimetic pattern is caused by a gene (c) on the W chromosome
  # Male color is encoded by a different gene (a), with allele a1 giving the mimetic pattern and is fixed among males
  df<-data.frame(matrix(777,ncol=20,nrow=endtime))
  
  colnames(df)<-c("A_a11","A_c1","A_c2","N_a11b11","N_a11b12","N_a11b22","N_c1b1d1","N_c1b1d2","N_c1b2d1","N_c1b2d2",
                  "N_c2b1d1","N_c2b1d2","N_c2b2d1","N_c2b2d2","p_b1","p_b2","p_c1","p_c2","p_d1","p_d2")
  
  df[1,]<-c(rep(0.5,3),250,500,250,rep(125,8),rep(0.5,6))
  
  
  if (dominance=="co2"){
    
    m_prob<-matrix(c(1,(1+G)/2,G,
                     G,G*(1+G)/2,G^2,
                     1,(1+G)/2,G,
                     G,G*(1+G)/2,G^2,
                     G,(1+G)/2,1,
                     G^2,G*(1+G)/2,G,
                     G,(1+G)/2,1,
                     G^2,G*(1+G)/2,G),ncol=3,byrow=TRUE)
    
  } else if (dominance=="1") {
    
    m_prob<-matrix(c(1,1,G,
                     G,G,G^2,
                     1,1,G,
                     G,G,G^2,
                     G,G,1,
                     G^2,G^2,G,
                     G,G,1,
                     G^2,G^2,G
                     ),ncol=3,byrow=TRUE)
    
  } else if (dominance=="null"){
    
    m_prob<-matrix(rep(1,24),ncol=3,byrow=TRUE)
    
  }
  
  for (i in 2:endtime){
    
    N_a11<-sum(df[i-1,c(4:6)])
    N_c1<-sum(df[i-1,c(7:10)])
    N_c2<-sum(df[i-1,c(11:14)])
    
    # N_b11<-sum(df[i-1,c(4,7,10)])
    # N_b12<-sum(df[i-1,c(5,8,11)])
    # N_b22<-sum(df[i-1,c(6,9,12)])
    # 
    # N_d1<-sum(df[i-1,c(7,9)])
    # N_d2<-sum(df[i-1,c(8,10)])
    
    Nm<-N_a11
    Nf<-N_c1+N_c2
    Nfocal<-Nm+Nf
    Ntotal<-Nfocal+N_com1+N_com2
    
    e_a11<-N_a11/Ntotal
    e_c1<-N_c1/Ntotal
    e_c2<-N_c2/Ntotal
    
    e_com1<-N_com1/Ntotal
    e_com2<-N_com2/Ntotal
    
    f_a11b11<-df[i-1,]$N_a11b11/Nm
    f_a11b12<-df[i-1,]$N_a11b12/Nm
    f_a11b22<-df[i-1,]$N_a11b22/Nm
    
    dA_a11<-((e_a11+e_c1+e_com1)*df[i-1,]$A_a11+G*(e_com2+e_c2)*df[i-1,]$A_c2)*(N_com1*alphaL_com1+N_a11*alphaL_homo+N_c1*alphaL_hete)/(N_com1+N_a11+N_c1)*((N_com1*lambdaL_com1+N_a11*lambdaL_homo+N_c1*lambdaL_hete)/(N_com1+N_a11+N_c1)-df[i-1,]$A_a11)+
      ((e_a11+e_c1+e_com1)*(1-df[i-1,]$A_a11)+(1-(e_a11+e_c1+e_com1)))*alphaF*(0.5-df[i-1,]$A_a11)
    
    dA_c1<-dA_a11
    
    dA_c2<-((e_com2+e_c2)*df[i-1,]$A_c2+(1-G)*(e_a11+e_c1+e_com1)*df[i-1,]$A_a11)*(N_com2*alphaL_com2+N_c2*alphaL_hete)/(N_com2+N_c2)*((N_com2*lambdaL_com2+N_c2*lambdaL_hete)/(N_com2+N_c2)-df[i-1,]$A_c2)+
      ((e_com2+e_c2)*(1-df[i-1,]$A_c2)+(1-(e_com2+e_c2)))*alphaF*(0.5-df[i-1,]$A_c2)
    
    
    if (msys=="poly") {
      
      msysco<-2*Nm/(Nm+Nf)
      Ne<-Nm+Nf} else if (msys=="lott") {
        
        msysco<-1
        Ne<-2/3*(Nm+Nf)
        
      }
    
    
    b_a11b11<-(1-Nfocal/K)*msysco*O*M*(  f_a11b11*df[i-1,]$N_c1b1d1*m_prob[1,1]*1+
                     f_a11b11*df[i-1,]$N_c1b1d2*m_prob[2,1]*1+
                     f_a11b12*df[i-1,]$N_c1b1d1*m_prob[1,2]*0.5+
                     f_a11b12*df[i-1,]$N_c1b1d2*m_prob[2,2]*0.5+
                       
                     f_a11b11*df[i-1,]$N_c2b1d1*m_prob[5,1]*1+
                     f_a11b11*df[i-1,]$N_c2b1d2*m_prob[6,1]*1+
                     f_a11b12*df[i-1,]$N_c2b1d1*m_prob[5,2]*0.5+
                     f_a11b12*df[i-1,]$N_c2b1d2*m_prob[6,2]*0.5)
    
    b_a11b12<-(1-Nfocal/K)*msysco*O*M*(f_a11b11*df[i-1,]$N_c1b2d1*m_prob[3,1]*1+
                     f_a11b11*df[i-1,]$N_c1b2d2*m_prob[4,1]*1+
                     f_a11b12*df[i-1,]$N_c1b1d1*m_prob[1,2]*0.5+
                     f_a11b12*df[i-1,]$N_c1b1d2*m_prob[2,2]*0.5+
                     f_a11b12*df[i-1,]$N_c1b2d1*m_prob[3,2]*0.5+
                     f_a11b12*df[i-1,]$N_c1b2d2*m_prob[4,2]*0.5+
                     f_a11b22*df[i-1,]$N_c1b1d1*m_prob[1,3]*1+
                     f_a11b22*df[i-1,]$N_c1b1d2*m_prob[2,3]*1+
                     
                     f_a11b11*df[i-1,]$N_c2b2d1*m_prob[7,1]*1+
                     f_a11b11*df[i-1,]$N_c2b2d2*m_prob[8,1]*1+
                     f_a11b12*df[i-1,]$N_c2b1d1*m_prob[5,2]*0.5+
                     f_a11b12*df[i-1,]$N_c2b1d2*m_prob[6,2]*0.5+
                     f_a11b12*df[i-1,]$N_c2b2d1*m_prob[7,2]*0.5+
                     f_a11b12*df[i-1,]$N_c2b2d1*m_prob[8,2]*0.5+
                     f_a11b22*df[i-1,]$N_c2b1d1*m_prob[5,3]*1+
                     f_a11b22*df[i-1,]$N_c2b1d2*m_prob[6,3]*1)
    
    b_a11b22<-(1-Nfocal/K)*msysco*O*M*(f_a11b12*df[i-1,]$N_c1b2d1*m_prob[3,2]*0.5+
                     f_a11b12*df[i-1,]$N_c1b2d2*m_prob[4,2]*0.5+
                     f_a11b22*df[i-1,]$N_c1b2d1*m_prob[3,3]*1+
                     f_a11b22*df[i-1,]$N_c1b2d2*m_prob[4,3]*1+
                     
                     f_a11b12*df[i-1,]$N_c2b2d1*m_prob[7,2]*0.5+
                     f_a11b12*df[i-1,]$N_c2b2d2*m_prob[8,2]*0.5+
                     f_a11b22*df[i-1,]$N_c2b2d1*m_prob[7,3]*1+
                     f_a11b22*df[i-1,]$N_c2b2d2*m_prob[8,3]*1)
    
    
    b_c1b1d1<-(1-Nfocal/K)*msysco*O*(1-M)*(f_a11b11*df[i-1,]$N_c1b1d1*m_prob[1,1]*1+
                        f_a11b11*df[i-1,]$N_c1b2d1*m_prob[3,1]*1+
                        f_a11b12*df[i-1,]$N_c1b1d1*m_prob[1,2]*0.5+
                        f_a11b12*df[i-1,]$N_c1b2d1*m_prob[3,2]*0.5)
    
    b_c1b1d2<-(1-Nfocal/K)*msysco*O*(1-M)*(f_a11b11*df[i-1,]$N_c1b1d2*m_prob[2,1]*1+
                         f_a11b11*df[i-1,]$N_c1b2d2*m_prob[4,1]*1+
                         f_a11b12*df[i-1,]$N_c1b1d2*m_prob[2,2]*0.5+
                         f_a11b12*df[i-1,]$N_c1b2d2*m_prob[4,2]*0.5)
    
    b_c1b2d1<-(1-Nfocal/K)*msysco*O*(1-M)*(f_a11b12*df[i-1,]$N_c1b1d1*m_prob[1,2]*0.5+
                        f_a11b12*df[i-1,]$N_c1b2d1*m_prob[3,2]*0.5+
                        f_a11b22*df[i-1,]$N_c1b1d1*m_prob[1,3]*1+
                        f_a11b22*df[i-1,]$N_c1b2d1*m_prob[3,3]*1)
    
    b_c1b2d2<-(1-Nfocal/K)*msysco*O*(1-M)*(f_a11b12*df[i-1,]$N_c1b1d2*m_prob[2,2]*0.5+
                         f_a11b12*df[i-1,]$N_c1b2d2*m_prob[4,2]*0.5+
                         f_a11b22*df[i-1,]$N_c1b1d2*m_prob[2,3]*1+
                         f_a11b22*df[i-1,]$N_c1b2d2*m_prob[4,3]*1)
    
    b_c2b1d1<-(1-Nfocal/K)*msysco*O*(1-M)*(f_a11b11*df[i-1,]$N_c2b1d1*m_prob[5,1]*1+
                         f_a11b11*df[i-1,]$N_c2b2d1*m_prob[7,1]*1+
                         f_a11b12*df[i-1,]$N_c2b1d1*m_prob[5,2]*0.5+
                         f_a11b12*df[i-1,]$N_c2b2d1*m_prob[7,2]*0.5)
    
    b_c2b1d2<-(1-Nfocal/K)*msysco*O*(1-M)*(f_a11b11*df[i-1,]$N_c2b1d2*m_prob[6,1]*1+
                         f_a11b11*df[i-1,]$N_c2b2d2*m_prob[8,1]*1+
                         f_a11b12*df[i-1,]$N_c2b1d2*m_prob[6,2]*0.5+
                         f_a11b12*df[i-1,]$N_c2b2d2*m_prob[8,2]*0.5)
    
    b_c2b2d1<-(1-Nfocal/K)*msysco*O*(1-M)*(f_a11b12*df[i-1,]$N_c2b1d1*m_prob[5,2]*0.5+
                         f_a11b12*df[i-1,]$N_c2b2d1*m_prob[8,2]*0.5+
                         f_a11b22*df[i-1,]$N_c2b1d1*m_prob[5,3]*1+
                         f_a11b22*df[i-1,]$N_c2b2d1*m_prob[8,3]*1)
    
    b_c2b2d2<-(1-Nfocal/K)*msysco*O*(1-M)*(f_a11b12*df[i-1,]$N_c2b1d2*m_prob[6,2]*0.5+
                         f_a11b12*df[i-1,]$N_c2b2d2*m_prob[8,2]*0.5+
                         f_a11b22*df[i-1,]$N_c2b1d2*m_prob[6,3]*1+
                         f_a11b22*df[i-1,]$N_c2b2d2*m_prob[8,3]*1)
    
    b_expected<-c(b_a11b11,b_a11b12,b_a11b22,b_c1b1d1,b_c1b1d2,b_c1b2d1,b_c1b2d2,b_c2b1d1,b_c2b1d2,b_c2b2d1,b_c2b2d2)
    
    prob_genotypes<-b_expected/sum(b_expected)
    
    drift_sample<-rmultinom(n = 1,size = round(Ne),prob = prob_genotypes)
    
    b_drift<-drift_sample*(sum(b_expected)/round(Ne))
    
    # N_a11b11: Losses from a1->a2 (2 alleles) and b1->b2 (2 alleles)
    mut_a11b11 <- mu * df[i-1,]$N_a11b12 - 2 * mu * df[i-1,]$N_a11b11
    # N_a11b12: Gains from b11 and b22; losses from a1->a2 and b12->b11/b22
    mut_a11b12 <- 2 * mu * df[i-1,]$N_a11b11 + 2 * mu * df[i-1,]$N_a11b22 - 2 * mu * df[i-1,]$N_a11b12
    # N_a11b22: Gains from a12b22 and a11b12; losses from a1->a2 and b2->b1
    mut_a11b22 <- mu * df[i-1,]$N_a11b12 - 2 * mu * df[i-1,]$N_a11b22
    
    # N_c1b1d1: Gains from c2b1d1,c1b2d1, and c1b1d2
    mut_c1b1d1 <- mu * df[i-1,]$N_c2b1d1 + mu * df[i-1,]$N_c1b2d1 + mu*df[i-1,]$N_c1b1d2 - 3 * mu * df[i-1,]$N_c1b1d1
    # N_c1b1d2: Gains from c2b1d2, c1b1d1, and c1b2d2
    mut_c1b1d2 <- mu * df[i-1,]$N_c2b1d2 + mu * df[i-1,]$N_c1b1d1 + mu * df[i-1,]$N_c1b2d2 - 3 * mu * df[i-1,]$N_c1b1d2
    # N_c1b2d1: Gains from c2b2d1, c1b1d2, and c1b2d2
    mut_c1b2d1 <- mu * df[i-1,]$N_c2b2d1 + mu * df[i-1,]$N_c1b1d2 + mu * df[i-1,]$N_c1b2d2 - 3 * mu * df[i-1,]$N_c1b2d1
    # N_c1b2d2: Gains from c2b2d2, c1b1d2, and c1b2d1
    mut_c1b2d2 <- mu * df[i-1,]$N_c2b2d2 + mu * df[i-1,]$N_c1b1d2 + mu * df[i-1,]$N_c1b2d1 - 3 * mu * df[i-1,]$N_c1b2d2
    
    # N_c2b1d1: Gains from c1b1d1,c2b2d1, and c2b1d2
    mut_c2b1d1 <- mu * df[i-1,]$N_c1b1d1 + mu * df[i-1,]$N_c2b2d1 + mu*df[i-1,]$N_c2b1d2 - 3 * mu * df[i-1,]$N_c2b1d1
    # N_c2b1d2: Gains from c1b1d2, c2b1d1, and c2b2d2
    mut_c2b1d2 <- mu * df[i-1,]$N_c1b1d2 + mu * df[i-1,]$N_c2b1d1 + mu * df[i-1,]$N_c2b2d2 - 3 * mu * df[i-1,]$N_c2b1d2
    # N_c2b2d1: Gains from c1b2d1, c2b1d2, and c2b2d2
    mut_c2b2d1 <- mu * df[i-1,]$N_c1b2d1 + mu * df[i-1,]$N_c2b1d2 + mu * df[i-1,]$N_c2b2d2 - 3 * mu * df[i-1,]$N_c2b2d1
    # N_c2b2d2: Gains from c1b2d2, c2b1d2, and c2b2d1
    mut_c2b2d2 <- mu * df[i-1,]$N_c1b2d2 + mu * df[i-1,]$N_c2b1d2 + mu * df[i-1,]$N_c2b2d1 - 3 * mu * df[i-1,]$N_c2b2d2
    
    dN_a11b11<--df[i-1,]$N_a11b11*df[i-1,]$A_a11+
      b_drift[1]+mut_a11b11
    
    dN_a11b12<--df[i-1,]$N_a11b12*df[i-1,]$A_a11+
      b_drift[2]+mut_a11b12
    
    dN_a11b22<--df[i-1,]$N_a11b22*df[i-1,]$A_a11+
      b_drift[3]+mut_a11b22
    
    dN_c1b1d1<--df[i-1,]$N_c1b1d1*df[i-1,]$A_c1+
      b_drift[4]+mut_c1b1d1
    
    dN_c1b1d2<--df[i-1,]$N_c1b1d2*df[i-1,]$A_c1+
      b_drift[5]+mut_c1b1d2
    
    dN_c1b2d1<--df[i-1,]$N_c1b2d1*df[i-1,]$A_c1+
      b_drift[6]+mut_c1b2d1
    
    dN_c1b2d2<--df[i-1,]$N_c1b2d2*df[i-1,]$A_c1+
      b_drift[7]+mut_c1b2d2
    
    dN_c2b1d1<--df[i-1,]$N_c2b1d1*df[i-1,]$A_c2+
      b_drift[8]+mut_c2b1d1
    
    dN_c2b1d2<--df[i-1,]$N_c2b1d2*df[i-1,]$A_c2+
      b_drift[9]+mut_c2b1d2
    
    dN_c2b2d1<--df[i-1,]$N_c2b2d1*df[i-1,]$A_c2+
     b_drift[10]+mut_c2b2d1
    
    dN_c2b2d2<--df[i-1,]$N_c2b2d2*df[i-1,]$A_c2+
     b_drift[11]+mut_c2b2d2
    
    df[i,]$A_a11<-df[i-1,]$A_a11+dA_a11
    df[i,]$A_c1<-df[i-1,]$A_c1+dA_c1
    df[i,]$A_c2<-df[i-1,]$A_c2+dA_c2
    
    df[i,]$N_a11b11<-df[i-1,]$N_a11b11+dN_a11b11
    df[i,]$N_a11b12<-df[i-1,]$N_a11b12+dN_a11b12
    df[i,]$N_a11b22<-df[i-1,]$N_a11b22+dN_a11b22
    
    df[i,]$N_c1b1d1<-df[i-1,]$N_c1b1d1+dN_c1b1d1
    df[i,]$N_c1b1d2<-df[i-1,]$N_c1b1d2+dN_c1b1d2
    df[i,]$N_c1b2d1<-df[i-1,]$N_c1b2d1+dN_c1b2d1
    df[i,]$N_c1b2d2<-df[i-1,]$N_c1b2d2+dN_c1b2d2
    
    df[i,]$N_c2b1d1<-df[i-1,]$N_c2b1d1+dN_c2b1d1
    df[i,]$N_c2b1d2<-df[i-1,]$N_c2b1d2+dN_c2b1d2
    df[i,]$N_c2b2d1<-df[i-1,]$N_c2b2d1+dN_c2b2d1
    df[i,]$N_c2b2d2<-df[i-1,]$N_c2b2d2+dN_c2b2d2
    
    df[i,]$p_c1<-(df[i-1,]$N_c1b1d1+df[i-1,]$N_c1b1d2+df[i-1,]$N_c1b2d1+df[i-1,]$N_c1b2d2)/Nf
    df[i,]$p_c2<-(df[i-1,]$N_c2b1d1+df[i-1,]$N_c2b1d2+df[i-1,]$N_c2b2d1+df[i-1,]$N_c2b2d2)/Nf
    df[i,]$p_b1<-(2*df[i-1,]$N_a11b11+df[i-1,]$N_a11b12+df[i-1,]$N_c1b1d1+df[i-1,]$N_c1b1d2+df[i-1,]$N_c2b1d1+df[i-1,]$N_c2b1d2)/(2*Nm+Nf)
    df[i,]$p_b2<-(2*df[i-1,]$N_a11b22+df[i-1,]$N_a11b12+df[i-1,]$N_c1b2d1+df[i-1,]$N_c1b2d2+df[i-1,]$N_c2b2d1+df[i-1,]$N_c2b2d2)/(2*Nm+Nf)
    df[i,]$p_d1<-(df[i-1,]$N_c1b1d1+df[i-1,]$N_c1b2d1+df[i-1,]$N_c2b1d1+df[i-1,]$N_c2b2d1)/Nf
    df[i,]$p_d2<-(df[i-1,]$N_c1b1d2+df[i-1,]$N_c1b2d2+df[i-1,]$N_c2b1d2+df[i-1,]$N_c2b2d2)/Nf
  }
  
  # tail(df)
  # 
  # cv<-data.frame(matrix(777,ncol=20,nrow=1))
  # colnames(cv)<-c("N_a11b11","N_a11b12","N_a11b22","N_c1b1d1","N_c1b1d2","N_c1b2d1","N_c1b2d2",
  #                 "N_c2b1d1","N_c2b1d2","N_c2b2d1","N_c2b2d2","p_b1","p_b2","p_c1","p_c2","p_d1","p_d2")
  # 
  # for (i in 1:17){
  #   
  #   cv[,i]<-sd(df[c((0.8*endtime):endtime),i+3])/mean(df[c((0.8*endtime):endtime),i+3])
  #   
  # }
  # 
  # pdf(paste0(lambdaL_homo,"_",lambdaL_hete,"_",lambdaL_com1,"_",lambdaL_com2,"_",N_com1,"_",N_com2,"_",G,"_",msys,"_",dominance,".pdf"),width = 10,height = 7)
  # 
  # par(mfrow=c(3,2))
  # 
  # plot(x = c(1:endtime),y = df[c(1:endtime),]$N_a11b11,type="l",ylim = c(0,K))
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_a11b12,type="l",lty=2)
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_a11b22,type="l",lty=3)
  # 
  # plot(x = c(1:endtime),y = df[c(1:endtime),]$N_c1b1d1,type="l",ylim = c(0,K))
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_c1b1d2,type="l",lty=2)
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_c1b2d1,type="l",lty=3)
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_c1b2d2,type="l",lty=4)
  # 
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_c2b1d1,type="l",lty=1,col="red")
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_c2b1d2,type="l",lty=2,col="red")
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_c2b2d1,type="l",lty=3,col="red")
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_c2b2d2,type="l",lty=4,col="red")
  # 
  # plot(x = c(1:endtime),y = df[c(1:endtime),]$p_c1,type="l",ylim=c(0,1))
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$p_c2,type="l",lty=2)
  # 
  # plot(x = c(1:endtime),y = df[c(1:endtime),]$p_b1,type="l",ylim=c(0,1))
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$p_b2,type="l",lty=2)
  # 
  # plot(x = c(1:endtime),y = df[c(1:endtime),]$p_d1,type="l",ylim=c(0,1))
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$p_d2,type="l",lty=2)
  # 
  # dev.off()
  
  parameters<-data.frame(matrix(c(lambdaL_homo,lambdaL_hete,lambdaL_com1,lambdaL_com2,N_com1,N_com2,G,msys,dominance),ncol=9,byrow = TRUE))
  colnames(parameters)<-c("lambdaL_homo","lambdaL_hete","lambdaL_com1","lambdaL_com2","N_com1","N_com2","G","msys","dominance")
  df2<-cbind(df,parameters)
  write_csv(df2[c(80:100),],paste0(lambdaL_homo,"_",lambdaL_hete,"_",lambdaL_com1,"_",lambdaL_com2,"_",N_com1,"_",N_com2,"_",G,"_",msys,"_",dominance,".csv"))
  # write_csv(cv,paste0("cv_",lambdaL_homo,"_",lambdaL_hete,"_",lambdaL_com1,"_",lambdaL_com2,"_",N_com1,"_",N_com2,"_",G,"_",msys,"_",dominance,".csv"))
  
}