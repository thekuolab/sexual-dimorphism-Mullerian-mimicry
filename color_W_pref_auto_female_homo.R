color_W_pref_auto_female_homo<-function(lambdaL_homo,lambdaL_hete,lambdaL_com1,lambdaL_com2,G,N_com1,N_com2,msys,dominance,p0_c1,p0_c2,p0_b1,p0_b2){
  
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
  
  # In this scenario, female-limited deviation from the mimetic pattern is caused by a gene (c) on the W chromosome
  # Male color is encoded by a different gene (a), with allele a1 giving the mimetic pattern and is fixed among males
  df<-data.frame(matrix(777,ncol=16,nrow=endtime))
  
  colnames(df)<-c("A_a11","A_c1","A_c2","N_a11b11","N_a11b12","N_a11b22","N_c1b11","N_c1b12","N_c1b22","N_c2b11","N_c2b12","N_c2b22","p_c1","p_c2","p_b1","p_b2")
  
  df[1,]<-c(rep(0.5,3),1000*p0_b1^2,1000*2*p0_b1*p0_b2,1000*p0_b2^2,1000*p0_c1*p0_b1^2,1000*p0_c1*2*p0_b1*p0_b2,1000*p0_c1*p0_b2^2,1000*p0_c2*p0_b1^2,1000*p0_c2*2*p0_b1*p0_b2,1000*p0_c2*p0_b2^2,p0_c1,p0_c2,p0_b1,p0_b2)
  
  
  if (dominance=="co2"){
    
    m_prob<-matrix(c(1,(1+G)/2,G,
                     (1+G)/2,((1+G)/2)^2,G*(1+G)/2,
                     G,G*(1+G)/2,G^2,
                     G,(1+G)/2,1,
                     G*(1+G)/2,((1+G)/2)^2,(1+G)/2,
                     G^2,G*(1+G)/2,G),ncol=3,byrow=TRUE)
    
  } else if (dominance=="1") {
    
    m_prob<-matrix(c(1,1,G,
                     1,1,G,
                     G,G,G^2,
                     G,G,1,
                     G,G,1,
                     G^2,G^2,G),ncol=3,byrow=TRUE)
    
  } else if (dominance=="null"){
    
    m_prob<-matrix(rep(1,18),ncol=3,byrow=TRUE)
    
  }
  
  for (i in 2:endtime){
    
    N_a11<-sum(df[i-1,c(4:6)])
    N_c1<-sum(df[i-1,c(7:9)])
    N_c2<-sum(df[i-1,c(10:12)])
    
    # N_b11<-sum(df[i-1,c(4,7,10)])
    # N_b12<-sum(df[i-1,c(5,8,11)])
    # N_b22<-sum(df[i-1,c(6,9,12)])
    
    Nf<-max(0,N_a11)
    Nm<-max(0,N_c1+N_c2)
    Nfocal<-Nm+Nf
    Ntotal<-Nfocal+N_com1+N_com2
    
    e_a11<-N_a11/Ntotal
    e_c1<-N_c1/Ntotal
    e_c2<-N_c2/Ntotal
    
    e_com1<-N_com1/Ntotal
    e_com2<-N_com2/Ntotal
    
    f_c1b11<-df[i-1,]$N_c1b11/Nm
    f_c1b12<-df[i-1,]$N_c1b12/Nm
    f_c1b22<-df[i-1,]$N_c1b22/Nm
    f_c2b11<-df[i-1,]$N_c2b11/Nm
    f_c2b12<-df[i-1,]$N_c2b12/Nm
    f_c2b22<-df[i-1,]$N_c2b22/Nm
    
    dA_a11<-((e_a11+e_c1+e_com1)*df[i-1,]$A_a11+G*(e_com2+e_c2)*df[i-1,]$A_c2)*(N_com1*alphaL_com1+N_a11*alphaL_homo+N_c1*alphaL_hete)/(N_com1+N_a11+N_c1)*((N_com1*lambdaL_com1+N_a11*lambdaL_homo+N_c1*lambdaL_hete)/(N_com1+N_a11+N_c1)-df[i-1,]$A_a11)+
      ((e_a11+e_c1+e_com1)*(1-df[i-1,]$A_a11)+(1-(e_a11+e_c1+e_com1)))*alphaF*(0.5-df[i-1,]$A_a11)
    
    dA_c1<-dA_a11
    
    dA_c2<-((e_com2+e_c2)*df[i-1,]$A_c2+(1-G)*(e_a11+e_c1+e_com1)*df[i-1,]$A_a11)*(N_com2*alphaL_com2+N_c2*alphaL_hete)/(N_com2+N_c2)*((N_com2*lambdaL_com2+N_c2*lambdaL_hete)/(N_com2+N_c2)-df[i-1,]$A_c2)+
      ((e_com2+e_c2)*(1-df[i-1,]$A_c2)+(1-(e_com2+e_c2)))*alphaF*(0.5-df[i-1,]$A_c2)
    
    
    if (msys=="poly") {
      
      msysco<-Nm/(Nm+Nf)
      Ne<-Nm+Nf} else if (msys=="lott") {
        
        msysco<-1
        Ne<-2/3*(Nm+Nf)
        
      }
    
    
    b_a11b11<-(1-Nfocal/K)*msysco*O*M*(f_c1b11*df[i-1,]$N_a11b11*m_prob[1,1]*1+
                                         f_c1b12*df[i-1,]$N_a11b11*m_prob[2,1]*0.5+
                                         f_c1b11*df[i-1,]$N_a11b12*m_prob[1,2]*0.5+
                                         f_c1b12*df[i-1,]$N_a11b12*m_prob[2,2]*0.25+
                                         f_c2b11*df[i-1,]$N_a11b11*m_prob[4,1]*1+
                                         f_c2b12*df[i-1,]$N_a11b11*m_prob[5,1]*0.5+
                                         f_c2b11*df[i-1,]$N_a11b12*m_prob[4,2]*0.5+
                                         f_c2b12*df[i-1,]$N_a11b12*m_prob[5,2]*0.25)
    
    b_a11b12<-(1-Nfocal/K)*msysco*O*M*(f_c1b12*df[i-1,]$N_a11b11*m_prob[2,1]*0.5+
                                         f_c1b22*df[i-1,]$N_a11b11*m_prob[3,1]*1+
                                         f_c1b11*df[i-1,]$N_a11b12*m_prob[1,2]*0.5+
                                         f_c1b12*df[i-1,]$N_a11b12*m_prob[2,2]*0.5+
                                         f_c1b22*df[i-1,]$N_a11b12*m_prob[3,2]*0.5+
                                         f_c1b11*df[i-1,]$N_a11b22*m_prob[1,3]*1+
                                         f_c1b12*df[i-1,]$N_a11b22*m_prob[2,3]*0.5+
                                         f_c2b12*df[i-1,]$N_a11b11*m_prob[5,1]*0.5+
                                         f_c2b22*df[i-1,]$N_a11b11*m_prob[6,1]*1+
                                         f_c2b11*df[i-1,]$N_a11b12*m_prob[4,2]*0.5+
                                         f_c2b12*df[i-1,]$N_a11b12*m_prob[5,2]*0.5+
                                         f_c2b22*df[i-1,]$N_a11b12*m_prob[6,2]*0.5+
                                         f_c2b11*df[i-1,]$N_a11b22*m_prob[4,3]*1+
                                         f_c2b12*df[i-1,]$N_a11b22*m_prob[5,3]*0.5)
    
    b_a11b22<-(1-Nfocal/K)*msysco*O*M*(f_c1b12*df[i-1,]$N_a11b12*m_prob[2,2]*0.25+
                                         f_c1b22*df[i-1,]$N_a11b12*m_prob[3,2]*0.5+
                                         f_c1b12*df[i-1,]$N_a11b22*m_prob[2,3]*0.5+
                                         f_c1b22*df[i-1,]$N_a11b22*m_prob[3,3]*1+
                                         f_c2b12*df[i-1,]$N_a11b12*m_prob[5,2]*0.25+
                                         f_c2b22*df[i-1,]$N_a11b12*m_prob[6,2]*0.5+
                                         f_c2b12*df[i-1,]$N_a11b22*m_prob[5,3]*0.5+
                                         f_c2b22*df[i-1,]$N_a11b22*m_prob[6,3]*1)
    
    
    b_c1b11<-(1-Nfocal/K)*msysco*O*(1-M)*(f_c1b11*df[i-1,]$N_a11b11*m_prob[1,1]*1+
                                            f_c1b12*df[i-1,]$N_a11b11*m_prob[2,1]*0.5+
                                            f_c1b11*df[i-1,]$N_a11b12*m_prob[1,2]*0.5+
                                            f_c1b12*df[i-1,]$N_a11b12*m_prob[2,2]*0.25)
    
    b_c1b12<-(1-Nfocal/K)*msysco*O*(1-M)*(f_c1b12*df[i-1,]$N_a11b11*m_prob[2,1]*0.5+
                                            f_c1b22*df[i-1,]$N_a11b11*m_prob[3,1]*1+
                                            f_c1b11*df[i-1,]$N_a11b12*m_prob[1,2]*0.5+
                                            f_c1b12*df[i-1,]$N_a11b12*m_prob[2,2]*0.5+
                                            f_c1b22*df[i-1,]$N_a11b12*m_prob[3,2]*0.5+
                                            f_c1b11*df[i-1,]$N_a11b22*m_prob[1,3]*1+
                                            f_c1b12*df[i-1,]$N_a11b22*m_prob[2,3]*0.5)
    
    b_c1b22<-(1-Nfocal/K)*msysco*O*(1-M)*(f_c1b12*df[i-1,]$N_a11b12*m_prob[2,2]*0.25+
                                            f_c1b22*df[i-1,]$N_a11b12*m_prob[3,2]*0.5+
                                            f_c1b12*df[i-1,]$N_a11b22*m_prob[2,3]*0.5+
                                            f_c1b22*df[i-1,]$N_a11b22*m_prob[3,3]*1)
    
    b_c2b11<-(1-Nfocal/K)*msysco*O*(1-M)*(f_c2b11*df[i-1,]$N_a11b11*m_prob[4,1]*1+
                                            f_c2b12*df[i-1,]$N_a11b11*m_prob[5,1]*0.5+
                                            f_c2b11*df[i-1,]$N_a11b12*m_prob[4,2]*0.5+
                                            f_c2b12*df[i-1,]$N_a11b12*m_prob[5,2]*0.25)
    
    b_c2b12<-(1-Nfocal/K)*msysco*O*(1-M)*(f_c2b12*df[i-1,]$N_a11b11*m_prob[5,1]*0.5+
                                            f_c2b22*df[i-1,]$N_a11b11*m_prob[6,1]*1+
                                            f_c2b11*df[i-1,]$N_a11b12*m_prob[4,2]*0.5+
                                            f_c2b12*df[i-1,]$N_a11b12*m_prob[5,2]*0.5+
                                            f_c2b22*df[i-1,]$N_a11b12*m_prob[6,2]*0.5+
                                            f_c2b11*df[i-1,]$N_a11b22*m_prob[4,3]*1+
                                            f_c2b12*df[i-1,]$N_a11b22*m_prob[5,3]*0.5)
    
    b_c2b22<-(1-Nfocal/K)*msysco*O*(1-M)*(f_c2b12*df[i-1,]$N_a11b12*m_prob[5,2]*0.25+
                                            f_c2b22*df[i-1,]$N_a11b12*m_prob[6,2]*0.5+
                                            f_c2b12*df[i-1,]$N_a11b22*m_prob[5,3]*0.5+
                                            f_c2b22*df[i-1,]$N_a11b22*m_prob[6,3]*1)
    
    b_expected<-c(b_a11b11,b_a11b12,b_a11b22,b_c1b11,b_c1b12,b_c1b22,b_c2b11,b_c2b12,b_c2b22)
    
    prob_genotypes<-b_expected/sum(b_expected)
    
    drift_sample<-rmultinom(n = 1,size = round(Ne),prob = prob_genotypes)
    
    b_drift<-drift_sample*(sum(b_expected)/round(Ne))
    
    # N_a11b11: Losses from a1->a2 (2 alleles) and b1->b2 (2 alleles)
    mut_a11b11 <- mu * df[i-1,]$N_a11b12 - 2 * mu * df[i-1,]$N_a11b11
    # N_a11b12: Gains from b11 and b22; losses from a1->a2 and b12->b11/b22
    mut_a11b12 <- 2 * mu * df[i-1,]$N_a11b11 + 2 * mu * df[i-1,]$N_a11b22 - 2 * mu * df[i-1,]$N_a11b12
    # N_a11b22: Gains from a12b22 and a11b12; losses from a1->a2 and b2->b1
    mut_a11b22 <- mu * df[i-1,]$N_a11b12 - 2 * mu * df[i-1,]$N_a11b22
    
    # N_c1b11: Gains from c2b11 and c1b12
    mut_c1b11 <- mu * df[i-1,]$N_c2b11 + mu * df[i-1,]$N_c1b12 - 3 * mu * df[i-1,]$N_c1b11
    # N_c1b12: Gains from c2b12, c1b11, and c1b22
    mut_c1b12 <- mu * df[i-1,]$N_c2b12 + 2 * mu * df[i-1,]$N_c1b11 + 2 * mu * df[i-1,]$N_c1b22 - 3 * mu * df[i-1,]$N_c1b12
    # N_c1b22: Gains from c2b22 and c1b12
    mut_c1b22 <- mu * df[i-1,]$N_c2b22 + mu * df[i-1,]$N_c1b12 - 3 * mu * df[i-1,]$N_c1b22
    
    # N_c2b11: Gains from c1b11 and c2b12
    mut_c2b11 <- mu * df[i-1,]$N_c1b11 + mu * df[i-1,]$N_c2b12 - 3 * mu * df[i-1,]$N_c2b11
    # N_c2b12: Gains from c1b12, c2b11, and c2b22
    mut_c2b12 <- mu * df[i-1,]$N_c1b12 + 2 * mu * df[i-1,]$N_c2b11 + 2 * mu * df[i-1,]$N_c2b22 - 3 * mu * df[i-1,]$N_c2b12
    # N_c2b22: Gains from c1b22 and c2b12
    mut_c2b22 <- mu * df[i-1,]$N_c1b22 + mu * df[i-1,]$N_c2b12 - 3 * mu * df[i-1,]$N_c2b22
    
    dN_a11b11<--df[i-1,]$N_a11b11*df[i-1,]$A_a11+
      b_drift[1]+mut_a11b11
    
    dN_a11b12<--df[i-1,]$N_a11b12*df[i-1,]$A_a11+
      b_drift[2]+mut_a11b12
    
    dN_a11b22<--df[i-1,]$N_a11b22*df[i-1,]$A_a11+
      b_drift[3]+mut_a11b22
    
    dN_c1b11<--df[i-1,]$N_c1b11*df[i-1,]$A_c1+
      b_drift[4]+mut_c1b11
    
    dN_c1b12<--df[i-1,]$N_c1b12*df[i-1,]$A_c1+
      b_drift[5]+mut_c1b12
    
    dN_c1b22<--df[i-1,]$N_c1b22*df[i-1,]$A_c1+
      b_drift[6]+mut_c1b22
    
    dN_c2b11<--df[i-1,]$N_c2b11*df[i-1,]$A_c2+
      b_drift[7]+mut_c2b11
    
    dN_c2b12<--df[i-1,]$N_c2b12*df[i-1,]$A_c2+
      b_drift[8]+mut_c2b12
    
    dN_c2b22<--df[i-1,]$N_c2b22*df[i-1,]$A_c2+
      b_drift[9]+mut_c2b22
    
    df[i,]$A_a11<-df[i-1,]$A_a11+dA_a11
    df[i,]$A_c1<-df[i-1,]$A_c1+dA_c1
    df[i,]$A_c2<-df[i-1,]$A_c2+dA_c2
    
    df[i,]$N_a11b11<-df[i-1,]$N_a11b11+dN_a11b11
    df[i,]$N_a11b12<-df[i-1,]$N_a11b12+dN_a11b12
    df[i,]$N_a11b22<-df[i-1,]$N_a11b22+dN_a11b22
    
    df[i,]$N_c1b11<-df[i-1,]$N_c1b11+dN_c1b11
    df[i,]$N_c1b12<-df[i-1,]$N_c1b12+dN_c1b12
    df[i,]$N_c1b22<-df[i-1,]$N_c1b22+dN_c1b22
    df[i,]$N_c2b11<-df[i-1,]$N_c2b11+dN_c2b11
    df[i,]$N_c2b12<-df[i-1,]$N_c2b12+dN_c2b12
    df[i,]$N_c2b22<-df[i-1,]$N_c2b22+dN_c2b22
    
    df[i,]$p_c1<-(df[i-1,]$N_c1b11+df[i-1,]$N_c1b12+df[i-1,]$N_c1b22)/Nf
    df[i,]$p_c2<-(df[i-1,]$N_c2b11+df[i-1,]$N_c2b12+df[i-1,]$N_c2b22)/Nf
    df[i,]$p_b1<-(2*(df[i-1,]$N_a11b11+df[i-1,]$N_c1b11+df[i-1,]$N_c2b11)+(df[i-1,]$N_a11b12+df[i-1,]$N_c1b12+df[i-1,]$N_c2b12))/(2*(Nm+Nf))
    df[i,]$p_b2<-(2*(df[i-1,]$N_a11b22+df[i-1,]$N_c1b22+df[i-1,]$N_c2b22)+(df[i-1,]$N_a11b12+df[i-1,]$N_c1b12+df[i-1,]$N_c2b12))/(2*(Nm+Nf))
    
  }
  
  # tail(df)
  # 
  # cv<-data.frame(matrix(777,ncol=13,nrow=1))
  # colnames(cv)<-c("N_a11b11","N_a11b12","N_a11b22","N_c1b11","N_c1b12","N_c1b22","N_c2b11","N_c2b12","N_c2b22","p_c1","p_c2","p_b1","p_b2")
  # 
  # for (i in 1:13){
  #   
  #   cv[,i]<-sd(df[c((0.8*endtime):endtime),i+3])/mean(df[c((0.8*endtime):endtime),i+3])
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
  # plot(x = c(1:endtime),y = df[c(1:endtime),]$N_c1b11,type="l",ylim = c(0,K))
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_c1b12,type="l",lty=2)
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_c1b22,type="l",lty=3)
  # 
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_c2b11,type="l",lty=1,col="red")
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_c2b12,type="l",lty=2,col="red")
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$N_c2b22,type="l",lty=3,col="red")
  # 
  # plot(x = c(1:endtime),y = df[c(1:endtime),]$p_c1,type="l",ylim=c(0,1))
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$p_c2,type="l",lty=2)
  # 
  # plot(x = c(1:endtime),y = df[c(1:endtime),]$p_b1,type="l",ylim=c(0,1))
  # lines(x = c(1:endtime),y = df[c(1:endtime),]$p_b2,type="l",lty=2)
  # 
  # dev.off()
  
  parameters<-data.frame(matrix(c(lambdaL_homo,lambdaL_hete,lambdaL_com1,lambdaL_com2,N_com1,N_com2,G,msys,dominance,p0_c1),ncol=10,byrow = TRUE))
  colnames(parameters)<-c("lambdaL_homo","lambdaL_hete","lambdaL_com1","lambdaL_com2","N_com1","N_com2","G","msys","dominance","p0_c1_b1")
  df2<-cbind(df,parameters)
  write_csv(df2[c(80:100),],paste0(lambdaL_homo,"_",lambdaL_hete,"_",lambdaL_com1,"_",lambdaL_com2,"_",N_com1,"_",N_com2,"_",G,"_",msys,"_",dominance,"_",p0_c1,".csv"))
  # write_csv(cv,paste0("cv_",lambdaL_homo,"_",lambdaL_hete,"_",lambdaL_com1,"_",lambdaL_com2,"_",N_com1,"_",N_com2,"_",G,"_",msys,"_",dominance,".csv"))
  
}

