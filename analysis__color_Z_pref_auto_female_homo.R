library(tidyverse)
library(parallel)
source("color_Z_pref_auto_female_homo.R")

lambdaL_homo<-seq(0.01,0.4,length.out=20)
lambdaL_hete<-seq(0.01,0.4,length.out=20)
G<-c(0,0.4,0.9)
N_com2<-c(0,10000)
msys<-c("lott","poly")
dom<-c("co2","null")

all_combo<-expand.grid(lambdaL_homo,lambdaL_hete,G,N_com2,msys,dom)
parameter.space1<-as.data.frame(matrix(unlist(all_combo[all_combo$Var2>all_combo$Var1,]),ncol = 6))
parameter.space2<-as.data.frame(matrix(unlist(all_combo[all_combo$Var2<all_combo$Var1,]),ncol = 6))
parameter.space<-rbind(parameter.space1,parameter.space2)
colnames(parameter.space)<-c("lambdaL_homo","lambdaL_hete","G","N_com2","msys","dom")

parameter.space$msys2<-ifelse(parameter.space$msys==1,"lott","poly")
parameter.space$dom2<-ifelse(parameter.space$dom==1,"co2","null")

no.Cores<-detectCores()
clust<-makeCluster(no.Cores, setup_timeout = 0.5)

clusterEvalQ(clust,library(tidyverse))
clusterExport(clust,"color_Z_pref_auto_female_homo")
clusterExport(clust,"parameter.space")

parApply(cl = clust,parameter.space,1,function(y){color_Z_pref_auto_female_homo(lambdaL_homo = as.numeric(y["lambdaL_homo"]),lambdaL_hete = as.numeric(y["lambdaL_hete"]),lambdaL_com1 = 0.01,
                                                                    lambdaL_com2 = 0.01,G = as.numeric(y["G"]),N_com1 = 10000,N_com2 = as.numeric(y["N_com2"]),msys = y["msys2"],dominance = y["dom2"])})

stopCluster(clust)

files<-list.files("D:/Desktop/color_Z_pref_auto/data3")

data<-data.frame(matrix(999,ncol = 33,nrow=length(files)))
colnames(data)<-c("A_a11","A_a12","A_a22","A_a1","A_a2","N_a11b11","N_a11b12","N_a11b22","N_a12b11","N_a12b12",
                  "N_a12b22","N_a22b11","N_a22b12","N_a22b22","N_a1b11","N_a1b12","N_a1b22","N_a2b11","N_a2b12",
                  "N_a2b22","p_a1","p_a2","p_b1","p_b2","lambdaL_homo","lambdaL_hete","lambdaL_com1","lambdaL_com2",
                  "N_com1","N_com2","G","msys","dominance")


for (i in 1:length(files)){
  
  df<-read.csv(paste0("D:/Desktop/color_Z_pref_auto/data3/",files[i]))
  data[i,]<-df[nrow(df),]
  
}

write_csv(data,"color_Z_pref_auto_female_homo.csv")
