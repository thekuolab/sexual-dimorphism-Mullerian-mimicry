library(tidyverse)
library(parallel)
source("color_W_pref_auto_female_homo.R")

# 1. General analyses
lambdaL_homo<-seq(0.01,0.4,length.out=20)
lambdaL_hete<-seq(0.01,0.4,length.out=20)
G<-c(0.4,0.9)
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
clusterExport(clust,"color_W_pref_auto_female_homo")
clusterExport(clust,"parameter.space")

parApply(cl = clust,parameter.space,1,function(y){color_W_pref_auto_female_homo(lambdaL_homo = as.numeric(y["lambdaL_homo"]),lambdaL_hete = as.numeric(y["lambdaL_hete"]),lambdaL_com1 = 0.01,
                                                                    lambdaL_com2 = 0.01,G = as.numeric(y["G"]),N_com1 = 10000,N_com2 = as.numeric(y["N_com2"]),msys = y["msys2"],dominance = y["dom2"],
                                                                    p0_b2 = 0.5,p0_b1 = 0.5,p0_c2 = 0.5,p0_c1 = 0.5)})

stopCluster(clust)


files<-list.files("D:/Desktop/color_W_pref_auto/data4")

data<-data.frame(matrix(999,ncol = 25,nrow=length(files)))
colnames(data)<-c("A_a11","A_c1","A_c2","N_a11b11","N_a11b12","N_a11b22","N_c1b11","N_c1b12","N_c1b22",
                  "N_c2b11","N_c2b12","N_c2b22","p_c1","p_c2","p_b1","p_b2","lambdaL_homo","lambdaL_hete",
                  "lambdaL_com1","lambdaL_com2","N_com1","N_com2","G","msys","dominance")


for (i in 1:length(files)){
  
  df<-read.csv(paste0("D:/Desktop/color_W_pref_auto/data4/",files[i]))
  data[i,]<-df[nrow(df),c(1:25)]
  
}

write_csv(data,"color_W_pref_auto_female_homo.csv")


# 2. Testing minimum allele frequencies for c1 and b1
lambdaL_homo<-seq(0.01,0.4,length.out=20)
lambdaL_hete<-seq(0.01,0.4,length.out=20)
G<-c(0,0.4,0.9)
N_com2<-c(0,10000)
# dom<-"null"
p0_c1_b1<-c(0.99,0.999)

all_combo<-expand.grid(lambdaL_homo,lambdaL_hete,G,N_com2,p0_c1_b1)
parameter.space1<-as.data.frame(matrix(unlist(all_combo[all_combo$Var2>all_combo$Var1,]),ncol = 5))
parameter.space2<-as.data.frame(matrix(unlist(all_combo[all_combo$Var2<all_combo$Var1,]),ncol = 5))
parameter.space3<-rbind(parameter.space1,parameter.space2)

colnames(parameter.space3)<-c("lambdaL_homo","lambdaL_hete","G","N_com2","p0_c1_b1")
# parameter.space3$dom2<-ifelse(parameter.space3$dom==1,"co2","null")

# parameter.space<- parameter.space3 %>% filter(!(dom2=="co2" & N_com2==0))

no.Cores<-detectCores()
clust<-makeCluster(no.Cores, setup_timeout = 0.5)

clusterEvalQ(clust,library(tidyverse))
clusterExport(clust,"color_W_pref_auto")
clusterExport(clust,"parameter.space3")

parApply(cl = clust,parameter.space3,1,function(y){color_W_pref_auto(lambdaL_homo = as.numeric(y["lambdaL_homo"]),lambdaL_hete = as.numeric(y["lambdaL_hete"]),lambdaL_com1 = 0.01,
                                                                     lambdaL_com2 = 0.01,G = as.numeric(y["G"]),N_com1 = 10000,N_com2 = as.numeric(y["N_com2"]),msys = "lott",dominance = "null",
                                                                     p0_c1 = as.numeric(y["p0_c1_b1"]),p0_c2 = 1-as.numeric(y["p0_c1_b1"]),p0_b1 = as.numeric(y["p0_c1_b1"]),p0_b2 = 1-as.numeric(y["p0_c1_b1"]))})

stopCluster(clust)



files<-list.files("D:/Desktop/color_W_pref_auto/data3")

firstfile<-read_csv(paste0("D:/Desktop/color_W_pref_auto/data3/",files[1]))

data<-data.frame(matrix(999,ncol = ncol(firstfile),nrow=length(files)))
colnames(data)<-colnames(firstfile)
data[1,]<-firstfile[nrow(firstfile),]


for (i in 2:length(files)){
  
  df<-read.csv(paste0("D:/Desktop/color_W_pref_auto/data3/",files[i]))
  data[i,]<-df[nrow(df),]
  
}

color_W_pref_auto_p0<-read_csv("color_W_pref_auto_p0.csv")
color_W_pref_auto_p02<-rbind(color_W_pref_auto_p0,data)


write_csv(color_W_pref_auto_p02,"color_W_pref_auto_p0_2.csv")



