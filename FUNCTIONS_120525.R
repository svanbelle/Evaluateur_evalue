###############################################################
# R FUCTIONS
# Quand l’évaluateur devient l’évalué : 
# étude des désaccords au travers une approche statistique
#
# Auteure: Sophie Vanbelle
# Contact: sophie.vanbelle@maastrichtuniversity.nl
#
# version 05/12/2025
#########################################################################



#################################
# MSD, RMSD pour deux évaluateurs
#################################

#Description
#Cette fonction determine MSD,RMSD et MAD pour deux évaluateurs

#Argument
#dat: Tableau de dimension Nx2 matrix. Chaque ligne représente les deux évaluations d'un participant

#Résultat
# Rend la valeur de MSD, RMSD ou MAD

MSD<-function(dat){return(mean((dat[,1]-dat[,2])^2))}              # Déviation carrée moyenne (mean square deviation)
RMSD<-function(dat){return(sqrt(mean((dat[,1]-dat[,2])^2)))}       # Racine carrée de la déviation carrée moyenne (root mean square deviation)
MAD<-function(dat){return(mean(abs(dat[,1]-dat[,2])))}             # Déviation absolue moyenne (mean absolute deviation)
qo<-function(dat){return(mean(as.numeric(dat[,1]!=dat[,2])))}      # Désaccord


#############################################
# qo, MSD, RMSD, MAD entre plusieurs évaluateurs 
#############################################

#Description
#Cette fonction détermine MSD, RMSD et MAD entre plusieurs évaluateurs
#Example: évaluateurs 1, 2 et 3. La fonction retourne la moyenne entre les paires (1,2), (1,3) et (2,3) 


#Argument
#data.within: Tableau NxR. Chaque ligne représente les R évaluations d'un participant
#ind: index d'identification du participant (nécessaire pour le bootstrap) 

#Résultat
#within group MSD, RMSD or MAE

MSD_within<-function(data.within,ind){
  
#Nombre d'évalauteurs
  nrat<-ncol(data.within) 

#Détermination de toutes les paires d'évaluateurs
  comb_<- expand.grid(x = 1:nrat, y = 1:nrat)
  comb<-comb_[comb_$x>comb_$y,]
  ncomb<-nrow(comb)

#Calcul de MSD
  return(mean(sapply(1:ncomb, function(i) MSD(cbind(data.within[ind,comb[i,1]],data.within[ind,comb[i,2]])))))
}


RMSD_within<-function(data.within,ind){
  
  nrat<-ncol(data.within)
  comb_<- expand.grid(x = 1:nrat, y = 1:nrat)
  comb<-comb_[comb_$x>comb_$y,]
  ncomb<-nrow(comb)
  
  return(mean(sapply(1:ncomb, function(i) RMSD(cbind(data.within[ind,comb[i,1]],data.within[ind,comb[i,2]])))))
}


MAD_within<-function(data.within,ind){
  
  nrat<-ncol(data.within)
  comb_<- expand.grid(x = 1:nrat, y = 1:nrat)
  comb<-comb_[comb_$x>comb_$y,]
  ncomb<-nrow(comb)
  
  return(mean(sapply(1:ncomb, function(i) MAD(cbind(data.within[ind,comb[i,1]],data.within[ind,comb[i,2]])))))
}



qo_within<-function(data.within,ind){
  
  nrat<-ncol(data.within)
  comb_<- expand.grid(x = 1:nrat, y = 1:nrat)
  comb<-comb_[comb_$x>comb_$y,]
  ncomb<-nrow(comb)
  
  return(mean(sapply(1:ncomb, function(i) qo(cbind(data.within[ind,comb[i,1]],data.within[ind,comb[i,2]])))))
}


#############################################
# kappa non pondéré et pondéré
#############################################

#Description
#Cette fonction détermine la valeur des différentes version de kappa entre plusieurs évaluateurs


#Argument
#data: Tableau NxR. Chaque ligne représente les R évaluations d'un participant
#weight: "binary" correspond à pas de poids, "linear" aux poids lineaires (MAD), "quadratic" aux poids quadratiques (MSD)
#chance: défintion de la chance basée sur 
# 1: classifications totalement aléatoires (version Brennan et Prediger)
# 2: le style de chaque évaluateur est pris en compte (version Cohen)
# 3: style commun pour tous les évaluateurs (version Fleiss)


#Résultat
#La valeur du kappa choisi (kappa), l'intervalle de confiance (LOW, HIGH) et l'intervalle de confiance avec la transformation de Fisher (LOW.Z, HIGH.Z)


kappaw<-function(data,weight,chance)
{
  check<-all(sweep(data,MARGIN=1,STATS=data[,1],FUN="=="))
  
  if (check==TRUE){
    return(list("ICC"=1,
                "LOW"=1,
                "HIGH"=1,
                "LOW.Z"=1,
                "HIGH.Z"=1
    ))
  }
  if (check==FALSE){
    n<-nrow(data)
    nrat<-ncol(data)
    npair<-nrat*(nrat-1)/2
    if (min(data==0)){data<-data+1}
    all<-c(data.matrix(data))
    all.f<-factor(all,levels=names(table(all)))
    ncat<-nlevels(all.f)    		#number of categories of the scale
    score <- matrix(1:ncat, nrow = ncat, ncol = ncat, byrow = TRUE)
    
    if (weight=="binary"){
      w<-diag(ncat)
    }
    if (weight=="linear"){
      w<-1-abs(score - t(score))/(ncat-1)
    }
    if (weight=="quadratic"){
      w<-1-(score - t(score))^2/(ncat-1)^2
    }
    
    freq<-t(sapply(1:n,fun2<-function(i){ table(factor(data[i,],levels=names(table(all))))}))
    
    p<-matrix(NA,nrow=ncat,ncol=ncat)
    oprim<-rep(NA,n)
    for (h in 1:n){
      for (i in 1:ncat){
        for (j in 1:ncat){
          if (i==j){
            p[i,j]<-w[i,j]*freq[h,i]*(freq[h,i]-1)/(nrat*(nrat-1))
          }
          if (i!=j){
            p[i,j]<-w[i,j]*freq[h,i]*freq[h,j]/(nrat*(nrat-1))
          }
        }
        
      }
      oprim[h]<-sum(p)
    }
    
    P_o<-mean(oprim)
    
    
    if (chance==1){
      #chance=1
      eprim<-rep(NA,n)
      p_j<-rep(1/ncat,ncat)
      eprim_tmp<-matrix(NA,nrow=n,ncol=nrat)
      eprim<-rep(NA,n)
      
      for (h in 1:n){
        for (r in 1:nrat){
          temp<-rep(NA,nrat-1)
          l<-1
          for (s in setdiff(1:nrat,r)){
            temp[l]<-sum(p_j*w[,data[h,s]])
            l<-l+1
          }
          eprim_tmp[h,r]<-sum(temp)
        }
        eprim[h]<-sum(eprim_tmp[h,])/(nrat*(nrat-1))
      }
      
      P_e<-mean(eprim)
      
      d1<-sum(((1-P_e)*oprim-2*(1-P_o)*eprim)^2)/n
      d2<-(P_o*P_e-2*P_e+P_o)^2
      var<-(d1-d2)/(n*(1-P_e)^4)
      kappa<-(P_o-P_e)/(1-P_e)
    }
    
    if (chance==3){
      #chance=3
      eprim<-rep(NA,n)
      p_j<-colMeans(sweep(freq,1,nrat,"/"))
      eprim_tmp<-matrix(NA,nrow=n,ncol=nrat)
      eprim<-rep(NA,n)
      
      for (h in 1:n){
        for (r in 1:nrat){
          temp<-rep(NA,nrat-1)
          l<-1
          for (s in seq(1,nrat)[-r]){
            temp[l]<-sum(p_j*w[,data[h,s]])
            l<-l+1
          }
          eprim_tmp[h,r]<-sum(temp)
        }
        eprim[h]<-sum(eprim_tmp[h,])/(nrat*(nrat-1))
      }
      
      P_e<-mean(eprim)
      
      d1<-sum(((1-P_e)*oprim-2*(1-P_o)*eprim)^2)/n
      d2<-(P_o*P_e-2*P_e+P_o)^2
      var<-(d1-d2)/(n*(1-P_e)^4)
      kappa<-(P_o-P_e)/(1-P_e)
    }
    
    
    if (chance==2){
      #chance=2
      eprim<-rep(NA,n)
      M<-replicate(nrat,matrix(0,ncol=ncat,nrow=1), simplify=FALSE)
      M<-lapply(1:nrat,f1<-function(idd){prop.table(table(factor(data[,idd],levels=names(table(all)))))})
      eprim_tmp<-matrix(NA,nrow=n,ncol=nrat)
      eprim<-rep(NA,n)
      
      for (h in 1:n){
        for (r in 1:nrat){
          temp<-rep(NA,nrat-1)
          l<-1
          for (s in seq(1,nrat)[-r]){
            temp[l]<-sum(M[[r]]*w[,data[h,s]])
            l<-l+1
          }
          eprim_tmp[h,r]<-sum(temp)
        }
        eprim[h]<-sum(eprim_tmp[h,])/(nrat*(nrat-1))
      }
      
      P_e<-mean(eprim)
      
      d1<-sum(((1-P_e)*oprim-2*(1-P_o)*eprim)^2)/n
      d2<-(P_o*P_e-2*P_e+P_o)^2
      var<-(d1-d2)/(n*(1-P_e)^4)
      kappa<-(P_o-P_e)/(1-P_e)
    }
    
    z.kap<-Z.transform(kappa,sqrt(var))
    
    return(list("Kappa"=kappa,
                "LOW"=kappa-1.96*sqrt(var),
                "HIGH"=min(1,kappa+1.96*sqrt(var)),
                "LOW.Z"=unlist(unname(z.kap[1])),
                "HIGH.Z"=unlist(unname(z.kap[2]))
    ))
  }
}



Z.transform<-function(point,se){
  z_point<-0.5*log((1+point)/(1-point))
  z_se<-sqrt(se^2/(1-point^2)^2)
  z_lower<-z_point-1.96*z_se
  z_upper<-z_point+1.96*z_se
  lower<-(exp(2*z_lower)-1)/(exp(2*z_lower)+1)
  upper<-(exp(2*z_upper)-1)/(exp(2*z_upper)+1)
  
  return(list("z.low"=lower,"z.hig"=upper))
}


#############################################
# coefficient de correlation de concordance
#############################################

#Description
#Cette fonction détermine la valeur du coefficient de correlation de concordance


#Argument
#dataset: Tableau NxR. Chaque ligne représente les R évaluations d'un participant


#Résultat
#La valeur du coefficient de correlation de concordance et son intervalle de confiance à 95%


CCC_within<-function(dataset){
  
  
  dat<-dataset
  
  
  ns <- nrow(dat) #Number of subjects
  nmet<-ncol(dat)
  
  if (nmet>2){
    y<-c(data.matrix(dat,rownames.force =NA))
    met<-as.factor(rep(seq(from=1,to=nmet),each=ns))
    id<-as.factor(rep(seq(1,ns),nmet))
    
    dades<-data.frame(cbind(y,met,id))
    # Model with no interaction;
    
    CCC<-ccc_vc(dataset=dades,ry="y",rind="id",rmet="met")
    
    return(unname(CCC$ccc[c(1,2,3)]))
  }
  
  if (nmet==2){
    return(unlist(unname(CCC(dataset[,1],dataset[,2])$rho.c)))
  }
  
  
  
}




#################################   end   ##########################################################

