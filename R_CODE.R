#########################################################################
# R CODE accompagnant le chapitre
#
# Quand l'évaluateur devient l'évalué : 
# Etude des désaccords au travers une approche statistique
#
# Auteure: Sophie Vanbelle
# Contact: sophie.vanbelle@maastrichtuniversity.nl
#
# version 05/12/2025
#########################################################################

#################################
# Installation des librairies
#################################

#Charge les librairies necessaires et les installe si elles ne sont pas déjà installées
if (!require(nlme)) install.packages('nlme')        # Pour le diagramme en treilli
if (!require(ggplot2)) install.packages('ggplot2')  # Pour le diagramme en treilli
if (!require(irr)) install.packages('irr')  # Pour claculer le coefficient de corrélation intraclasse
if (!require(boot)) install.packages('boot')  # Pour determiner l'intervalle de confiance par la méthode du bootstrap
if (!require(cccrm)) install.packages('cccrm')  # Pour determiner le coefficient de correlation de concordance (plus de deux évaluateurs)
if (!require(DescTools)) install.packages('DescTools')  # Pour determiner le coefficient de correlation de concordance (deux évalauteurs)


#################################################
# INDIQUER L'ADRESSE OU LES FICHIERS SONT SAUVES
#################################################

wd<-"C:/Users/sophie.vanbelle/Desktop/Accord/"
setwd(wd)

#################################################
# CHARGER LES FONCTIONS ECRITES POUR LE CHAPITRE
#################################################

source("./FUNCTIONS_120525.R") #Charge les fonctions écrites pour le chapitre



#############################
# Lecture du jeu de donn??es 
#############################


examen<-read.csv("./examen.csv")

examen_C<-examen[,1:5]
examen_O<-examen[,6:10]
examen_B<-examen[,11:15]


########################################
# Statistiques descriptives - Tableau 1
########################################


# Echelle ordinale par évaluateur
#################################

#Nom des cat??gories
cats <- c("Echec",
          "Réussite",
          "Réussite avec mention",
          "Réussite avec mention spéciale")

# Fonction pour calculer les pourcentage à une décimale
col_perc <- function(x) {
  round(100*table(x)/99, 1)
}

# Calcul des fréquences pour chaque évaluateur
rows <- t(sapply(examen_O[,1:5], col_perc))

# Nom des évaluateurs
rownames(rows) <- paste0("Evaluateur_", 1:5)

# Ligne total
total_row <- round(100 * table(unlist(examen_O)) / (99*5), 1)

# Table pour l'échelle ordinale
result_o <- rbind(rows, Total = total_row)

result_o


# Echelle quantitative par évaluateur
######################################

# Fonction pour calculer la moyenne, l'écart-type et la médiane
stats_fun <- function(x) {
  c(
    Moyenne   = round(mean(x),1),
    Ecart_type     = round(sd(x),1),
    M??diane = round(median(x),1)
  )
}

# Calcul des statistiques descriptives pour chaque évaluateur
rows <- t(sapply(examen_C[,1:5], stats_fun))

# Nom des évaluateurs
rownames(rows) <- paste0("Evaluateur_", 1:5)

# Calcul de la ligne total
total_row <- stats_fun(unlist(examen_C[,1:5]))

# Table pour l'échelle quantitative
result_q <- rbind(rows, Total = total_row)

# Show the final table
result_q



# Diagramme en bo??te
########################


boxplot(examen_C[,1:5],
        names = 1:5,
        main = "",
        xlab = "Evaluateur",
        ylab = "Score")




# Graphique en treillis
########################

# Création d'un jeu de données en format long

data_long  <- as.vector(as.matrix(examen_C))
n          <- nrow(examen_C)

subject    <- factor(rep(1:n, each = 5))      # 1 à n répété pour chaque évaluateur
measure    <- factor(rep(1:5, times = n))     # Evaluateurs 1 à 5
method2    <- factor(rep(1, length(data_long)))  # vecteur de 1 en format facteur


ggplot(data = groupedData(data_long ~ method2 |subject, order.groups = TRUE,inner=method2), mapping = aes(x = data_long, y = subject,group=interaction(method2, subject))) +
  geom_line(mapping = aes(colour =method2),show.legend = FALSE)+geom_point(mapping = aes(colour = method2,size=1), alpha = 0.5,show.legend = FALSE)+xlab("Note")+
  ylab("Identifiants des livrets tries par note moyenne")+theme(text = element_text(size=rel(1.8)),axis.text.y=element_blank(),axis.text=element_text(size=11))+ggtitle("")




########################################
# Indices absolus d'accord - Tableau 2
########################################


# Echelle binaire
##################

#qo: bootstrap avec 5000 replications
#fixer le "seed" pour des résultats reproductibles
set.seed(123)
results.qo <- boot(data=examen_B,statistic=qo_within,R=5000)
#plot(results.qo) #produit un histogramme avec des MSD obtenues à chaque itération de bootstrap
print(results.qo)
boot.ci(results.qo, type="perc") #intervalle de confiance obtenu par la méthode des percentiles "?boot.ci" pour d'autres options




# Echelle ordinale
##################

#qo: bootstrap avec 5000 replications
#fixer le "seed" pour des résultats reproductibles
set.seed(123)
results.qo <- boot(data=examen_O,statistic=qo_within,R=5000)
#plot(results.qo) #produit un histogramme avec des MSD obtenues à chaque itération de bootstrap
print(results.qo)
boot.ci(results.qo, type="perc") #intervalle de confiance obtenu par la méthode des percentiles "?boot.ci" pour d'autres options



#MAD: bootstrap avec 5000 replications

#fixer le "seed" pour des résultats reproductibles
set.seed(123)
results.MAD <- boot(data=examen_O,statistic=MAD_within,R=5000)
#plot(results.MAD) #produit un histogramme avec des MSD obtenues à chaque itération de bootstrap
print(results.MAD)
boot.ci(results.MAD, type="perc") #intervalle de confiance obtenu par la méthode des percentiles "?boot.ci" pour d'autres options


#MSD: bootstrap avec 5000 replications
set.seed(123)

results.MSD <- boot(data=examen_O,statistic=MSD_within,R=5000)
#plot(results.MSD) 
print(results.MSD) 
boot.ci(results.MSD, type="perc") 

  
# Echelle quantitative
######################

#qo: bootstrap avec 5000 replications

#fixer le "seed" pour des résultats reproductibles
set.seed(123)
results.qo <- boot(data=examen_C,statistic=qo_within,R=5000)
#plot(results.qo) #produit un histogramme avec des MSD obtenues à chaque itération de bootstrap
print(results.qo)
boot.ci(results.qo, type="perc") #intervalle de confiance obtenu par la méthode des percentiles "?boot.ci" pour d'autres options


#MAD: bootstrap avec 5000 replications

set.seed(123)
results.MAD <- boot(data=examen_C,statistic=MAD_within,R=5000)
#plot(results.MAD) 
print(results.MAD)
boot.ci(results.MAD, type="perc")


#MSD: bootstrap avec 5000 replications
set.seed(123)

results.MSD <- boot(data=examen_C,statistic=MSD_within,R=5000)
#plot(results.MSD) 
print(results.MSD) 
boot.ci(results.MSD, type="perc") 


#RMSD: bootstrap avec 5000 replications
set.seed(123)
results.RMSD <- boot(data=examen_C,statistic=RMSD_within,R=5000)
#plot(results.RMSD)
print(results.RMSD)
boot.ci(results.RMSD, type="perc")



########################################
# Indices relatifs d'accord - Tableau 4
########################################

#Argument
#data: Tableau NxR. Chaque ligne représente les R évaluations d'un participant
#weight: "binary" correspond ?? pas de poids, "linear" aux poids lineaires (MAD), "quadratic" aux poids quadratiques (MSD)
#chance: défintion de la chance basée sur 
# 1: classifications totalement aléatoires (version Brennan et Prediger)
# 2: le style de chaque évaluateur est pris en compte (version Cohen)
# 3: style commun pour tous les évaluateurs (version Fleiss)


# Echelle binaire
##################
kappaw(examen_B+1,"binary",2)

# Echelle ordinale
##################

# Kappa de Cohen
kappaw(examen_O,"binary",2)

# Kappa pondéré linéaire
kappaw(examen_O,"linear",2)

# Kappa pondéré quadratique
kappaw(examen_O,"quadratic",2)

# Echelle quantitative
######################

#Coefficient de correlation de concordance
CCC_within(examen_C)

#Coefficient de correlation intra-classe basé sur un modèle ANOVA à deux effets aléatoires, ICC(A,1)
icc(data.frame(examen_C), model = "twoway", type = "agreement", unit = "single", r0 = 0, conf.level = 0.95)



########################################
# Calculs de taille d'échantillon
########################################

# Voir les applications shiny correspondantes




