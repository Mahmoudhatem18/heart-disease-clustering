library(dplyr)
library(cluster)

setwd("D:/Inference Project")
getwd()

hd <- read.csv("Heartdiseas.csv", na.strings = "")

dim(hd)
names(hd)
str(hd)
summary(hd)


#DATA CLEANING
sum(duplicated(hd))
hdclean <- hd[!duplicated(hd), ]
dim(hdclean)

colSums(is.na(hdclean))
hdclean <- na.omit(hdclean)
sum(is.na(hdclean))
dim(hdclean)

summary(hdclean)
table(hdclean$sex)
table(hdclean$cp)
table(hdclean$fbs)
table(hdclean$restecg)
table(hdclean$exang)
table(hdclean$slope)

hdclean$id <- NULL
names(hdclean)
dim(hdclean)

par(mfrow = c(1, 2))
boxplot(hdclean$chol, col = "lightblue",
        main = "Cholesterol Boxplot", ylab = "chol")
rug(hdclean$chol, side = 2)

boxplot(hdclean$trestbps, col = "lightgreen",
        main = "Blood Pressure Boxplot", ylab = "trestbps")
rug(hdclean$trestbps, side = 2)
par(mfrow = c(1, 1))

par(mfrow = c(1, 2))
hist(hdclean$age, col = "lightblue", breaks = 10,
     main = "Age Distribution", xlab = "Age")
hist(hdclean$thalach, col = "lightgreen", breaks = 10,
     main = "Max Heart Rate Distribution", xlab = "thalach")
par(mfrow = c(1, 1))

plot(hdclean$age, hdclean$thalach, pch = 19, col = "darkblue",
     main = "Age vs Max Heart Rate",
     xlab = "Age", ylab = "Max Heart Rate (thalach)")

hd.feat <- mutate(hdclean,
                  hr.pct = thalach / (220 - age),
                  rpp = (trestbps * thalach) / 1000)
names(hd.feat)
dim(hd.feat)

par(mfrow = c(1, 2))
hist(hd.feat$hr.pct, col = "lightblue", breaks = 10,
     main = "HR Percentage (hr.pct)", xlab = "thalach / (220 - age)")
hist(hd.feat$rpp, col = "lightgreen", breaks = 10,
     main = "Rate Pressure Product (rpp)", xlab = "(trestbps * thalach) / 1000")
par(mfrow = c(1, 1))

hdscale <- scale(hd.feat)
head(hdscale, 3)
round(colMeans(hdscale), 2)

set.seed(123)

distanceMatrix <- dist(hdscale)
totWithinss <- numeric(10)
silhouetteScores <- numeric(10)

totWithinss[1] <- kmeans(hdscale, centers = 1, nstart = 25)$tot.withinss

for (clustersCount in 2:10) {
  kmeansModel <- kmeans(hdscale, centers = clustersCount, nstart = 25)
  totWithinss[clustersCount] <- kmeansModel$tot.withinss
  
  silhouetteResult <- silhouette(kmeansModel$cluster, distanceMatrix)
  silhouetteScores[clustersCount] <- mean(silhouetteResult[, 3])
}

par(mfrow = c(1, 2))
plot(1:10, totWithinss, type = "b", pch = 19, col = "darkblue",
     xlab = "Number of Clusters (k)",
     ylab = "Total Within-Cluster SS",
     main = "Elbow Method")

plot(2:10, silhouetteScores[2:10], type = "b", pch = 19, col = "darkred",
     xlab = "Number of Clusters (k)",
     ylab = "Average Silhouette Score",
     main = "Silhouette Method")
par(mfrow = c(1, 1))

silhouette.table <- data.frame(
  Clusters = 2:10,
  Silhouette = round(silhouetteScores[2:10], 4)
)
print(silhouette.table)


# ==============================================================================
# CLUSTERING PIPELINE (Applied consistently across K-Means, C-Means, GMM, DBSCAN)
# 1. Model Fitting & Tuning  -> 2. Silhouette Score -> 3. K-Means Comparison
# 4. Unscaled Medical Profile -> 5. 2D Scatter Plots (age/thalach & hr.pct/rpp)
# ==============================================================================

#KMEAN
bestClustersCount <- 2
set.seed(123)

kmeansFinalModel <- kmeans(hdscale, centers = bestClustersCount, nstart = 25)

kmeansFinalModel$size
kmeansFinalModel$tot.withinss
kmeansFinalModel$betweenss

kmeansVarianceExplained <- (kmeansFinalModel$betweenss / kmeansFinalModel$totss) * 100
round(kmeansVarianceExplained, 2)

# Evaluate clustering quality using average Silhouette score
kmeansSilhouetteResult <- silhouette(kmeansFinalModel$cluster, distanceMatrix)
kmeansSilhouetteAverage <- mean(kmeansSilhouetteResult[, 3])
round(kmeansSilhouetteAverage, 4)

# Medical Profiling: calculate unscaled feature means per cluster for clinical interpretation
hdkmean <- hd.feat
hdkmean$Cluster <- kmeansFinalModel$cluster
kmeansMedicalProfile <- aggregate(. ~ Cluster, data = hdkmean, FUN = mean)
round(kmeansMedicalProfile, 2)

# Visualize clusters side-by-side: (Age vs Max Heart Rate) and (hr.pct vs rpp)
par(mfrow = c(1, 2))
plot(hdscale[, "age"], hdscale[, "thalach"],
     col = kmeansFinalModel$cluster,
     pch = 19,
     xlab = "Age (Scaled)",
     ylab = "Max Heart Rate (Scaled)",
     main = "K-Means: Age vs Heart Rate")
points(kmeansFinalModel$centers[, c("age", "thalach")],
       col = "gold", pch = 8, cex = 2, lwd = 2)

plot(hdscale[, "hr.pct"], hdscale[, "rpp"],
     col = kmeansFinalModel$cluster,
     pch = 19,
     xlab = "HR Percentage - hr.pct (Scaled)",
     ylab = "Heart Workload - rpp (Scaled)",
     main = "K-Means: hr.pct vs rpp")
points(kmeansFinalModel$centers[, c("hr.pct", "rpp")],
       col = "gold", pch = 8, cex = 2, lwd = 2)
par(mfrow = c(1, 1))


#CMEANS
library(e1071)
set.seed(123)

cmeansFinalModel <- cmeans(hdscale, centers = bestClustersCount, m = 1.2)

cmeansFinalModel$size
head(round(cmeansFinalModel$membership, 3), 10)

cmeansMaxMembership <- apply(cmeansFinalModel$membership, 1, max)
borderlinePatientsCount <- sum(cmeansMaxMembership < 0.60)
borderlinePatientsCount

cmeansSilhouetteResult <- silhouette(cmeansFinalModel$cluster, distanceMatrix)
cmeansSilhouetteAverage <- mean(cmeansSilhouetteResult[, 3])
round(cmeansSilhouetteAverage, 4)

# Cross-tabulate against baseline K-Means to measure clustering agreement
table(KMeans = kmeansFinalModel$cluster, CMeans = cmeansFinalModel$cluster)

hdcmean <- hd.feat
hdcmean$Cluster <- cmeansFinalModel$cluster
cmeansMedicalProfile <- aggregate(. ~ Cluster, data = hdcmean, FUN = mean)
round(cmeansMedicalProfile, 2)

par(mfrow = c(1, 2))
plot(hdscale[, "age"], hdscale[, "thalach"],
     col = cmeansFinalModel$cluster,
     pch = 19,
     xlab = "Age (Scaled)",
     ylab = "Max Heart Rate (Scaled)",
     main = "Fuzzy C-Means: Age vs Heart Rate")
points(cmeansFinalModel$centers[, c("age", "thalach")],
       col = "gold", pch = 8, cex = 2, lwd = 2)

plot(hdscale[, "hr.pct"], hdscale[, "rpp"],
     col = cmeansFinalModel$cluster,
     pch = 19,
     xlab = "HR Percentage - hr.pct (Scaled)",
     ylab = "Heart Workload - rpp (Scaled)",
     main = "Fuzzy C-Means: hr.pct vs rpp")
points(cmeansFinalModel$centers[, c("hr.pct", "rpp")],
       col = "gold", pch = 8, cex = 2, lwd = 2)
par(mfrow = c(1, 1))

#GMM
library(mclust)
set.seed(123)

gmmFinalModel <- Mclust(hdscale, G = bestClustersCount)

summary(gmmFinalModel)
gmmFinalModel$modelName
gmmFinalModel$BIC
head(round(gmmFinalModel$z, 3), 10)

gmmAlignedClusters <- ifelse(gmmFinalModel$classification == 1, 2, 1)

gmmSilhouetteResult <- silhouette(gmmAlignedClusters, distanceMatrix)
gmmSilhouetteAverage <- mean(gmmSilhouetteResult[, 3])
round(gmmSilhouetteAverage, 4)

# Cross-tabulate against baseline K-Means to measure clustering agreement
table(KMeans = kmeansFinalModel$cluster, GMM = gmmAlignedClusters)

hdgmm <- hd.feat
hdgmm$Cluster <- gmmAlignedClusters
gmmMedicalProfile <- aggregate(. ~ Cluster, data = hdgmm, FUN = mean)
round(gmmMedicalProfile, 2)

par(mfrow = c(1, 2))
plot(hdscale[, "age"], hdscale[, "thalach"],
     col = gmmAlignedClusters,
     pch = 19,
     xlab = "Age (Scaled)",
     ylab = "Max Heart Rate (Scaled)",
     main = "GMM: Age vs Heart Rate")
points(t(gmmFinalModel$parameters$mean)[, c("age", "thalach")],
       col = "gold", pch = 8, cex = 2, lwd = 2)

plot(hdscale[, "hr.pct"], hdscale[, "rpp"],
     col = gmmAlignedClusters,
     pch = 19,
     xlab = "HR Percentage - hr.pct (Scaled)",
     ylab = "Heart Workload - rpp (Scaled)",
     main = "GMM: hr.pct vs rpp")
points(t(gmmFinalModel$parameters$mean)[, c("hr.pct", "rpp")],
       col = "gold", pch = 8, cex = 2, lwd = 2)
par(mfrow = c(1, 1))

#DBSCAN
library(dbscan)

#bt7sb lkol patient el distance beno wben 5ames neighboor leh wba3den bn3mel sort mn elso8ayer llkebeer wel mkan ely el curve bytla3 feh fo2 faga2a hwa da a7sn value ll (eps)
kNNdistplot(hdscale, k = 5)
title("k-NN Distance Plot (k = 5) for DBSCAN")
abline(h = 3.2, lty = 2, col = "red")

# Hyperparameter Tuning for DBSCAN (eps):
# 1. Test multiple eps values (1.8 to 3.5) to compare cluster counts and noise points.
# 2. Inspect exact cluster sizes at (2.6, 2.8, 3.0) to check if the split is balanced
#    before finalizing eps = 3.2 (1 main cluster + 19 outliers).
epsValues <- c(1.8, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.5)
for (e in epsValues) {
  tempModel <- dbscan(hdscale, eps = e, minPts = 5)
  clustersNum <- max(tempModel$cluster)
  noiseNum <- sum(tempModel$cluster == 0)
  cat("eps =", e, "| Clusters =", clustersNum, "| Noise =", noiseNum, "\n")
}

for (e in c(2.6, 2.8, 3.0)) {
  cat("\n--- eps =", e, "---\n")
  print(table(dbscan(hdscale, eps = e, minPts = 5)$cluster))
}

dbscanEps <- 3.2  #Final value
dbscanMinPts <- 5
dbscanFinalModel <- dbscan(hdscale, eps = dbscanEps, minPts = dbscanMinPts)

#bnshoof ta2semet el clusters ezay
dbscanFinalModel
table(dbscanFinalModel$cluster) 

#bn7sb el sum bta3 el noise ely 3andna
dbscanNoiseCount <- sum(dbscanFinalModel$cluster == 0)
dbscanNoiseCount


nonNoiseIndex <- dbscanFinalModel$cluster != 0 #bn3ml hna filter meen noise wmeen laa
#lw 3andy 2 clusters aw aktar
if (length(unique(dbscanFinalModel$cluster[nonNoiseIndex])) > 1) {
  dbscanSilhouetteResult <- silhouette(dbscanFinalModel$cluster[nonNoiseIndex],
                                       dist(hdscale[nonNoiseIndex, ]))
  dbscanSilhouetteAverage <- mean(dbscanSilhouetteResult[, 3])
  #lw 3andy cluster wahda bs w fe noise
}else if (length(unique(dbscanFinalModel$cluster)) > 1) {
  dbscanSilhouetteResult <- silhouette(dbscanFinalModel$cluster, distanceMatrix)
  dbscanSilhouetteAverage <- mean(dbscanSilhouetteResult[, 3])
  #lw hya cluster wahda feha el 302 patient
} else {
  dbscanSilhouetteAverage <- NA
}

round(dbscanSilhouetteAverage, 4)  #bn3ml print lmotwaset el silhouette

# Cross-tabulate against baseline K-Means to measure clustering agreement
table(KMeans = kmeansFinalModel$cluster, DBSCAN = dbscanFinalModel$cluster) #compare ben clusters el kmean w dbscan

hddbscan <- hd.feat
hddbscan$Cluster <- dbscanFinalModel$cluster
dbscanMedicalProfile <- aggregate(. ~ Cluster, data = hddbscan, FUN = mean)
round(dbscanMedicalProfile, 2)

par(mfrow = c(1, 2))
plot(hdscale[, "age"], hdscale[, "thalach"],
     col = dbscanFinalModel$cluster + 1,
     pch = ifelse(dbscanFinalModel$cluster == 0, 4, 19),
     xlab = "Age (Scaled)",
     ylab = "Max Heart Rate (Scaled)",
     main = "DBSCAN: Age vs Heart Rate")

plot(hdscale[, "hr.pct"], hdscale[, "rpp"],
     col = dbscanFinalModel$cluster + 1,
     pch = ifelse(dbscanFinalModel$cluster == 0, 4, 19),
     xlab = "HR Percentage - hr.pct (Scaled)",
     ylab = "Heart Workload - rpp (Scaled)",
     main = "DBSCAN: hr.pct vs rpp")
par(mfrow = c(1, 1))


#MODELS COMPARISON
modelsComparison <- data.frame(
  Model = c("K-Means", "Fuzzy C-Means (m=1.2)", "GMM (VEV)", "DBSCAN (eps=3.2)"),
  Clusters = c(bestClustersCount, bestClustersCount, bestClustersCount, max(dbscanFinalModel$cluster)),
  NoisePoints = c(0, 0, 0, dbscanNoiseCount),
  Silhouette = round(c(kmeansSilhouetteAverage,
                       cmeansSilhouetteAverage,
                       gmmSilhouetteAverage,
                       dbscanSilhouetteAverage), 4)
)
modelsComparison