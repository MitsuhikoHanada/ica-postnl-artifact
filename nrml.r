library(MVN)
library(tidyr)

source("proc.r")

set.seed(298)

ntrials <- 1000

lr <- 0.1

algth <- c("InfomaxLeptokurtic", "InfomaxPlatykurtic", "fastICA")

seqbetaf <- 2^seq(0, 2, 0.5)   # array of parameter beta_f
nfactors  <- 3   # the number of factors
nobv <- 12   # the number of observation variables
N <- 1000  # sample size (number of observations)
noiseSD <- 0.1   # standard deviation of the noise

rst_dir <- "restults_normality_test"   # directory names to save results

# create a directory for the results files
if(!file.exists(rst_dir))
	dir.create(rst_dir, showWarnings = FALSE)  

betax <- 2   # beta_x for the generalized normal distribution used to transform observations nonlinearly. A value of 2 indicates Gaussianization.

resa_mvn_Xp <- c()
resa_mvn_Fp <- c()
resa_uni_Fi <- c()

# Main loop for the simulation
for(trial in 1:ntrials) {
	cat("Trial: ", trial, "\n")
	flush.console()
	for(betaf in seqbetaf) {
		resdat <- generate_data(betaf, noiseSD, nfactors , nobv, N)
	
		nfactors  <- ncol(resdat$A)
		nobv <- nrow(resdat$A)
		N <- nrow(resdat$X)

		for(pn in c("gaussianized", "non-transformed")) {

			Xs <- resdat$X
			if(pn == "gaussianized") {
				for(i in 1:nobv) {
					Xs[,i] <- trans_gn(Xs[,i], betax, -3.0, 3.0)
				}
			}
			Xp <- standardize(Xs)

			# multivariate normality test for observation data
			res_mvn_Xp <- mvn(Xp, mvn_test="hz")
			resa_mvn_Xp <- rbind(resa_mvn_Xp, c(trial, betaf, pn, res_mvn_Xp$multivariate_normality[,]))

			# principal component analysis and dimensionality reduction
			reso <- princomp(Xp, cor=TRUE, scores=TRUE)
			Fp <- reso$scores[,1:nfactors ]
			Fp <- sweep(Fp, 2, reso$sd[1:nfactors], FUN="/")
			Ap <- sweep(reso$loadings[, 1:nfactors ], 2, reso$sd[1:nfactors ], FUN="*")

			# multivariate normality test for dimensionality-reduced data
			res_mvn_Fp <- mvn(Fp, mvn_test="hz")
			resa_mvn_Fp <- rbind(resa_mvn_Fp, c(trial, betaf, pn, res_mvn_Fp$multivariate_normality[,]))

			for(alg in algth) {

				# ICA
				if(alg == "InfomaxLeptokurtic") {
					Tt <- InfoICA_Leptokurtic(Fp, lrate=lr)
				} else if(alg == "InfomaxPlatykurtic") {
					Tt <- InfoICA_Platykurtic(Fp, lrate=lr)
				} else {
					resf <- fastICA(Fp, nfactors )
					Tt <- resf$K %*% resf$W 
				}

				# factor scores and loadings rotated by ICA
				F_ica <- Fp %*% Tt
				A_ica <- Ap %*% Tt

				# multivariate normality test for dimensionality-reduced data. This test also returns the Anderson-Darling univariate normality test results for each column.
				res_mvn_Fi <- mvn(F_ica, mvn_test="hz")
				resa_uni_Fi <- rbind(resa_uni_Fi, cbind(trial, betaf, pn, alg, res_mvn_Fi$univariate_normality[,]))
			}
		}
	}

}

# unlist the elements in the result matrices
resa_mvn_Xp <- data.frame(lapply(as.data.frame(resa_mvn_Xp), unlist))
resa_mvn_Fp <- data.frame(lapply(as.data.frame(resa_mvn_Fp), unlist))
resa_uni_Fi <- data.frame(lapply(as.data.frame(resa_uni_Fi), unlist))

# rename columns 1, 2, and 3
colnames(resa_mvn_Xp)[1:3] <- c("No", "betaf", "pnl")
colnames(resa_mvn_Fp)[1:3] <- c("No", "betaf", "pnl")
colnames(resa_uni_Fi)[1:4] <- c("No", "betaf", "pnl", "algth")

# save the results of the normality tests
write.csv(resa_mvn_Xp, paste0(rst_dir, "/resa_mvn_Xp.csv") , row.names=FALSE)
write.csv(resa_mvn_Fp, paste0(rst_dir, "/resa_mvn_Fp.csv"), row.names=FALSE)
write.csv(resa_uni_Fi, paste0(rst_dir, "/resa_uni_Fi.csv"), row.names=FALSE)

# calculate the rejection rates in the multivariate normality test for the observations
pv <- resa_mvn_Xp$p.value 
pv[substr(pv, 1, 1)=="<"] <- 0.001  # convert p values less than 0.001 to 0.001
resa_mvn_Xp$p.value <- as.numeric(pv)
resa_mvn_Xp$nsg <- resa_mvn_Xp$p.value < 0.05 # logical values (TRUE/FALSE) regarding whether the p values are less than 0.05
tb_xp <- aggregate(nsg ~  betaf+pnl, resa_mvn_Xp, mean) # ratio of TRUE(1) to FALSE(0)

write.csv(tb_xp, paste0(rst_dir, "/mvn_xp.csv") , row.names=FALSE)

# calculate the rejection rates in the multivariate normality test for the dimensionality-reduced data
pv <- resa_mvn_Fp$p.value
pv[substr(pv, 1, 1)=="<"] <- 0.001 # convert p values less than 0.001 to 0.001
resa_mvn_Fp$p.value <- as.numeric(pv)
resa_mvn_Fp$nsg <- resa_mvn_Fp$p.value < 0.05 # logical values (TRUE/FALSE) regarding whether the p values are less than 0.05
tb_fp <- aggregate(nsg ~  betaf+pnl, resa_mvn_Fp, mean) # ratio of TRUE(1) to FALSE(0)

write.csv(tb_fp, paste0(rst_dir, "/mvn_fp.csv") , row.names=FALSE)

# calculate the occurrence rates of the number of factors for which the Anderson-Darling univariate normality test rejects normality in the ICA-rotated factor scores
pv <- resa_uni_Fi$p.value
pv[substr(pv, 1, 1)=="<"] <- 0.001 # convert p values less than 0.001 to 0.00
resa_uni_Fi$p.value <- as.numeric(pv)
resa_uni_Fi$nsg <- resa_uni_Fi$p.value < 0.05 # logical values (TRUE/FALSE) regarding whether the p values are less than 0.05
tb_fo1 <- aggregate(nsg ~ betaf+algth+pnl+No, resa_uni_Fi, sum) # count the normality rejections for each condition in a trial

# data frame for storing the counts
dat_gr  <- expand.grid(pnl=unique(tb_fo1$pnl), algth=unique(tb_fo1$algth), betaf=unique(tb_fo1$betaf), nsg=sort(unique(tb_fo1$nsg)))
dat_gr$nm <- NA

# save the occurrence rate for each condition in the corresponding cell of the result matrix
for(i in 1:nrow(dat_gr)) {
	dat_gr[i,"nm"] <- sum ( (tb_fo1$pnl == dat_gr[i,"pnl"]) & (tb_fo1$algth == dat_gr[i,"algth"]) & (tb_fo1$betaf == dat_gr[i,"betaf"]) & (tb_fo1$nsg == dat_gr[i,"nsg"]) ) /ntrials
}

# save the occurrence rates to a file
write.csv(dat_gr, paste0(rst_dir, "/uni_fo1.csv"), row.names=FALSE)

# restructure the results data frame and save it to a file
dat_gr2 <- spread(dat_gr, key = nsg, value = nm)
write.csv(dat_gr2, paste0(rst_dir, "/uni_fo2.csv"), row.names=FALSE)
