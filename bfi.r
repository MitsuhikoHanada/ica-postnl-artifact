library(psych)
library(MVN)
library(fastICA)

source("proc.r")

rst_dir <- "results_bfi"   # directory names to save results

# create a directory for the results files
if(!file.exists(rst_dir))
	dir.create(rst_dir)  

# omit observations with NA values
Xb <- na.omit(bfi[,1:25])

# remove observations with no response variation
Xb <-Xb[apply(Xb, 1, sd)!=0,]

# ipsatization
Xb <- t(standardize(t(Xb)))

nobv <- ncol(Xb)   # the number of observation variables
N <- nrow(Xb)   # sample size (number of observations)

np <- 5   # the number of factors

rst_Dl <- c()   # array to store dissimilarity Dl results
rst_Ds <- c()   # array to store dissimilarity Ds results

for(gn in c("nontransformed","gaussianized")) {

	if(gn == "nontransformed")
		Xp <- Xb
	else {
		Xp <- Xb	
		for(i in 1:nobv) {
			Xp[,i] <- trans_gn(Xp[,i], 2, -3.0, 3.0)
		}
	}
	Xp <- standardize(Xp) 

	# factor analysis using the MinRes method, with unrotated factor loadings and factor scores obtained using the Anderson-Rubin method
	resp <- fa(Xp, np, rotate="none", scores="Anderson", fm="minres")
	Fp <-  standardize(resp$scores)   # Since factor scores are standardized based on the variance divided by N-1, they are re-standardized using the variance divided by N. 
	Ap <-  resp$loadings
	Cp <- resp$communality			
	Kp <- apply(Fp, 2, kurtosis)

	# save factor scores, loadings, communalities, and kurtoses
	write.csv(Fp, paste0(rst_dir, "/", gn, "_Fp.csv"))
	write.csv(Ap, paste0(rst_dir, "/", gn, "_Ap.csv"))
	write.csv(Cp, paste0(rst_dir, "/", gn, "_Cp.csv"))
	write.csv(Kp, paste0(rst_dir, "/", gn, "_Kp.csv"))

	# multivariate normality test for dimensionally reduced data
	res_mvn_Fp <- mvn(Fp, mvn_test="hz")
	write.csv(res_mvn_Fp$multivariate_normality[,], paste0(rst_dir, "/", gn, "_MVN.csv"))

	# varimax rotation
	Tt_varimax <- vari(Ap, lrate=0.1)
	Fo_varimax <- Fp %*% Tt_varimax
	Ao_varimax <- Ap %*% Tt_varimax
	Ko_varimax <- apply(Fo_varimax, 2, kurtosis)

	# save factor scores, loadings, and kurtoses
	write.csv(Fo_varimax, paste0(rst_dir, "/", gn, "_Fo_varimax.csv"))
	write.csv(Ao_varimax, paste0(rst_dir, "/", gn, "_Ao_varimax.csv"))
	write.csv(Ko_varimax, paste0(rst_dir, "/", gn, "_Ko_varimax.csv"))

	# multivariate normality test for varimax-rotated factor scores, with the Anderson-Darling univariate normality test applied to each factor
	res_mvn_Fo_varimax <- mvn(Fo_varimax, mvn_test="hz")
	write.csv(res_mvn_Fo_varimax$multivariate_normality[,], paste0(rst_dir, "/", gn, "_MVNv.csv"))
	write.csv(res_mvn_Fo_varimax$univariate_normality[,], paste0(rst_dir, "/", gn, "_UVNv.csv"))

	# skewness, kurtosis, and their standard errors and z-scores for each factor
	res_sk_Fo_varimax <- skew_kurt(Fo_varimax)
	write.csv(res_sk_Fo_varimax, paste0(rst_dir, "/", gn, "_SkewKurt_varimax.csv"))

	# Infomax ICA for platykurtic factors
	Tt_ica <- InfoICA_Platykurtic(Fp, lrate=0.1)
	Fo_ica <- Fp %*% Tt_ica
	Ao_ica <- Ap %*% Tt_ica
	Ko_ica <- apply(Fo_ica, 2, kurtosis)

	# save factor scores, loadings, and kurtoses
	write.csv(Fo_ica, paste0(rst_dir, "/", gn, "_Fo_ica.csv"))
	write.csv(Ao_ica, paste0(rst_dir, "/", gn, "_Ao_ica.csv"))
	write.csv(Ko_ica, paste0(rst_dir, "/", gn, "_Ko_ica.csv"))

	# multivariate normality test for varimax-rotated factor scores, with the Anderson-Darling univariate normality test applied to each factor
	res_mvn_Fo_ica <- mvn(Fo_ica, mvn_test="hz")
	write.csv(res_mvn_Fo_ica$multivariate_normality[,], paste0(rst_dir, "/", gn, "_MVNq.csv"))
	write.csv(res_mvn_Fo_ica$univariate_normality[,], paste0(rst_dir, "/", gn, "_UVNq.csv"))

	# skewness, kurtosis, and their standard errors and z-scores for each factor
	res_sk_Fo_ica <- skew_kurt(Fo_ica)
	write.csv(res_sk_Fo_ica, paste0(rst_dir, "/", gn, "_SkewKurt_ica.csv"))

	# dissimilarity Dl between the varimax and ICA loadings
	Dl <- dissim_Dl(Ao_varimax, Ao_ica)
	rst_Dl <- rbind(rst_Dl, c("Dl", gn, "varimax", gn, "InfomaxPlatykurtic", Dl$value)) 

	# dissimilarity Ds between the varimax and ICA loadings
	Ds <- dissim_Ds(Fo_varimax, Fo_ica)
	rst_Ds <- rbind(rst_Ds, c("Ds", gn, "varimax", gn, "InfomaxPlatykurtic", Ds$value)) 
}

# read the varimax loadings for Gaussianized and non-transformed observations
Ao_varimax_ga <- read.table(paste0(rst_dir, "/gaussianized_Ao_varimax.csv"), sep=",",header=TRUE, row.names=1)
Ao_varimax_nt <- read.table(paste0(rst_dir, "/nontransformed_Ao_varimax.csv"), sep=",",header=TRUE, row.names=1)

# dissimilarity Dl between the varimax loadings for Gaussianized and non-transformed observations
Dl <- dissim_Dl(as.matrix(Ao_varimax_nt), as.matrix(Ao_varimax_ga))
rst_Dl <- rbind(rst_Dl, c("Dl", "nontransformed", "varimax", "gaussianized", "varimax", Dl$value)) 

# read the ICA loadings for Gaussianized and non-transformed observations
Ao_ica_ga <- read.table(paste0(rst_dir, "/gaussianized_Ao_ica.csv"), sep=",",header=TRUE, row.names=1)
Ao_ica_nt <- read.table(paste0(rst_dir, "/nontransformed_Ao_ica.csv"), sep=",",header=TRUE, row.names=1)

# dissimilarity Dl between the ICA loadings for Gaussianized and non-transformed observations
Dl <- dissim_Dl(as.matrix(Ao_ica_ga), as.matrix(Ao_ica_nt))
rst_Dl <- rbind(rst_Dl, c("Dl", "nontransformed", "InfomaxPlatykurtic", "gaussianized", "InfomaxPlatykurtic", Dl$value)) 

# dissimilarity Dl between the ICA loadings for Gaussianized observations and the varimax loadings for non-transformed observations
rst_Dl <- rbind(rst_Dl, c("Dl", "nontransformed", "InfomaxPlatykurtic", "gaussianized", "varimax", Dl$value)) 

# dissimilarity Dl between the ICA loadings for Gaussianized observations and the varimax loadings for nontransformed observatios
Dl <- dissim_Dl(as.matrix(Ao_ica_ga), as.matrix(Ao_varimax_nt))
rst_Dl <- rbind(rst_Dl, c("Dl", "nontransformed", "varimax", "gaussianized", "InfomaxPlatykurtic", Dl$value)) 

# save Dl dissimilarities
colnames(rst_Dl) <- c("dissimilarity", "obs1", "rotation1", "obs2", "rotation2", "Dl")
write.csv(rst_Dl, paste0(rst_dir, "/rst_Dl.csv"), row.names=FALSE)


# read the varimax factor scores for Gaussianized and non-transformed observations
Fo_varimax_ga <- read.table(paste0(rst_dir, "/gaussianized_Fo_varimax.csv"), sep=",",header=TRUE, row.names=1)
Fo_varimax_nt <- read.table(paste0(rst_dir, "/nontransformed_Fo_varimax.csv"), sep=",",header=TRUE, row.names=1)

# dissimilarity Ds between the varimax scores for Gaussianized and non-transformed observations
Ds <- dissim_Ds(as.matrix(Fo_varimax_ga), as.matrix(Fo_varimax_nt))
rst_Ds <- rbind(rst_Ds, c("Ds", "nontransformed", "varimax", "gaussianized", "varimax", Ds$value)) 

# read the ICA factor scores for Gaussianized and non-transformed observations
Fo_ica_ga <- read.table(paste0(rst_dir, "/gaussianized_Fo_ica.csv"), sep=",",header=TRUE, row.names=1)
Fo_ica_nt <- read.table(paste0(rst_dir, "/nontransformed_Fo_ica.csv"), sep=",",header=TRUE, row.names=1)

# dissimilarity Ds between the ICA scores for Gaussianized and non-transformed observations
Ds <- dissim_Ds(as.matrix(Fo_ica_ga), as.matrix(Fo_ica_nt))
rst_Ds <- rbind(rst_Ds, c("Ds", "nontransformed", "InfomaxPlatykurtic", "gaussianized", "InfomaxPlatykurtic", Ds$value)) 

# dissimilarity Ds between the varimax scores for Gaussianized observations and the ICA scores for non-transformed observations
rst_Ds <- rbind(rst_Ds, c("Ds", "nontransformed", "InfomaxPlatykurtic", "gaussianized", "varimax", Ds$value)) 

# dissimilarity Ds between the ICA scores for Gaussianized observations and the varimax scores for non-transformed observations
Ds <- dissim_Ds(as.matrix(Fo_ica_ga), as.matrix(Fo_varimax_nt))
rst_Ds <- rbind(rst_Ds, c("Ds", "nontransformed", "varimax", "gaussianized", "InfomaxPlatykurtic", Ds$value)) 

# save Ds dissimilarities
colnames(rst_Ds) <- c("dissimilarity", "obs1", "rotation1", "obs2", "rotation2", "Ds")
write.csv(rst_Ds, paste0(rst_dir, "/rst_Ds.csv"), row.names=FALSE)
