# Simulation code for examining artifacts and biases caused by post-nonlinearity

source("proc.r")   # load the functions used for the simulation

set.seed(167)   # set a seed for the random number generator

ntrials <- 100   # the number of trials for the simulation

lr <- 0.1   # initial learning rate for optimization functions.

algorithms <- c("InfomaxLeptokurtic", "InfomaxPlatykurtic", "fastICA")   # algorithms for ICA

seqbetaf <- 2^seq(0, 2, 0.5)   # array of parameter beta_f
seqbetax <- 2^seq(-1, 3, 0.25)   # array of parameter beta_x

nfactors <- 3   # the number of factors
nobv <- 12   # the number of observation variables
N <- 1000   # sample size (number of observations)
noiseSD  <- 0.1   # standard deviation of the noise

rst_dir <- "results_dissimilarities"   # directory names to save results

# create a directory for the results files
if(!file.exists(rst_dir))
	dir.create(rst_dir)  

# Main loop for the simulation
for(betaf in seqbetaf) {
	cflag <- 0
	for(trial in 1:ntrials) {
		cat("beta_f: ", betaf, ", Trial: ", trial, "\n")
		flush.console()

		# generate the loading (mixing) matrix, factor scores (source signals), and observations
		resdat <- generate_data(betaf, noiseSD , nfactors, nobv, N)

		i <- 1
		for(alg in algorithms) {		
			# simulation block
			res <- block(resdat$X, resdat$A, resdat$F, betaf, trial, alg, lr, rst_dir, noiseSD , seqbetax)

			# create an array to save the results from the first trial
			if(cflag==0) {
				rnr <- nrow(res)
				rnc <- ncol(res)
				rnl <- length(algorithms) 
				adata <- array(rep(0, rnr*rnc*rnl*ntrials), c(rnr, rnc, rnl, ntrials))
				nkt <- paste0("k", 1:nfactors)
				colnames(adata) <- c("betaf", "betax", "varimax_Dl", "varimin_Dl", "original_Dl", "random_Dl", "varimax_Ds", "varimin_Ds", "original_Ds", "random_Ds", "mean_kurtosis", nkt)
				cflag <- 1
			}

			# save the results for one trial to the result array
			adata[,,i,trial] <- res

			i <- i+1
		}
	}

	# calculation of the mean, SD, and SE for each condition
	adat <- apply(adata, 1:3, mean)
	adatsd <- apply(adata, 1:3, sd)
	adatse <- adatsd/sqrt(ntrials)
	adatsd[,1:2,] <- adat[,1:2,]
	adatse[,1:2,] <- adat[,1:2,]

	# add prefixes to column names to indicate SD or SE
	colnames(adatsd) <- paste0("sd-", colnames(adatsd))
	colnames(adatse) <- paste0("se-", colnames(adatse))

	# save the mean, SD, and SE to files
	i <- 1
	for(alg in algorithms) {
		fn <- paste0(rst_dir, "/vd_", alg, "_", round(100*betaf,0), "_mean.csv") 
		write.csv(adat[,,i], fn, row.names=FALSE)
		fn <- paste0(rst_dir, "/vd_", alg, "_", round(100*betaf,0), "_SD.csv") 
		write.csv(adatsd[,,i], fn, row.names=FALSE)
		fn <- paste0(rst_dir, "/vd_", alg, "_", round(100*betaf,0), "_SE.csv") 
		write.csv(adatse[,,i], fn, row.names=FALSE)
		i <- i+1
	}
}

