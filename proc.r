library(gnorm)
library(fastICA)

# function to compute varimax/varimin loadings
vari_criterion <- function(Bf) {
	nr <- nrow(Bf)
	v <- sum(Bf^4)-1/nr*(sum(apply(Bf^2, 2, sum)^2))
	return(v)
}

# function to compute varimax/varimin loadings
# if lrate < 0, compute varimin loadings by minimizing the varimax/varimin criterion
# if lrate > 0, compute varimax loadings by maximizing the varimax/varimin criterion
vari <- function(Af, nitr=10000, lrate=0.5, elimit=10E-12) {
	ncf <- ncol(Af)
	nrf <- nrow(Af)

	Tof <- diag(rep(1, ncf))

	Bf <- Af %*% Tof	
	v1 <- vari_criterion(Bf)
	lr <- lrate
	ulimit <- nrf

	for(i in 1:nitr) {
		
		Gp <- 1/nrf * t(Af) %*% (Bf^3-(1/nrf)*Bf%*%diag(apply(Bf^2, 2, sum)))
		if(abs(lr)<ulimit) lr <- 2 * lr
		for(j in 1:10) {
			Toe <- Tof + lr*Gp
			svdToe <- svd(Toe)
			Toe <- svdToe$u %*% t(svdToe$v)
		
			Be <- Af %*% Toe	
			v2 <- vari_criterion(Be)

			if(lrate<0) {
				vc <- v1-v2
			} else {
				vc <- v2-v1
			}
		
			if(vc<0) {
				lr <- lr/2.0 
			} else {
				Tof <- Toe
				Bf <- Be
				v1 <- v2
				break
			}
		}

		if(vc < elimit) break
	}

	return(Tof)
}

# function to perform Infomax ICA for platykurtic factors
InfoICA_Platykurtic <- function(Ff, nitr=50000, lrate=0.1, elimit=10E-12) {
	ncf <- ncol(Ff)
	nrf <- nrow(Ff)

	Tof <- diag(rep(1, ncf))

	Gf <- Ff %*% Tof	
	v1 <- sum(Gf^4)
	lr <- lrate
	ulimit <- nrf

	Im<- diag(rep(1, ncf))

	for (i in 1:nitr) {

		Gp <- Tof %*% (Im - 1/nrf * t(Gf) %*% Gf^3)
		if(abs(lr)<ulimit) lr <- 2 * lr
		for(j in 1:10) {
			Toe <- Tof + lr*Gp
			svdToe <- svd(Toe)
			Toe <- svdToe$u %*% t(svdToe$v)

			Ge <- Ff %*% Toe
			v2 <- sum(Ge^4)

			vc <- v1-v2
		
			if(vc<0) {
				lr <- lr/2.0
			} else {
				Tof <- Toe
				Gf <- Ge
				v1 <- v2
				break
			}
		}

		if(vc < elimit) break
	}

	return(Tof)
}

# function to perform Infomax ICA for leptokurtic factors
InfoICA_Leptokurtic  <- function(Ff, nitr=50000, lrate=0.1, elimit=10E-12) {
	ncf <- ncol(Ff)
	nrf <- nrow(Ff)

	Tof <- diag(rep(1, ncf))

	Gf <- Ff %*% Tof
	v1 <- sum(log(cosh(Gf)))
	lr <- lrate
	ulimit <- nrf

	Im<- diag(rep(1, ncf))

	for (i in 1:nitr) {

		Gp <- Tof %*% (Im - 1/nrf * t(Gf) %*% tanh(Gf))
		if(abs(lr)<ulimit) lr <- 2 * lr
		for(j in 1:10) {
			Toe <- Tof + lr*Gp
			svdToe <- svd(Toe)
			Toe <- svdToe$u %*% t(svdToe$v)

			Ge <- Ff %*% Toe
			v2 <- sum(log(cosh(Ge)))

			vc <- v1-v2
		
			if(vc<0) {
				lr <- lr/2.0
			} else {
				Tof <- Toe
				Gf <- Ge
				v1 <- v2
				break
			}
		}

		if(vc < elimit) break
	}

	return(Tof)
}

# function to create a permutation table
permtable <- function(pm) {

	res <- c()

	if(length(pm)==1) {
		res <- as.matrix(pm)
	}
	else {
		for(i in pm) {
			rs  <- permtable(pm[pm!=i, drop=FALSE])
			rs <- cbind(rep(i, nrow(rs)), rs)
			res <- rbind(res, rs)
		}
	}

	rownames(res) <- 1:nrow(res)
	colnames(res) <- 1:ncol(res)

	return (res)
}

# function to compute dissimilarity Dl between factor rotation solutions based on factor loadings
dissim_Dl <- function(B1, B2) {

	pm_table <- permtable(1:ncol(B1))

	nr <- nrow(pm_table)
	nc <- ncol(pm_table)

	numer <- abs(t(B1) %*% B2)
	denom <- sqrt(sum(B1^2)*sum(B2^2))

	maxv <- 0
	maxi <- NA	
	for(i in 1:nr) {
		s <- 0
		for(j in 1:nc){
			s <- s + numer[j, pm_table[i,j]]
		}
		if(s > maxv) {
			maxv <- s
			maxi <- pm_table[i,]
		}
	}

	return(list(value=(1-maxv/denom), idx=maxi))
}

# function to compute dissimilarity Ds between factor rotation solutions based on factor loadings
dissim_Ds <- function(B1, B2) {

	pm_table <- permtable(1:ncol(B1))

	nr <- nrow(pm_table)
	nc <- ncol(pm_table)

	minv <- 1
	mini <- NA	
	for(i in 1:nr) {
		B2p <- B2[, pm_table[i,]]
		for(j in 1:nc){
			if(cor(B1[,j], B2p[,j])<0) B2p[,j] <- -B2p[,j]
			
		}

		s <- mean( (B1-B2p)^2 )
		if(s < minv) {
			minv <- s
			mini <- pm_table[i,]
		}
	}

	return(list(value=minv, idx=mini))
}

# function to standardize each column to have zero mean and unit variance
standardize <- function(Fs, subm=TRUE) {
	N <- nrow(Fs)

	if(subm) Fs2 <- sweep(Fs, 2, apply(Fs, 2, mean), FUN="-") else Fs2 <-Fs
	Fs2 <- sweep(Fs2, 2, apply(Fs2, 2, sd)*sqrt((N-1)/N), FUN="/")
	return(Fs2)
}

# function to calculate kurtosis
kurtosis <- function(x) {
	n <- length(x)
	mn <- mean(x)
	m2 <- sum((x-mn)^2)/n
	m4 <- sum((x-mn)^4)/n
	ks <- (n-1)/((n-2)*(n-3))*((n+1)*(m4/m2^2-3)+6)
	return(ks) 
}

# function to compute skewness, kurtosis, their standard errors, and z-scores for each column of data frame X
skew_kurt <- function(X) {
	nc <- ncol(X)
	nr <- nrow(X)

	rst <- matrix(NA, 6, nc)
	rownames(rst) <- c("skewness", "skewness_se", "skewness_Z", "kurtosis", "kurtosis_se", "kurtosis_Z")
	colnames(rst) <- 1:5

	for(i in 1:nc) {
		x <- na.omit(X[,i])
		mn <- mean(x)
		m2 <- sum((x-mn)^2)/nr
		m3 <- sum((x-mn)^3)/nr
		m4 <- sum((x-mn)^4)/nr

		skew <- sqrt(nr*(nr-1))/(nr-2)*m3/m2^(3/2)
		kurt <- (nr-1)/((nr-2)*(nr-3))*((nr+1)*(m4/m2^2-3)+6)

		skew_se <- sqrt(6*nr*(nr-1) / ((nr-2)*(nr+1)*(nr+3)))
		kurt_se <- sqrt(4*(nr^2-1)*skew_se^2 / ((nr-3)*(nr+5)))

		skew_Z <- skew/skew_se
		kurt_Z <- kurt/kurt_se
		rst[,i] <- c(skew, skew_se, skew_Z, kurt, kurt_se, kurt_Z)
	}	

	return(rst)
}

# function to transform data so that the transformed data follow a generalized normal distribution with unit variance
trans_gn <- function(x, beta, minlmt, maxlmt) {

	alpha <- sqrt(gamma(1/beta)/gamma(3/beta))

	N <- length(x)

	y <- x

	ecdf_func <- ecdf(x) 

	for(i in 1:N) {
		cr <- ecdf_func(x[i])
		y[i] <- qgnorm(cr, beta=beta, alpha=alpha)
		if(y[i]<minlmt) {
			y[i] <- minlmt
		}
		if(y[i]>maxlmt) {
			y[i] <- maxlmt
		}
	}
	return(y)
}

# function to generate factor scores, factor loadings, and observation data for a trial
generate_data <- function(beta, noiseSD, nr, nc, N) {

	Fs <- matrix(rgnorm(nr*N, beta=beta, alpha=sqrt(gamma(1/beta)/gamma(3/beta))), N)
	As <- matrix(rnorm(nr*nc),nc)
	As <- sweep(As, 1, apply(As, 1, function(x) sqrt(sum(x^2))), FUN="/")
	Xs <- Fs %*% t(As) + matrix(noiseSD *rnorm(nc*N), N)
	Xs <- standardize(Xs)

	return(list(X=Xs, A=As, F=Fs))
}

# function to perform PCA and dimensionality reduction
dim_reduction <- function(X, nfactors, beta) {

	nc <- ncol(X)
	N <- nrow(X)

	Xs <- X

	# post-nonlinear transformation to induce a generalized normal distribution with a specified beta value
	for(i in 1:nc) {
		Xs[,i] <- trans_gn(Xs[,i], beta, -3.0, 3.0)
	}
	Xp <- standardize(Xs)

	# dimensionality reduction using PCA
	reso <- princomp(Xp, cor=TRUE, scores=TRUE)
	Fp <- reso$scores[,1:nfactors]
	Fp <- sweep(Fp, 2, reso$sd[1:nfactors], FUN="/") # stardarized with unit variance
	Ap <- sweep(reso$loadings[, 1:nfactors], 2, reso$sd[1:nfactors], FUN="*") # changed according to the standarization 

	return(list(Ap=Ap, Fp=Fp, X=X, nfactors=nfactors, beta=beta))
}

# function to perform one trial
sim_dissim <- function(Ap, Fp, As, Fs, betax, alg, lr) {

	nfactors <- ncol(As)

	# ICA
	if(alg == "InfomaxLeptokurtic") {
		Tt <- InfoICA_Leptokurtic(Fp, lrate=lr)
	} else if(alg == "InfomaxPlatykurtic") {
		Tt <- InfoICA_Platykurtic(Fp, lrate=lr)
	} else {
		resf <- fastICA(Fp, nfactors, fun = "logcosh", w.init=diag(rep(1,nfactors)))
		Tt <- resf$K %*% resf$W 
	}

	# factor scores and loadings rotated using ICA
	F_ica <- Fp %*% Tt
	A_ica <- Ap %*% Tt

	# kurtosis calculation
	kt <- apply(F_ica, 2, kurtosis)

	# varimax and varimin rotation
	T_varimax <- vari(Ap, lrate=1.0)
	T_varimin <- vari(Ap, lrate=-1.0)

	# varimax and varimin loadings
	A_varimax <- Ap %*% T_varimax
	A_varimin <- Ap %*% T_varimin

	# varimax and varimin factor scores
	F_varimax <- Fp %*% T_varimax
	F_varimin <- Fp %*% T_varimin

	# calculate dissimilarities Dl and Ds
	Dl_varimax <- dissim_Dl(A_ica, A_varimax)$value
	Dl_varimin <- dissim_Dl(A_ica, A_varimin)$value

	Ds_varimax <- dissim_Ds(F_ica, F_varimax)$value
	Ds_varimin <- dissim_Ds(F_ica, F_varimin)$value

	Dl_original <- dissim_Dl(A_ica, As)$value
	Ds_original <- dissim_Ds(F_ica, Fs)$value

	# random rotation
	Rm <- matrix(rnorm(nfactors*nfactors), nfactors)
	qrRm <- qr(Rm)
	Rm <- qr.Q(qrRm)
	A_random <- Ap %*% Rm
	F_random <- Fp %*% Rm

	# dissimilarities between the original factor loadings/scores and randomly rotated loadings/scores
	Dl_random <-  dissim_Dl(A_random, As)$value
	Ds_random <-  dissim_Ds(F_random, Fs)$value

	return(c(betax, Dl_varimax, Dl_varimin, Dl_original, Dl_random, Ds_varimax, Ds_varimin, Ds_original, Ds_random, mean(kt), kt))
}

# function to perform one block in which the value of beta_x is varied
block <- function(Xs, As, Fs, betaf, rp, alg, lr, pat, noiseSD , seqbetax) {

	nfactors <- ncol(As)
	nobv <- nrow(As)

	res <- c()
	for(betax in seqbetax) {
		dim_DimRed <- dim_reduction(Xs, nfactors, betax)
		res <- rbind(res, c(betaf, sim_dissim(dim_DimRed$Ap, dim_DimRed$Fp, As, Fs, betax, alg, lr)))
	}

	no_kt <- paste("k", 1:nfactors, sep="")
	colnames(res) <- c("betaf", "betax", "varimax_Dl", "varimin_Dl", "original_Dl", "random_Dl", "varimax_Ds", "varimin_Ds", "original_Ds", "random_Ds", "mean_kurtosis", no_kt)

	dir.create(paste(pat, "/resdat1", sep=""), showWarnings = FALSE)
	fn <- paste(pat, "/resdat1/vd_", alg, "_", "_", round(100*betaf,0), "_", rp, "_", nfactors, "_", nobv, "_", noiseSD , ".csv", sep="") 
	write.csv(res, fn)

	return(res)
}
