## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(cache = TRUE,
  collapse = TRUE,
  comment = "#>"
)


## ----setup--------------------------------------------------------------------
require(SBtabVFGEN)
require(rgsl)
library(uqsa)
require(parallel)


## ----read-model, eval=TRUE----------------------------------------------------
modelName <- checkModel("AKAP79",uqsa_example("AKAP79",pat="_gvf[.]c$"))
modelFiles <- uqsa_example(modelName,pat="[.]tsv$")
SBtab <- SBtabVFGEN::sbtab_from_tsv(modelFiles)
experiments <- SBtabVFGEN::sbtab.data(SBtab)


## ----defaults, eval=TRUE------------------------------------------------------
parVal <- SBtabVFGEN::sbtab_quantity(SBtab$Parameter)


## ----bounds, eval=TRUE--------------------------------------------------------
ll <- log10(SBtab$Parameter[["!Min"]])
ul <- log10(SBtab$Parameter[["!Max"]])

set.seed(7619201)


## ----schedule, eval=TRUE------------------------------------------------------
chunks <- list(c(3, 12,18, 9), c(2, 11, 17, 8), c(1, 10, 16, 7))


## ----sample-size, eval=TRUE---------------------------------------------------
ns <- 300 # Size of the sub-sample from each chain
npc <- 7000 # pre-calibration sample size


## ----ABC, eval=TRUE-----------------------------------------------------------
delta <- 5

set.seed(7619201)

distanceMeasure <- function(funcSim, dataExpr=Inf, dataErr=Inf){
  if (all(is.finite(funcSim))){
    distance <- mean(((funcSim-t(dataExpr))/t(dataErr))^2, na.rm=TRUE)
  } else {
    distance <- Inf
  }
  return(distance)
}


## ----initial-prior, eval=TRUE-------------------------------------------------
rprior <- rUniformPrior(ll, ul)
dprior <- dUniformPrior(ll, ul)

priorSample <- rprior(ns)
options(mc.cores = parallel::detectCores() %% 2)
start_ <- Sys.time()
for (j in seq_along(chunks)){
	simulate <- uqsa::simcf(experiments[chunks[[j]]], modelName, parMap=log10ParMap)
	obj <- makeObjective(experiments[chunks[[j]]], modelName, distanceMeasure, log10ParMap, simulate)
	pC <- preCalibration(obj, npc, rprior, num=parallel::detectCores())

	res <- mclapply(
		seq(parallel::detectCores()),
		function(i) {
			return(ABCMCMC(obj, pC$startPar[,i], ns, pC$Sigma, delta, dprior))
		}
	)
	postSample <- Reduce(\(a,b) return(rbind(a,b$draws)), res, init=NULL)
	postScores <- Reduce(\(a,b) return(c(a,b$scores)), res, init=NULL)
	C <- fitCopula(postSample)
	dprior <- dCopulaPrior(C)
	rprior <- rCopulaPrior(C)
}
end_ <- Sys.time()

end_ - start_

cat("Total Wall Clock Time: ",difftime(end_,start_,unit="min")," minutes\n")

showPosterior(postSample[,seq(6)],priorSample[,seq(6)])


