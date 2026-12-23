#' @title Match Column Names to be Excluded
#' @aliases covarExclude
#' @description Internal function called by \code{hbal} to serially expand covariates.
#' @param colname              column name.
#' @param exclude              list of covariate name pairs or triplets to be excluded.
#' @return Logical
#' @author Yiqing Xu, Eddie Yang

covarExclude <- function(colname, exclude){
	out <- FALSE
	for (i in 1:length(exclude)){
		drop.name <- exclude[[i]]
		drop.logical <- rep(NA, length(drop.name))
		for (k in 1:length(drop.name)){
			# whole names only: "X1" must not match "X10"
			drop.logical[k] <- grepl(paste0(".", drop.name[k], "."), paste0(".", colname, "."), fixed = TRUE)
		}
		if (sum(drop.logical)==length(drop.logical)){
			out <- TRUE
		}
	}
	return(out)
}