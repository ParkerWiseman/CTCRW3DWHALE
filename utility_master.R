


############################################################
# utility_master.R
#
# other functions used across multiple files
############################################################


get_first_non_missing <- function(x) {
  idx <- which(!is.na(x))[1]
  if (length(idx) == 0) return(0)
  x[idx]
}



make_gamma <- function(
    covariate,
    gamma_intercept,
    gamma_coef,
    df = 6
) {
  
  B <- splines::bs(
    covariate,
    df = df,
    degree = 3
  )
  
  gamma_intercept +
    as.vector(B %*% gamma_coef)
}






