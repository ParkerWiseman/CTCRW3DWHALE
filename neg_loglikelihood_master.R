


############################################################
# neg_loglikelihood_master.R
############################################################


source("utility_master.R")


neg_loglikelihood_master <- function(
    params,
    data_aug,
    model_type = "no_gammat"
) {
  
  y <- as.matrix(data_aug[, c("x", "y", "depth")])
  N <- nrow(data_aug)
  
  if(model_type == "no_gammat") {
    
    gamma_vec <- rep(0,N)
    
  }
  
  if(model_type == "gammat_vert_timeofday") {
    
    gamma_intercept <- params["gamma_intercept"]
    
    gamma_coef <- c(
      params["gamma_b1"],
      params["gamma_b2"],
      params["gamma_b3"],
      params["gamma_b4"],
      params["gamma_b5"],
      params["gamma_b6"]
    )
    
    gamma_vec <-
      make_gamma(
        covariate = data_aug$covariate,
        gamma_intercept = gamma_intercept,
        gamma_coef = gamma_coef
      )
  }

  if(model_type == "gammat_vert_depth") {
    
    gamma_vec <- NULL
    
    alpha0 <- params["alpha0"]
    
    alpha1 <- params["alpha1"]
    
  }
  
  beta_horiz  <- exp(params["beta_horiz"])
  beta_vert   <- exp(params["beta_vert"])
  sigma_horiz <- exp(params["sigma_horiz"])
  sigma_vert  <- exp(params["sigma_vert"])
  
  y <- as.matrix(data_aug[, c("x", "y", "depth")])
  N <- nrow(data_aug)
  
  # Using the numeric time column Time_sec directly (and removing two unnecessary lines)
  delta <- c(diff(data_aug$Time_sec),0)
  
  var_horiz_vec <- rep(sigma_horiz^2, N)
  var_vert_vec  <- rep(sigma_vert^2,  N)
  
  beta_horiz_vec <- rep(beta_horiz, N)
  beta_vert_vec  <- rep(beta_vert,  N)
  
  #Hmat <- matrix(0, N, 3)
  #Hmat[,1] <- 5^2   # x
  #Hmat[,2] <- 5^2   # y
  #Hmat[,3] <- 10^2  # depth
  
  Hmat <- matrix(0, N, 3)
  
  Hmat[,3] <- 2^2
  
  gps_rows <- !is.na(data_aug$x) &
    !is.na(data_aug$y)
  
  Hmat[,1] <- 25^2
  Hmat[,2] <- 25^2
  
  Hmat[gps_rows,1] <- 25^2 * data_aug$hdop[gps_rows]
  
  Hmat[gps_rows,2] <-25^2 * data_aug$hdop[gps_rows]
  
  
  a <- c(
    get_first_non_missing(y[,1]), 0,
    get_first_non_missing(y[,2]), 0,
    get_first_non_missing(y[,3]), 0
  )
  
  P <- diag(c(100, 10, 100, 10, 100, 10))
  
  filt <- CTCRW_filter_master(
    y              = y,
    Hmat           = Hmat,
    beta_horiz_vec = beta_horiz_vec,
    beta_vert_vec  = beta_vert_vec,
    var_horiz_vec  = var_horiz_vec,
    var_vert_vec   = var_vert_vec,
    delta          = delta,
    a              = a,
    P              = P,
    model_type     = model_type,
    gamma_vec      = gamma_vec,
    alpha0 = if(model_type == "gammat_vert_depth")
      alpha0 else NULL,
    alpha1 = if(model_type == "gammat_vert_depth")
      alpha1 else NULL
  )
  
  -filt$ll
}








