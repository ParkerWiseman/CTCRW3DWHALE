


############################################################
# neg_loglikelihood_master3gammas.R
############################################################


source("utility_master.R")


neg_loglikelihood_master3gammas <- function(
    params,
    data_aug,
    model_type = "no_gammat"
) {
  
  y <- as.matrix(data_aug[, c("x", "y", "depth")])
  N <- nrow(data_aug)
  gamma_x_vec <- NULL
  gamma_y_vec <- NULL
  gamma_z_vec <- NULL
  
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
  
  if(model_type == "gammat_xyz_timeofday") {
    
    ##################################################
    # gamma_x
    ##################################################
    
    gamma_x_coef <- c(
      params["gamma_x_b1"],
      params["gamma_x_b2"],
      params["gamma_x_b3"],
      params["gamma_x_b4"],
      params["gamma_x_b5"],
      params["gamma_x_b6"]
    )
    
    gamma_x_vec <- make_gamma(
      covariate = data_aug$covariate,
      gamma_intercept =
        params["gamma_x_intercept"],
      gamma_coef = gamma_x_coef
    )
    
    ##################################################
    # gamma_y
    ##################################################
    
    gamma_y_coef <- c(
      params["gamma_y_b1"],
      params["gamma_y_b2"],
      params["gamma_y_b3"],
      params["gamma_y_b4"],
      params["gamma_y_b5"],
      params["gamma_y_b6"]
    )
    
    gamma_y_vec <- make_gamma(
      covariate = data_aug$covariate,
      gamma_intercept =
        params["gamma_y_intercept"],
      gamma_coef = gamma_y_coef
    )
    
    ##################################################
    # gamma_z
    ##################################################
    
    gamma_z_coef <- c(
      params["gamma_z_b1"],
      params["gamma_z_b2"],
      params["gamma_z_b3"],
      params["gamma_z_b4"],
      params["gamma_z_b5"],
      params["gamma_z_b6"]
    )
    
    gamma_z_vec <- make_gamma(
      covariate = data_aug$covariate,
      gamma_intercept =
        params["gamma_z_intercept"],
      gamma_coef = gamma_z_coef
    )
    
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
  
  Hmat <- matrix(0, N, 3)
  Hmat[,1] <- 5^2   # x
  Hmat[,2] <- 5^2   # y
  Hmat[,3] <- 10^2  # depth
  
  
  a <- c(
    get_first_non_missing(y[,1]), 0,
    get_first_non_missing(y[,2]), 0,
    get_first_non_missing(y[,3]), 0
  )
  
  P <- diag(c(100, 10, 100, 10, 100, 10))
  
  filt <- CTCRW_filter_master3gammas(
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
    gamma_vec      = if(model_type == "gammat_vert_timeofday")
      gamma_vec else NULL,
    gamma_x_vec    = gamma_x_vec,
    gamma_y_vec    = gamma_y_vec,
    gamma_z_vec    = gamma_z_vec,
    alpha0         = if(model_type == "gammat_vert_depth")
      alpha0 else NULL,
    alpha1         = if(model_type == "gammat_vert_depth")
      alpha1 else NULL
  )
  
  -filt$ll
}






