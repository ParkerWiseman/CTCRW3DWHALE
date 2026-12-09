


############################################################
# SpermWhale_AnalysisCode_master_xyz.R
#
# Uses time of day (more biologically meaningful)
#
# 3D Sperm Whale Movement Model
############################################################


############################################################
# LIBRARIES
############################################################

library(MASS)
library(dplyr)
library(lubridate)
library(ggplot2)
library(plotly)

set.seed(123)

############################################################
# MODEL SELECTION
############################################################

  model_type <- "no_gammat"

# model_type <- "gammat_vert_timeofday"

# model_type <- "gammat_vert_depth"


############################################################
# SOURCE MODEL FILES
############################################################

source("CTCRW_filter_master_xyz.R")
source("CTCRW_smoother_master.R")
source("neg_loglikelihood_master_xyz.R")
source("utility_master.R")
source("matrices_xyz.R")

############################################################
# INPUT AND LOAD DATA FILE
############################################################

# data_file <- "sperm_whale_processed.csv"

# data_file <- "sperm_whale_processed_1MinDepthYMD.csv"

# data_file <- "sperm_whale_4405883_processed_1MinDepthYMD_WithUTMCoords.csv"

# data_file <- "sperm_whale_4405963_processed_1MinDepthYMD.csv"

# data_file <- "sperm_whale_4405963_processed_1MinDepthYMD_WithUTMCoords.csv"

# data_file <- "sperm_whale_4405910_processed_1MinDepthYMD.csv"

# data_file <- "sperm_whale_4405910_processed_1MinDepthYMD_WithUTMCoords.csv"

# data_file <- "sperm_whale_4700837_processed_1MinDepthYMD.csv"

# data_file <- "sperm_whale_4700837_processed_1MinDepthYMD_WithUTMCoords.csv"


whale <- read.csv(data_file)

############################################################
# DO NOT OVERWRITE HDOP
############################################################

if (!"hdop" %in% names(whale)) {
  whale$hdop <- 0
}

############################################################
# CONVERT TIME
############################################################

whale$time <- ymd_hms(whale$time, quiet = TRUE)

############################################################
# REMOVE ROWS WITH INVALID TIME
############################################################

whale <- whale %>% filter(!is.na(time))

############################################################
# SORT BY TIME
############################################################

whale <- whale %>% arrange(time)

############################################################
# REPLACE MISSING DEPTHS WITH 0 WHEN POSITION IS OBSERVED
############################################################

whale <- whale %>%
  mutate(
    depth = ifelse(
      !is.na(x) & !is.na(y) & is.na(depth),
      0,
      depth
    )
  )

############################################################
# CREATE AUGMENTED DATA
############################################################

prediction_interval_sec <- 60

regular_grid <- seq(
  min(whale$time),
  max(whale$time),
  by = prediction_interval_sec
)

all_times <- sort(
  unique(
    c(
      whale$time,
      regular_grid
    )
  )
)

aug <- data.frame(
  time = all_times
) %>%
  left_join(
    whale,
    by = "time"
  ) %>%
  arrange(time) %>%
  mutate(
    Time_sec =
      as.numeric(
        difftime(
          time,
          min(time),
          units = "secs"
        )
      )
  )




aug <- aug %>%
  mutate(
    observed =
      !is.na(x) |
      !is.na(y) |
      !is.na(depth)
  )



if(model_type == "gammat_vert_timeofday") {
  
  # rescaling time before constructing the spline, so the spline is
  # working in hours rather than seconds.
  # This gives much better numerical stability for optimization.
  aug$covariate <- hour(aug$time) + minute(aug$time)/60 + second(aug$time)/3600
  
}

############################################################
# OBSERVATION MATRIX
############################################################

y <- as.matrix(aug[, c("x", "y", "depth")])
N <- nrow(aug)

############################################################
# INITIAL VALUES (Michelot & Blackwell style)
############################################################

tau_horiz_hours <- 8
tau_vert_hours  <- 3

tau_horiz_sec <- tau_horiz_hours * 3600
tau_vert_sec  <- tau_vert_hours * 3600

beta_x_start <- 1/tau_horiz_sec
beta_y_start <- 1/tau_horiz_sec
beta_z_start <- 1/tau_vert_sec

v_rms_horiz <- 1.0
v_rms_vert  <- 0.5

sigma_x_start <- v_rms_horiz * sqrt(2 * beta_x_start)
sigma_y_start <- v_rms_horiz * sqrt(2 * beta_y_start)
sigma_z_start <- v_rms_vert  * sqrt(2 * beta_z_start)


if(model_type == "no_gammat") {
  
  params_start <- c(
    beta_x  = log(beta_x_start),
    beta_y  = log(beta_y_start),
    beta_z  = log(beta_z_start),
    sigma_x = log(sigma_x_start),
    sigma_y = log(sigma_y_start),
    sigma_z = log(sigma_z_start)
  )
}

if(model_type == "gammat_vert_timeofday") {
  
  params_start <- c(
    beta_x  = log(beta_x_start),
    beta_y  = log(beta_y_start),
    beta_z  = log(beta_z_start),
    sigma_x = log(sigma_x_start),
    sigma_y = log(sigma_y_start),
    sigma_z = log(sigma_z_start),
    
    gamma_intercept = 0,
    
    gamma_b1 = 0,
    gamma_b2 = 0,
    gamma_b3 = 0,
    gamma_b4 = 0,
    gamma_b5 = 0,
    gamma_b6 = 0
  )
  
}

if(model_type == "gammat_vert_depth") {
  
  params_start <- c(
    beta_x  = log(beta_x_start),
    beta_y  = log(beta_y_start),
    beta_z  = log(beta_z_start),
    sigma_x = log(sigma_x_start),
    sigma_y = log(sigma_y_start),
    sigma_z = log(sigma_z_start),
    
    alpha0 = 0,
    alpha1 = 0
  )
  
}

cat("\nINITIAL PARAMETERS\n==================\n")
print(params_start)



############################################################
# FIT MODEL
############################################################

cat("\nFITTING CTCRW MODEL...\n======================\n")

fit <- optim(
  par = params_start,
  
  fn = function(p) {
    
    neg_loglikelihood_master_xyz(
      params = p,
      data_aug = aug,
      model_type = model_type
    )
    
  },
  
  method = "L-BFGS-B",
  hessian = TRUE,
  control = list(
    trace = 1,
    maxit = 1000
  )
)

cat("\nOPTIMIZATION RESULT\n===================\n")
print(fit)


##############################################################################

############################################################
# TRANSFORM ESTIMATED PARAMETERS
############################################################

beta_x_hat  <- exp(fit$par["beta_x"])
beta_y_hat  <- exp(fit$par["beta_y"])
beta_z_hat   <- exp(fit$par["beta_z"])

sigma_x_hat <- exp(fit$par["sigma_x"])
sigma_y_hat <- exp(fit$par["sigma_y"])
sigma_z_hat  <- exp(fit$par["sigma_z"])

############################################################
# HESSIAN-BASED COVARIANCE MATRIX
############################################################

H <- fit$hessian

Sigma_log <- solve(H)

se_log <- sqrt(diag(Sigma_log))








if(model_type == "no_gammat") {
  
  gamma_vec_hat <- rep(0, N)
  
  p_hat <- c(
    beta_x  = beta_x_hat,
    beta_y  = beta_y_hat,
    beta_z  = beta_z_hat,
    sigma_x = sigma_x_hat,
    sigma_y = sigma_y_hat,
    sigma_z = sigma_z_hat
  )
  
  se_original <- p_hat * se_log
  
  lower <- p_hat - 1.96 * se_original
  upper <- p_hat + 1.96 * se_original
  
  param_table <- data.frame(
    Parameter = names(p_hat),
    Estimate  = p_hat,
    StdError  = se_original,
    Lower95   = lower,
    Upper95   = upper,
    row.names = NULL
  )
}



if(model_type == "gammat_vert_timeofday") {
  
  gamma_hat <- fit$par[
    c(
      "gamma_intercept",
      "gamma_b1",
      "gamma_b2",
      "gamma_b3",
      "gamma_b4",
      "gamma_b5",
      "gamma_b6"
    )
  ]
  
  gamma_coef_hat <- c(
    fit$par["gamma_b1"],
    fit$par["gamma_b2"],
    fit$par["gamma_b3"],
    fit$par["gamma_b4"],
    fit$par["gamma_b5"],
    fit$par["gamma_b6"]
  )
  
  gamma_vec_hat <- make_gamma(
    covariate = aug$covariate,
    gamma_intercept = fit$par["gamma_intercept"],
    gamma_coef = gamma_coef_hat
  )
  
  summary(gamma_vec_hat)
  
  cat(
    "\nRange of gamma_t:\n",
    min(gamma_vec_hat),
    "to",
    max(gamma_vec_hat),
    "\n"
  )
  
  p_hat <- c(
    beta_x  = beta_x_hat,
    beta_y  = beta_y_hat,
    beta_z  = beta_z_hat,
    sigma_x = sigma_x_hat,
    sigma_y = sigma_y_hat,
    sigma_z = sigma_z_hat,
    
    gamma_intercept = fit$par["gamma_intercept"],
    gamma_b1 = fit$par["gamma_b1"],
    gamma_b2 = fit$par["gamma_b2"],
    gamma_b3 = fit$par["gamma_b3"],
    gamma_b4 = fit$par["gamma_b4"],
    gamma_b5 = fit$par["gamma_b5"],
    gamma_b6 = fit$par["gamma_b6"]
  )
  
  se_param <- numeric(length(p_hat))
  names(se_param) <- names(p_hat)
  
  se_param["beta_horiz"]  <- beta_horiz_hat  * se_log["beta_horiz"]
  se_param["beta_vert"]   <- beta_vert_hat   * se_log["beta_vert"]
  se_param["sigma_horiz"] <- sigma_horiz_hat * se_log["sigma_horiz"]
  se_param["sigma_vert"]  <- sigma_vert_hat  * se_log["sigma_vert"]
  
  se_param["gamma_intercept"] <- se_log["gamma_intercept"]
  se_param["gamma_b1"] <- se_log["gamma_b1"]
  se_param["gamma_b2"] <- se_log["gamma_b2"]
  se_param["gamma_b3"] <- se_log["gamma_b3"]
  se_param["gamma_b4"] <- se_log["gamma_b4"]
  se_param["gamma_b5"] <- se_log["gamma_b5"]
  se_param["gamma_b6"] <- se_log["gamma_b6"]
  
  lower <- p_hat - 1.96 * se_param
  upper <- p_hat + 1.96 * se_param
  
  param_table <- data.frame(
    Parameter = names(p_hat),
    Estimate  = p_hat,
    StdError  = se_param,
    Lower95   = lower,
    Upper95   = upper,
    row.names = NULL
  )
  
}



if(model_type == "gammat_vert_depth") {
  
  p_hat <- c(
    beta_x  = beta_x_hat,
    beta_y  = beta_y_hat,
    beta_z  = beta_z_hat,
    sigma_x = sigma_x_hat,
    sigma_y = sigma_y_hat,
    sigma_z = sigma_z_hat,
    
    alpha0 = fit$par["alpha0"],
    alpha1 = fit$par["alpha1"]
  )
  
  se_param <- numeric(length(p_hat))
  names(se_param) <- names(p_hat)
  
  se_param["beta_x"]  <-
    beta_x_hat * se_log["beta_x"]
  
  se_param["beta_y"]  <-
    beta_y_hat * se_log["beta_y"]
  
  se_param["beta_z"]   <-
    beta_z_hat * se_log["beta_z"]
  
  se_param["sigma_x"] <-
    sigma_x_hat * se_log["sigma_x"]
  
  se_param["sigma_y"] <-
    sigma_y_hat * se_log["sigma_y"]
  
  se_param["sigma_z"]  <-
    sigma_z_hat * se_log["sigma_z"]
  
  se_param["alpha0"] <- se_log["alpha0"]
  se_param["alpha1"] <- se_log["alpha1"]
  
  lower <- p_hat - 1.96*se_param
  upper <- p_hat + 1.96*se_param
  
  param_table <- data.frame(
    Parameter = names(p_hat),
    Estimate  = p_hat,
    StdError  = se_param,
    Lower95   = lower,
    Upper95   = upper,
    row.names = NULL
  )
}

cat("\nESTIMATED PARAMETERS\n====================\n")

cat("beta_x  =", beta_x_hat, "\n")
cat("beta_y  =", beta_y_hat, "\n")
cat("beta_z   =", beta_z_hat, "\n")
cat("sigma_x =", sigma_x_hat, "\n")
cat("sigma_y =", sigma_y_hat, "\n")
cat("sigma_z  =", sigma_z_hat, "\n")

if(model_type == "gammat_vert_timeofday") {
  
  cat("\nGamma spline coefficients\n")
  
  print(gamma_hat)
  
}


cat(
  "\nPARAMETER SUMMARY TABLE\n",
  "=======================\n",
  sep = ""
)

print(param_table)

############################################################
# INTERPRETABLE PARAMETERS
############################################################

tau_x_hat <- 1/beta_x_hat
tau_y_hat <- 1/beta_y_hat
tau_z_hat <- 1/beta_z_hat

nu_x_hat <- sigma_x_hat * sqrt(pi)/(2*sqrt(beta_x_hat))
nu_y_hat <- sigma_y_hat * sqrt(pi)/(2*sqrt(beta_y_hat))
nu_z_hat <- sigma_z_hat * sqrt(pi)/(2*sqrt(beta_z_hat))

############################################################
# DELTA-METHOD STANDARD ERRORS FOR TAU
############################################################

var_log_beta_x <- Sigma_log["beta_x", "beta_x"]
var_log_beta_y <- Sigma_log["beta_y", "beta_y"]
var_log_beta_z <- Sigma_log["beta_z",  "beta_z"]

se_tau_x <- tau_x_hat * sqrt(var_log_beta_x)
se_tau_y <- tau_y_hat * sqrt(var_log_beta_y)
se_tau_z <- tau_z_hat * sqrt(var_log_beta_z)

tau_x_lower <- tau_x_hat - 1.96 * se_tau_x
tau_x_upper <- tau_x_hat + 1.96 * se_tau_x

tau_y_lower <- tau_y_hat - 1.96 * se_tau_y
tau_y_upper <- tau_y_hat + 1.96 * se_tau_y

tau_z_lower <- tau_z_hat - 1.96 * se_tau_z
tau_z_upper <- tau_z_hat + 1.96 * se_tau_z

############################################################
# DELTA-METHOD STANDARD ERRORS FOR NU
############################################################

Sigma_x <- Sigma_log[c("beta_x","sigma_x"),c("beta_x","sigma_x")]
grad_nu_x <- c(-nu_x_hat / 2, nu_x_hat)
se_nu_x <- sqrt(as.numeric(t(grad_nu_x) %*% Sigma_x %*% grad_nu_x))
nu_x_lower <- nu_x_hat - 1.96 * se_nu_x
nu_x_upper <- nu_x_hat + 1.96 * se_nu_x


Sigma_y <- Sigma_log[c("beta_y","sigma_y"),c("beta_y","sigma_y")]
grad_nu_y <- c(-nu_y_hat / 2, nu_y_hat)
se_nu_y <- sqrt(as.numeric(t(grad_nu_y) %*% Sigma_y %*% grad_nu_y))
nu_y_lower <- nu_y_hat - 1.96 * se_nu_y
nu_y_upper <- nu_y_hat + 1.96 * se_nu_y


Sigma_z <- Sigma_log[c("beta_z","sigma_z"),c("beta_z","sigma_z")]
grad_nu_z <- c(-nu_z_hat / 2, nu_z_hat)
se_nu_z <- sqrt(as.numeric(t(grad_nu_z) %*% Sigma_z %*% grad_nu_z))
nu_z_lower <- nu_z_hat - 1.96 * se_nu_z
nu_z_upper <- nu_z_hat + 1.96 * se_nu_z

############################################################
# PRINT INTERPRETABLE PARAMETERS
############################################################

cat("\nINTERPRETABLE PARAMETERS\n========================\n")

cat("x autocorrelation time scale tau_x (seconds): ",tau_x_hat,"\n")

cat("x autocorrelation time scale tau_x (hours): ",tau_x_hat / 3600,"\n")

cat("y autocorrelation time scale tau_y (seconds): ",tau_y_hat,"\n")

cat("y autocorrelation time scale tau_y (hours): ",tau_y_hat / 3600,"\n")

cat("z autocorrelation time scale tau_z (seconds): ",tau_z_hat,"\n")

cat("z autocorrelation time scale tau_z (hours): ",tau_z_hat / 3600,"\n")

cat("x RMS speed nu_x (m/s): ",nu_x_hat,"\n")

cat("y RMS speed nu_y (m/s): ",nu_y_hat,"\n")

cat("z RMS speed nu_z (m/s): ",nu_z_hat,"\n")

############################################################
# DELTA-METHOD CONFIDENCE INTERVALS
############################################################

interp_table <- data.frame(
  Parameter = c(
    "tau_x_sec",
    "tau_y_sec",
    "tau_z_sec",
    "nu_x",
    "nu_y",
    "nu_z"
  ),
  Estimate = c(
    tau_x_hat,
    tau_y_hat,
    tau_z_hat,
    nu_x_hat,
    nu_y_hat,
    nu_z_hat
  ),
  StdError = c(
    se_tau_x,
    se_tau_y,
    se_tau_z,
    se_nu_x,
    se_nu_y,
    se_nu_z
  ),
  Lower95 = c(
    tau_x_lower,
    tau_y_lower,
    tau_z_lower,
    nu_x_lower,
    nu_y_lower,
    nu_z_lower
  ),
  Upper95 = c(
    tau_x_upper,
    tau_y_upper,
    tau_z_upper,
    nu_x_upper,
    nu_y_upper,
    nu_z_upper
  )
)

cat(
  "\nDELTA-METHOD CONFIDENCE INTERVALS\n",
  "=================================\n",
  sep = ""
)

print(interp_table)

############################################################
# PRINT INTERPRETABLE PARAMETERS
############################################################

cat("\nINTERPRETABLE PARAMETERS\n========================\n")

cat("x autocorrelation time scale tau_x (seconds): ",tau_x_hat,"\n")

cat("x autocorrelation time scale tau_x (hours): ",tau_x_hat / 3600,"\n")

cat("y autocorrelation time scale tau_y (seconds): ",tau_y_hat,"\n")

cat("y autocorrelation time scale tau_y (hours): ",tau_y_hat / 3600,"\n")

cat("z autocorrelation time scale tau_z (seconds): ",tau_z_hat,"\n")

cat("z autocorrelation time scale tau_z (hours): ",tau_z_hat / 3600,"\n")

cat("x RMS speed nu_x (m/s): ",nu_x_hat,"\n")

cat("y RMS speed nu_y (m/s): ",nu_y_hat,"\n")

cat("z RMS speed nu_z (m/s): ",nu_z_hat,"\n")

############################################################
# FILTER + SMOOTHER USING ESTIMATED PARAMETERS
############################################################

delta <- c(diff(aug$Time_sec),0)


#Hmat_zero <- matrix(0, N, 3)
#Hmat_zero[,1] <- 100^2
#Hmat_zero[,2] <- 100^2
#Hmat_zero[,3] <- 10^2

Hmat_zero <- matrix(0, N, 3)

# constant depth-measurement variance
Hmat_zero[,3] <- 2^2

# initialize horizontal variances
Hmat_zero[,1] <- 25^2
Hmat_zero[,2] <- 25^2

# rows with observed GPS locations
gps_rows <- !is.na(aug$x) & !is.na(aug$y)

# HDOP-weighted horizontal variances
Hmat_zero[gps_rows,1] <- 25^2 * aug$hdop[gps_rows]

Hmat_zero[gps_rows,2] <- 25^2 * aug$hdop[gps_rows]


a1 <- c(
  get_first_non_missing(y[,1]), 0,
  get_first_non_missing(y[,2]), 0,
  get_first_non_missing(y[,3]), 0
)


P1 <- diag(c(100, 10, 100, 10, 100, 10))

cat("\nRUNNING KALMAN FILTER...\n")


if(model_type == "gammat_vert_depth") {
  
  alpha0_hat <- fit$par["alpha0"]
  alpha1_hat <- fit$par["alpha1"]
}

filt <- CTCRW_filter_master_xyz(
  y              = y,
  Hmat           = Hmat_zero,
  beta_x_vec = rep(beta_x_hat, N),
  beta_y_vec = rep(beta_y_hat, N),
  beta_z_vec = rep(beta_z_hat, N),
  var_x_vec = rep(sigma_x_hat^2, N),
  var_y_vec = rep(sigma_y_hat^2, N),
  var_z_vec = rep(sigma_z_hat^2, N),
  delta          = delta,
  a              = a1,
  P              = P1,
  model_type     = model_type,
  gamma_vec      = gamma_vec_hat,
  alpha0 = if(model_type == "gammat_vert_depth")
    alpha0_hat else NULL,
  
  alpha1 = if(model_type == "gammat_vert_depth")
    alpha1_hat else NULL
)

cat("RUNNING KALMAN SMOOTHER...\n")

smooth <- CTCRW_smoother_master(filt)

############################################################
# CREATE SMOOTHED TRACK DATA FRAME
############################################################

smooth_track <- as.data.frame(smooth$a_s)
names(smooth_track) <- c("x","vx","y","vy","depth","vdepth")
smooth_track$time <- aug$time

if(model_type == "gammat_vert_depth") {
  
  # gamma_vec_hat <- alpha0_hat + alpha1_hat * (smooth_track$depth / 1000)
  gamma_vec_hat <- alpha0_hat + alpha1_hat * ((smooth_track$depth / 1000) + 1)
  
}

smooth_track$gamma <- gamma_vec_hat



####################################################################################################
####################################################################################################
# CREATING PLOTS #
####################################################################################################
####################################################################################################


############################################################
# COMBINE OBSERVATIONS AND SMOOTHED TRACK
############################################################

plot_data <- aug %>%
  mutate(
    smooth_x     = smooth_track$x,
    smooth_y     = smooth_track$y,
    smooth_depth = smooth_track$depth
  )


############################################################
# FIRST 100 HORIZONTAL OBSERVATIONS
############################################################

xy_plot <- plot_data %>%
  filter(
    !is.na(x),
    !is.na(y)
  )

n_xy <- min(100, nrow(xy_plot))

subset_xy <- xy_plot[1:n_xy, ]



n_plot <- min(1000, nrow(plot_data))
subset_plot <- plot_data[1:n_plot, ]


############################################################
# FIRST 200 OBSERVATIONS
############################################################

n_200 <- min(200, nrow(plot_data))
subset_200 <- plot_data[1:n_200, ]



############################################################
# PLOT 1.0: DEPTH VS TIME (FIRST 200 OBSERVATIONS)
############################################################

p_depth_200 <- ggplot() +
  
  # green line connecting observations
  geom_line(
    data = subset_200,
    aes(x = time, y = depth),
    color = "green",
    linewidth = 1
  ) +
  
  # red line connecting smoothed states
  geom_line(
    data = subset_200,
    aes(x = time, y = smooth_depth),
    color = "red",
    linewidth = 1
  ) +
  
  # observed depths
  geom_point(
    data = subset_200,
    aes(x = time, y = depth),
    color = "blue",
    alpha = 0.5
  ) +
  
  # orange smoothed states
  geom_point(
    data = subset_200,
    aes(x = time, y = smooth_depth),
    color = "orange",
    size = 1
  ) +
  
  labs(
    title = paste0(
      "Depth vs Time — CTCRW Smoothed Track (First ",
      n_200,
      " rows)"
    ),
    subtitle =
      "Blue = observations; Green = line segments connecting observations; Orange = smoothed states; Red = line segments connecting smoothed states",
    x = "Time",
    y = "Depth"
  ) +
  
  theme_minimal()

print(p_depth_200)






############################################################
# PLOT 1: DEPTH VS TIME
############################################################

p_depth <- ggplot() +
  
  # green line connecting observations
  geom_line(
    data = subset_plot,
    aes(x = time, y = depth),
    color = "green",
    linewidth = 1
  ) +
  
  # red line connecting smoothed states
  geom_line(
    data = subset_plot,
    aes(x = time, y = smooth_depth),
    color = "red",
    linewidth = 1
  ) +
  
  # observed depths
  geom_point(
    data = subset_plot,
    aes(x = time, y = depth),
    color = "blue",
    alpha = 0.5
  ) +
  
  # orange smoothed states
  geom_point(
    data = subset_plot,
    aes(x = time, y = smooth_depth),
    color = "orange",
    size = 1
  ) +
  
  labs(
    title = paste0(
      "Depth vs Time — CTCRW Smoothed Track (First ",
      n_plot,
      " rows)"
    ),
    subtitle =
      "Blue = observations; Green = line segments connecting observations; Orange = smoothed states; Red = line segments connecting smoothed states",
    x = "Time",
    y = "Depth"
  ) +
  
  theme_minimal()

print(p_depth)



############################################################
# PLOT 2.0: X VS TIME (FIRST 100 X OBSERVATIONS)
############################################################

p_x <- ggplot() +
  
  # green line connecting observations
  geom_line(
    data = subset_xy,
    aes(x = time, y = x),
    color = "green",
    linewidth = 1
  ) +
  
  # red line connecting smoothed states
  geom_line(
    data = subset_xy,
    aes(x = time, y = smooth_x),
    color = "red",
    linewidth = 1
  ) +
  
  geom_point(
    data = subset_xy,
    aes(x = time, y = x),
    color = "blue",
    alpha = 0.5
  ) +
  
  geom_point(
    data = subset_xy,
    aes(x = time, y = smooth_x),
    color = "orange",
    size = 1
  ) +
  
  labs(
    title = paste0(
      "X vs Time — First ",
      n_xy,
      " X Observations"
    ),
    subtitle =
      "Blue = observations; Green = line segments connecting observations; Orange = smoothed states; Red = line segments connecting smoothed states",
    x = "Time",
    y = "X"
  ) +
  
  theme_minimal()

print(p_x)







############################################################
# PLOT 2: X VS TIME
############################################################

p_x <- ggplot() +
  
  # green line connecting observations
  geom_line(
    data = subset_plot,
    aes(x = time, y = x),
    color = "green",
    linewidth = 1
  ) +
  
  # red line connecting smoothed states
  geom_line(
    data = subset_plot,
    aes(x = time, y = smooth_x),
    color = "red",
    linewidth = 1
  ) +
  
  # observed positions
  geom_point(
    data = subset_plot,
    aes(x = time, y = x),
    color = "blue",
    alpha = 0.5
  ) +
  
  # orange smoothed states
  geom_point(
    data = subset_plot,
    aes(x = time, y = smooth_x),
    color = "orange",
    size = 1
  ) +
  
  labs(
    title = paste0(
      "X vs Time — CTCRW Smoothed Track (First ",
      n_plot,
      " rows)"
    ),
    subtitle =
      "Blue = observations; Green = line segments connecting observations; Orange = smoothed states; Red = line segments connecting smoothed states",
    x = "Time",
    y = "X"
  ) +
  
  theme_minimal()

print(p_x)


############################################################
# PLOT 3.0: Y VS TIME (FIRST 100 Y OBSERVATIONS)
############################################################

p_y <- ggplot() +
  
  # green line connecting observations
  geom_line(
    data = subset_xy,
    aes(x = time, y = y),
    color = "green",
    linewidth = 1
  ) +
  
  # red line connecting smoothed states
  geom_line(
    data = subset_xy,
    aes(x = time, y = smooth_y),
    color = "red",
    linewidth = 1
  ) +
  
  geom_point(
    data = subset_xy,
    aes(x = time, y = y),
    color = "blue",
    alpha = 0.5
  ) +
  
  geom_point(
    data = subset_xy,
    aes(x = time, y = smooth_y),
    color = "orange",
    size = 1
  ) +
  
  labs(
    title = paste0(
      "Y vs Time — First ",
      n_xy,
      " Y Observations"
    ),
    subtitle =
      "Blue = observations; Green = line segments connecting observations; Orange = smoothed states; Red = line segments connecting smoothed states",
    x = "Time",
    y = "Y"
  ) +
  
  theme_minimal()

print(p_y)


############################################################
# PLOT 3: Y VS TIME
############################################################

p_y <- ggplot() +
  
  # green line connecting observations
  geom_line(
    data = subset_plot,
    aes(x = time, y = y),
    color = "green",
    linewidth = 1
  ) +
  
  # red line connecting smoothed states
  geom_line(
    data = subset_plot,
    aes(x = time, y = smooth_y),
    color = "red",
    linewidth = 1
  ) +
  
  # observed positions
  geom_point(
    data = subset_plot,
    aes(x = time, y = y),
    color = "blue",
    alpha = 0.5
  ) +
  
  # orange smoothed states
  geom_point(
    data = subset_plot,
    aes(x = time, y = smooth_y),
    color = "orange",
    size = 1
  ) +
  
  labs(
    title = paste0(
      "Y vs Time — CTCRW Smoothed Track (First ",
      n_plot,
      " rows)"
    ),
    subtitle =
      "Blue = observations; Green = line segments connecting observations Orange = smoothed states; Red = line segments connecting smoothed states",
    x = "Time",
    y = "Y"
  ) +
  
  theme_minimal()

print(p_y)


############################################################
# PLOT 4: X VS Y
############################################################

xy_data <- plot_data %>%
  filter(
    !is.na(x),
    !is.na(y)
  )

n_xy_plot <- min(1000, nrow(xy_data))

xy_subset <- xy_data[1:n_xy_plot, ]

p_xy <- ggplot() +
  
  # observed track
  geom_path(
    data = xy_subset,
    aes(x = x, y = y),
    color = "green",
    linewidth = 1
  ) +
  
  # smoothed track
  geom_path(
    data = xy_subset,
    aes(x = smooth_x, y = smooth_y),
    color = "red",
    linewidth = 1
  ) +
  
  # observed positions
  geom_point(
    data = xy_subset,
    aes(x = x, y = y),
    color = "blue",
    alpha = 0.5
  ) +
  
  # smoothed positions
  geom_point(
    data = xy_subset,
    aes(x = smooth_x, y = smooth_y),
    color = "orange",
    size = 1
  ) +
  
  labs(
    title = paste0(
      "X vs Y — CTCRW Smoothed Track (First ",
      n_xy_plot,
      " horizontal observations)"
    ),
    subtitle =
      "Blue = observations; Green = observed track; Orange = smoothed states; Red = smoothed track",
    x = "X Position",
    y = "Y Position"
  ) +
  
  coord_equal() +
  theme_minimal()

print(p_xy)



############################################################
# PLOT 5: X VS Y with horizontal smoothed track
############################################################


p_xy_smooth <- ggplot() +
  
  # observed locations
  geom_point(
    data = xy_data,
    aes(x = x, y = y),
    colour = "blue",
    alpha = 0.5
  ) +
  
  # smooth CTCRW trajectory
  geom_path(
    data = smooth_track,
    aes(x = x, y = y),
    colour = "red",
    linewidth = 1
  ) +
  
  labs(
    title = "Smoothed Horizontal CTCRW Track",
    x = "X Position",
    y = "Y Position"
  ) +
  
  coord_equal() +
  theme_minimal()

print(p_xy_smooth)






######################################################################
# PLOT 6: SMOOTHED HORIZONTAL TRACK OVER GULF OF CALIFORNIA COASTLINE
######################################################################

library(sf)
library(rnaturalearth)
library(rnaturalearthdata)

############################################################
# Recover original UTM coordinates
############################################################

xmin <- unique(na.omit(whale$x_offset))[1]
ymin <- unique(na.omit(whale$y_offset))[1]

smooth_track$utm_x <- smooth_track$x + xmin
smooth_track$utm_y <- smooth_track$y + ymin

############################################################
# Convert smoothed track to lon/lat
############################################################

smooth_sf <- st_as_sf(
  smooth_track,
  coords = c("utm_x", "utm_y"),
  crs = "+proj=utm +zone=10"
)

smooth_sf <- st_transform(
  smooth_sf,
  crs = 4326
)

smooth_lonlat <- cbind(
  smooth_track,
  st_coordinates(smooth_sf)
)

names(smooth_lonlat)[
  (ncol(smooth_lonlat)-1):ncol(smooth_lonlat)
] <- c("lon","lat")

############################################################
# Surface observations (GPS locations)
############################################################

obs_lonlat <- whale %>%
  filter(
    !is.na(lon),
    !is.na(lat)
  )

############################################################
# Medium-resolution coastline
############################################################

coast <- ne_countries(
  scale = "medium",
  returnclass = "sf"
)

############################################################
# Plot limits
############################################################

lon_range <- range(
  c(obs_lonlat$lon, smooth_lonlat$lon),
  na.rm = TRUE
)

lat_range <- range(
  c(obs_lonlat$lat, smooth_lonlat$lat),
  na.rm = TRUE
)

############################################################
# Plot
############################################################

p_coast <- ggplot() +
  
  geom_sf(
    data = coast,
    fill = "grey80",
    colour = "black",
    linewidth = 0.2
  ) +
  
  geom_path(
    data = smooth_lonlat,
    aes(
      x = lon,
      y = lat
    ),
    colour = "red",
    linewidth = 0.8
  ) +
  
  geom_point(
    data = obs_lonlat,
    aes(
      x = lon,
      y = lat
    ),
    colour = "blue",
    size = 0.8,
    alpha = 0.6
  ) +
  
  coord_sf(
    xlim = lon_range + c(-0.2, 0.2),
    ylim = lat_range + c(-0.2, 0.2),
    expand = FALSE
  ) +
  
  labs(
    title = "CTCRW Smoothed Track Over Gulf of California Coastline",
    subtitle = "Blue = GPS observations, Red = smoothed CTCRW trajectory",
    x = "Longitude",
    y = "Latitude"
  ) +
  
  theme_minimal()

print(p_coast)




############################################################
# PLOT 7: INTERACTIVE 3D SMOOTHED MOVEMENT TRACK
############################################################

# Surface observations only
obs_3d <- aug %>%
  filter(
    !is.na(x),
    !is.na(y),
    !is.na(depth)
  )

p_3d <- plot_ly()

# Smoothed 3D trajectory
p_3d <- p_3d %>%
  add_trace(
    data = smooth_track,
    x = ~x,
    y = ~y,
    z = ~depth,
    type = "scatter3d",
    mode = "lines",
    line = list(
      color = "red",
      width = 4
    ),
    name = "Smoothed CTCRW Track"
  )

# Surface observations
p_3d <- p_3d %>%
  add_trace(
    data = obs_3d,
    x = ~x,
    y = ~y,
    z = ~depth,
    type = "scatter3d",
    mode = "markers",
    marker = list(
      color = "blue",
      size = 3
    ),
    name = "Observed Surface Locations"
  )

p_3d <- p_3d %>%
  layout(
    title = "3D Smoothed Sperm Whale Movement Track",
    scene = list(
      xaxis = list(title = "X Position (m)"),
      yaxis = list(title = "Y Position (m)"),
      zaxis = list(title = "Depth (m)")
    )
  )

p_3d


############################################################
# OPTIONAL: SAVE SMOOTHED TRACK
############################################################

if(data_file == "sperm_whale_processed.csv") {
  
  smoothed_file <- "sperm_whale_CTCRW_smoothed_track.csv"
  
} else if(data_file == "sperm_whale_processed_1MinDepthYMD.csv") {
  
  smoothed_file <- "sperm_whale_CTCRW_smoothed_track_1MinDepthYMD.csv"
  
} else {
  
  smoothed_file <- "sperm_whale_CTCRW_smoothed_track_unknown.csv"
  
}

write.csv(
  smooth_track,
  smoothed_file,
  row.names = FALSE
)

cat(
  "\nSMOOTHED TRACK CREATED\n",
  "======================\n",
  sep = ""
)

cat(
  "Number of observations: ",
  N,
  "\n"
)

cat(
  "Number of smoothed states: ",
  nrow(smooth_track),
  "\n"
)

cat(
  "Smoothed track saved to: ",
  smoothed_file,
  "\n",
  sep = ""
)

cat("\nDONE.\n")


if(model_type == "gammat_vert_timeofday") {
  
  gamma_df <- data.frame(
    time = aug$time,
    gamma = gamma_vec_hat
  )
  
  p_gamma <- ggplot(
    gamma_df,
    aes(x = time, y = gamma)
  ) +
    geom_line() +
    theme_minimal() +
    labs(
      title = expression(hat(gamma)[t]),
      x = "Time",
      y = expression(gamma[t])
    )
  
  print(p_gamma)
  
  
  
  ggplot(
    smooth_track,
    aes(x = time)
  ) +
    geom_line(
      aes(y = depth),
      colour = "blue"
    ) +
    geom_line(
      aes(y = 500 * gamma),
      colour = "red"
    ) +
    theme_minimal()
  
  
  
  gamma_df <- data.frame(
    hour_of_day = aug$covariate,
    gamma = gamma_vec_hat
  )
  
  ggplot(
    gamma_df,
    aes(
      x = hour_of_day,
      y = gamma
    )
  ) +
    geom_point(alpha = 0.05) +
    geom_smooth() +
    theme_minimal() +
    labs(
      x = "Hour of day",
      y = expression(gamma[t]),
      title = expression(hat(gamma)[t]~"vs Hour of Day")
    )
  
  ############################################################
  # PLOT: GAMMA_t VS TIME (FIRST 48 HOURS)
  ############################################################
  
  gamma_time_df <- data.frame(
    time  = aug$time,
    gamma = gamma_vec_hat
  )
  
  start_time <- min(gamma_time_df$time)
  
  gamma_time_df_48h <- gamma_time_df %>%
    filter(
      time <= start_time + hours(48)
    )
  
  p_gamma_48h <- ggplot(
    gamma_time_df_48h,
    aes(
      x = time,
      y = gamma
    )
  ) +
    geom_line(
      colour = "black",
      linewidth = 0.6
    ) +
    theme_minimal() +
    labs(
      title = expression(
        hat(gamma)[t] ~ "vs Time (First 48 Hours)"
      ),
      x = "Time",
      y = expression(gamma[t])
    )
  
  print(p_gamma_48h)
  
  summary(smooth_track$vdepth)
  summary(gamma_vec_hat)
}





