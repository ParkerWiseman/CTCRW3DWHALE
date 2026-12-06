


############################################################
# matrices_xyz.R
#
# CTCRW transition and process-noise matrices
#
# State:
#   [x, vx, y, vy, depth, vdepth]
#
# beta_horiz = horizontal velocity mean-reversion parameter
# beta_vert = vertical velocity mean-reversion parameter
#
# sigma/process noise parameters are supplied as variances
# through var_horiz_vec and var_vert_vec.
############################################################


############################################################
# TRANSITION MATRIX
############################################################

makeT_xyz <- function(beta_x, beta_y, beta_z, delta) {
  
  #ebd1 <- exp(-beta_horiz * delta)
  #ebd2 <- exp(-beta_vert * delta)
  ebdx <- exp(-beta_x * delta)
  ebdy <- exp(-beta_y * delta)
  ebdz <- exp(-beta_z * delta)
  
  T <- matrix(0, 6, 6)
  
  # X velocity
  T[1,1] <- 1
  T[2,2] <- ebdx
  T[1,2] <- (1-ebdx)/beta_x
  
  # Y velocity
  T[3,3] <- 1
  T[4,4] <- ebdy
  T[3,4] <- (1-ebdy)/beta_y
  
  # Z velocity
  T[5,5] <- 1
  T[6,6] <- ebdz
  T[5,6] <- (1-ebdz)/beta_z
  
  T
}

############################################################
# PROCESS NOISE MATRIX
############################################################

makeQ_xyz <- function(beta_x,beta_y,beta_z,var_x,var_y,var_z,delta) {
  
  ##########################################################
  # X component
  ##########################################################
  
  ebdx  <- exp(-beta_x*delta)
  e2bdx <- exp(-2*beta_x*delta)
  q11_x <- (delta - 2*(1-ebdx)/beta_x + (1-e2bdx)/(2*beta_x)) / beta_x^2
  q13_x <- ((1-ebdx) - (1-e2bdx)/2) / beta_x^2
  q33_x <- (1-e2bdx)/(2*beta_x)
  
  ##########################################################
  # Y component
  ##########################################################
  
  ebdy  <- exp(-beta_y*delta)
  e2bdy <- exp(-2*beta_y*delta)
  q11_y <- (delta - 2*(1-ebdy)/beta_y + (1-e2bdy)/(2*beta_y)) / beta_y^2
  q13_y <- ((1-ebdy) - (1-e2bdy)/2) / beta_y^2
  q33_y <- (1-e2bdy)/(2*beta_y)
  
  ##########################################################
  # Z component
  ##########################################################
  
  ebdz  <- exp(-beta_z*delta)
  e2bdz <- exp(-2*beta_z*delta)
  q11_z <- (delta - 2*(1-ebdz)/beta_z + (1-e2bdz)/(2*beta_z)) / beta_z^2
  q13_z <- ((1-ebdz) - (1-e2bdz)/2) / beta_z^2
  q33_z <- (1-e2bdz)/(2*beta_z)
  
  ##########################################################
  # Assemble 6 x 6 Q matrix
  ##########################################################
  
  Q <- matrix(0, 6, 6)
  
  # X
  Q[1,1] <- var_x * q11_x
  Q[2,2] <- var_x * q33_x
  Q[1,2] <- var_x * q13_x
  Q[2,1] <- var_x * q13_x
  
  # Y
  Q[3,3] <- var_y * q11_y
  Q[4,4] <- var_y * q33_y
  Q[3,4] <- var_y * q13_y
  Q[4,3] <- var_y * q13_y
  
  # Depth
  Q[5,5] <- var_z * q11_z
  Q[6,6] <- var_z * q33_z
  Q[5,6] <- var_z * q13_z
  Q[6,5] <- var_z * q13_z
  
  Q
}





