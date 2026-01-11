library(viridisLite)

robot <- function(xx)
{
  ##########################################################################
  #
  # ROBOT ARM FUNCTION
  #
  # Authors: Sonja Surjanovic, Simon Fraser University
  #          Derek Bingham, Simon Fraser University
  # Questions/Comments: Please email Derek Bingham at dbingham@stat.sfu.ca.
  #
  # Copyright 2013. Derek Bingham, Simon Fraser University.
  #
  # THERE IS NO WARRANTY, EXPRESS OR IMPLIED. WE DO NOT ASSUME ANY LIABILITY
  # FOR THE USE OF THIS SOFTWARE.  If software is modified to produce
  # derivative works, such modified software should be clearly marked.
  # Additionally, this program is free software; you can redistribute it 
  # and/or modify it under the terms of the GNU General Public License as 
  # published by the Free Software Foundation; version 2.0 of the License. 
  # Accordingly, this program is distributed in the hope that it will be 
  # useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
  # of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU 
  # General Public License for more details.
  #
  # For function details and reference information, see:
  # http://www.sfu.ca/~ssurjano/
  #
  ##########################################################################
  #
  # OUTPUT AND INPUTS:
  #
  # y = distance from the end of the arm to the origin
  # xx = c(theta1, theta2, theta3, theta4, L1, L2, L3, L4)
  #
  #########################################################################
  
  theta <- xx[1:4]
  L     <- xx[5:8]
  
  thetamat <- matrix(rep(theta,times=4), 4, 4, byrow=TRUE)
  thetamatlow <- thetamat
  thetamatlow[upper.tri(thetamatlow)] <- 0
  sumtheta <- rowSums(thetamatlow)
  
  u <- sum(L*cos(sumtheta))
  v <- sum(L*sin(sumtheta))
  
  y <- (u^2 + v^2)^(0.5)
  return(y)
}

# Fix all but one of inputs at midrange values

theta1 <- seq(0, 2*pi, 1/(2*pi))
theta1robot <- numeric()

for (i in 1:length(theta1)){
  input <- c(theta1[i], pi, pi, pi, 0.5, 0.5, 0.5, 0.6)
  theta1robot[i] <- robot(input)
  i <- i + 1
}

plot(theta1, theta1robot, type = "l", ylab = "f(x)")

##

theta2 <- seq(0, 2*pi, 1/(2*pi))
theta2robot <- numeric()

for (i in 1:length(theta2)){
  input <- c(pi, theta2[i], pi, 2*pi, 0.5, 0.5, 0.5, 0.5)
  theta2robot[i] <- robot(input)
  i <- i + 1
}

plot(theta2, theta2robot, type = "l", ylab = "f(x)")

##

theta3 <- seq(0, 2*pi, 1/(2*pi))
theta3robot <- numeric()

for (i in 1:length(theta3)){
  input <- c(pi, pi, theta3[i], pi, 0.5, 0.5, 0.5, 0.6)
  theta3robot[i] <- robot(input)
  i <- i + 1
}

plot(theta3, theta3robot, type = "l", ylab = "f(x)")

##

theta4 <- seq(0, 2*pi, 1/(2*pi))
theta4robot <- numeric()

for (i in 1:length(theta4)){
  input <- c(pi, pi, pi, theta4[i], 0.5, 0.5, 0.5, 0.5)
  theta4robot[i] <- robot(input)
  i <- i + 1
}

plot(theta4, theta4robot, type = "l", ylab = "f(x)")

##

l1 <- seq(0, 1, 1/100)
l1robot <- numeric()

for (i in 1:length(l1)){
  input <- c(pi, pi, pi, pi, l1[i], 0.5, 0.5, 0.5)
  l1robot[i] <- robot(input)
  i <- i + 1
}

plot(l1, l1robot, type = "l", ylab = "f(x)")

##

l2 <- seq(0, 1, 1/100)
l2robot <- numeric()

for (i in 1:length(l2)){
  input <- c(pi, pi, pi, pi, 0.5, l2[i], 0.5, 0.5)
  l2robot[i] <- robot(input)
  i <- i + 1
}

plot(l2, l2robot, type = "l", ylab = "f(x)")

##

l3 <- seq(0, 1, 1/100)
l3robot <- numeric()

for (i in 1:length(l3)){
  input <- c(pi, pi, pi, pi, 0.5, 0.5, l3[i], 0.5)
  l3robot[i] <- robot(input)
  i <- i + 1
}

plot(l3, l3robot, type = "l", ylab = "f(x)")

##

l4 <- seq(0, 1, 1/100)
l4robot <- numeric()

for (i in 1:length(l4)){
  input <- c(pi, pi, pi, pi, 0.5, 0.5, 0.5, l4[i])
  l4robot[i] <- robot(input)
  i <- i + 1
}

plot(l4, l4robot, type = "l", ylab = "f(x)")

# Now we scale each parameter to be on [0, 1] scale - only required for the theta_j!

lower_bounds <- c(rep(0, 4), rep(0, 4))
upper_bounds <- c(rep(2*pi, 4), rep(1, 4))

robot_scaled <- function(scaled_xx) {
  physical_xx <- scaled_xx * (upper_bounds - lower_bounds) + lower_bounds
  return(robot(physical_xx))
}

fixed_inputs <- rep(0.5, 8)
fixed_inputs[4] <- 1
xD_theta2 <- seq(0.01, 0.99, len = 6)

eval2 <- function(xD_theta_2){
  input <- fixed_inputs
  input[2] <- xD_theta_2
  return(robot_scaled(input))
}

D_theta2 <- sapply(xD_theta2, eval2)

##############################################################################################
### Define simple Bayes Linear emulator for single input ###
simple_BL_emulator_v1 <- function(x,              # the emulator prediction point
                                  xD,             # the run input locations xD
                                  D,              # the run outputs D = (f(x^1),...,f(x^n))
                                  theta = 1,      # the correlation lengths
                                  sigma = 1,      # the prior SD sigma sqrt(Var[f(x)])
                                  E_f = 0         # prior expectation of f: E(f(x)) = 0 
){
  
  # store length of runs D  
  n <- length(D)
  
  ### Define Covariance structure of f(x): Cov[f(x),f(xdash)] ###
  Cov_fx_fxdash <- function(x,xdash) sigma^2 * exp(-(x-xdash)^2/theta^2) 
  
  
  ### Define 5 objects needed for BL adjustment ###
  # Create E[D] vector
  E_D <- rep(E_f,n)
  
  # Create Var_D matrix:
  Var_D <- matrix(0,nrow=n,ncol=n)
  for(i in 1:n) for(j in 1:n) Var_D[i,j] <- Cov_fx_fxdash(xD[i],xD[j])
  
  # Create E[f(x)]
  E_fx <- E_f
  
  # Create Var_f(x) 
  Var_fx <- sigma^2
  
  # Create Cov_fx_D row vector
  Cov_fx_D <- matrix(0,nrow=1,ncol=n)
  for(j in 1:n) Cov_fx_D[1,j] <- Cov_fx_fxdash(x,xD[j])
  
  
  ### Perform Bayes Linear adjustment to find Adjusted Expectation and Variance of f(x) ###
  ED_fx   <-  E_fx + Cov_fx_D %*% solve(Var_D) %*% (D - E_D)   
  VarD_fx <-  Var_fx - Cov_fx_D %*% solve(Var_D) %*% t(Cov_fx_D)  
  
  ### return emulator expectation and variance ###
  return(c("ExpD_f(x)"=ED_fx,"VarD_f(x)"=VarD_fx))  
  
}
### End simple Bayes Linear emulator for single input ###
##############################################################################################

xP <- seq(0, 1, len = 100)
nP <- length(xP)

em_out <- t(sapply(xP, simple_BL_emulator_v1, xD = xD_theta2, D = D_theta2, theta = 0.4, sigma = 0.5))
head(em_out)

##############################################################################################
### Function to plot simple emulator output
plot_BL_emulator_V1 <- function(
    em_out,         # a nP x 2 matrix of emulator outputs
    xP,             # vector of nP inputs where emulator evaluated
    xD,             # the run input locations
    D,              # the run outputs D = (f(x^1),...,f(x^n))
    maintitle=NULL  # title of the plot, blank if NULL
){
  
  ### plot emulator output ###
  plot(xP,em_out[,"ExpD_f(x)"],ylim=c(0, 1),ty="l",col="blue",lwd=2.5,
       xlab="Input parameter theta_2",ylab="Output f(x)",main=maintitle) # main argument: plot title
  lines(xP,em_out[,"ExpD_f(x)"]+3*sqrt(em_out[,"VarD_f(x)"]),col="red",lwd=2.5)
  lines(xP,em_out[,"ExpD_f(x)"]-3*sqrt(em_out[,"VarD_f(x)"]),col="red",lwd=2.5)
  
  ### plot true function: we would not normally be able to do this! ###
  lines(xP,sapply(xP, eval2),lwd=2,lty=1)
  
  ### Plot the runs ###
  points(xD,D,pch=21,col=1,bg="green",cex=1.5)
  legend('bottom',legend=c("Emulator Expectation","Emulator Prediction Interval",
                             "True function f(x)","Model Evaluations"),
         lty=c(1,1,1,NA),pch=c(NA,NA,NA,16),col=c("blue","red",1,"green"),lwd=2.5,pt.cex=1., cex = 0.7)
}
### Function to plot simple emulator output
##############################################################################################

plot_BL_emulator_V1(em_out, xP, xD_theta2, D_theta2, maintitle = "Emulator Output")


####### Emulation in 2D #######
##############################################################################################
### Define simple Bayes Linear emulator for single input in 2D ###

simple_BL_emulator_v2 <- function(x,              # the emulator prediction point
                                  xD,             # the run input locations xD
                                  D,              # the run outputs D = (f(x^1),...,f(x^n))
                                  theta = 1,      # the correlation lengths
                                  sigma = 1,      # the prior SD sigma sqrt(Var[f(x)])
                                  E_f = 0         # prior expectation of f: E(f(x)) = 0 
){
  
  # store length of runs D  
  n <- length(D)
  
  ### Define Covariance structure of f(x): Cov[f(x),f(xdash)] ###
  # Cov_fx_fxdash <- function(x,xdash) sigma^2 * exp(-(x-xdash)^2/theta^2)    # XXX Old 1D version
  Cov_fx_fxdash <- function(x,xdash) sigma^2 * exp(-sum((x-xdash)^2)/theta^2) # XXX New 2D version
  
  
  ### Define 5 objects needed for BL adjustment ###
  # Create E[D] vector
  E_D <- rep(E_f,n)
  
  # Create Var_D matrix:
  Var_D <- matrix(0,nrow=n,ncol=n)
  # for(i in 1:n) for(j in 1:n) Var_D[i,j] <- Cov_fx_fxdash(xD[i],xD[j])  # XXX Old 1D version
  for(i in 1:n) for(j in 1:n) Var_D[i,j] <- Cov_fx_fxdash(xD[i,],xD[j,])  # XXX New 2D version
  
  # Create E[f(x)]
  E_fx <- E_f
  
  # Create Var_f(x) 
  Var_fx <- sigma^2
  
  # Create Cov_fx_D row vector
  Cov_fx_D <- matrix(0,nrow=1,ncol=n)
  # for(j in 1:n) Cov_fx_D[1,j] <- Cov_fx_fxdash(x,xD[j])    # XXX Old 1D version
  for(j in 1:n) Cov_fx_D[1,j] <- Cov_fx_fxdash(x,xD[j,])    # XXX New 2D version
  
  
  ### Perform Bayes Linear adjustment to find Adjusted Expectation and Variance of f(x) ###
  ED_fx   <-  E_fx + Cov_fx_D %*% solve(Var_D) %*% (D - E_D)   
  VarD_fx <-  Var_fx - Cov_fx_D %*% solve(Var_D) %*% t(Cov_fx_D)  
  
  ### return emulator expectation and variance ###
  return(c("ExpD_f(x)"=ED_fx,"VarD_f(x)"=VarD_fx))  
  
}
### End simple Bayes Linear emulator for single input in 2D ###
##############################################################################################

### define filled contour plot function for emulator output ###
emul_fill_cont <- function(
    cont_mat,            # matrix of values we want contour plot of 
    cont_levs=NULL,      # contour levels (NULL: automatic selection)
    nlev=20,             # approx no. of contour levels for auto select  
    plot_xD=TRUE,        # plot the design runs TRUE or FALSE
    xD=NULL,             # the design points if needed
    xD_col="green",      # colour of design runs
    x_grid,              # grid edge locations that define xP
    ...                  # extra arguments passed to filled.contour
){
  
  ### Define contour levels if necessary ###
  if(is.null(cont_levs)) cont_levs <- pretty(cont_mat,n=nlev)     
  
  ### create the filled contour plot ###
  filled.contour(x_grid,x_grid,cont_mat,levels=cont_levs,xlab="theta_2",ylab="l_2",...,  
                 plot.axes={axis(1);axis(2)                 # sets up plotting in contour box
                   contour(x_grid,x_grid,cont_mat,add=TRUE,levels=cont_levs,lwd=0.8)   # plot contour lines
                   if(plot_xD) points(xD,pch=21,col=1,bg=xD_col,cex=1.5)})  # plot design points
}


##############################################################################################
### Function to plot simple emulator output
plot_BL_emulator_V2 <- function(
    em_out,         # a nP x 2 matrix of emulator outputs
    xP,             # vector of nP inputs where emulator evaluated
    xD,             # the run input locations
    D,              # the run outputs D = (f(x^1),...,f(x^n))
    maintitle=NULL,  # title of the plot, blank if NULL
    z=NULL,         # the observed data z
    sigma_e=NULL,   # the observation errors SD s.t. Var[e] = sigma_e^2
    sigma_epsilon=NULL, # the model discrepancy SD s.t. Var[epsilon] = sigma_epsilon^2
    plot_true=FALSE   # don't plot true function unless this is TRUE
){
  
  ### plot emulator output ###
  plot(xP,em_out[,"ExpD_f(x)"],ylim=c(-1.3,1.2),ty="l",col="blue",lwd=2.5,
       xlab="Input parameter x",ylab="Output f(x)",main=maintitle) # main argument: plot title
  lines(xP,em_out[,"ExpD_f(x)"]+3*sqrt(em_out[,"VarD_f(x)"]),col="red",lwd=2.5)
  lines(xP,em_out[,"ExpD_f(x)"]-3*sqrt(em_out[,"VarD_f(x)"]),col="red",lwd=2.5)
  
  ### plot true function: we would not normally be able to do this! ###
  if(plot_true) lines(xP,f(xP),lwd=2,lty=1)
  
  ### Plot the runs ###
  points(xD,D,pch=21,col=1,bg="green",cex=1.5)
  
  ### Plot the Observed data plus errors due to obs and MD ###
  if(!is.null(z)){
    abline(h=z,lwd=1.4)
    abline(h=z+3*sqrt(sigma_e^2+ sigma_epsilon^2),lty=2,lwd=1.2)
    abline(h=z-3*sqrt(sigma_e^2+ sigma_epsilon^2),lty=2,lwd=1.2)
  }
  
  if(plot_true) legend('topright',legend=c("Emulator Expectation",
                                           "Emulator Prediction Interval",
                                           "True function f(x)","Model Evaluations"), 
                       lty=c(1,1,1,NA),pch=c(NA,NA,NA,16),col=c("blue","red",1,"green"),lwd=2.5,pt.cex=1.3)
  if(!is.null(z)) legend('topright',legend=c("Emulator Expectation",
                                             "Emulator Prediction Interval",
                                             "Model Evaluations","Observation z",
                                             "3 sigma interval"), 
                         lty=c(1,1,NA,1,2),pch=c(NA,NA,16,NA,NA),col=c("blue","red","green",1,1),
                         lwd=c(2.5,2.5,NA,1.4,1.2),pt.cex=1.3)
}
### Function to plot simple emulator output
##############################################################################################

##############################################################################################
### Create Type 1 LHD ###

lhd_maximin <- function(nl=16){                    # nl = number of points in LHD 
  
  x_lhd <- cbind("theta_2"=sample(0:(nl-1)),"l_2"=sample(0:(nl-1))) / nl  +  0.5/nl  # create LHD
  
  ### Maximin loop: performs swaps on 1st of two closest points with another random point
  for(i in 1:1000){
    mat <- as.matrix(dist(x_lhd)) + diag(10,nl) # creates matrix of distances between points
    # note the inflated diagonal 
    closest_runs <- which(mat==min(mat),arr.ind=TRUE)   # finds pairs of closest runs
    ind <- closest_runs[sample(nrow(closest_runs),1),1] # chooses one of close runs at random
    swap_ind <- sample(setdiff(1:nl,ind),1)       # randomly selects another run to swap with
    x_lhd2 <- x_lhd                               # creates second version of LHD
    x_lhd2[ind[1],1]   <- x_lhd[swap_ind,1] # swaps x_1 vals between 1st close run & other run
    x_lhd2[swap_ind,1] <- x_lhd[ind[1],1]   # swaps x_1 vals between 1st close run & other run
    if(min(dist(x_lhd2)) >= min(dist(x_lhd))-0.00001) {  # if min distance between points is same or better
      x_lhd <- x_lhd2                                    # we replace LHD with new LHD with the swap
      # cat("min dist =",min(dist(x_lhd)),"Iteration = ",i,"\n") # write out min dist 
    }
  }
  
  ### plot maximin LHD ###
  plot(x_lhd,xlim=c(0,1),ylim=c(0,1),pch=16,xaxs="i",yaxs="i",col="blue",
       xlab="x1",ylab="x2",cex=1.4)
  abline(h=(0:nl)/nl,col="grey60")
  abline(v=(0:nl)/nl,col="grey60")
  return(x_lhd)
}

### Create Type 1 LHD ###
##############################################################################################

lower_bounds <- c(rep(0, 4), rep(0, 4))
upper_bounds <- c(rep(2*pi, 4), rep(1, 4))

robot_scaled <- function(scaled_xx) {
  physical_xx <- scaled_xx * (upper_bounds - lower_bounds) + lower_bounds
  return(robot(physical_xx))
}

set.seed(2026)

fixed_inputs <- rep(0.5, 8)
fixed_inputs[4] <- 1
D_grid <- c(0.15, 0.4, 0.6, 0.85)
#xD <- as.matrix(expand.grid("theta_2" = D_grid, "l_2" = D_grid))
xD <- lhd_maximin(nl = 16)


eval2D <- function(xD_theta_2, xD_l_2){
  input <- fixed_inputs
  input[2] <- xD_theta_2
  input[6] <- xD_l_2
  return(robot_scaled(input))
}

x_grid <- seq(-0.001, 1.001, len = 50)
xP <- as.matrix(expand.grid("theta_2" = x_grid, "l2" = x_grid))

D <- mapply(eval2D, xD[, 1], xD[, 2]) # looping over more than one vector here!
fxP <- mapply(eval2D, xP[, 1], xP[, 2])

em_out_2D <- t(apply(xP, 1, simple_BL_emulator_v2, xD = xD, D = D, theta = 0.5, sigma = 0.5))
head(em_out_2D)

E_D_fx_mat <- matrix(em_out_2D[,"ExpD_f(x)"],nrow=length(x_grid),ncol=length(x_grid)) 
Var_D_fx_mat <- matrix(em_out_2D[,"VarD_f(x)"],nrow=length(x_grid),ncol=length(x_grid)) 
fxP_mat <- matrix(fxP, nrow = length(x_grid), ncol = length(x_grid))
S_diag_mat <- (E_D_fx_mat - fxP_mat) / sqrt(Var_D_fx_mat)


exp_cols <- magma
var_cols <- function(n) hcl.colors(n, "YlOrRd", rev = TRUE)
diag_cols <- turbo

emul_fill_cont(cont_mat=fxP_mat,cont_levs=seq(-2,2,0.2),xD=NULL,x_grid=x_grid,
               color.palette=exp_cols,main="True Computer Model Function f(x)")

emul_fill_cont(cont_mat=E_D_fx_mat,cont_levs=seq(-2,2,0.2),xD=xD,x_grid=x_grid,
               main="Emulator Adjusted Expectation E_D[f(x)]",
               color.palette = exp_cols)

emul_fill_cont(cont_mat=Var_D_fx_mat,cont_levs=NULL,xD=xD,x_grid=x_grid,
               color.palette=var_cols,
               main="Emulator Adjusted Variance Var_D[f(x)]")

emul_fill_cont(cont_mat=S_diag_mat,cont_levs=seq(-3,3,0.25),xD=xD,x_grid=x_grid,
               xD_col="purple",
               color.palette=diag_cols,
               main="Emulator Diagnostics S_D[f(x)]")


################################# History Matching #################################
##############################################################################################
### define filled contour plot function for emulator output ###
emul_fill_cont_V2 <- function(
    cont_mat,            # matrix of values we want contour plot of 
    cont_levs=NULL,      # contour levels (NULL: automatic selection)
    cont_levs_lines=NULL,   # contour levels for lines (NULL: automatic selection)
    nlev=20,             # approx no. of contour levels for auto select  
    plot_xD=TRUE,        # plot the design runs TRUE or FALSE
    xD=NULL,             # the design points if needed
    xD_col="green",      # colour of design runs
    x_grid,              # grid edge locations that define xP
    ...                  # extra arguments passed to filled.contour
){
  
  ### Define contour levels if necessary ###
  if(is.null(cont_levs)) cont_levs <- pretty(cont_mat,n=nlev)
  
  ### create the filled contour plot ###
  filled.contour(x_grid,x_grid,cont_mat,levels=cont_levs,xlab="theta_2",ylab="l_2",...,  
                 plot.axes={axis(1);axis(2)                 # sets up plotting in contour box
                   if(is.null(cont_levs_lines)) contour(x_grid,x_grid,cont_mat,add=TRUE,levels=cont_levs,lwd=0.8) # plot usual contour lines 
                   if(!is.null(cont_levs_lines)) {
                     contour(x_grid,x_grid,cont_mat,add=TRUE,levels=cont_levs,lwd=0.4,labels="")   # plot thin contour lines 
                     contour(x_grid,x_grid,cont_mat,add=TRUE,levels=cont_levs_lines,lwd=2)   # plot thick contour lines
                   }
                   if(plot_xD) points(xD,pch=21,col=1,bg=xD_col,cex=1.5)})  # plot design points
}
### end define filled contour plot function for emulator output ###
##############################################################################################

set.seed(2026)
xD_w1 <- lhd_maximin(nl = 16)
x_grid <- seq(-0.001, 1.001, len = 50)
xP <- as.matrix(expand.grid("theta_2" = x_grid, "l2" = x_grid))

z <- 0.9
sigma_e <- 0.04
sigma_epsilon <- 0.05

xD <- xD_w1

D <- mapply(eval2D, xD[, 1], xD[, 2]) # looping over more than one vector here!
fxP <- mapply(eval2D, xP[, 1], xP[, 2])

em_out_2D <- t(apply(xP, 1, simple_BL_emulator_v2, xD = xD, D = D, theta = 0.5, sigma = 0.5))

E_D_fx_mat <- matrix(em_out_2D[,"ExpD_f(x)"],nrow=length(x_grid),ncol=length(x_grid)) 
Var_D_fx_mat <- matrix(em_out_2D[,"VarD_f(x)"],nrow=length(x_grid),ncol=length(x_grid)) 
fxP_mat <- matrix(fxP, nrow = length(x_grid), ncol = length(x_grid))

Imp_mat <- sqrt((E_D_fx_mat - z)^2 / (Var_D_fx_mat + sigma_e^2 + sigma_epsilon^2))

imp_cols <- function(n) turbo(n,begin=0.15,end=1)
imp_levs <- c(0,seq(1,2.75,0.25),seq(3,18,2),20,30,41)

emul_fill_cont_V2(cont_mat=Imp_mat,cont_levs=imp_levs,cont_levs_lines=3,xD=xD,x_grid=x_grid,
                  xD_col="purple",color.palette=imp_cols,main="Implausibility I(x): Wave 1")


#### Wave 2 ####

xD_w2 <- matrix(c(0.25, 0.25,
                  0.45, 0.65, 
                  0.65, 0.6, 
                  0.8, 0.2),
                ncol = 2, byrow = TRUE)

emul_fill_cont_V2(cont_mat=Imp_mat,cont_levs=imp_levs,cont_levs_lines=3,xD=rbind(xD,xD_w2),
                  x_grid=x_grid,xD_col=rep(c("purple","pink"),c(nrow(xD),nrow(xD_w2))),
                  color.palette=imp_cols,main="Implausibility I(x): Wave 1")

### loop over adding the wave 2 runs: add k runs ###
for(k in 0:4){                          # k=0: wave 1, k>0 add k wave 2 runs sequentially
  
  xD <- xD_w1                           # the 16 point wave 1 design
  if(k>0) xD <- rbind(xD,xD_w2[1:k,])   # k=0: wave 1, k>0 add wave 2 runs sequentially
  
  ### Perform 16 + k runs of model and store as D (would take days for realistic example!) ###
  D <- mapply(eval2D, xD[, 1], xD[, 2])
  
  ### Evaluate emulator over 50x50=2500 prediction points xP and store as matrices ###
  em_out_HM <- t(apply(xP,1,simple_BL_emulator_v2,xD=xD,D=D,theta=0.5,sigma=0.5))   
  E_D_fx_mat <- matrix(em_out_HM[,"ExpD_f(x)"],nrow=length(x_grid),ncol=length(x_grid)) 
  Var_D_fx_mat <- matrix(em_out_HM[,"VarD_f(x)"],nrow=length(x_grid),ncol=length(x_grid)) 
  
  ### Evaluate true function and store in matrix for diagnostic comparisons ###
  fxP_mat <- mapply(eval2D, xP[, 1], xP[, 2])
  
  ### Calculate Implausibility Measure Over All 50x50 = 2500 input points in xP ###
  Imp_mat <- sqrt( (E_D_fx_mat - z)^2 / (Var_D_fx_mat + sigma_e^2 + sigma_epsilon^2) ) 
  
  ### Calculate Imp Measure for True f(x) Over All 50x50 = 2500 input points in xP ###
  Imp_true_mat <- sqrt( (fxP_mat - z)^2 / (sigma_e^2 + sigma_epsilon^2) ) 
  
  ### Define colours and levels for implausibility plots ###
  imp_cols <- function(n) turbo(n,begin=0.15,end=1)
  imp_levs <- c(0,seq(1,2.75,0.25),seq(3,18,2),20,30,41)
  
  ### if k=0 plot wave 1 runs only ###
  if(k==0) emul_fill_cont_V2(cont_mat=Imp_mat,cont_levs=imp_levs,cont_levs_lines=3,xD=xD,
                             x_grid=x_grid,xD_col="purple",color.palette=imp_cols,
                             main="Implausibility I(x): Wave 1")
  ### plot current runs in purple and remaining unevaluated wave 2 runs in pink ###
  emul_fill_cont_V2(cont_mat=Imp_mat,cont_levs=imp_levs,cont_levs_lines=3,xD=rbind(xD,xD_w2),
                    x_grid=x_grid,xD_col=rep(c("purple","pink"),c(nrow(xD)+k,nrow(xD_w2)-k)),  # cover unevaluated w2 points in pink
                    color.palette=imp_cols,main="Implausibility I(x): Wave 2")
  ### once last run done so k=4, plot implausibility for true function f(x) to compare ###
  if(k==nrow(xD_w2)) emul_fill_cont_V2(cont_mat=Imp_true_mat,cont_levs=imp_levs,
                                       cont_levs_lines=3,xD=xD,x_grid=x_grid,xD_col="purple",plot_xD=FALSE,
                                       color.palette=imp_cols,main="Implausibility I(x) using True f(x)")
}


################### Improved Emulator using HM #######################

set.seed(2026)

fixed_inputs <- rep(0.5, 8)
fixed_inputs[4] <- 1
D_grid <- c(0.15, 0.4, 0.6, 0.85)
#xD <- as.matrix(expand.grid("theta_2" = D_grid, "l_2" = D_grid))
xD <- lhd_maximin(nl = 16)
xD_new <- matrix(c(0.2, 0.25,
                   0.3, 0.4,
                   0.5, 0.6,
                   0.8, 0.1),
                 ncol = 2, byrow = TRUE)
xD <- rbind(xD, xD_new)


eval2D <- function(xD_theta_2, xD_l_2){
  input <- fixed_inputs
  input[2] <- xD_theta_2
  input[6] <- xD_l_2
  return(robot_scaled(input))
}

x_grid <- seq(-0.001, 1.001, len = 50)
xP <- as.matrix(expand.grid("theta_2" = x_grid, "l2" = x_grid))

D <- mapply(eval2D, xD[, 1], xD[, 2]) # looping over more than one vector here!
fxP <- mapply(eval2D, xP[, 1], xP[, 2])

em_out_2D <- t(apply(xP, 1, simple_BL_emulator_v2, xD = xD, D = D, theta = 0.5, sigma = 0.5))

E_D_fx_mat <- matrix(em_out_2D[,"ExpD_f(x)"],nrow=length(x_grid),ncol=length(x_grid)) 
Var_D_fx_mat <- matrix(em_out_2D[,"VarD_f(x)"],nrow=length(x_grid),ncol=length(x_grid)) 
fxP_mat <- matrix(fxP, nrow = length(x_grid), ncol = length(x_grid))
S_diag_mat <- (E_D_fx_mat - fxP_mat) / sqrt(Var_D_fx_mat)


exp_cols <- magma
var_cols <- function(n) hcl.colors(n, "YlOrRd", rev = TRUE)
diag_cols <- turbo

emul_fill_cont(cont_mat=fxP_mat,cont_levs=seq(-2,2,0.2),xD=NULL,x_grid=x_grid,
               color.palette=exp_cols,main="True Computer Model Function f(x)")

emul_fill_cont(cont_mat=E_D_fx_mat,cont_levs=seq(-2,2,0.2),xD=xD,x_grid=x_grid,
               main="Emulator Adjusted Expectation E_D[f(x)]",
               color.palette = exp_cols)

emul_fill_cont(cont_mat=Var_D_fx_mat,cont_levs=NULL,xD=xD,x_grid=x_grid,
               color.palette=var_cols,
               main="Emulator Adjusted Variance Var_D[f(x)]")

emul_fill_cont(cont_mat=S_diag_mat,cont_levs=seq(-3,3,0.25),xD=xD,x_grid=x_grid,
               xD_col="purple",
               color.palette=diag_cols,
               main="Emulator Diagnostics S_D[f(x)]")
