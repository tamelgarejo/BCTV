##This script was modified from Xavier Didelot, Vinicius Franceschi, Simon D. W Frost, 
#Ann Dennis, Erik M Volz Virus Evolution, Volume 9, Issue 1, 2023, vead028, 
#https://doi.org/10.1093/ve/vead028

##mlesky : Maximum likelihood phylodynamic inference
##load the software to install the program
library(devtools)
##Install mlesky
devtools::install_github('emvolz-phylodynamics/mlesky')
library(mlesky)
library(ape)
#######EXAMPLE WITH DATA FROM THE PROGRAM ####
treeMRSA <- ape::read.tree(system.file('mrsa.nwk', package = 'mlesky'))
treeMRSA$root.time=1967.306
fit <- mlskygrid(treeMRSA)
plot (fit, logy = FALSE)
#######WITH MY DATA ######
##Loading the dated-tree:
treeBactdat <- ape::read.tree(file = "FL-133-Gub_bactDating-nw.tre")
#Checking the properties of the tree:
is.ultrametric(treeBactdat) # here for mlesky is not important..
# But if you want to force the tree to be ultrametric:
# use phytool
library(phytools)
treeBactdat2 <- force.ultrametric(treeBactdat, method=c("nnls"))
# Now ask again:
is.ultrametric(treeBactdat2) # it should be TRUE
# We can print the ultrametric tree in a file:
ape::write.tree(treeBactdat2, file='FL-133-Gub_bactDating-tree-ultra.nwk') 

is.binary.tree(treeBactdat) # TRUE for mlesky
# Now to check min branch length:
min(treeBactdat$edge.length) ## should be > 0

##Setting the age of the root:
treeBactdat$root.time=1299.0
treeBactdat
##Here is the `mlesky` analysis 
fit <- mlskygrid(treeBactdat)
plot( fit, logy=FALSE)
## See viggnetes::
vignette("mlesky")
#The analysis above assumed the default smoothing parameter `tau=1`.
#We can use cross-validation to optimize this smoothing parameter: 
fit <- mlskygrid(treeBactdat, tau = NULL, tau_lower = 0.1, tau_upper = 20 , ncpu = 6)
##Plotting
plot(fit, logy=FALSE) 
##We can use AIC to optimise res and then use the cross-validation to optimise tau:
res=optim_res_aic(treeBactdat,ncpu = 6)
print(res)
fit <- mlskygrid(treeBactdat, tau = NULL, tau_lower = 1, tau_upper = 30, ncpu = 6,res=res)
plot(fit,logy=FALSE)

##Let's compare the three models:
fit1 <- mlskygrid(treeBactdat, tau = NULL, tau_lower = 1, tau_upper = 20, ncpu = 6,res=20,model=1)
plot(fit1,logy=FALSE)
fit2 <- mlskygrid(treeBactdat, tau = NULL, tau_lower = 1, tau_upper = 20, ncpu = 6,res=20,model=2)
plot(fit2,logy=FALSE)
fit3 <- mlskygrid(treeBactdat, tau = NULL, tau_lower = 1, tau_upper = 20, ncpu = 6,res=20,model=3)
plot(fit3,logy=FALSE) 
taxis <- fit2$time 
taxis
##the above analysis revealed that model 3 has lower tau value (17.2) compared to model 2 
# and model 1(19.99).
##Parametric bootstrap for the Intervals:
par <- parboot(fit3)
par2 <- parboot(fit2)
par3 <- parboot(fit1)
##Plotting
plot(par)
plot(par2)
plot(par3)
####################################################

grid <- suggest_res(treeBactdat, th = 0.001)
grid
##We can use BIC to optimise res and then use the cross-validation to optimise tau:
res1=optim_res_bic(treeBactdat,ncpu = 6)
print(res1)
fit <- mlskygrid(treeBactdat, tau = NULL, tau_lower = 1, tau_upper = 20, ncpu = 6,res=res)
plot(fit,logy=FALSE)
#############################################################################
#################### FOR FL133-BactDating_tree ##############################
#############################################################################
# Finding the res value for the model:
grid <- suggest_res(treeBactdat, th = 0.001)
grid ## it was 53
#Here I am using the Scripts from: Kotokwe K, Nascimento FF, Moyo S, Gaseitsiwe S, 
#Holme MP, Makhema J, Essex M, Novitsky V, Volz E, Ragonnet-Cronin M; PANGEA Consortium. 
#Phylodynamic Structure in the Botswana HIV Epidemic. Res Sq [Preprint]. 
#2024 Oct 18:rs.3.rs-4969814. doi: 10.21203/rs.3.rs-4969814/v1.

ml_mlesky <- mlskygrid(treeBactdat, tau = NULL, tau_lower=.001, tau_upper = 10, 
                       res = 53, ncpu = 1)
## with optimized data:
f1 <- mlskygrid(treeBactdat, res = ml_mlesky$res,
                 tau = ml_mlesky$tau, tau_tol = ml_mlesky$tau_tol , 
                ncross = ml_mlesky$ncross, 
                 ne0 = median( ml_mlesky$ne ), adapt_time_axis = FALSE, ncpu = 1)

## with optimized data including model 2 (Skygrid model)
f2 <- mlskygrid(treeBactdat, res = ml_mlesky$res,
                tau = ml_mlesky$tau, tau_tol = ml_mlesky$tau_tol , 
                ncross = ml_mlesky$ncross, model = 2, 
                ne0 = median( ml_mlesky$ne ), adapt_time_axis = FALSE, ncpu = 1)

##Plotting
plot(f2,logy=FALSE)
plot(ml_mlesky,logy = F)

##Parametric bootstrap for the Intervals for f2
par <- parboot(f2)
plot(par)
