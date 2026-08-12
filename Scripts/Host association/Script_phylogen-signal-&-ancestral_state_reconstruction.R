#This Script was modified from: Soghigian, J., Sither, C., Justi, S.A. et al. 
#Phylogenomics reveals the history of host use in mosquitoes. Nat Commun 14, 6252 (2023). 
#https://doi.org/10.1038/s41467-023-41764-y. 

##ancestral_states
#Reconstructing evolution of a single discrete character
#Two methods - ancestral state reconstruction and stochastic character mapping.
# from: http://lukejharmon.github.io/assets/classWebPages/ace
install.packages("remotes")
remotes::install_github("liamrevell/phytools")
install.packages("geiger")
install.packages("corHMM")
install.packages("phylosignal")
install.packages("treeio")
install.packages("phytools")
library(phytools)
library(ape)
library(ggplot2)
library(maps)
library(geiger)
library(viridisLite)
library(plotrix)
library(dplyr)
library(tidyr)
library(tibble)
library(geomorph) ### Don't load this!!
library(phylosignal)
library(phylobase)
library(treeio)
##Which version of phytools?
packageVersion("phytools")
# read in the data
host_data <- read.csv("FL125_host_names.csv", row.names = 1)
#print dimensions of our data frame:
dim(host_data)
#Read phylogenetic tree:
tree_FL125 <- read.tree(file = "FL125_Gub_BactD_newick.tre")
print(tree_FL125, printlen = 2)
#Plot our tree:
plotTree(tree_FL125,type="fan",lwd=1,fsize=0.3,ftype="i")
#Get the tip lables
tree_FL125$tip.label
###########################################################################
######################## Now extract discrete character:################
hostMode <- setNames(as.factor(host_data[,"host"]),row.names(host_data))
head(hostMode)
## Now we are ready to fit our models (this part I took from the book:
#########################################################################
# We will compare the ER, SYM and ARD methods using stochastic character
# Mapping (from Soghigian et al. paper)

# 1) The equal-rates (ER) model:
# fit ER model to BCTV host data using fitDiscrete
fitER <- make.simmap(tree_FL125, hostMode, model = "ER", nsim = 1000)
print(fitER, digits=3)

# 2) The symmetric transition model (SYM)
# fit the SYM model
fitSYM <- make.simmap(tree_FL125, hostMode, model = "SYM", nsim = 1000)
print(fitSYM,digits=3)

# 3) All rates-different model:
# fit the ARD model:
fitARD <- make.simmap(tree_FL125, hostMode, model = "ARD", nsim = 1000)
print(fitARD,digits=3)

#collect results
er.res.1000 <-do.call(c, fitER)
sym.res.1000 <-do.call(c, fitSYM)
ard.res.1000 <-do.call(c, fitARD)

#set class of the results
class(er.res.1000)<-c('multiSimmap', class(er.res.1000))
class(sym.res.1000)<-c('multiSimmap', class(sym.res.1000))
class(ard.res.1000)<-c('multiSimmap', class(ard.res.1000))

#summarize the results
er.res.1000.sum<-summary(er.res.1000, plot = F)
sym.res.1000.sum<-summary(sym.res.1000, plot = F)
ard.res.1000.sum<-summary(ard.res.1000, plot = F)

#compute AICc and weights compare er, sym, and ard models
aic<-function(logL,k) 2*k-2*logL
simmap.res<-list(er.res.1000, sym.res.1000, ard.res.1000)
names(simmap.res)<-c('ER', 'SYM', 'ARD')
simmap.aic.res<-mapply(aic,unlist(lapply(simmap.res, function(x) x[[1]]$logL)), c(1, 6, 12))
#To see AIC values
simmap.aic.res
#To see AIC.weight
(aic.w(simmap.aic.res)) #best model for FL125 is ARD

########## Compute posterior probabilities at nodes model "ARD" ###########
pd <- summary(fitARD)
pd
#Now let's compute the marginal frequencies at all the internal nodes of the tree using 
#summary.
#1) Setting the size of the figure
par(mfrow=c(1,1))
#set host colors
host<-setNames(viridis(5), levels(hostMode))
#Summarizing
obj<-summary(ard.res.1000)
## To get get posterior probabilities at all nodes
## from stochastic 
ard.res.1000.sum$ace
# Plot tree with labels on each node without the tip labels:
plotTree(tree_FL125,type="fan", ftype="off",fsize=0.7,lwd=1)
nodelabels(bg="white",cex=0.3,frame="circle")
#Plotting
plot(obj,colors=host,type="fan",ftype="i",fsize=0.7)
legend("bottomleft",levels(hostMode),pch=21,pt.bg=host,
       pt.cex=2,bty="n")
#This is OK, but we actually have limitless ability to add graphical elements to a plotted 
#phylogeny in R, as long as we know where in our plot to add them!
#To get this information, we want to pull the object last_plot.phylo from the R 
#environment .PlotPhyloEnv. It doesn't matter if you don't really know what that means, or 
#even what an environment is in R, you can still take advantage of this trick.

#To start we'll re-plot our phylogeny, and then leave this graphical device open.
plotTree(tree_FL125,type="fan",ftype="i",fsize=0.5,lwd=1,offset=0.5)
pp<-get("last_plot.phylo",envir=.PlotPhyloEnv)
#This object that we just pulled, contains (among other things) 
#the x and y coordinates of all the nodes and tips of the phylogeny!
str(pp)
#To see that this is true, let's just plot simple points at 
#all the nodes and tips as follows:
points(pp$xx,pp$yy)
#Now, let's attempt the simple task of setting the colors of the points 
#shown at the tips by the states of our discrete character for each tip.
h<-max(nodeHeights(tree_FL125))
plotTree(tree_FL125,type="fan",ftype="i",fsize=0.5,lwd=1,offset=0.5)
points(pp$xx[1:Ntip(tree_FL125)]+0.01*h,pp$yy[1:Ntip(tree_FL125)],pch=20,
       col=host[hostMode[tree_FL125$tip.label]])
#Let's add pie charts to the nodes. We're not going to do this, however, using
#ape::nodelabels. Instead, we'll use plotrix::floating.pies. plotrix is a dependency 
#of phytools, so you already have it installed.
for(i in 1:tree_FL125$Nnode){
  plotrix::floating.pie(pp$xx[i+Ntip(tree_FL125)],
                        pp$yy[i+Ntip(tree_FL125)],radius=0.030*h,
                        x=obj$ace[i,],col=host,border="transparent")
}
#Finally, add a legend.
legend("bottomleft",levels(hostMode),pch=16,col=host,
       pt.cex=2,bty="n")
#Just to see how this gives us more flexibility, here's an example in which 
#I offset the tip labels, and then also adjust the internal node label size 
#depending on whether or not there's uncertainty (max. PP < 0.99) 
#for each state.
h<-max(nodeHeights(tree_FL125))
plotTree(tree_FL125,ftype="i",fsize=0.5,lwd=1,offset=0.5)
points(pp$xx[1:Ntip(tree_FL125)]+0.005*h,pp$yy[1:Ntip(tree_FL125)],pch=16,
       col=host[hostMode[tree_FL125$tip.label]])
for(i in 1:tree_FL125$Nnode){
  plotrix::floating.pie(pp$xx[i+Ntip(tree_FL125)],
                        pp$yy[i+Ntip(tree_FL125)],
                        radius=if(max(obj$ace[i,]^2)<0.98) 0.02*h else 0.01*h,
                        x=obj$ace[i,],col=host,border="transparent")
}
legend("bottomleft",levels(hostMode),pch=16,col=host,
       pt.cex=2,bty="n")

###########################################################################
###########################################################################
###########################################################################
#Testing the strength of phylogenetic signal in host adapted
#(i.e., that closely related BCTV isolates tend to share hosts). 
#We did this using a multivariate generalization of Blomberg’s K
library(geomorph)
tree<-read.tree('FL125_Gub_BactD_newick.tre')
tree<-force.ultrametric(tree)
print(tree,printlen=2)
#To make sure the tree was read properly:
plotTree(tree,ftype="i",fsize=0.5,lwd=1,mar=c(2.1,2.1,0.1,1.1))
#Now read the data host
data<-read.csv('FL125_host_number.csv', row.names = 1)
head(data)
#Checking that the name of the data matches the names on the tree:
name.check(tree,data)
#Let's take the host data from data.frame (data):
host_bctv<-data[,"host"] 
host_bctv #here you notice that the names of the taxon are absent!
#Asign the row names to our data frame to our trait vector:
names(host_bctv)<-row.names(data)
head(host_bctv) # Now is ready to run phylosignal:
#Estimate phylogenetic signal (K-mult) for all host classes together as well as each
#Host class individually (K)
kmult<-physignal(as.matrix(host_bctv), phy = tree, iter = 10000)
kmult
#To estimate phylosignal to estimate effect size
kmult_size<-physignal.z(as.matrix(host_bctv), 
                        phy = tree_FL125, iter = 10000) #This did't work!
kmult_size
#Plot the results (null distribution and observed value of K)
par(cex=0.8,mar=c(5.1,4.1,2.1,2.1))
plot(kmult,las=1,cex.axis=0.9)
plot(kmult_size,las=1,cex.axis=0.9)

#Try another popular measure of phylogenetic signal (Pagel's lambda):
#Compute phylogenetic signal for host of BCTV and test for significance:
lambda_host<-phylosig(tree,host_bctv,method = "lambda",test = TRUE)
lambda_host
#Testing the null hypothesis that lambda=1
## First our likelihood ratio test statistic:
LR_host<--2*(lambda_host$lik(1)-lambda_host$logL)
LR_host
## Second compute P value:
Pval_lambda_host<-pchisq(LR_host,df=1,lower.tail = FALSE)
Pval_lambda_host

#use phylosignal to estimate phylogenetic signal using a phylogenetic correlogram
#these take a while to run. This is to make the phylo4d object.
phylosignal.dat<-phylo4d(tree, host_bctv) #Don;t worry for the Warning message!
phylosignal.dat #Run this to see the name of the tip (which is the trait name)
amp_corr<-phyloCorrelogram(p4d = phylosignal.dat, trait = 'dt') #If there is one trait associated with the tree, this function computes Moran's I.

#Plotting the correlogram:
plot(amp_corr, main = 'Moran`s I for Host', cex.main = 0.75)

######################################################################
######################################################################
######################################################################


