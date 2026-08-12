##Source: Didelot et al (2018). Bayesian inference of ancestral dates on bacterial 
#phylogenetic trees. Nucleic Acids Research, 46:e134.
#Testing the temporal signal with BactDating
#Xavier Didelot #2021-02-17##
##Installation
library(devtools)
devtools::install_github("xavierdidelot/BactDating")
install.packages("vegan")
install.packages("TreeTools")
#Initialisation
library("BactDating")
#First input: phylogenetic tree
library(ape)
library(vegan)
library(TreeTools)
t=loadGubbins(prefix='FL-133-m-t')
#################### This is for ClonalFrame #########################
### NOTE: you can load other trees with these commands:
t=read.tree('ClonalFrame.output.labelled_tree.newick')
t=read.nexus('filename.nex')
#This tree should have branch lengths measured in units of substitutions. In other words, 
#the branch lengths should not be measured in substitutions per site. If you are not sure 
#whether the branch lengths are measured correctly or not, try to compute 
#sum(t$edge.length). This should be the total number of substitutions throughout the tree, 
#so if you get a value below one or even only a bit above one, your branch lengths are 
#probably not in the correct unit.
#Checking the unit of my tree:
sum(t$edge)
#Checking the lenght of the tip
min(t$edge.length) #if this is too small add values to reduce...
###################################################################
### Multiply BL of the t tree x10000
t$edge.length=t$edge.length*100000
#checking again:
sum(t$edge)
min(t$edge.length)
#### This is another way to correct the lenght ####
#If the branch lengths are measured per site, you will need to rescale them using the command:
t$edge.length=t$edge.length*2930 #2930 is the # of sites used to make the tree

#Getting the labels on the tip of the tree
t$tip.label
#Plotting the tree
plot(t, edge.width = 2)
#################################################################
#################################################################

##Second input: isolation dates. Here I consider NA for unknown dates:
# 1) Upload the date of isolation as means of two columns:
d=c(2019.5,2022.5,2014.5,2021.5,2022.5,2021.5,2021.5,2022.5,2022.5,2021.5,2021.5,1996.5,2005.5,2009.5,2006.5,2007.5,1986.5,2007.5,2006.5,2007.5,2007.5,2007.5,2007.5,2006.5,2006.5,2006.5,2007.5,2006.5,2007.5,2007.5,NA,2013.5,2013.5,NA,NA,2006.5,2007.5,2007.5,2006.5,2007.5,2007.5,2006.5,2006.5,2001.5,2003.5,2021.5,2014.5,2009.5,2007.5,2007.5,2007.5,2007.5,2013.5,2006.5,2009.5,2007.5,2007.5,2015.5,2015.5,2013.5,2006.5,2006.5,1995.5,2006.5,2014.5,2014.5,2014.5,2006.5,2013.5,2007.5,2013.5,2013.5,2013.5,2013.5,2013.5,2017.5,2013.5,2022.5,2013.5,2013.5,2013.5,2019.5,2013.5,2013.5,2013.5,2013.5,2014.5,2013.5,2008.5,2007.5,2022.5,2010.5,2013.5,2013.5,2022.5,2013.5,2022.5,2013.5,2013.5,2013.5,2007.5,2006.5,2018.5,2006.5,2006.5,2006.5,1986.5,2006.5,2006.5,2006.5,2015.5,2015.5,2014.5,2014.5,2022.5,2014.5,1995.5,2019.5,2019.5,2022.5,2022.5,2022.5,2020.5,2014.5,2014.5,2012.5,2021.5,2020.5,2015.5,2015.5,2015.5,2022.5,2022.5)
#### This option (interval of dates) is also posible but it didn't work!
date <- as.matrix(read.table("date_interval.txt", sep="\t", header=TRUE))
#### convert the data matrix in "d" for bactDating with rbind:
d=rbind(date, deparse.level = 0) # middle 2 rownames

#################################################################
#################################################################
## Checking temporal signal
## Before running the main bactdate analysis, it is also a good idea to assess 
# the strength of the temporal signal using a root-to-tip linear regression:

r=roottotip(t,d) ##initial try here consider the mean of each date
                           ##beacuse initRoot function uses a single date estimate 
                           ##instead of a range

##Rooting the tree: If your tree is unrooted you can find an optimal root using:
rooted=initRoot(t,d)

## Once the tree is rooted try again root to tip regression:
r=roottotip(rooted,d) # the temporal signal is very weak!!

#Let’s try the clustered permutation test analysis:
##Clustered permutation test:
clus=clusteredTest(rooted,d)

##### Let's do a more strength tests of the temporal signal ######
## WAIT!... first choose which is the best model based on the DIC values:
## GO TO STEP d:::

#Run bactdating with a Isochronous dates:
#a) set up the same date to all tips (iso-dates)
d1=c(2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5,2005.5)

#b) run res with arc model and 1e5:
res2iso=bactdate(t,d1,nbIts=1e5,useRec=T,model = 'negbin')
res4iso=bactdate(t,d1,nbIts=1e5,useRec=T,model = 'relaxedgamma')
res6iso=bactdate(t,d1,nbIts = 1e5,useRec = T,model = 'arc')
#c) compare both: res10 (iso-dates) and res6 (hetero-dates)
modelcompare(res6iso,res6) #here res6 is hetero and res10 is iso

#d) We will run BactDating using the main command:
#Finding which model is most appropiated for the data:
res1=bactdate(t,d,nbIts=1e7,useRec=T,model = 'poisson') 
res2=bactdate(t,d,nbIts=1e7,useRec=T,model = 'negbin')
res3=bactdate(t,d,nbIts=1e7,useRec=T,model = 'strictgamma')
res4=bactdate(t,d,nbIts=1e7,useRec=T,model = 'relaxedgamma')
res5=bactdate(t,d,nbIts=1e7,useRec=T,model = 'mixedgamma')
res6=bactdate(t,d,nbIts=1e7,useRec=T,model = 'arc')
res7=bactdate(t,d,nbIts=1e7,useRec=T,model = 'carc')
res8=bactdate(t,d,nbIts=1e7,useRec=T,model = 'mixedcarc')
##Now after we identify the best model is "ARC" based on the 1e5 MCMC, we will run
#again the model 'ARC' with 1e7 MCMC BactDating is a MCMC algorithm which needs to be run for long enough to ensure that the 
#results are meaningful. The length of the algorithm can be controlled using the nbIts 
#argument of the bactdate function, which by default is 10e4 but may need increasing for 
#example ten folds:
res9=bactdate(t,d,nbIts=1e7,useRec = T,model = 'arc')

##Checking for MCMC convergence
#To test the MCMC convergence, a good start is to check that the traces 
#of the parameters look stable using the command:
plot(res6,'trace')
##Plotting the tree::
plot(res6,'treeCI',show.tip.label = F)

#Let’s see where the root is likely to be:
plot(res6,'treeRoot',show.tip.label=F)

##Print to see the estimated values of the model::
print(res6)

##Comparing two models:
modelcompare(res6,res9) # here see the DIC values

##To see how the rate varies between clades::
plot(res6,'scatter')

## To evaluate or calculate the sample size it should be > 200
library("coda")
mcmc=as.mcmc.resBactDating(res6)
effectiveSize(mcmc)

## multiple chains were run separately and compared to ensure that 
#the multivariate version of the Gelman-Rubin diagnostic::
#1) make a "list" of mcmc
mcmc1=as.mcmc.resBactDating(res6)
mcmc2=as.mcmc.resBactDating(res6a)

x=mcmc.list(mcmc1,mcmc2)
#2) apply Gelmen diagnostic in the two mcmc chains (this is to test consistence
#between different running with the same method):
gelman.diag(x, confidence = 0.95, transform=FALSE, autoburnin=TRUE,
            multivariate=TRUE) #It should be close to 1.0!


## to save the tree:
capture.output(res, file = "Gubbing")
ape::write.tree(res, file='Gubbings-bactDating.txt') 

####### Now exporting the final tree with intervals for FigTree #####
install.packages("BiocManager")
library(BiocManager)
BiocManager::install("ggtree") ## this install ggtree and treeio

# Load these programs... if you already installed:
library(ggtree)
library(treeio)

l=as.treedata.resBactDating(res9)
obj=methods::new('treedata',phylo=l[[1]],data=tibble::as_tibble(as.data.frame(l[[2]]))) #this first

ggtree(obj) + geom_range(range='length_0.95_HPD', color='red', alpha=.6, size=2) #this second

#This final command write the tree for FigTree.. but the dates are not coorect!!
write.beast(obj, file = "FL-132-Gub_treeTime-range", translate = TRUE, tree.name = "UNTITLED")

## Now trying to find the exact date for each node::
#What are tips? 
res9$tree$tip.label 
#What are the node labels:
res9$tree$node.label
#Combining tree tip and node labels from res object:
combined <- c(res9$tree$tip.label,res9$tree$node.label)
#Combining previous object (combined) with CIs:
combinedCIs <- cbind(combined,res9$CI)
##to see the actual CI values per each node::
combinedCIs
############ for report ##############
#report the dates for the most likely root, which is what you get from 
#res$tree$root.time and the credible interval is given by 
#res$CI[Ntip(res$tree)+1,]
res9$tree$root.time
res9$CI[Ntip(res9$tree)+1,]

#Another way to see a tree with ggtree:
tree1<-as.treedata.resBactDating(res9)
tree2<-methods::new('treedata',phylo=tree1[[1]],data=dplyr::tbl_df(as.data.frame(tree1[[2]])))
ggtree(tree2)

## Simulation of observed phylogeny given a dated tree:
# 1) write the tree of the model arc (res6):
write.tree(res6$tree, file = 'FL-42.nwk')
# 2) upload the tree:
tree1 <- read.tree(file = "FL-42.nwk")
# 3) Simulation of observed phylogeny given a dated tree
simobsphy(tree1, mu = 10, sigma = 10, model = "arc")
