##THIS IS THE PROGRAM treestructure
#Citation:E.M. Volz, Wiuf, C., Grad, Y., Frost, S., Dennis, A., Didelot, X.D. (2020) 
#Identification of hidden population structure in time-scaled phylogenies. 
#Systematic Biology (in press). https://doi.org/10.1101/704528

#Quick start
#This example shows trestructure applied to a simulated structured coalescent tree that
#includes samples from a large constant size population and samples from three small
#'outbreaks' which are growing exponentially.
install.packages("treestructure")
library("treestructure")
library("ape")
install.packages("ggtree")
library("ggtree")

## load the tree
tree <- ape::read.tree("FL-133-Gub_bactDating-nw.tre")
## Now run treestructure:
s <- trestruct(tree) 
##Now plot the tree::
plot(s)  + ggtree::geom_tiplab() 
##You can print the results:
print(s)
##Printing with more details:
as.data.frame(s)

##If not, or if desired, ape plots are available
plot( s, use_ggtree = FALSE )
##Printing the tree file:
ape::write.tree(tree, file='FL-133-Gub_bactDating-treeStructure.txt')

