## Creating haplotype networks with R – Farré lab
## This tutorial will explain how to create haplotype networks using R and “pegas”
library("ape")
library("pegas")
##Loading data (fasta alignment NRR0)
data_align <- read.dna("NRR0-120_mild_severe.fas", format="fasta")
checkAlignment(data_align)
##Calculating basic population genetics estimates for mild vs classic strains
mild <- data_align[1:69,]
classic <- data_align[70:98,]
LH71 <- data_align[99:108,]
SpCT <- data_align[109:120,]
## MMD: Mismatch Distribution fo mild:
mmd.mild <- MMD(mild)
## MMD: Mismatch Distribution fo classic:
mmd.severe <- MMD(severe)
## Printing data for mild
mmd.mild$histogram
mmd.mild$expected.curve
## Printing data for classic:
mmd.severe$histogram
mmd.severe$expected.curve
##############################################################################
# This function computes Ramos-Onsins and Rozas's test of neutrality for 
#a set of DNA sequences.
R2_test_mild <- R2.test(mild, B = 10000, theta = 32.47255, 
                        plot = TRUE, quiet = FALSE)
R2_test_mild

R2_test_classic <- R2.test(classic, B = 10000, theta = 13.49572, 
                        plot = TRUE, quiet = FALSE)
R2_test_classic

R2_test_LH71 <- R2.test(LH71, B = 10000, theta = 15.55337, 
                           plot = TRUE, quiet = FALSE)
R2_test_LH71

R2_test_SpCT <- R2.test(SpCT, B = 10000, theta = 11.92101, 
                           plot = TRUE, quiet = FALSE)
R2_test_SpCT
#Here B is the number of the number of replicates used for the simulation procedure.
#the value of the θw population parameter used in the simulation.
### To estimate theta-W install fscSS:
remotes::install_github("trevorjwilli/fscSS") #this is for Watterson theta
library("fscSS")
theta_watt(mild)
theta_watt(classic)
theta_watt(LH71)
theta_watt(SpCT)
##############################################################################

