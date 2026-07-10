 # "A hybrid approach, combining a phylogenetic method and Approximate Bayesian Computation Random Forest, for phylogenetic network inference : application to the rice domestication process in Asia "

The authors are

            Charles-Elie Rabier (1,2), Vincent Berry (3), 
            Jean-Christophe Glaszmann (4)

    
    from

          (1) IMAG, Univ. Montpellier, CNRS, Montpellier, France

          (2) Univ. Angers, Institut Agro, INRAE, IRHS, SFR QUASAV, France

          (3) LIRMM, Univ. Montpellier, CNRS, Montpellier, France
 
          (4) AGAP, CIRAD, Montpellier, France 


In this repository, you will find the materials and the analyses presented in our manuscript. 

## About SNARF
SNARF is a hybrid approach to infer phylogenetic networks.
SNARF combines:
- a mathematical phylogenetic method, SnappNet
- a powerful machine learning classifier, Approximate Bayesian Computation Random Forest (ABC-RF).

          
## SnappNet in a Bayesian framework (step 1)
In the folder `OneVarietyPerGroup`, you will find DataSets 1-17  with the 2 samplings.
For each analysis, you will find a file called `SummaryTopology` (= a summary of the topologies sampled by SnappNet in the MCMC framework), 
a file `MaximumAPosteriori` (= the MAP network found by SnappNet) and the nexus file containing the genomic data.

## SnappNet in a penalized likelihood framework (step 2)
In the folder `16Network`, you will find DataSets 18-21 with the 2 samplings, and the sub folder Network 1-16 (i.e. with the studied topology).
For each analysis (i.e. for a given topology), you will find a file LogFile.tar.gz (= likelihood values , etc ...) , MLNetwork (= the maximum likelihood network), NetworkFile (= all the networks sampled)

## SimSnappNet for Approximate Bayesian Computation Random Forest (SimSnappNetABCRF)   (step 3)

Our C++ simulator "SimSnappNetABCRF" is a new version of the simulator "SimSnappNet" published in 

*Rabier, C. E., Berry, V., Stoltz, M., Santos, J. D., Wang, W., Glaszmann, J. C., ... & Scornavacca, C., 2021, On the inference of complex phylogenetic networks by Markov Chain Monte-Carlo. PLoS Computational Biology, 17(9), e1008380.*

This new version allows to generate a reference table, based on summary statistics inspired by phylogenetic network literature.
Note that "SimSnappNet" is built on the software "SimSnapp" written by David Bryant and Remco Bouckaert.

*D. Bryant, R. Bouckaert, J. Felsenstein, N.A. Rosenberg, A. RoyChoudhury, 2012, Inferring Species Trees Directly from Biallelic Genetic Markers: Bypassing gene trees in a full coalescent analysis. (Molecular Biology and Evolution, Volume 29, Issue 8.*

In the folder `mySimSnappNetABCRF`, you will find the C++ code

Have a look at the example file to figure out how to run SimSnappNetABCRF

--- Type `make` in a terminal for compiling c++ files 

--- To see SimSnappNetABCRF's arguments type `./simSnapNetABCRF`

--- To obtained examples on how to run it type `more example`

--- Once your ref tables are generated, run the R script `ScriptForGit.R` for ABCRF


