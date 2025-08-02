 # "A hybrid method, combining SnappNet and Approximate Bayesian Computation Random Forest, for phylogenetic network inference : application to the rice domestication process in Asia"

The authors are

            Charles-Elie Rabier, Vincent Berry, 
            Jean-Christophe Glaszmann

    
    from

          IMAG, Univ. Montpellier, CNRS, Montpellier, France

          Univ Angers, Institut Agro, INRAE, IRHS, SFR QUASAV, France

          LIRMM, Univ.Montpellier, CNRS, Montpellier, France
 
          AGAP, CIRAD, Montpellier, France 
          
## SnappNet in a Bayesian framework
In Folder "OneVarietyPerGroup", you will find DataSets 1-17  with the 2 samplings.
For each analysis, you will find a file SummaryTopology (= a summary of the topologies sampled by SnappNet in the MCMC framework), 
a file MaximumAPosteriori (= the MAP network found by SnappNet) and the nexus file containing the genomic data.

## SnappNet in a penalized likelihood framework
In Folder "16Network", you will find DataSets 18-21 with the 2 samplings, and the sub folder Network 1-16 (i.e. with the studied topology).
For each analysis (i.e. for a given topology), you will find a file LogFile.tar.gz (= likelihood values , etc ...) , MLNetwork (= the maximum likelihood network), NetworkFile (= all the networks sampled)

## SimSnappNet for Approximate Bayesian Computation Random Forest (SimSnappNetABCRF)

Our C++ simulator "SimSnappNetABCRF" is a new version of the simulator "SimSnappNet" published in 

Rabier, C. E., Berry, V., Stoltz, M., Santos, J. D., Wang, W., Glaszmann, J. C., ... & Scornavacca, C. (2021). On the inference of complex phylogenetic networks by Markov Chain Monte-Carlo. PLoS Computational Biology, 17(9), e1008380.

This new version allows to generate a reference table, based on summary statistics inspired by phylogenetic network literature.
Note that "SimSnappNet" is built on the software "SimSnapp" written by David Bryant and Remco Bouckaert.

D. Bryant, R. Bouckaert, J. Felsenstein, N.A. Rosenberg, A. RoyChoudhury : Inferring Species Trees Directly from Biallelic Genetic Markers: Bypassing gene trees in a full coalescent analysis. (Molecular Biology and Evolution, Volume 29, Issue 8, 2012) 

In folder, "mySimSnappNetABCRF", you will find the C++ code

Have a look at the example file to figure out how to run SimSnappNetABCRF

--- Type make in a terminal for compiling c++ files 
make

--- To see SimSnappNetABCRF's arguments
./simSnapNetABCRF 

--- To obtained examples on how to run it
more example

--- Once your ref tables are generated, run the R script ScriptForGit.R for ABCRF


