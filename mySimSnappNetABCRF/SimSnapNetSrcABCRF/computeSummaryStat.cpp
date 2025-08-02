#include "computeSummaryStat.h"
#include "sortingSimulation.h"

#include <iostream>
#include <random>

#include <algorithm>

// Here we deal with the observed real data

void calcSumStatOnRealData(default_random_engine &generator,ostream& os1, vector<vector<int> >& haplotypes, vector<uint>& idToSpecies, const vector<uint>& sampleSizes, int nSites, int nbSets4Var, int nbSets5Var, uint nbSpecies) {

//First Summary Stat : PiAll 
//i.e. the average number of pairwise differences between two individuals sampled 
//from all species at a given site

	std::vector<double> PiAll(nSites,0);

	double sumPiAll=0;
   

	for(int j=0;j<nSites;j++) {  	 	    	
		summaryStatPiAll(haplotypes[j],PiAll[j]);
		sumPiAll=sumPiAll+PiAll[j];
	}
 
 
	// WARNING: I use the code 100 for specifying real data
	os1<<100<<" "<<sumPiAll/nSites<<" ";
	 

//Second Summary Stat : PiWithin
//i.e. the average number of pairwise differences between two individuals sampled within 
//one given species (averaged over all sites)

	std::vector<double> PiWithin(nbSpecies,0); 
	summaryStatPiWithin(haplotypes,idToSpecies,PiWithin);
 

//write the summary stat in the file
	for(uint i=0;i<nbSpecies;i++){
		os1<<PiWithin[i]<<" ";
	}
 
//Third Summary Stat : PiBetween 
//i.e. the average number of pairwise differences between individuals from one species and
// all individuals from other species (it is like a contrast). We take the average over all sites

	std::vector<double> PiBetween(nbSpecies,0);
	summaryStatPiBetween(haplotypes,idToSpecies,PiBetween);
	//write the summary stat in the file
	for(uint i=0;i<nbSpecies;i++){
		os1<<PiBetween[i]<<" ";
	}
 

//Fourth Summary Stat : LD 
// i.e. the average LD over consecutive sites, based on all individuals
// we use r2 as LD measure 
	double LD=0;
	summaryStatLDAll(haplotypes,LD);
	
	//write the summary stat in the file
	os1<<LD<<" ";

//Fifth Summary Stat : LDWithin 

// compute the summary stat LDWithin, i.e.
//compute the average LD over consecutive sites, within each species
//we use r2 as LD measure
	std::vector<double> LDWithin(nbSpecies,0);
	summaryStatLDWithin(haplotypes,LDWithin,idToSpecies);
	
 	//LDWithin
	for(uint i=0;i<nbSpecies;i++){
		os1<<LDWithin[i]<<" ";
	}


// For computing summary stat six and seven
// I need to compute a vector SpeciesToFirstId
vector<uint> allSpeciesToFirstId(nbSpecies,0);
vectSpeciesToFirstId(allSpeciesToFirstId,idToSpecies);

//Sixth Summary Stat :  ABBA and cousins
// it will compute summary stat based on the two following papers 

	// Blishak et al, Syst Biol 2018
	// "HyDe: A Python Package for Genome-Scale Hybridization Detection", Syst Biol 2018"
	
	// and on the paper 
	// Chifman and Kubatko,  BMC Evol Biol 2019
	// "An invariants-based method for efficient identification of hybrid species
	// from large-scale genomic data" 

//see the function summaryStatPatterson for more details 
	 // it requires 4 species, that's why we have to first choose the 4 species
// warning : the 4 species will have to be assigned the same id number whatever the tested network
 
	vector<uint> idSpeciesABBA;
	vector<uint> firstIndSpeciesABBA;
	std::vector<double> ABBAAndCousins(13,0);
 	//for a given quartet, we will compute 13 summary statistics
 
 
    for(uint i=0;i<(nbSpecies-3);i++){	 
    	for(uint k=(i+1);k<(nbSpecies-2);k++){	 
    		for(uint m=(k+1);m<(nbSpecies-1);m++){	 
    			for(uint q=(m+1);q<(nbSpecies);q++){	

   				 //we will consider the four species i, k, m and q
    				idSpeciesABBA.push_back(i);
    				idSpeciesABBA.push_back(k);
    				idSpeciesABBA.push_back(m);
    				idSpeciesABBA.push_back(q); 
 
    				for(uint j=0;j<idSpeciesABBA.size();j++){	
    					  					
    					firstIndSpeciesABBA.push_back(allSpeciesToFirstId[idSpeciesABBA[j]]);	   					

					}
 

					//if you want to consider all varieties use summaryStatPatterson
					//summaryStatPatterson(ABBAAndCousins,haplotypes,sampleSizes,firstIndSpeciesABBA,idSpeciesABBA);

					//if you want to sample varieties use summaryStatPattersonSampleVarieties
					// Here, I consider 625 sets of 4 varieties, cf. 625 is the last parameter below
					//summaryStatPattersonSampleVarieties(ABBAAndCousins,haplotypes,sampleSizes,firstIndSpeciesABBA,idSpeciesABBA,625);	
					summaryStatPattersonSampleVarieties(ABBAAndCousins,haplotypes,sampleSizes,firstIndSpeciesABBA,idSpeciesABBA,nbSets4Var);	
					

					os1<<ABBAAndCousins[0]<<" "<<ABBAAndCousins[1]<<" "<<ABBAAndCousins[2]<<" "<<ABBAAndCousins[3]<<" "<<ABBAAndCousins[4]<<" ";
 					os1<<ABBAAndCousins[5]<<" "<<ABBAAndCousins[6]<<" "<<ABBAAndCousins[7]<<" "<<ABBAAndCousins[8]<<" ";
 					os1<<ABBAAndCousins[9]<<" "<<ABBAAndCousins[10]<<" "<<ABBAAndCousins[11]<<" "<<ABBAAndCousins[12]<<" ";
 
 					idSpeciesABBA.clear();
 					firstIndSpeciesABBA.clear(); 
 					
    			}
    		}
    	}
    }
 


//Seventh Summary Stat :  DFoil based on the paper 
	// "Detection and Polarization of Introgression in a Five-Taxon Phylogeny"
	// by Pease and Hahn, Syst Biol 2015

	// let us compute now DFoil and its cousins 
	vector<uint> idSpeciesFoil;
	vector<uint> firstIndSpeciesFoil;
	std::vector<double> FoilAndCousins(4,0);

	// for a given quintet, we will compute 4 summary statistics

	// FoilAndCousins[0] is DFO
	// FoilAndCousins[1] is DIL
	// FoilAndCousins[2] is DFI
	// FoilAndCousins[3] is DOL


	// Note that I am considering only one given order for the 5 species, ie only 
	// one quintet (cf the loops below)
	// we will see if we ll consider all cases later

	for(uint z=0;z<(nbSpecies-4);z++){	
    	for(uint i=(z+1);i<(nbSpecies-3);i++){	
    		for(uint k=(i+1);k<(nbSpecies-2);k++){	
    			for(uint m=(k+1);m<(nbSpecies-1);m++){	
    				for(uint q=(m+1);q<(nbSpecies);q++){	

    				// we define here the quintet based on species z, i, k, m and q
    				// note that q refers to the outgroup
 
    				idSpeciesFoil.push_back(z);
    				idSpeciesFoil.push_back(i);
    				idSpeciesFoil.push_back(k);
    				idSpeciesFoil.push_back(m);
    				idSpeciesFoil.push_back(q); 

    				for(uint j=0;j<idSpeciesFoil.size();j++){	

    					firstIndSpeciesFoil.push_back(allSpeciesToFirstId[idSpeciesFoil[j]]);	

					}
 

 					// if you want to consider all varieties
					//summaryStatDFoil(FoilAndCousins,haplotypes,sampleSizes,firstIndSpeciesFoil,idSpeciesFoil); 
 					// if you want to consider only sampled varieties, see the parameter 3125 below
					//summaryStatDFoilSampleVarieties(FoilAndCousins,haplotypes,sampleSizes,firstIndSpeciesFoil,idSpeciesFoil,3125); 
					summaryStatDFoilSampleVarieties(FoilAndCousins,haplotypes,sampleSizes,firstIndSpeciesFoil,idSpeciesFoil,nbSets5Var); 



					os1<<FoilAndCousins[0]<<" "<<FoilAndCousins[1]<<" "<<FoilAndCousins[2]<<" "<<FoilAndCousins[3]<<" ";
 					
					idSpeciesFoil.clear();
					firstIndSpeciesFoil.clear(); 
					}

    			}
    		}
    	}
    }
  

	os1<<"\n";

 

}
 
