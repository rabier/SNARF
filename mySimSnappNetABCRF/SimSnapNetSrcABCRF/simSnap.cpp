/*
 *  simSnap.cpp
 *  SimSnap
 *
 *  Created by David Bryant on 8/03/10.
 *  Copyright 2010 University of Auckland. All rights reserved.
 *
 *  Modified by Charles-Elie Rabier to handle phylogenetic networks
 *  and to handle ABC. This code generates an ABC summary statistics table from a species network
 */

#include <unistd.h>
#include "sortingSimulation.h"
#include "computeSummaryStat.h"
#include "characterData.h" 
 

void printUsage(ostream& os) {
	os<<"simSnapNetABCRF\n\ngenerates a reference table from a species network. The summary statistics are motivated by phylogenetic network literature. Next, the reference table can be used for performing ABC RF\n";
	os<<"\t\tNote that it simulates only polymorphic sites \n\n"; 

	os<<"Usage:\n\n\tsimSnapNetABCRF [-sptr] [tolLevelInHeritanceProbPrior] [tolLevelOnU] [averageTheta] [realDataFileName] [nsites] [nsimul] [nbSets4Var] [nbSets5Var] [seed] filename\n\n"; 
	 
 	// example  ./simSnapNetABCRF -sptr 0.1 0.005 200 allChrSecondSampling.txt 12000 10 70 75 3 test_Rice_Net1WithNodeNames  

	os<<"\t\t Flags are the followings\n\n"; 
	os<<"\t\t option s for a specific inheritance probability prior\n\n";
	os<<"\t\t option p for considering a prior on the rates u And v\n\n";
	os<<"\t\t option t for considering the same prior on theta on each branch \n\n";
	os<<"\t\t option r for dealing with real data\n\n";

	os<<"\t\t if option s is specified, the tolerance Level for inHeritance Probability Prior must be given\n\n";

	os<<"\t\t if option p is specified, the tolerance Level on the rate u must be given\n\n";

	os<<"\t\t if option t is specified, the average of the prior on theta must be given\n\n";

	os<<"\t\t if option r is specified, the name of the real data file must be given\n\n";


	os<<"nsites : number of sites\n\n";
	os<<"nsimul : number of simulations for each network\n\n";
	os<<"nbSets4Var : number of sets of 4 varieties (i.e. 4 individuals) to be considered for computing Summary Stats based on Patterson (e.g. 625 in the paper)\n\n";
	os<<"nbSets5Var : number of sets of 5 varieties (i.e. 5 individuals) for computing Summary Stats based on DFOIL (e.g. 3125 in the paper)\n\n";

	os<<"seed : seed of the random generator\n\n";
 
	os<<"filename refers to the name of the following input file\n\n";
	os<<"INPUT FILE FORMAT:\n\n";
	os<<"<number of species>\n";
	os<<"<species1-name>\t<sample size species 1>\n";
	os<<"<species2-name>\t<sample size species 2>\n";
	os<<"...\n";
	os<<"<species_n-name>\t<sample size species n>\n";
	os<<"<mutation rate u> <mutation rate v>\n";
	os<<"<number of networks>\n\n";
	os<<"Networks in extended newick notation, with branch lengths.\n";
	os<<"Theta values indicated in square brackets following node.\n";
	os<<"Be careful, the reticulation node is considered as a species, its name has to begin with #, followed by one letter, and the probability of going left. The sample size must be set to 0 for that node (see example below)\n";
	os<<"Be careful, in the list of species (not in the extended newick), we ll have to specify true species before reticulation nodes\n";
	os<<"In the extended newick, all nodes must have a name\n";
	os<<"Optionall insert <scale> before the network to specify a branch length scaler.\n\n";
	os<<".     ";

	os<<"EXAMPLE 7 SPECIES 1 RETICULATION\n\n";
    os<<"8\n";
 	os<<"Jap 10\nAro 10\nAus 10\nInd 10\nOr1 10\nOrBis 10\nOr3 10\n#H0.31 0 \n";
 	os<<"1.0 1.0\n1\n";
 	os<<"<1.0>(((Ind[0.13934190398583796]:4.3899322002486335E-5,Or1[0.095764379792403]:4.3899322002486335E-5)S5[0.22963030177955368]:0.07654654392300134,((Aus[0.032651682992363394]:0.0010191018857614589,OrBis[0.27892063548018553]:0.0010191018857614589)S6[0.07424534364542808]:0.008980292296774313,(Aro[0.05043448961424159]:0.00894890823451011)#H0.31[0.06759946039196077]:0.0010504859480256618)S3[0.347854910474298]:0.06659104906246804)S1[0.5347127533517531]:0.042042339922634106,((Jap[0.16799036525721098]:0.010461379437510606,#H0.31[0.0026723725686661256]:0.0015124712030004962)S4[0.0808684909721035]:0.03220699984621469,Or3[0.24513667662792563]:0.04266837928372529)S28[0.07070637718280962]:0.07596440388391262)S2[0.6414905538345069]:0.021835978759964736;\n\n"<<endl;
	
 	os<<"Be careful, there must be, for each species, the same sample size in the real data file and in the input file\n"<<endl; 

 	os<<"An example of  REAL DATA FILE \n\n";
 	os<<"the real data file must have on each line\n\n";
	os<<"the name of the variety, the species, the alleles coded 0 or 1 at all sites\n\n";
	os<<"for instance\n\n";
	os<<"B001 Jap 0000000000000001000\n";
	os<<"CX110 Aro 0001000000101000000\n";
	os<<"CX150 Ind 0001000000000000001\n\n";

	os<<"OUTPULE FILE is named TableSumStat, it is the reference table\n\n";
	os<<"First line of TableSumStat: all the names of variables (model + the different summary statistics) \n\n";
	os<<"Other lines refers to simulated data\n\n"; 
	os<<"If a realdataFile is provided, the line starting by 100 (ie model=100) in TableSumStat refers to real data (it is the last line and we consider that the model number 100 refers to real data) \n\n";

	exit(1);
}
  


class ArgumentParser {
public: 
	
  
	bool initialiseAtTrue;  
	
	string inputfile;
	int nsites;
	int nsimul;
	int nbSets4Var;
	int nbSets5Var;
    int seedValue;

    bool specificInHeritanceProbPrior;
    double tolLevelInHeritanceProbPrior;

    bool priorOnUAndV;
    double tolLevelOnU;

    bool noSpecificTheta; // Thetas have the same mean for each branch
    double averageTheta;

    bool realData;
    string realDataFileName;

	ArgumentParser(int argc, char* argv[]) {
            		
		nsites=0;
		nsimul=2;
		nbSets4Var=625;
		nbSets5Var=3125;
 
		seedValue=1;
		inputfile = "";
		specificInHeritanceProbPrior = false;
		realData = false;
		tolLevelInHeritanceProbPrior = 0;
		priorOnUAndV = false;
		tolLevelOnU = 0;
		realDataFileName = "";

		noSpecificTheta = false;
		averageTheta = 0;
		
		if (argc<3)
			printUsage(cerr);
		
		int arg = 1;
		
		//First read in the flags.
		string flags = string(argv[arg]);
		if (flags[0]=='-') {
			if (flags.find_first_not_of("-sptr")!=string::npos)
				printUsage(cerr);

			if (flags.find_first_of('s')!=string::npos){
				specificInHeritanceProbPrior = true;
				}
			if (flags.find_first_of('p')!=string::npos){
				priorOnUAndV = true; 
				}
			if (flags.find_first_of('t')!=string::npos){
				noSpecificTheta = true; 
				}
			if (flags.find_first_of('r')!=string::npos){
				realData = true; 
				}


			arg++;
			if (argc < 3)
				printUsage(cerr);
		}


		if (specificInHeritanceProbPrior){
			tolLevelInHeritanceProbPrior= atof(argv[arg]);
			cerr<<"The tolerance level for inheritance prior is "<<tolLevelInHeritanceProbPrior<<"\n\n";;
			arg++;
		}
		

		if (priorOnUAndV){
			tolLevelOnU = atof(argv[arg]);
			cerr<<"The tolerance level for u is "<<tolLevelOnU<<"\n\n";;

			arg++;
		}


		if (noSpecificTheta){

			averageTheta = atof(argv[arg]);
			cerr<<"The average for the prior on Theta is "<<averageTheta<<"\n\n";;

			arg++;
		}
 


		if (realData){
			realDataFileName = string(argv[arg]); 
			arg++;
		}


		nsites = atoi(argv[arg]); 
		arg++;
		cerr<<"The number of sites is "<<nsites<<"\n\n";;

		nsimul = atoi(argv[arg]); 		
		arg++;
		cerr<<"The number of simulations is "<<nsimul<<"\n\n";;
 
		nbSets4Var = atoi(argv[arg]); 		
		arg++;
		cerr<<"The number of sets (to be considered for computing Summary Stats) with 4 varieties is "<<nbSets4Var<<"\n\n";;

		nbSets5Var = atoi(argv[arg]); 		
		arg++;
		cerr<<"The number of sets (to be considered for computing Summary Stats) with 5 varieties is "<<nbSets5Var<<"\n\n";;

		seedValue = atoi(argv[arg]); 
		arg++; 
		cerr<<"The seed is "<<seedValue<<"\n\n";;

		inputfile = string(argv[arg]);


	}
};




int main(int argc, char* argv[]) {
  
 
	ArgumentParser ap(argc,argv);	
	//setting seed
	seed_random(ap.seedValue);
	//I am using the method from random.h in phylib
	// but srand(ap.seedValue) is also fine 

  	std::default_random_engine generator;
  	generator.seed(ap.seedValue);
 

	//Read in the input file.
	//First line is number of taxa
	int nspecies;
	// nr of trees to generate sequences for
	int ntrees;
	ifstream is(ap.inputfile.c_str());
	if (!is) {
		cerr<<"Error reading in file "<<ap.inputfile<<"\n\n";
		printUsage(cerr);
	}
	is>>nspecies;
	if (nspecies<=0)
		printUsage(cerr);

	
	//Get the prefix from the filename.
	size_t dotpos = ap.inputfile.find_last_of('.');
	string fileroot;
	if (dotpos != string::npos) 
		fileroot = ap.inputfile.substr(0,dotpos);
	else
		fileroot = ap.inputfile;
	
	
	//Now read in the taxon names and sample sizes
	vector<uint> sampleSizes(nspecies);
	vector<string> species(nspecies);
	for(int i=0;i<nspecies;i++) {
		is>>species[i];
		is>>sampleSizes[i];
	}
	double u,v;
	is>>u;
	is>>v;
	
	is>>ntrees;
	if (ntrees<=0)
		printUsage(cerr);
	  

	cerr<<"Simulating data from "<<ntrees<<" species network\n";
	cerr<<"Mutation rates u = "<<u<<" v = "<<v<<"\n";
	cerr<<"Number of sites = "<<ap.nsites<<"\n";
	cerr<<"Number of simul = "<<ap.nsimul<<"\n";
	cerr<<"Number of trees = "<<ntrees<<"\n";  
	
	cerr<<"Species and sample sizes:\n";
	for(int i=0;i<nspecies;i++)
		cerr<<(i+1)<<" "<<species[i]<<"\t"<<sampleSizes[i]<<"\n";
	cerr<<endl;
	
	cerr<<"Fileroot = "<<fileroot<<endl;
	
  
	cerr<<"specificInHeritanceProbPrior = "<<ap.specificInHeritanceProbPrior<<endl;
	cerr<<"tolLevel = "<<ap.tolLevelInHeritanceProbPrior<<endl;


	cerr<<"priorOnUAndV = "<<ap.priorOnUAndV<<endl;
 	cerr<<"tolLevel = "<<ap.tolLevelOnU<<endl;
 

	//Creating a summary Stat table that will contain the summary stats for all the networks 
	// present in my input file
	ostringstream s2;
	s2 << "TableSumStat";

	ofstream * osSumStat =  new ofstream(s2.str());
 
	uint nbSpecies=0;
	
	for (int iTree = 0; iTree < ntrees; iTree++) {
		//Now read in tree string
		string treeString;
		is>>treeString;
		//Check for scaling
		double scaling = 1.0;
		size_t pos = treeString.find_first_of("<");
		
		if (pos!=string::npos) {
			size_t pos2 = treeString.find_first_of(">");
			string scaleString = treeString.substr(pos+1,pos2-1);
			treeString = treeString.substr(pos2+1);
			//cerr<<"Scale String is "<<scaleString<<endl;
			scaling = strtod(scaleString.c_str(),NULL);
		}
		 
		
		phylo<basic_newick> tree;
		read_newick(treeString, tree, species, 0.0);
		
		//Scale tree here.
		
		for(phylo<basic_newick>::iterator p = tree.root();!p.null();p=p.next_pre()) {
			(*p).length *= scaling;
		}
		
		print_newick(cerr,tree,true,true);
		cerr<<endl;
		

		// Write the newick with species names
		printf("\n");
		print_newick(cerr,tree,species,true,true);

		vector<string> taxa_names=species;
		 
		vector<int> retic_id;
		vector<double> retic_proba;
		int nbRetic=0;
 
				
		for(int i=0; i<taxa_names.size(); i++)
		  {
		    //printf("The name of taxon%d is  %s\n",i,(taxa_names[i]).c_str());		    
		    char b = taxa_names[i].at(0);
		    // printf("First letter of taxon%d is  %c\n",i,Cb);

		    if (b=='#'){
		      //printf(" this is a reticulation node\n");
		      // its id is i by definition
		      retic_id.push_back(i);
		      //printf("the interesting part of the reticulation node is %s\n",taxa_names[i].substr(2,taxa_names[i].length()-2).c_str());

		      //We suppose that the reticulation name has only one letter e.g. #B, not #BB 
		      //printf("the probability associated with this retic node is %f\n",atof(taxa_names[i].substr(2,taxa_names[i].length()-2).c_str()));
		      retic_proba.push_back(atof(taxa_names[i].substr(2,taxa_names[i].length()-2).c_str()));
		      nbRetic++;
		    }

 		    
		} 

 
   		// be careful in fact there are only nbSpecies species since reticulations nodes are fake species
  		nbSpecies=sampleSizes.size()-retic_id.size();
  		 
		vector<vector<uint> > alleleCounts;
		vector<vector<int> > myHaplotypes;
		vector<uint>  idToSpecies;
		 
  		// we exclude constants sites since argument is set to true in simulateMultipleSites
  		// we set onlyrootMutation to false
  		// we set hasDominantMarkers to false
	 	simulateMultipleSitesAllSimulation(generator,*osSumStat, tree, u, v, ap.priorOnUAndV, ap.tolLevelOnU, ap.specificInHeritanceProbPrior, ap.tolLevelInHeritanceProbPrior, ap.noSpecificTheta, ap.averageTheta, sampleSizes, ap.nsites, ap.nsimul, ap.nbSets4Var, ap.nbSets5Var, true, false, false, alleleCounts, myHaplotypes, idToSpecies, false,retic_id,retic_proba,nbSpecies,iTree);
 

		//default_random_engine generator
		//Remove scaling from tree
		for(phylo<basic_newick>::iterator p = tree.root();!p.null();p=p.next_pre()) {
			(*p).length /= scaling;
		}
 

	} 

  	//WARNING the true number of species considered here is based on the last network 
  	//of the input file   
    // /*

if (ap.realData){
    	// we now have to deal with real data !
 
 	ifstream myObservedDataFile(ap.realDataFileName);
 
  	if (myObservedDataFile) {
  		printf("We have opened the real data file\n");
  		}
 

  	vector<int> indivForSpecies(nbSpecies,0); 
  	indivForSpecies[0] = 0;

  	//Time to initialize the vector indivForSpecies
	for(uint i=1;i<nbSpecies;i++){	
		indivForSpecies[i] = sampleSizes[i-1] + indivForSpecies[i-1] ;		

	}

	int countAll=0;
 
	for(uint i=0;i<nbSpecies;i++){	
		countAll= countAll+sampleSizes[i];
	}
 
	vector<vector<int> > myObservedHaplotypes(ap.nsites);
	for(uint i=0;i<ap.nsites;i++){
		//i is the id of an individual, i.e. of a variety
		myObservedHaplotypes[i].resize(countAll,0);
	}

  	string line;

  	while (getline(myObservedDataFile, line)){
 
  	std::string first_token = line.substr(0, line.find(' '));
  	//printf("The name of the observed variety is %s\n",first_token.c_str());
  	//cerr<<"The name of the observed variety\n"<<first_token.c_str();
  	 
  	int index = 0;
  	index = (line.find(" ", index)) + 1;
  	int index2 = line.find(" ", index) ;

  	index2++;   
  	  
  		for(int i=0;i<nspecies;i++) { 
  			
    		if (line.substr(index,index2-1-index)==species[i]){   			 

       			for(int indice=index2;indice<(ap.nsites+index2);indice++) {     				 

       				if (stoi(line.substr(indice,1))==0){      						
       						myObservedHaplotypes[(indice-index2)][indivForSpecies[i]] = -1;
       					}else{
       						myObservedHaplotypes[(indice-index2)][indivForSpecies[i]] = 1;
       				}


      			}
       
      			indivForSpecies[i]++; 
      			break;
      			//FIX IT : i think the break was fine
    		}
		}
  
  	}
 

    myObservedDataFile.close(); 

    // FIX IT dire que j ai mis le code 100 pour les real data dans la table summary
  

   // Now, let us compute the summary stat for observed data
   //at this time idToSpecies has not been intitialized for the real data
   // so we initialize it right now 

    vector<uint>  idToSpecies(countAll,0);

 	uint count=sampleSizes[0];
 	uint currentSpecies=0;
    
  	// countAll is the total number of varieties
	for(uint i=0;i<countAll;i++){	
 
		if (i==count){
			currentSpecies++;
			count=count+sampleSizes[currentSpecies];
		}
 
		idToSpecies[i]=currentSpecies;		 
        
	}
 
	
	cerr<<"Let us compute summary stat on real data\n";
    calcSumStatOnRealData(generator, *osSumStat, myObservedHaplotypes, idToSpecies, sampleSizes, ap.nsites, ap.nbSets4Var, ap.nbSets5Var, nbSpecies);	
     

}// end if (ap.realData)
	(*osSumStat).close();

	
	
}

