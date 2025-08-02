/*
 *  simulation.h
 *  SingleSiteSorter
 *
 *  Created by David Bryant on 29/08/08.
 *  Copyright 2008 David Bryant
 *
 */

#ifndef SORTING_SIMULATION_H
#define SORTING_SIMULATION_H

#include "phylib.h"

using namespace Phylib;

extern string g_simtree;



//TRY Gamma
#include <iostream>
#include <random>
// END TRY



/**
 Node type for gene trees 
 **/
class geneTreeNode : public basic_newick {
public: 
	int state;
	int species;
	double height;
	double P[2][2]; //Transition probabilities.

	int recon; //reconciliation


};

/**
 Node type for species trees
 **/
class simNodeData : public basic_newick {
public:
    double theta;
	
	double theta_right;
	list< phylo<geneTreeNode> > lineages_right;
	double gamma_right;
	int numberCoalescences_right;
	
	double gamma;	
	list< phylo<geneTreeNode> > lineages;
	int numberCoalescences;
	int numberCoalescencesTotal;
	bool hasBeenTreated;

	
 simNodeData() : basic_newick(), gamma(1.0) , gamma_right(1.0), numberCoalescences(0), numberCoalescences_right(0), hasBeenTreated(0) {}
	//FIX IT to intinialize gamma_right 
                simNodeData(int id, double len, double gamma_val): basic_newick(id, len), gamma(gamma_val), numberCoalescences(0), numberCoalescences_right(0) {}
	        simNodeData(const basic_newick& data) {

		basic_newick::copy(data);
		
		
		size_t equalPos = data.meta_data.find_first_of("=");
		if (equalPos!=string::npos) {
			if (data.meta_data.compare(0,5,"theta") == 0)
				theta = atof((data.meta_data.substr(equalPos+1)).c_str());
			else if (data.meta_data.compare(0,15,"coalescenceRate")==0)
				theta = 2.0 / atof((data.meta_data.substr(equalPos+1)).c_str());
			else	{		
				theta = atof((data.meta_data.substr(equalPos+1)).c_str());
				cerr<<"Error reading in tree"<<endl;
			}
		}
		else
			theta = atof(data.meta_data.c_str());
		
		//TODO: Make this more robust.
		
		gamma = 0.0;
		numberCoalescences = 0;
	}
		
	void copy(const simNodeData& data) {
		basic_newick::copy(data);
		gamma = data.gamma;
		theta = data.theta;
		gamma_right = data.gamma_right;
		theta_right = data.theta_right;
		numberCoalescences = data.numberCoalescences;
		
		lineages.clear();
		lineages.insert(lineages.begin(),data.lineages.begin(),data.lineages.end());
		lineages_right.clear();
		lineages_right.insert(lineages_right.begin(),data.lineages_right.begin(),data.lineages_right.end());
		
	}
	
	
	simNodeData& operator=(const simNodeData& data) {
		if (this!=&data) 
			copy(data);
		return *this;
	}
	
	
};

/**
 Copies the tree structure and initialises the fields for gene tree simulation.
 **/
phylo<simNodeData> initialiseSimTree(phylo<basic_newick>& tree);


/*
 Copies the tree structure and initialises the fields for gene tree simulation in presence of network */
phylo<simNodeData> initialiseSimTreeNetworkWithParamFromPriors(default_random_engine &generator, phylo<basic_newick>& tree, double rate, const vector<int>& retic_id, const vector<double>& retic_proba, list<phylo<simNodeData>::iterator > &myListNodesNetwork, bool specificInHeritanceProbPrior, double tolLevelInHeritanceProbPrior, bool noSpecificTheta, double averageTheta);
 


//function that will change the node height of one internal network node, which is sampled at random 
void nodeBudger(default_random_engine &generator, list<phylo<simNodeData>::iterator > &myListNodesNetwork);




/**
 Simulates a gene tree. 
 **/
phylo<geneTreeNode> simulateGeneTree(phylo<simNodeData>& speciesTree, const vector<uint>& sampleSizes);


/**
Simulate a gene tree from a network
**/
void simulateSubGeneTreeAboveReticulateNode(phylo<simNodeData>::iterator& s);
void simulateSubGeneTreeWithinSingleBranch(phylo<simNodeData>::iterator& s);
phylo<geneTreeNode> simulateGeneTreeFromNetwork(phylo<simNodeData>& speciesTree, const vector<uint>& sampleSizes, list<phylo<simNodeData>::iterator > &myListNodesNetwork);

/**
 Simulate a single SNP. if rejectConstant = true, a non-constant site (polymorphism) will be generated.
 **/

phylo<geneTreeNode> simulateSingleSiteAndKeepGeneTree(phylo<simNodeData>& speciesTree, double u, double v, const vector<uint>& sampleSizes, vector<uint>& redCounts, vector<int>& haplotypes, vector<uint>& idToSpecies, vector<uint>& painting, bool rejectConstant, bool onlyRootMutation, bool hasDominantMarkers, double& numberAttempts, bool outputTree, int site, list<phylo<simNodeData>::iterator >& myListNodesNetwork, const vector<int>& ancestor_painting_id);

 
 
/**
 Simulate multiple unlinked sites. 
 **/


//void simulateMultipleSitesAllSimulation(default_random_engine  &generator, ostream& os1, ostream& os2, phylo<basic_newick>& tree, double u, double v, bool priorOnUAndV, double tolLevelOnU, bool specificInHeritanceProbPrior, double tolLevelInHeritanceProbPrior, bool noSpecificTheta, double averageTheta, const vector<uint>& sampleSizes, int nSites, int nSimul, bool rejectConstant, bool onlyRootMutation, bool hasDominantMarkers, vector<vector<uint> >& redCounts, vector<vector<int> >& haplotypes, vector<uint>& idToSpecies, vector<vector<uint> >& painting, bool outputTrees = false,const vector<int>& retic_id=vector<int>(), const vector<double>& retic_proba=vector<double>(),const vector<int>& ancestor_painting_id=vector<int>(), uint nbSpecies=0, int iTree=0);
void simulateMultipleSitesAllSimulation(default_random_engine  &generator, ostream& os1, phylo<basic_newick>& tree, double u, double v, bool priorOnUAndV, double tolLevelOnU, bool specificInHeritanceProbPrior, double tolLevelInHeritanceProbPrior, bool noSpecificTheta, double averageTheta, const vector<uint>& sampleSizes, int nSites, int nSimul, int nbSets4Var, int nbSets5Var, bool rejectConstant, bool onlyRootMutation, bool hasDominantMarkers, vector<vector<uint> >& redCounts, vector<vector<int> >& haplotypes, vector<uint>& idToSpecies,  bool outputTrees = false, const vector<int>& retic_id=vector<int>(), const vector<double>& retic_proba=vector<double>(), uint nbSpecies=0, int iTree=0);
 
 
//void simulateMultipleSitesSingleSimulation(default_random_engine  &generator, ostream& os1, ostream& os2, phylo<basic_newick>& tree, double u, double v, bool priorOnUAndV, double tolLevelOnU, bool specificInHeritanceProbPrior, double tolLevelInHeritanceProbPrior, bool noSpecificTheta, double averageTheta, const vector<uint>& sampleSizes, int nSites, bool rejectConstant, bool onlyRootMutation, bool hasDominantMarkers, vector<vector<uint> >& redCounts, vector<vector<int> >& haplotypes, vector<uint>& idToSpecies, vector<vector<uint> >& painting, bool outputTrees = false,const vector<int>& retic_id=vector<int>(),const vector<double>& retic_proba=vector<double>(),const vector<int>& ancestor_painting_id=vector<int>(),uint nbSpecies=0,int iTree=0);
void simulateMultipleSitesSingleSimulation(default_random_engine  &generator, ostream& os1, phylo<basic_newick>& tree, double u, double v, bool priorOnUAndV, double tolLevelOnU, bool specificInHeritanceProbPrior, double tolLevelInHeritanceProbPrior, bool noSpecificTheta, double averageTheta, const vector<uint>& sampleSizes, int nSites, int nbSets4Var, int nbSets5Var, bool rejectConstant, bool onlyRootMutation, bool hasDominantMarkers, vector<vector<uint> >& redCounts, vector<vector<int> >& haplotypes, vector<uint>& idToSpecies, bool outputTrees = false,const vector<int>& retic_id=vector<int>(),const vector<double>& retic_proba=vector<double>(),uint nbSpecies=0,int iTree=0);
 


void summaryStatPiAll(vector<int>& haplotypes, double& PiAll);

void summaryStatPiWithin(vector<vector<int> >& haplotypes, vector<uint>& idToSpecies, vector<double>& PiWithin);
 
void summaryStatPiBetween(vector<vector<int> >& haplotypes,  vector<uint>& idToSpecies, vector<double>& PiBetween);

void summaryStatLDAll(vector<vector<int> >& haplotypes, double& LD);


void summaryStatLDWithin(vector<vector<int> >& haplotypes, vector<double>& LDWithin, vector<uint>& idToSpecies);

//double  summaryStatPatterson(vector<vector<int> >& haplotypes, const vector<uint>& sampleSizes, const vector<uint>& firstIndSpeciesABBA, const vector<uint>& idSpeciesABBA);
void summaryStatPatterson(vector<double>& ABBAAndCousins, vector<vector<int> >& haplotypes, const vector<uint>& sampleSizes, const vector<uint>& firstIndSpeciesABBA, const vector<uint>& idSpeciesABBA);


void summaryStatPattersonSampleVarieties(vector<double>& ABBAAndCousins, vector<vector<int> >& haplotypes, const vector<uint>& sampleSizes, const vector<uint>& firstIndSpeciesABBA, const vector<uint>& idSpeciesABBA, int nbSets);
 
void summaryStatDFoil(vector<double>& FoilAndCousins, vector<vector<int> >& haplotypes, const vector<uint>& sampleSizes, const vector<uint>& firstIndSpeciesFoil, const vector<uint>& idSpeciesFoil);
 
void summaryStatDFoilSampleVarieties(vector<double>& FoilAndCousins, vector<vector<int> >& haplotypes, const vector<uint>& sampleSizes, const vector<uint>& firstIndSpeciesFoil, const vector<uint>& idSpeciesFoil, int nbSets);


uint giveIndices(uint& speciesOfInterest, const vector<uint>& sampleSizes);

uint SpeciesToFirstId(uint& speciesOfInterest, vector<uint>& idToSpecies);

void vectSpeciesToFirstId(vector<uint>& allSpeciesToFirstId, vector<uint>& idToSpecies);

int factorial(int n);
 

#endif
