/*
 *  simulation.cpp
 *  SingleSiteSorter
 *
 *  Created by David Bryant on 29/08/08.
 *  Copyright 2008 David Bryant
 *
 */

#include "sortingSimulation.h"

#include <iostream>
#include <random>


#include <algorithm>


using namespace Phylib;
/**
 Copies the tree structure and initialises the fields for gene tree simulation.
 
 rate is the mutation rate, needed to convert theta values into gamma values
 **/
phylo<simNodeData> initialiseSimTree(phylo<basic_newick>& tree, double rate) {
	typedef phylo<simNodeData>::iterator S_ITER;	
	
	phylo<simNodeData> simTree;
	Phylib::copy(tree,simTree);
	
	//Convert the theta values into gamma values
	// The expected divergence between two individuals is 
	// theta = 2*rate/gamma.
	for(S_ITER s = simTree.leftmost_leaf();!s.null(); s = s.next_post()) {
		s->gamma = 2.0*rate/(s->theta);
		s->numberCoalescences = 0;
		s->numberCoalescencesTotal = 0;
	}
	
	
	return simTree;
}


// Function initialiseSimTreeNetwork is the same as initialiseSimTree for Network now !!!
// Transform tree into network structure and initialises the fields for gene tree simulation.
// We set also the parameter values from priors

phylo<simNodeData> initialiseSimTreeNetworkWithParamFromPriors(default_random_engine &generator, phylo<basic_newick>& tree, double rate, const vector<int>& retic_id, const vector<double>& retic_proba,list<phylo<simNodeData>::iterator > &myListNodesNetwork, bool specificInHeritanceProbPrior, double tolLevelInHeritanceProbPrior, bool noSpecificTheta, double averageTheta) {
	typedef phylo<simNodeData>::iterator S_ITER;
	
	phylo<simNodeData> simTree;
	Phylib::copy(tree,simTree);

	//Look for reticulation nodes ... the ghost will be the leaf with the #, the true will be the internal node with the #
	phylo<simNodeData>::iterator  GhostReticulate;
	phylo<simNodeData>::iterator  TrueReticulate;

	int MyBoolGhostRetic=0; 

	for(phylo<simNodeData>::iterator  MyPointer= simTree.leftmost_leaf();!MyPointer.null();MyPointer=MyPointer.next_post()) {	  

	  MyBoolGhostRetic=0;
	  for(int i=0; i<retic_id.size(); i++){
	    if ((MyPointer->id==retic_id[i]) && (MyPointer.leaf())){
	       MyBoolGhostRetic=1;
	      break;}
	  }

	  if (MyBoolGhostRetic==0) {
	    myListNodesNetwork.push_back(MyPointer);
	  }
	}
	// we now have the list of nodes of interestz

	std::list<phylo<simNodeData>::iterator >::iterator it=myListNodesNetwork.begin();
	//create a list of reticulation nodes (all the ghost and true retic nodes)
	list<phylo<simNodeData>::iterator >  myListNodesRetic;

	for(int i=0; i<retic_id.size(); i++){
	  // deal with ith reticulation node  
	  // look for true retic and ghost retic
	  for(phylo<simNodeData>::iterator  MyPointer= simTree.leftmost_leaf();!MyPointer.null();MyPointer=MyPointer.next_post()) {
	    if (MyPointer->id==retic_id[i]){
		myListNodesRetic.push_back(MyPointer);
	      }
	  }
	}
	  
	// the list size is myListNodesRetic.size()

	double rand_retic_proba_left=0;
	int i=0;// useful for initializing reticulation probabilities
	//regraft each true reticulation node to his second parent and handle all the pointer changes.

	//we use the fact that each true retic node is immediately followed by his ghost analogue in myListNodesRetic
	while(myListNodesRetic.size()>0) {	  
	  //take the first two elements
	  it=myListNodesRetic.begin();
	  TrueReticulate=*it;


      // we assume a uniform prior for the hybridization probability
	  if (specificInHeritanceProbPrior){
	   // First Version based on ML from SnappNet 
        //rand_retic_proba_left=randu(fmax(0.05,retic_proba[i]-0.1),fmin(0.95,retic_proba[i]+0.1));
	  	rand_retic_proba_left=randu(fmax(0.05,retic_proba[i]-tolLevelInHeritanceProbPrior),fmin(0.95,retic_proba[i]+tolLevelInHeritanceProbPrior));
	  } else {
      // Second Version , prior uniform on 0.05 0.95
		rand_retic_proba_left=randu(0.05,0.95);
	  }

	  //initialize the probability left	  
	  TrueReticulate.initialise_proba_left(rand_retic_proba_left);
	  
	  advance(it,1);
	  GhostReticulate=*it;	  	  	 
	  myListNodesRetic.pop_front();
	  myListNodesRetic.pop_front();
	  simTree.graft_reticulate_node(GhostReticulate.par(), TrueReticulate);
	  i++;
	}

	GhostReticulate.set_null();
	TrueReticulate.set_null();
	//Be careful I have not handled numberCoalescences and numberCoalescencesTotal in the code
	// FIX IT Later, but we do not care at this time

  	double randomsArrowTheta=0;

	phylo<simNodeData>::iterator  s;
	it=myListNodesNetwork.begin();
	for(int i=0; i<myListNodesNetwork.size(); i++){
	  s=*it;	  
 

	  if (noSpecificTheta){
 
 		// no Specific Theta is used, so we use the same prior on each branch (average given by users)  		
	  	std::gamma_distribution<double> distribution(1.0,averageTheta);
	  	randomsArrowTheta = distribution(generator);
	  	s->gamma = 2.0*rate/(randomsArrowTheta);

	  	} else {

	  	// a Specific Theta is used for each branch

	  	//not sampled from prior for pop sizes
	  	//s->gamma = 2.0*rate/(s->theta);
	  	// in order to sample from prior
	  	std::gamma_distribution<double> distribution(1.0,s->theta);
	  	randomsArrowTheta = distribution(generator);
	  	s->gamma = 2.0*rate/(randomsArrowTheta);

	  }


	  s->numberCoalescences = 0;
	  s->numberCoalescencesTotal = 0;

	  if (s->theta_right!=0){
	    // handle reticulation node
	    // intialize gamma for branch on the right side of retic node
	  	
	  	

	  	if (noSpecificTheta){

	  		// no Specific Theta is used, so we use the same prior on each branch (average given by users)
	  		std::gamma_distribution<double> distribution(1.0,averageTheta);
	  		randomsArrowTheta = distribution(generator);
	  		s->gamma_right = 2.0*rate/(randomsArrowTheta);	


	  	} else {

	  	 	//not sampled from prior for pop sizes
	  		//s->gamma_right = 2.0*rate/(s->theta_right);	

	    	// in order to sample from prior
	  		std::gamma_distribution<double> distribution(1.0,s->theta_right);
	  		randomsArrowTheta = distribution(generator);
	  		s->gamma_right = 2.0*rate/(randomsArrowTheta);	     

	  	}


	  }
	  advance(it,1);
	}

	return simTree;
}

 
 
 
 
 void nodeBudger(default_random_engine &generator, list<phylo<simNodeData>::iterator > &myListNodesNetwork) {

//function that will change the node height of one internal network node, which is sampled at random

	//First, choose randomly a node 
	int nodeChosenRandomly=random_num(myListNodesNetwork.size());

	std::list<phylo<simNodeData>::iterator >::iterator it=myListNodesNetwork.begin();
	advance(it,nodeChosenRandomly);
	//be careful, the node id is not consecutive, that s why I am not using nodeid,
	// but the position in myListNodesNetwork

	//this node it must not be a leaf or a header
	while ((*it).leaf() || (*it).root()) {

		nodeChosenRandomly=random_num(myListNodesNetwork.size());
		it=myListNodesNetwork.begin();
		advance(it,nodeChosenRandomly);

	}//end while

	//the algorithm starts here
	double rand_for_change = 0;

	if ((*it).reticulate_node()){
	    // it is a reticulation node 
	  
	
	rand_for_change=randu(-(*it).left()->length,fmin((*it)->length_right,(*it)->length));
 	(*it).left()->length += rand_for_change;
 	(*it)->length -= rand_for_change;
 	(*it)->length_right -= rand_for_change;
 

 	} else {
 		 // it is not a reticulation node 

 	rand_for_change=randu(-fmin((*it).left()->length,(*it).left().right()->length),(*it)->length);
 	
 	(*it).left()->length  += rand_for_change;
 	(*it).left().right()->length += rand_for_change;
 	(*it)->length -= rand_for_change;

 	}


}// end function NodeBudger

 

/**
 Simulates a gene tree. 
 We use GIllespie's algorithm up each branch of the species tree to simulate the coalescent.
 **/
phylo<geneTreeNode> simulateGeneTree(phylo<simNodeData>& speciesTree, const vector<uint>& sampleSizes) {
	typedef phylo<simNodeData>::iterator S_ITER;
	typedef phylo<geneTreeNode>::iterator G_ITER;
	typedef list<phylo<geneTreeNode> >::iterator L_ITER;
	
	uint nleaves = 0;
	
	for(S_ITER s = speciesTree.leftmost_leaf(); !s.null(); s = s.next_post()) {
		if (s.leaf()) {
			//Create new lineages at the base of the branch, one for each individual in the sample.
			int count=sampleSizes[s->id];
			s->lineages.clear();
			for(int i=0;i<count;i++) {
				phylo<geneTreeNode> leafNode;
				G_ITER newLeaf = leafNode.insert_child(leafNode.header());
				newLeaf->id = nleaves;
				newLeaf->length = 0.0;
				newLeaf->species = s->id;
				newLeaf->recon = s->id; //recon is useless for leaves, but for consitency we
				//use recon also for all gene tree nodes
				nleaves++;
				s->lineages.push_back(leafNode);
			}
		

		} else {
			//Splice the lineages from the children to the bottom of this branch.
			s->lineages.clear();
			for(S_ITER c = s.left(); !c.null(); c=c.right()) 
				s->lineages.splice(s->lineages.end(),c->lineages);
		}
		
		//cerr<<"This gamma = "<<s->gamma<<endl;
		
		//Evolve the lineages up the branch.
		double height_in_branch = 0.0;
		int k = s->lineages.size();
		double branch_length = s->length;
		
		for( ; ; ) {
			
			
			if (k==1) { //All lineages coalesced
				if(s.root()) {//If we're at the root of the species tree, and coalesced to one lineage, we're done.
					phylo<geneTreeNode> geneTree;
					geneTree.swap(s->lineages.front());
					s->lineages.clear();
					geneTree.root()->recon = s->id;
					return geneTree;
				}
				else {
					//Skip straight to the top of the branch
 
					for(L_ITER node = s->lineages.begin();node!=s->lineages.end();node++){
						(*node).root()->length+=branch_length - height_in_branch;						 
					}
					break;
					
				}	
			}
			
			//Waiting time until next coalescent event.
			
			double wait = random_exp(2.0 / ( (double)k*(k-1.0) * s->gamma));
			
			if (!s.root() && height_in_branch+wait>=branch_length) {
				//Reached the top of the branch
				for(L_ITER node = s->lineages.begin();node!=s->lineages.end();node++) 
					(*node).root()->length+=branch_length - height_in_branch;
				break;
			}
			
			s->numberCoalescences++; 
			for(L_ITER node = s->lineages.begin();node!=s->lineages.end();node++) {
				(*node).root()->length+=wait;
			}
			
			height_in_branch+=wait;
						
			
			//Choose a random pair (a,b),  a<b, to coalesce.
			int a = random_num(k);
			int b = random_num(k-1);
			if (b>=a) 
				b++;
			else { //Swap a and b so that a<b.
				int c=a; a=b; b = c;		
			}	
			
			//Update the gene tree and list of lineages.
			phylo<geneTreeNode> newNode;
			newNode.insert_child(newNode.header());
			newNode.root()->length = 0.0;
			
			L_ITER ptr = s->lineages.begin();
			std::advance(ptr,a);
			phylo<geneTreeNode>& child_a = *ptr;
			std::advance(ptr,b-a);
			phylo<geneTreeNode>& child_b = *ptr;
			
			newNode.graft_child(newNode.root(),child_a);
			newNode.graft_child(newNode.root(),child_b);
			ptr = s->lineages.begin();
			advance(ptr,b);
			s->lineages.erase(ptr);
			ptr = s->lineages.begin();
			advance(ptr,a);
			s->lineages.erase(ptr);
			s->lineages.push_back(newNode);
			k--;
			
			//TODO: Clean up this list pointer rubbish.
		}
	}
	throw PhylibException("Error in gene tree simulation");
	phylo<geneTreeNode> nullTree;
	return nullTree;
}



void simulateSubGeneTreeWithinSingleBranch(phylo<simNodeData>::iterator& s) {

  typedef list<phylo<geneTreeNode> >::iterator L_ITER;
  //Evolve the lineages up the branch.
  double height_in_branch = 0.0;
  int k = s->lineages.size();
  double branch_length = s->length;
 

  for( ; ; ) {
			 
    if (k==0) { //no lineages quit
      break;}
		      	
    if (k==1) { //All lineages coalesced
			 
      //Skip straight to the top of the branch
    	L_ITER node = s->lineages.begin();
		(*node).root()->length+=branch_length - height_in_branch;

		phylo<geneTreeNode> newNode1;
    	newNode1.insert_child(newNode1.header());
    	newNode1.root()->length = 0.0;
    	phylo<geneTreeNode>& child_unique = *node;
    	newNode1.graft_child(newNode1.root(),child_unique);
    	newNode1.root()->recon = s.par()->id;
    	s->lineages.erase(node);
    	s->lineages.push_back(newNode1);
 
     break;} 
			
    //Waiting time until next coalescent event.			
    double wait = random_exp(2.0 / ( (double)k*(k-1.0) * s->gamma));

    if ((height_in_branch+wait)>=branch_length) {
      //Reached the top of the branch

      	int myListSize = s->lineages.size();
      	for(int i=0; i<myListSize; i++){

		L_ITER node = s->lineages.begin(); 
		(*node).root()->length+=branch_length - height_in_branch;

		phylo<geneTreeNode> newNode2;
    	newNode2.insert_child(newNode2.header());
    	newNode2.root()->length = 0.0;
    	
    	phylo<geneTreeNode>& child_unique = *node;
    	newNode2.graft_child(newNode2.root(),child_unique);
    	newNode2.root()->recon = s.par()->id;
    	s->lineages.erase(node);
    	s->lineages.push_back(newNode2);
 
		}


      break;
    }
			
    s->numberCoalescences++; 
    for(L_ITER node = s->lineages.begin();node!=s->lineages.end();node++) {
      (*node).root()->length+=wait;
    }
			
    height_in_branch+=wait;    
			
    //Choose a random pair (a,b),  a<b, to coalesce.
    int a = random_num(k);
    int b = random_num(k-1);
    if (b>=a) 
      b++;
    else { //Swap a and b so that a<b.
      int c=a; a=b; b = c;		
    }	
			
    //Update the gene tree and list of lineages.
    phylo<geneTreeNode> newNode;
    newNode.insert_child(newNode.header());
    newNode.root()->length = 0.0;
    newNode.root()->recon = s->id;

 
    L_ITER ptr = s->lineages.begin();
    std::advance(ptr,a);
    phylo<geneTreeNode>& child_a = *ptr;
    std::advance(ptr,b-a);
    phylo<geneTreeNode>& child_b = *ptr;
 
    
    newNode.graft_child(newNode.root(),child_a);
    newNode.graft_child(newNode.root(),child_b);
    ptr = s->lineages.begin();
    advance(ptr,b);
    s->lineages.erase(ptr);
    ptr = s->lineages.begin(); 
    advance(ptr,a);
    s->lineages.erase(ptr);
    s->lineages.push_back(newNode);
    k--;
    // there are  s->lineages.size() lineages going above this branch !!!
    //TODO: Clean up this list pointer rubbish.
 			
		}
}




//handle reticulation node
void simulateSubGeneTreeAboveReticulateNode(phylo<simNodeData>::iterator& s) {
  typedef list<phylo<geneTreeNode> >::iterator L_ITER;
	
  // Handle the left branch

  //Evolve the lineages up the branch.
  double height_in_branch = 0.0;
  int k = s->lineages.size();
  double branch_length = s->length;		
 
 
  //have to handle k lineages on the branch of size branch_length
  for( ; ; ) {
 					   
    if (k==0) {
      // no lineage on the left branch above reticulation node    
      break;}
    if (k==1) {
      // only one lineage remaining on the left branch above reticulation node
      //Skip straight to the top of the branch      
    	L_ITER node = s->lineages.begin();
		(*node).root()->length+=branch_length - height_in_branch;

		//creer un nouveau noeud ici !
		phylo<geneTreeNode> newNode1;
    	newNode1.insert_child(newNode1.header());
    	newNode1.root()->length = 0.0;
    	phylo<geneTreeNode>& child_unique = *node;
    	newNode1.graft_child(newNode1.root(),child_unique);
    	newNode1.root()->recon = s.par()->id;
    	s->lineages.erase(node);
    	s->lineages.push_back(newNode1); 
 
      	break;
    }	
 
    // more than 1 lineage remaining on the left branch   
    //Waiting time until next coalescent event.

    double wait = random_exp(2.0 / ( (double)k*(k-1.0) * s->gamma));
    // recall that s->gamma is the gamma on the left side of reticulation node

    if ( (height_in_branch+wait)>=branch_length) {
      //Reached the top of the branch

    	// my new version
      	int myListSize = s->lineages.size();
      	for(int i=0; i<myListSize; i++){

		L_ITER node = s->lineages.begin();
		(*node).root()->length+=branch_length - height_in_branch;

		phylo<geneTreeNode> newNode2;
    	newNode2.insert_child(newNode2.header());
    	newNode2.root()->length = 0.0;

    	phylo<geneTreeNode>& child_unique = *node;
    	newNode2.graft_child(newNode2.root(),child_unique);
    	newNode2.root()->recon = s.par()->id;
 
    	s->lineages.erase(node);
    	s->lineages.push_back(newNode2);
 
		}

      break;
    }
			
    s->numberCoalescences++; 
    for(L_ITER node = s->lineages.begin();node!=s->lineages.end();node++) {
      (*node).root()->length+=wait;
    }

    height_in_branch+=wait;
    // there is one coalescent event
    //Choose a random pair (a,b),  a<b, to coalesce.
    int a = random_num(k);
    int b = random_num(k-1);
    if (b>=a) 
      b++;
    else { //Swap a and b so that a<b.
      int c=a; a=b; b = c;		
    }	
			
    //Update the gene tree and list of lineages.
    phylo<geneTreeNode> newNode;
    newNode.insert_child(newNode.header());
    newNode.root()->length = 0.0;

    newNode.root()->recon = s->id;
 
    L_ITER ptr = s->lineages.begin();
    std::advance(ptr,a);
    phylo<geneTreeNode>& child_a = *ptr;
    std::advance(ptr,b-a);
    phylo<geneTreeNode>& child_b = *ptr;

    newNode.graft_child(newNode.root(),child_a);
    newNode.graft_child(newNode.root(),child_b);
    ptr = s->lineages.begin();
    advance(ptr,b);
    s->lineages.erase(ptr);
    ptr = s->lineages.begin(); 
    advance(ptr,a);
    s->lineages.erase(ptr);
    s->lineages.push_back(newNode);
    k--;}			 

  // Let us now handle the right branch of reticulation node
  //Evolve the lineages up the branch.
  double height_in_branch_right = 0.0;
  int k_right = s->lineages_right.size();
  double branch_length_right = s->length_right;
  // there are k_right lineages to handle on the right on a branch of size branch_length_right

  for( ; ; ) {
     
    if (k_right==0) { 
      // there are no lineages going on the rightside
      // case where no lineage within a species
      break;}
    if (k_right==1) {
      // only one lineage remaining
      //Skip straight to the top of the branch
      
      L_ITER node = s->lineages_right.begin();
	  (*node).root()->length+=branch_length_right - height_in_branch_right;
			//creer un nouveau noeud ici !
	  phylo<geneTreeNode> newNode1;
      newNode1.insert_child(newNode1.header());
      newNode1.root()->length = 0.0;
      phylo<geneTreeNode>& child_unique = *node;
      newNode1.graft_child(newNode1.root(),child_unique);
      newNode1.root()->recon = s.par_right()->id;
      s->lineages_right.erase(node);
      s->lineages_right.push_back(newNode1); 
 
 
      break;
    }	
 
    // more than 1 lineage remaining 
    //Waiting time until next coalescent event.
    double wait_right = random_exp(2.0 / ( (double)k_right*(k_right-1.0) * s->gamma_right));
 
    if ((height_in_branch_right+wait_right) >= branch_length_right) {
      //Reached the top of the branch
    	 // my new version
      	int myListSize = s->lineages_right.size();
 
      	for(int i=0; i<myListSize; i++){ 
		L_ITER node = s->lineages_right.begin(); 
		(*node).root()->length+=branch_length_right - height_in_branch_right;
		phylo<geneTreeNode> newNode2;
    	newNode2.insert_child(newNode2.header());
    	newNode2.root()->length = 0.0;
    	phylo<geneTreeNode>& child_unique = *node;
    	newNode2.graft_child(newNode2.root(),child_unique);
    	newNode2.root()->recon = s.par_right()->id;
    	s->lineages_right.erase(node);
    	s->lineages_right.push_back(newNode2);
  
		}


      break;
    }
    
    s->numberCoalescences_right++; 
    for(L_ITER node = s->lineages_right.begin();node!=s->lineages_right.end();node++) {
      (*node).root()->length+=wait_right;
    }
    

    height_in_branch_right+=wait_right;
    // one coalescent event
    //Choose a random pair (a,b),  a<b, to coalesce.
    int a = random_num(k_right);
    int b = random_num(k_right-1);
    if (b>=a) 
      b++;
    else { //Swap a and b so that a<b.
      int c=a; a=b; b = c;		
    }	
			
    //Update the gene tree and list of lineages.
    phylo<geneTreeNode> newNode;
    newNode.insert_child(newNode.header());
    newNode.root()->length = 0.0;    
    newNode.root()->recon = s->id;

    L_ITER ptr = s->lineages_right.begin();
    std::advance(ptr,a);
    phylo<geneTreeNode>& child_a = *ptr;
    std::advance(ptr,b-a);
    phylo<geneTreeNode>& child_b = *ptr;
    
    newNode.graft_child(newNode.root(),child_a);
    newNode.graft_child(newNode.root(),child_b);
    ptr = s->lineages_right.begin();
    advance(ptr,b);
    s->lineages_right.erase(ptr);
    ptr = s->lineages_right.begin(); 
    advance(ptr,a);
    s->lineages_right.erase(ptr);
    s->lineages_right.push_back(newNode);
    k_right--;
  }
  // there are s->lineages_right.size() that will go above the right branch of reticulation node
  // Recall that there are s->lineages.size() that will go above the left branch of reticulation node

}



/**
 Simulates a gene tree coming from a network  using the list of nodes of the network
 **/
phylo<geneTreeNode> simulateGeneTreeFromNetwork(phylo<simNodeData>& speciesTree, const vector<uint>& sampleSizes, list<phylo<simNodeData>::iterator > &myListNodesNetwork) {
  typedef phylo<simNodeData>::iterator S_ITER;
  typedef phylo<geneTreeNode>::iterator G_ITER;
  typedef list<phylo<geneTreeNode> >::iterator L_ITER;
	
  phylo<simNodeData>::iterator speciesTreeBis;
  uint nleaves = 0;    

  S_ITER s = speciesTree.leftmost_leaf();
  std::list<phylo<simNodeData>::iterator >::iterator myFirstSNode;
  bool dealWithMe;

 

  while(myListNodesNetwork.size()>0) {
    dealWithMe=0;    
     
    while(dealWithMe==0) {
       
      myFirstSNode=myListNodesNetwork.begin();    
      s=*myFirstSNode;
      //is the first Node of the List
      	   	
      // check if the children have been treated 
      if (s.leaf()){ 
		dealWithMe=1;
	 	 
      } else if (s.reticulate_node()){
	//s is a reticulation
	//it has one child
	//be careful s.numChildren() can be greater than one because of half sibs
	// that is why I am not using  s.numChildren() here	
	 
	dealWithMe=s.left()->hasBeenTreated;	 
      }  else if (s.numChildren()>1){ 
	// s is not a reticulation and has at least 2 children
	// note that s.numChildren() can be equal to 3 but we take just the first two, because of half sibs
     
	dealWithMe=(s.left()->hasBeenTreated && s.left().right()->hasBeenTreated);
	 
      }

      //take next node of the list when dealWithMe=0
      if (dealWithMe==0){
	// put the node at the end of the list
    
	myListNodesNetwork.push_back(s);	
	myListNodesNetwork.pop_front();
	
      }
    }


    if (s.leaf()) {
      //Create new lineages at the base of the branch, one for each individual in the sample.
       
      int count=sampleSizes[s->id];
      s->lineages.clear();
       
      for(int i=0;i<count;i++) {
		phylo<geneTreeNode> leafNode;
		G_ITER newLeaf = leafNode.insert_child(leafNode.header());
		newLeaf->id = nleaves;
		newLeaf->length = 0.0;
		newLeaf->species = s->id;
		newLeaf->recon = s->id;
		nleaves++;
		s->lineages.push_back(leafNode); 
      }

      // the sampleSizes[s->id] lineages for species s->id have been created
      
      if (count>0){
	// simulate coalescent process within the branch
		 
		speciesTreeBis=s;

       	simulateSubGeneTreeWithinSingleBranch(speciesTreeBis);}
      // after the coalescent process, s->lineages.size() will be remaining      
       	
    } else if (s.reticulate_node())  {
      // handle a reticulation node
     	
      s->lineages.clear();
      s->lineages_right.clear();
      // have to handle s.left()->lineages.size() lineages 
      // species associated to this reticulation node is  s->id
      // reticul probability is s.retic_proba_left()
      L_ITER myPtr = s.left()->lineages.begin();
      // have to handle s.left()->lineages.size() lineages 
      // species associated to this reticulation node is  s->id
      // reticul probability is s.retic_proba_left()

      for(int i=0;i<s.left()->lineages.size();i++) {
 
      	if (randu()<s.retic_proba_left()){// go left

	 	//the lineage goes left
	 	s->lineages.push_back(*myPtr);

		}
		else{ //the lineage goes  right
	  	s->lineages_right.push_back(*myPtr);}	  
	  advance(myPtr,1);
      }

      //Have now on the left s->lineages.size()
      //Have on the right s->lineages_right.size()
      speciesTreeBis=s;
      simulateSubGeneTreeAboveReticulateNode(speciesTreeBis);
      //it will simulate coalescent processes above the reticulation node (left and right branches)
      
    }  else if (s.left().reticulate_node()){ 
      // s is a parent of reticulation node, whose left child is a reticulation node    
      // We are on the internal branch going up from s->id
      // First handle right node of reticulation node, ie s
      //Splice the lineages from the children to the bottom of this branch.
         
       s->lineages.clear();
       S_ITER c = s.left();       
       s->lineages.splice(s->lineages.end(),c->lineages_right);
       c = c.right();      
       s->lineages.splice(s->lineages.end(),c->lineages); 
       speciesTreeBis=s;

       //simulate coalescent process in internal branch going up from s->id
       simulateSubGeneTreeWithinSingleBranch(speciesTreeBis);
       
     
    }else if (!s.root())  { 
      // we are on an internal branch going up from  s->id
      // s is an internal node, and not a reticulation node, and not a node whose left child is a reticulation node 
      //Splice the lineages from the children to the bottom of this branch.
       
      s->lineages.clear();
      // s.left()->lineages.size() lineages are coming from the left
      // s.left().right()->lineages.size() are coming from the right
      s->lineages.splice(s->lineages.end(),s.left()->lineages);
      s->lineages.splice(s->lineages.end(),s.left().right()->lineages);
      speciesTreeBis=s;

      //simulate coalescence process within the branch matching this species
      simulateSubGeneTreeWithinSingleBranch(speciesTreeBis);
 

    }else{
      // s is the root
      // we deal with the branch above the root			  
    	//Splice the lineages from the children to the bottom of this branch.
	 
	s->lineages.clear();
	for(S_ITER c = s.left(); !c.null(); c=c.right()){	  
	  s->lineages.splice(s->lineages.end(),c->lineages);
	}

	 
	//have to handle s->lineages.size() lineages
	//cerr<<"This gamma = "<<s->gamma<<endl;
		
	//Evolve the lineages up the branch.
	double height_in_branch = 0.0;
	int k = s->lineages.size();
	double branch_length = s->length;
	
		for( ; ; ) {
			
		      	
		       if (k==1) {
			 // we're at the root of the species tree, and/All lineages coalesced, we're done.
					phylo<geneTreeNode> geneTree;
					geneTree.swap(s->lineages.front());		
					speciesTreeBis=s;
					s->lineages.clear();				       
					return geneTree;
			       				
				}
			
			//Waiting time until next coalescent event.
			
			double wait = random_exp(2.0 / ( (double)k*(k-1.0) * s->gamma));					
			
			s->numberCoalescences++; 
			for(L_ITER node = s->lineages.begin();node!=s->lineages.end();node++) {
				   
				(*node).root()->length+=wait;

			}
			
			height_in_branch+=wait;
			 
			
			//Choose a random pair (a,b),  a<b, to coalesce.
			int a = random_num(k);
			int b = random_num(k-1);
			if (b>=a) 
				b++;
			else { //Swap a and b so that a<b.
				int c=a; a=b; b = c;		
			}	
			
			//Update the gene tree and list of lineages.
			phylo<geneTreeNode> newNode;
			newNode.insert_child(newNode.header());
			newNode.root()->length = 0.0;

			newNode.root()->recon = s->id;

			
			L_ITER ptr = s->lineages.begin();
			std::advance(ptr,a);
			phylo<geneTreeNode>& child_a = *ptr;
			std::advance(ptr,b-a);
			phylo<geneTreeNode>& child_b = *ptr;
			
			newNode.graft_child(newNode.root(),child_a);
			newNode.graft_child(newNode.root(),child_b);
			ptr = s->lineages.begin();
			advance(ptr,b);
			s->lineages.erase(ptr);
			ptr = s->lineages.begin(); 
			advance(ptr,a);
			s->lineages.erase(ptr);
			s->lineages.push_back(newNode);
			k--;
			
			//TODO: Clean up this list pointer rubbish.
			
		}
    }

    s->hasBeenTreated=1;
    myListNodesNetwork.pop_front();
  }
  //end while
  
  throw PhylibException("Error in gene tree simulation");
  phylo<geneTreeNode> nullTree;
  return nullTree;
	

} 




typedef phylo<geneTreeNode>::iterator G_ITER;

/**
 Pre-compute the mutation probabilities using the 2-state model
 **/
static void computeTransitionProbs(phylo<geneTreeNode>& G, double u, double v) {
	double pi_0 = u/(u+v), pi_1 = 1.0-pi_0;  //0 = green, 1 = red.
	
	//	printf("je suis dans compute transition probs\n");
	for(G_ITER p = G.leftmost_leaf();p!=G.root();p=p.next_post()) {
		double t = p->length;
		double x = 1.0 - std::exp(-(u+v)*t);
		p->P[1][0] = pi_0*x;
		p->P[1][1] = 1.0 - pi_0*x;
		p->P[0][1] = pi_1*x;
		p->P[0][0] = 1.0 - pi_1*x;
	      
	}
}

/**
 Simulate a two state character on the tree
 **/
static void simulateCharacter(phylo<geneTreeNode>& G, double pi_0) {
	G.root()->state = (randu()<pi_0)?0:1;
	
	for(G_ITER p = G.root().next_pre();!p.null();p=p.next_pre()) {
		uint i = p.par()->state;
		p->state = (randu()<p->P[i][0])?0:1;
		//	printf("voici mon etat %d\n",p->state);
	}
}

/**
 Check to see whether a character (given by allele counts) is constant or not.
 **/
static bool checkIfConstant(const vector<uint>& redCount, const vector<uint>& sampleSizes) {
	bool allGreen, allRed;
	allGreen = allRed = true;
	for(uint i=0;i<redCount.size();i++) {
		uint r = redCount[i];
		if (r>0)
			allGreen = false;
		if (r<sampleSizes[i])
			allRed = false;
		if (!allGreen && !allRed)
			break;
	}
	//cerr<<((allRed||allGreen)?"constant":"variable")<<endl;
	return (allRed || allGreen);
}
 
 

//FIXIT remove outputTree in the future
  
phylo<geneTreeNode> simulateSingleSiteAndKeepGeneTree(phylo<simNodeData>& speciesTree, double u, double v, const vector<uint>& sampleSizes, vector<uint>& redCounts, vector<int>& haplotypes, vector<uint>& idToSpecies, bool rejectConstant, bool onlyRootMutation, bool hasDominantMarkers, double& numberAttempts, bool outputTree, int site, list<phylo<simNodeData>::iterator >& myListNodesNetwork) {
	
	
	//Now evolve the markers.
	double pi_0 = u/(u+v);
	uint nSpecies = sampleSizes.size();
	numberAttempts = 0;
	
	bool allConstant = true;
	
	vector<uint> effectiveSampleSizes(nSpecies);

	//need to copy myListNodesNetwork, otherwise it will get empty each time I generate a gene tree
	list<phylo<simNodeData>::iterator > myListNodesNetworkSaved;
	std::list<phylo<simNodeData>::iterator >::iterator it=myListNodesNetwork.begin();

	phylo<geneTreeNode> G;
	//G will be my GeneTree. It is the output of this function

		
	for(uint i=0;i<nSpecies;i++)
		if (hasDominantMarkers)
			effectiveSampleSizes[i] = 2*sampleSizes[i];
		else
			effectiveSampleSizes[i] = sampleSizes[i];
			
	do {
		numberAttempts++;
		
		// we copy my  myListNodesNetwork into myListNodesNetworkSaved
		it=myListNodesNetwork.begin();
		for(int i=0; i<myListNodesNetwork.size(); i++){
		  myListNodesNetworkSaved.push_back(*it);
		  advance(it,1);
		}
		  
		 
		//phylo<geneTreeNode> G = simulateGeneTreeFromNetwork(speciesTree, effectiveSampleSizes, myListNodesNetworkSaved);
		G = simulateGeneTreeFromNetwork(speciesTree, effectiveSampleSizes, myListNodesNetworkSaved);
 
		
		if (onlyRootMutation) {
		  //FIX IT since it does not work yet! probably because of postorder...
			//In this model we condition on there being no mutation below the root of the species tree.
			//To simulate this lazily, we generate a gene tree, and then draw a line across it at height speciesRootHeight
			//Any branches (or parts of branches) below that line are contracted to 0.
		   
		  //my version to compute height if the root
		  phylo<simNodeData>::iterator sNode;
		  sNode=*(myListNodesNetwork.begin());
		  double speciesRootHeight = sNode->length;
		  while(!(sNode.par().null())){
		    speciesRootHeight += sNode.par()->length;
		    sNode=sNode.par();}
		   
		  //Compute height of the root.		
		  /* A REMETTRE 
		  double speciesRootHeight = 0.0;
		  for(phylo<simNodeData>:: iterator p = speciesTree.root().left();!p.null();p=p.left()) 
		    speciesRootHeight += p->length;
		  printf("voici la hauteur de l arbre d especes %f!!!\n",speciesRootHeight);
		  // END A REMETTRE
		  */	
			
		  
		  //Traverse gene tree, Compute nod heights
		  for(phylo<geneTreeNode>::iterator p = G.leftmost_leaf();!p.null();p=p.next_post() ){
		    if (p.leaf())
		      p->height = 0.0;
		    else 
		      p->height = p.left()->height + p.left()->length;
		  }
		  //Now adjust branch lengths
		  for(phylo<geneTreeNode>::iterator p = G.leftmost_leaf();!p.null();p=p.next_post() ){
		    if (p->height < speciesRootHeight) 
		      p->length = max(0.0,p->height + p->length - speciesRootHeight);
		  } 

		}//end if
				
		
		computeTransitionProbs(G,u,v);		
		simulateCharacter(G, pi_0);
		redCounts.resize(nSpecies);
		std::fill(redCounts.begin(),redCounts.end(),0);
		vector<int> lastAllele(nSpecies);
		std::fill(lastAllele.begin(),lastAllele.end(),-1);		
		

		int countAll=0;

		for(uint i=0;i<nSpecies;i++){	

			if (hasDominantMarkers)
			countAll= countAll+2*sampleSizes[i];
			else
			countAll= countAll+sampleSizes[i];

		}

 

		haplotypes.resize(countAll);
		std::fill(haplotypes.begin(),haplotypes.end(),-1);
	    //nous. allons remplir un vecteur d haplotypes !  
	    // comme il y a juste 2 states , 1 et -1, j initialise tout a -1


	    idToSpecies.resize(countAll);
		std::fill(idToSpecies.begin(),idToSpecies.end(),0);

 	

		int ind=0;

		for(G_ITER p = G.root();!p.null();p=p.next_pre()) {
 

			//I did not handle DominantMarkers ...
			if (p.leaf()) { 
				if (hasDominantMarkers) {
					uint species = p->species;
					if (lastAllele[species]<0)
						lastAllele[species] = (int)p->state;
					else {
						if (lastAllele[species]==1 || p->state == 1)
							redCounts[p->species]++;
						lastAllele[species]=-1;
					}
				} else {
					 // I handle only this case

					if (p->state==1) {
						redCounts[p->species]++;
						haplotypes[p->id]=1;
					}	

					//link id to species, it will be useful when considering haplotypes later
					idToSpecies[p->id]=p->species;
 

				}
			}
		}


		
		if (rejectConstant) 
			allConstant = checkIfConstant(redCounts, sampleSizes);	
		
		

		if (allConstant && rejectConstant){
		// I erase the Gene tree only if I have to resimulate it 
		// Otherwise I keep it, since I want to have this information 
		// to generate extra sites from this gene tree, using my new function called ...
		G.clear();
		} 


		myListNodesNetworkSaved.clear();	
	} while(allConstant && rejectConstant);	

	//I return the geneTree that was finally used to generate data at this single site !
	return G;
 

}

/**
 Simulate multiple sites.
 
 For each site, simulates a gene tree according to the multi-species coalescent, then simulates a single binary character on that gene tree.
 If rejectConstant is set to true, the process will repeat at each site until a non-constant character is obtained. This could cause problems
 if the mutation rate is really low.
 **/

/**wrapper**/



int factorial(int n)
{
  return (n == 1 || n == 0) ? 1 : factorial(n - 1) * n;
}


//////////////////////////////////////////////////////

void simulateMultipleSitesAllSimulation(default_random_engine &generator, ostream& os1, phylo<basic_newick>& tree, double u, double v, bool priorOnUAndV, double tolLevelOnU, bool specificInHeritanceProbPrior, double tolLevelInHeritanceProbPrior, bool noSpecificTheta, double averageTheta, const vector<uint>& sampleSizes, int nSites, int nSimul, int nbSets4Var, int nbSets5Var, bool rejectConstant, bool onlyRootMutation, bool hasDominantMarkers, vector<vector<uint> >& redCounts, vector<vector<int> >& haplotypes, vector<uint>& idToSpecies, bool outputTrees,const vector<int>& retic_id,const vector<double>&  retic_proba, uint nbSpecies, int iTree) {
	//iTree is the id of the nework under study 		   

	os1<<"Model PiAll";
	for(uint i=0;i<nbSpecies;i++){
		os1<<" PiWithin"<<i;
	}


	for(uint i=0;i<nbSpecies;i++){
		os1<<" PiBetween"<<i;
	} 
	
	os1<<" LDMean";

	for(uint i=0;i<nbSpecies;i++){
		os1<<" LDWithin"<<i;
	} 

 
	//deal with ABBA and cousins
	//number of combinations of 4 species that we can consider
	int nbCases=factorial(nbSpecies)/(factorial(nbSpecies-4)*factorial(4));


	for(uint i=0;i<nbCases;i++){
		os1<<" DStat_"<<i;
		os1<<" RatioF1F2_"<<i;
		//os1<<" GammaHat_"<<i;
		os1<<" RatioF1SumF1F2_"<<i;		
		os1<<" SigmaF1Square_"<<i;
		os1<<" SigmaF2Square_"<<i;
		os1<<" SigmaF1F2_"<<i;
		os1<<" HillTestF1F2_"<<i;

		os1<<" RatioF3F4_"<<i;
		os1<<" RatioF3SumF3F4_"<<i;
		os1<<" SigmaF3Square_"<<i;
		os1<<" SigmaF4Square_"<<i;
		os1<<" SigmaF3F4_"<<i;
		os1<<" HillTestF3F4_"<<i;
	}

	//now deal with DFoil

	int nbCasesDFoil=factorial(nbSpecies)/(factorial(nbSpecies-5)*factorial(5));
	 
	for(uint i=0;i<nbCasesDFoil;i++){
		os1<<" DFO"<<i;
		os1<<" DIL"<<i;
		os1<<" DFI"<<i;
		os1<<" DOL"<<i;
	}


	os1<<"\n";
  
 
	//for(uint i=0;i<14000;i++){
	for(uint i=0;i<nSimul;i++){
 
		simulateMultipleSitesSingleSimulation(generator,os1,tree,u,v, priorOnUAndV, tolLevelOnU, specificInHeritanceProbPrior, tolLevelInHeritanceProbPrior, noSpecificTheta, averageTheta, sampleSizes, nSites, nbSets4Var, nbSets5Var, rejectConstant, onlyRootMutation, hasDominantMarkers, redCounts, haplotypes, idToSpecies, outputTrees, retic_id, retic_proba, nbSpecies, iTree);

	}
	
 
}

 


void summaryStatPiAll(vector<int>& haplotypes, double& PiAll) {
  
//compute the Summary Stat PiAll at one given site
//i.e. the average number of pairwise differences between two individuals sampled from all populations
//I am using an abuse of notations here : haplotypes refer to only one given site

	uint nbPairs=0;
	
	for(uint i=0;i<(haplotypes.size()-1);i++){	
		for(uint j=(i+1);j<haplotypes.size();j++){
			 
	     	if (haplotypes[i]!=haplotypes[j]){  
               PiAll=PiAll+1;               
	     	}
	     	nbPairs++;
	     	           
		}

	}	
 	 
	PiAll=PiAll/nbPairs; 

}
 


void summaryStatPiBetween(vector<vector<int> >& haplotypes,  vector<uint>& idToSpecies, vector<double>& PiBetween) {
 
//compute the SummaryStat PiBetween, averaged over all sites
//i.e. the average number of pairwise differences between individuals from one species and
// all individuals from other species (it is like a contrast)


// PiBetween will contain the results for each species

	uint nbSpecies=PiBetween.size();
	//nbSpecies is the number of species (without counting the reticulation nodes) 
	vector<uint> nbPairs(nbSpecies,0);
	//nbPairs will give count the number of pairs studied for each species
 
	for(uint j=0;j<haplotypes.size();j++){	
			// j is one site

		for(uint k=0;k<(haplotypes[1].size()-1);k++){	
 			// k is one individual

			for(uint l=(k+1);l<haplotypes[1].size();l++){	
	 			// l is one individual

				if (idToSpecies[k]!=idToSpecies[l]){
 
					nbPairs[idToSpecies[k]]++;
					nbPairs[idToSpecies[l]]++;

					if (haplotypes[j][k]!=haplotypes[j][l]){
               		       
						PiBetween[idToSpecies[k]]=PiBetween[idToSpecies[k]]+1;
						PiBetween[idToSpecies[l]]=PiBetween[idToSpecies[l]]+1;
		     		}
		     	}		     	
		     }		
		}     
	}
	

// we compute the mean for each species

	for(uint id=0;id<nbSpecies;id++){	
		//id is the species id 
		PiBetween[id]=PiBetween[id]/nbPairs[id];
	}

}



void summaryStatPiWithin(vector<vector<int> >& haplotypes,  vector<uint>& idToSpecies, vector<double>& PiWithin) {
 
	//compute the Summary Stat PiWithin, averaged over all sites
	//i.e. the average number of pairwise differences between two individuals sampled within one given population

	//PiWithin will contain the results for each species

	uint nbSpecies=PiWithin.size();
	//nbSpecies is the number of species (without counting the reticulation nodes) 
	vector<uint> nbPairs(nbSpecies,0);
	//nbPairs will give the number of pairs studied for each species

 
	for(uint j=0;j<haplotypes.size();j++){	
			// j is one site

		for(uint k=0;k<(haplotypes[1].size()-1);k++){	
 			// k is one individual

			for(uint l=(k+1);l<haplotypes[1].size();l++){	
	 			// l is one individual

				if (idToSpecies[k]==idToSpecies[l]){

					nbPairs[idToSpecies[k]]++;

					if (haplotypes[j][k]!=haplotypes[j][l]){
               		 
	             		 PiWithin[idToSpecies[k]]++; 
	             		
		     		}

		     	}

			}

		}

	}
	

// we compute the mean for each species

	for(uint id=0;id<nbSpecies;id++){	
		//id is the species id  
		PiWithin[id]=PiWithin[id]/nbPairs[id];
		

	} 

}
 



void summaryStatLDAll(vector<vector<int> >& haplotypes, double& LD) {

// compute the summary stat LD, i.e.
// the average (squared) LD over consecutive sites, based on all individuals
// we use r2 as LD measure
	vector<double> ProdConsecutiveSites(haplotypes.size(),0);
	vector<double> ExpectedValSites(haplotypes.size(),0);
	vector<double> ExpectedValSquaredSites(haplotypes.size(),0);
 	vector<double> VarianceSites(haplotypes.size(),0);

 

	for(uint j=0;j<haplotypes.size()-1;j++){	
			// j is one site
 			for(uint k=0;k<haplotypes[1].size();k++){	
 				// k is one individual
				int myProd=haplotypes[j][k]*haplotypes[j+1][k];
				ProdConsecutiveSites[j]+=myProd;				 
			}
		ProdConsecutiveSites[j] = ProdConsecutiveSites[j]/haplotypes[1].size();
	}


	for(uint j=0;j<haplotypes.size();j++){	
			// j is one site
 			for(uint k=0;k<haplotypes[1].size();k++){
 			// k is one individual	
 
 				ExpectedValSites[j] += haplotypes[j][k];
 				ExpectedValSquaredSites[j] += haplotypes[j][k]*haplotypes[j][k];
 				 
 			}
 			ExpectedValSites[j] = ExpectedValSites[j]/haplotypes[1].size();
 			ExpectedValSquaredSites[j] = ExpectedValSquaredSites[j]/haplotypes[1].size();
 			VarianceSites[j]= ExpectedValSquaredSites[j] - (ExpectedValSites[j]*ExpectedValSites[j]);

 	}		


 	double Term1=0;
 	uint Cpteur=0;
	//compute the average LD over consecutive sites
	for(uint j=0;j<haplotypes.size()-1;j++){	
		Term1=(ProdConsecutiveSites[j]-ExpectedValSites[j]*ExpectedValSites[j+1]);
		   
		if ((VarianceSites[j]>0) && (VarianceSites[j+1]>0)){
		LD=LD + Term1*Term1/(VarianceSites[j]*VarianceSites[j+1]);
		Cpteur++;
		} else {
		 cerr<<"Issue with variance equal to zero\n"; 
		}


	} 

	LD = LD/Cpteur;
	ProdConsecutiveSites.clear(); 
	ExpectedValSites.clear(); 
	ExpectedValSquaredSites.clear(); 
	VarianceSites.clear(); 

}

 

////////////////////////////////////////////////////////////////////////////////////////////



void summaryStatLDWithin(vector<vector<int> >& haplotypes, vector<double>& LDWithin, vector<uint>& idToSpecies) {

// compute the summary stat LDWithin, i.e.
//compute the average LD over consecutive sites, within each species
//we use r2 as LD measure
 
	uint nbSpecies=LDWithin.size();

	vector<vector<double> > ProdConsecutiveSites(haplotypes.size(),vector<double>(nbSpecies,0));
	vector<vector<double> > ExpectedValSites(haplotypes.size(),vector<double>(nbSpecies,0));
	vector<vector<double> > ExpectedValSquaredSites(haplotypes.size(),vector<double>(nbSpecies,0));
 	vector<vector<double> > VarianceSites(haplotypes.size(),vector<double>(nbSpecies,0));
 	vector<uint> Cpteur(nbSpecies,0);
 
	for(uint j=0;j<haplotypes.size()-1;j++){	
			// j is one site

 			for(uint k=0;k<haplotypes[1].size();k++){	
 				// k is one individual
				//compute prodConsecutiveSites  site j and j+1				 
				int toAdd=haplotypes[j][k]*haplotypes[j+1][k];
				ProdConsecutiveSites[j][idToSpecies[k]]+=toAdd;				 			 
				Cpteur[idToSpecies[k]]++;			 
			}


			for(uint i=0;i<nbSpecies;i++){
				ProdConsecutiveSites[j][i] = ProdConsecutiveSites[j][i]/Cpteur[i];
				Cpteur[i]=0; 	
			}

	}

	for(uint j=0;j<haplotypes.size();j++){	
			// j is one site 
 			for(uint k=0;k<(haplotypes[1].size());k++){
 			// k is one individual	
 				ExpectedValSites[j][idToSpecies[k]] = ExpectedValSites[j][idToSpecies[k]] + haplotypes[j][k];
 				ExpectedValSquaredSites[j][idToSpecies[k]] = ExpectedValSquaredSites[j][idToSpecies[k]] + haplotypes[j][k]*haplotypes[j][k];
 				Cpteur[idToSpecies[k]]++;
 			}

 			for(uint i=0;i<nbSpecies;i++){
 				ExpectedValSites[j][i]= ExpectedValSites[j][i]/Cpteur[i];
 				ExpectedValSquaredSites[j][i] = ExpectedValSquaredSites[j][i]/Cpteur[i];
 				VarianceSites[j][i]= ExpectedValSquaredSites[j][i] - (ExpectedValSites[j][i]*ExpectedValSites[j][i]);
 				Cpteur[i]=0; 
 			}

 	}		



 	double Term1=0;
	//compute the average over consecutive r2
	for(uint i=0;i<nbSpecies;i++){

		Cpteur[i]=0; 		
		for(uint j=0;j<haplotypes.size()-1;j++){	
			// j is one site
			if ((VarianceSites[j][i]>0) && (VarianceSites[j+1][i]>0)){
				Term1=(ProdConsecutiveSites[j][i]-ExpectedValSites[j][i]*ExpectedValSites[j+1][i]);
				LDWithin[i]=LDWithin[i] + Term1*Term1/(VarianceSites[j][i]*VarianceSites[j+1][i]);
				Cpteur[i]++;
			}
		}
 
		LDWithin[i] = LDWithin[i]/Cpteur[i];  

	}
 

}
 

uint giveIndices(uint& speciesOfInterest, const vector<uint>& sampleSizes){
// for a given species, this function gives the indices of the individuals that belong to that species
//recall that in order this code to work properly, reticulation nodes must be mentioned 
// after species name in the input file

	uint firstIndSpeciesOfInterest=0;
	uint i=0;
	while (i<speciesOfInterest){
		firstIndSpeciesOfInterest+=sampleSizes[i];
		i++;
	}

  	return firstIndSpeciesOfInterest;


}
 
 
uint SpeciesToFirstId(uint& speciesOfInterest, vector<uint>& idToSpecies){
	// for a given species, this function gives the indices of the first individual that belong to that species
	//recall that in order this code to work properly, reticulation nodes must be mentioned 
	// after species name in the input file
 
	uint nbInd=idToSpecies.size();
	uint firstId=0;
	
	for(uint i=0;i<nbInd;i++){

		if (idToSpecies[i]==speciesOfInterest){ 
			firstId=i;
			break;
			}

	}

	return firstId;

} 

 
void vectSpeciesToFirstId(vector<uint>& allSpeciesToFirstId, vector<uint>& idToSpecies){

	uint nbInd=idToSpecies.size();
	//allSpeciesToFirstId.size() is the number of species

	for(uint j=0;j<allSpeciesToFirstId.size();j++){
		// j is the current speciesOfInterest	
		for(uint i=0;i<nbInd;i++){

			if (idToSpecies[i]==j){
				allSpeciesToFirstId[j]=i;
				break;
				}

		}

	}	
} 


//////////////////////////////////////////////////////  
 

void summaryStatDFoil(vector<double>& FoilAndCousins, vector<vector<int> >& haplotypes, const vector<uint>& sampleSizes, const vector<uint>& firstIndSpeciesFoil, const vector<uint>& idSpeciesFoil) {
 
//we compute the summary statistics linked to DFoil 

int Pattern01011=0;
int Pattern00011=0;
int Pattern10101=0;
int Pattern11101=0;
int Pattern01101=0;
//int Pattern00101=0;
int Pattern01100=0;
int Pattern11100=0;
int Pattern10100=0;
int Pattern01000=0;
int Pattern10010=0;
int Pattern10110=0; 
int Pattern01010=0;
int Pattern01110=0; 
int Pattern10000=0;
int Pattern00010=0;
int Pattern11010=0;
int Pattern00100=0;
int Pattern11001=0;


for(uint s=0;s<haplotypes.size();s++){	
			// s is one site
 
	for(uint i=firstIndSpeciesFoil[0];i<firstIndSpeciesFoil[0]+sampleSizes[idSpeciesFoil[0]];i++){
		//i ind of idSpeciesFoil[0]
 

		for(uint j=firstIndSpeciesFoil[1];j<firstIndSpeciesFoil[1]+sampleSizes[idSpeciesFoil[1]];j++){
		//j ind of idSpeciesFoil[1]
		
 		
 			for(uint k=firstIndSpeciesFoil[2];k<firstIndSpeciesFoil[2]+sampleSizes[idSpeciesFoil[2]];k++){
 			//k ind of idSpeciesFoil[2]

				for(uint m=firstIndSpeciesFoil[3];m<firstIndSpeciesFoil[3]+sampleSizes[idSpeciesFoil[3]];m++){
				//m ind of idSpeciesFoil[3]


					for(uint q=firstIndSpeciesFoil[4];q<firstIndSpeciesFoil[4]+sampleSizes[idSpeciesFoil[4]];q++){
					//q ind of idSpeciesFoil[4]



					if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==1) && (haplotypes[s][q]==1))
						{
							Pattern01011++;
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==1) && (haplotypes[s][q]==1))						
						{
							Pattern00011++;
					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==1))
						{
							Pattern10101++;
		
					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==1))
						{
							Pattern11101++;
							
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==1))
						{
							Pattern01101++;
 
 
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==-1))
						{
							Pattern01100++;

					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==-1))
						{
							Pattern11100++;
					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==1) && (haplotypes[s][q]==-1))
						{
							Pattern10010++;
					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==-1))
						{
							Pattern10100++;
					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==1) && (haplotypes[s][q]==-1))
						{
							Pattern10110++;
					
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==-1))
						{
							Pattern01000++;
					
					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==1) && (haplotypes[s][q]==-1))
						{
							Pattern10110++;
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==-1))
						{
							Pattern01100++;
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==-1))
						{
							Pattern01100++;
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==-1))
						{
							Pattern01000++;
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==1) && (haplotypes[s][q]==-1))
						{
							Pattern01010++;
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==1) && (haplotypes[s][q]==-1))
						{
							Pattern01110++;
					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==-1))
						{
							Pattern10100++;
					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==-1))
						{
							Pattern10000++;
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==1) && (haplotypes[s][q]==-1))
						{
							Pattern00010++;
					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==1) && (haplotypes[s][q]==-1))
						{
							
							Pattern11010++;
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==-1))
						{

							Pattern00100++;
					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==1))
						{

							Pattern11001++;

					}


					}//end q

				}//end m

			}//end k
		}//end j

   } //end i
}//end s


uint NumFO=0;
uint DenomFO=0;
double DFO=0;


uint NumIL=0;
uint DenomIL=0;
double DIL=0;


uint NumFI=0;
uint DenomFI=0;
double DFI=0;


uint NumOL=0;
uint DenomOL=0;
double DOL=0;



NumIL=Pattern01100+Pattern11100+Pattern10010+Pattern00010-(Pattern01010+Pattern11010+Pattern10100+Pattern00100);

DenomIL=Pattern01100+Pattern11100+Pattern10010+Pattern00010+(Pattern01010+Pattern11010+Pattern10100+Pattern00100);

DIL=NumIL/double(DenomIL);


NumFO=Pattern10100+Pattern11100+Pattern01010+Pattern00010-(Pattern10010+Pattern11010+Pattern01100+Pattern00100);

DenomFO=Pattern10100+Pattern11100+Pattern01010+Pattern00010+(Pattern10010+Pattern11010+Pattern01100+Pattern00100);

DFO=NumFO/double(DenomFO);


NumFI=Pattern10100+Pattern10110+Pattern01010+Pattern01000-(Pattern01100+Pattern01110+Pattern10010+Pattern10000);

DenomFI=Pattern10100+Pattern10110+Pattern01010+Pattern01000+(Pattern01100+Pattern01110+Pattern10010+Pattern10000);

DFI=NumFI/double(DenomFI);


NumOL=Pattern10010+Pattern10110+Pattern01100+Pattern01000-(Pattern01010+Pattern01110+Pattern10100+Pattern10000);

DenomOL=Pattern10010+Pattern10110+Pattern01100+Pattern01000+(Pattern01010+Pattern01110+Pattern10100+Pattern10000);

DOL=NumOL/double(DenomOL);
 

FoilAndCousins[0]=DFO;
FoilAndCousins[1]=DIL;
FoilAndCousins[2]=DFI;
FoilAndCousins[3]=DOL;


}

/////////////////////////////////////////////////////////////////////////////////////////


void summaryStatDFoilSampleVarieties(vector<double>& FoilAndCousins, vector<vector<int> >& haplotypes, const vector<uint>& sampleSizes, const vector<uint>& firstIndSpeciesFoil, const vector<uint>& idSpeciesFoil, int nbSets) {
 
//Same function as summaryStatDFoil but we sample varieties

int Pattern01011=0;
int Pattern00011=0;
int Pattern10101=0;
int Pattern11101=0;
int Pattern01101=0;
//int Pattern00101=0;
int Pattern01100=0;
int Pattern11100=0;
int Pattern10100=0;
int Pattern01000=0;
int Pattern10010=0;
int Pattern10110=0; 
int Pattern01010=0;
int Pattern01110=0; 
int Pattern10000=0;
int Pattern00010=0;
int Pattern11010=0;
int Pattern00100=0;
int Pattern11001=0;
 

 

for(uint idSet=0;idSet<nbSets;idSet++){	
	// idSet is the id of a set of 4 varieties belonging to different species
 
 	  
 	uint i=random_num(sampleSizes[idSpeciesFoil[0]]) + firstIndSpeciesFoil[0];
 
 	uint j=random_num(sampleSizes[idSpeciesFoil[1]]) + firstIndSpeciesFoil[1];
 	//j ind of idSpeciesFoil[1]

 	uint k=random_num(sampleSizes[idSpeciesFoil[2]]) + firstIndSpeciesFoil[2];
 	//k ind of idSpeciesFoil[2]

 	uint m=random_num(sampleSizes[idSpeciesFoil[3]]) + firstIndSpeciesFoil[3];
 	//m ind of idSpeciesFoil[3]
 
 	uint q=random_num(sampleSizes[idSpeciesFoil[4]]) + firstIndSpeciesFoil[4];
 	//q ind of idSpeciesFoil[4]

  

 				for(uint s=0;s<haplotypes.size();s++){	
					// s is one site

					if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==1) && (haplotypes[s][q]==1))
						{
							Pattern01011++;
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==1) && (haplotypes[s][q]==1))						
						{
							Pattern00011++;
					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==1))
						{
							Pattern10101++;
		
					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==1))
						{
							Pattern11101++;
							
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==1))
						{
							Pattern01101++;

 
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==-1))
						{
							Pattern01100++;

					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==-1))
						{
							Pattern11100++;
					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==1) && (haplotypes[s][q]==-1))
						{
							Pattern10010++;
					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==-1))
						{
							Pattern10100++;
					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==1) && (haplotypes[s][q]==-1))
						{
							Pattern10110++;
					
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==-1))
						{
							Pattern01000++;
					
					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==1) && (haplotypes[s][q]==-1))
						{
							Pattern10110++;
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==-1))
						{
							Pattern01100++;
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==-1))
						{
							Pattern01100++;
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==-1))
						{
							Pattern01000++;
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==1) && (haplotypes[s][q]==-1))
						{
							Pattern01010++;
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==1) && (haplotypes[s][q]==-1))
						{
							Pattern01110++;
					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==-1))
						{
							Pattern10100++;
					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==-1))
						{
							Pattern10000++;
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==1) && (haplotypes[s][q]==-1))
						{
							Pattern00010++;
					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==1) && (haplotypes[s][q]==-1))
						{
							
							Pattern11010++;
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==-1))
						{

							Pattern00100++;
					}else if ((haplotypes[s][i]==1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==-1) && (haplotypes[s][q]==1))
						{

							Pattern11001++;

					}

				}//end s

}//end idSet


uint NumFO=0;
uint DenomFO=0;
double DFO=0;


uint NumIL=0;
uint DenomIL=0;
double DIL=0;


uint NumFI=0;
uint DenomFI=0;
double DFI=0;


uint NumOL=0;
uint DenomOL=0;
double DOL=0;



NumIL=Pattern01100+Pattern11100+Pattern10010+Pattern00010-(Pattern01010+Pattern11010+Pattern10100+Pattern00100);

DenomIL=Pattern01100+Pattern11100+Pattern10010+Pattern00010+(Pattern01010+Pattern11010+Pattern10100+Pattern00100);

DIL=NumIL/double(DenomIL);


NumFO=Pattern10100+Pattern11100+Pattern01010+Pattern00010-(Pattern10010+Pattern11010+Pattern01100+Pattern00100);

DenomFO=Pattern10100+Pattern11100+Pattern01010+Pattern00010+(Pattern10010+Pattern11010+Pattern01100+Pattern00100);

DFO=NumFO/double(DenomFO);


NumFI=Pattern10100+Pattern10110+Pattern01010+Pattern01000-(Pattern01100+Pattern01110+Pattern10010+Pattern10000);

DenomFI=Pattern10100+Pattern10110+Pattern01010+Pattern01000+(Pattern01100+Pattern01110+Pattern10010+Pattern10000);

DFI=NumFI/double(DenomFI);


NumOL=Pattern10010+Pattern10110+Pattern01100+Pattern01000-(Pattern01010+Pattern01110+Pattern10100+Pattern10000);

DenomOL=Pattern10010+Pattern10110+Pattern01100+Pattern01000+(Pattern01010+Pattern01110+Pattern10100+Pattern10000);

DOL=NumOL/double(DenomOL);
 

FoilAndCousins[0]=DFO;
FoilAndCousins[1]=DIL;
FoilAndCousins[2]=DFI;
FoilAndCousins[3]=DOL;


} 



void summaryStatPatterson(vector<double>& ABBAAndCousins, vector<vector<int> >& haplotypes, const vector<uint>& sampleSizes, const vector<uint>& firstIndSpeciesABBA, const vector<uint>& idSpeciesABBA) {
 
	 // we compute summary stat based on the 2 following papers 

	// Blishak et al, Syst Biol 2018
	// "HyDe: A Python Package for Genome-Scale Hybridization Detection", Syst Biol 2018"
	
	// and on the paper 
	// Chifman and Kubatko,  BMC Evol Biol 2019
	// "An invariants-based method for efficient identification of hybrid species
	// from large-scale genomic data" 
	 
	// Reminder : 
	// True species are mentioned before reticulation nodes in the input file
	// this way, for each haplotype, we can obtain easily its species

	//idSpeciesABBA refers to the 4 species we are studying here
	//firstIndSpeciesABBA refers to the indices for the individuals
	//belonging to the 4 species of interest 
	// the first species refers to the outgroup and the third species will be the hybrid


	//output
	// we compute 11 summary statistics that will be contained in the vector ABBAAndCousins.
	// the different components are the followings :
	//DStat : equation (1)  of Blishak, Syst Biol 2018 
	//RatioF1F2 : equation (2)  of Blishak, Syst Biol 2018 
	//RatioF1SumF1F2 : equation (3)  of Blishak, Syst Biol 2018 

	// SigmaF2Square : Equation (10) of Kubatko and Chifman 
	// SigmaF1Square :  Equation (9) of Kubatko and Chifman 
	// SigmaF1F2: just above equation (11) of Kubatko and Chifman
	// HillTestF1F2 :  Equation (13) of Kubatko and Chifman for performing the test
 	// SigmaF3Square : same as before but for f3 and f4
	// SigmaF4Square 
	// SigmaF3F4 
	// HillTestF3F4 
 
	//Patterns for f1 and f2
	uint Pattern0110=0;
	uint Pattern0101=0;
	uint Pattern0011=0;

	//Patterns for f3 and f4
	uint Pattern0001=0;
	uint Pattern0010=0;
	uint Pattern0100=0;
 
	uint nbCount=0;
	double DStat=0;
	double RatioF1F2=0; 
	double RatioF1SumF1F2=0;

	double SigmaF2Square=0;  
	double SigmaF1Square=0;

	double SigmaF1F2=0;
	double HillTestF1F2=0; 

	// for f3 and f4
	double HillTestF3F4=0;
	double RatioF3F4=0;
	double RatioF3SumF3F4=0;
	double SigmaF3F4=0;
	double SigmaF4Square=0;
	double SigmaF3Square=0;


for(uint s=0;s<haplotypes.size();s++){	
			// s is one site 
	for(uint i=firstIndSpeciesABBA[0];i<firstIndSpeciesABBA[0]+sampleSizes[idSpeciesABBA[0]];i++){
		//i ind of idSpeciesABBA[0] 
		for(uint j=firstIndSpeciesABBA[1];j<firstIndSpeciesABBA[1]+sampleSizes[idSpeciesABBA[1]];j++){
		//j ind of idSpeciesABBA[1] 
 			for(uint k=firstIndSpeciesABBA[2];k<firstIndSpeciesABBA[2]+sampleSizes[idSpeciesABBA[2]];k++){
 			//k ind of idSpeciesABBA[2] 
				for(uint m=firstIndSpeciesABBA[3];m<firstIndSpeciesABBA[3]+sampleSizes[idSpeciesABBA[3]];m++){
				//m ind of idSpeciesABBA[3] 
					nbCount++;

					if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1))
						{
							Pattern0110++;
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==1))						
						{
							Pattern0101++;
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==1))
						{
							Pattern0011++;
		
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==1))
						{
							Pattern0001++;
							
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1))
						{
							Pattern0010++;
						
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==-1))
						{
							Pattern0100++;

						}


				}// end m

			}//end k


 		} //end j

	} //end i

}// end s

	//Mean over Patterns for f1 and f2
	double Pattern0110Mean=double(Pattern0110)/nbCount;
	double Pattern0101Mean=double(Pattern0101)/nbCount;
	double Pattern0011Mean=double(Pattern0011)/nbCount;

	//Patterns for f3 and f4
	double Pattern0001Mean=double(Pattern0001)/nbCount;
	double Pattern0010Mean=double(Pattern0010)/nbCount;
	double Pattern0100Mean=double(Pattern0100)/nbCount;

	//paper Blishak 2018, Hyde  
	// equation (1) 
 
	DStat=(Pattern0110Mean-Pattern0101Mean)/(Pattern0110Mean+Pattern0101Mean);
 
	// equation (2) 
	RatioF1F2=(Pattern0011Mean-Pattern0101Mean)/(Pattern0110Mean-Pattern0101Mean);

	// equation (3) 
	RatioF1SumF1F2=(Pattern0011Mean-Pattern0101Mean)/(Pattern0110Mean-2*Pattern0101Mean+Pattern0011Mean);
	 
	//Note that I am using RatioF1SumF1F2 and not  GammaHat.
	// Indeed, in my model, I consider ony two bases (A or T, ie 1 or 0). It is not the model with
	// 4 bases  A C T G 
 	
	ABBAAndCousins[0]=DStat;
	ABBAAndCousins[1]=RatioF1F2;
	ABBAAndCousins[2]=RatioF1SumF1F2;

	//end of  Blishak paper

	// Paper Chifman and Kubatko now
	// Let us consider their notations
	//Let us compute the HillTest based on F1F2
 
	// Equation (10) of Kubatko and Chifman 
	SigmaF2Square = Pattern0110Mean*(1-Pattern0110Mean)/nbCount + Pattern0101Mean*(1-Pattern0101Mean)/nbCount + 2*Pattern0110Mean*Pattern0101Mean/nbCount;

 	// Equation (9) of Kubatko and Chifman 
	SigmaF1Square = Pattern0011Mean*(1-Pattern0011Mean)/nbCount + Pattern0101Mean*(1-Pattern0101Mean)/nbCount + 2*Pattern0011Mean*Pattern0101Mean/nbCount;

	//Just above equation (11) of Kubatko and Chifman
	SigmaF1F2 = -Pattern0011Mean*Pattern0110Mean/nbCount + Pattern0011Mean*Pattern0101Mean/nbCount + Pattern0110Mean*Pattern0101Mean/nbCount + Pattern0101Mean*(1-Pattern0101Mean)/nbCount;
	
	// Equation (13) of Kubatko and Chifman for performing the test (see their paragraph below their Equation 13)
	HillTestF1F2 = (Pattern0011Mean-Pattern0101Mean) / sqrt(SigmaF2Square*RatioF1F2*RatioF1F2 - 2*SigmaF1F2*RatioF1F2 + SigmaF1Square);
 
	ABBAAndCousins[3]=SigmaF1Square;
	ABBAAndCousins[4]=SigmaF2Square;
	ABBAAndCousins[5]=SigmaF1F2;
	ABBAAndCousins[6]=HillTestF1F2; 
 
	SigmaF3Square=  Pattern0100Mean*(1-Pattern0100Mean)/nbCount + Pattern0010Mean*(1-Pattern0010Mean)/nbCount + 2*Pattern0100Mean*Pattern0010Mean/nbCount;	  

	SigmaF4Square=  Pattern0001Mean*(1-Pattern0001Mean)/nbCount + Pattern0010Mean*(1-Pattern0010Mean)/nbCount + 2*Pattern0001Mean*Pattern0010Mean/nbCount;
 
	SigmaF3F4= -Pattern0100Mean*Pattern0001Mean/nbCount + Pattern0100Mean*Pattern0010Mean/nbCount + Pattern0001Mean*Pattern0010Mean/nbCount + Pattern0010Mean*(1-Pattern0010Mean)/nbCount;

	RatioF3F4=(Pattern0100Mean-Pattern0010Mean)/(Pattern0001Mean-Pattern0010Mean);

	RatioF3SumF3F4=(Pattern0100Mean-Pattern0010Mean)/(Pattern0100Mean-2*Pattern0010Mean+Pattern0001Mean);
	

	HillTestF3F4 = (Pattern0100Mean-Pattern0010Mean) / sqrt(SigmaF4Square*RatioF3F4*RatioF3F4 - 2*SigmaF3F4*RatioF3F4 + SigmaF3Square);

	ABBAAndCousins[7]=RatioF3F4;
	ABBAAndCousins[8]=RatioF3SumF3F4;
	ABBAAndCousins[9]=SigmaF3Square;
	ABBAAndCousins[10]=SigmaF4Square;
	ABBAAndCousins[11]=SigmaF3F4;
	ABBAAndCousins[12]=HillTestF3F4;

 
}

 
void summaryStatPattersonSampleVarieties(vector<double>& ABBAAndCousins, vector<vector<int> >& haplotypes, const vector<uint>& sampleSizes, const vector<uint>& firstIndSpeciesABBA, const vector<uint>& idSpeciesABBA, int nbSets) {
  
	//Patterns for f1 and f2
	uint Pattern0110=0;
	uint Pattern0101=0;
	uint Pattern0011=0;

	//Patterns for f3 and f4
	uint Pattern0001=0;
	uint Pattern0010=0;
	uint Pattern0100=0;
	uint nbCount=0;
	double DStat=0;
	double RatioF1F2=0; 
	double RatioF1SumF1F2=0;


	double SigmaF2Square=0;  
	double SigmaF1Square=0;

	double SigmaF1F2=0;
	double HillTestF1F2=0; 

	// for f3 and f4
	double HillTestF3F4=0;
	double RatioF3F4=0;
	double RatioF3SumF3F4=0;
	double SigmaF3F4=0;
	double SigmaF4Square=0;
	double SigmaF3Square=0;
	//
 


for(uint q=0;q<nbSets;q++){	
			// q is the id of a set of 4 varieties belonging to different species
 	 
 	uint i=random_num(sampleSizes[idSpeciesABBA[0]]) + firstIndSpeciesABBA[0];
 	//i ind of idSpeciesABBA[0]
 
 	uint j=random_num(sampleSizes[idSpeciesABBA[1]]) + firstIndSpeciesABBA[1];
 	//j ind of idSpeciesABBA[1]
 
 	uint k=random_num(sampleSizes[idSpeciesABBA[2]]) + firstIndSpeciesABBA[2];
 	//k ind of idSpeciesABBA[2]
 
 	uint m=random_num(sampleSizes[idSpeciesABBA[3]]) + firstIndSpeciesABBA[3];
 	//m ind of idSpeciesABBA[3]
 
 				for(uint s=0;s<haplotypes.size();s++){	
					// s is one site
 
					nbCount++;

					if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1))
						{
							Pattern0110++;
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==1))						
						{
							Pattern0101++;
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==1))
						{
							Pattern0011++;
		
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==1))
						{
							Pattern0001++;
							
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==-1) && (haplotypes[s][k]==1) && (haplotypes[s][m]==-1))
						{
							Pattern0010++;
						
					}else if ((haplotypes[s][i]==-1) && (haplotypes[s][j]==1) && (haplotypes[s][k]==-1) && (haplotypes[s][m]==-1))
						{
							Pattern0100++;

						}
 

				}// end s

}// end q
 
	//Mean over Patterns for f1 and f2
	double Pattern0110Mean=double(Pattern0110)/nbCount;
	double Pattern0101Mean=double(Pattern0101)/nbCount;
	double Pattern0011Mean=double(Pattern0011)/nbCount;

	//Patterns for f3 and f4
	double Pattern0001Mean=double(Pattern0001)/nbCount;
	double Pattern0010Mean=double(Pattern0010)/nbCount;
	double Pattern0100Mean=double(Pattern0100)/nbCount;

	//paper Blishak 2018, Hyde  
	// equation (1) 
 
	DStat=(Pattern0110Mean-Pattern0101Mean)/(Pattern0110Mean+Pattern0101Mean);
 
	// equation (2) 
	RatioF1F2=(Pattern0011Mean-Pattern0101Mean)/(Pattern0110Mean-Pattern0101Mean);

	// equation (3) 
	RatioF1SumF1F2=(Pattern0011Mean-Pattern0101Mean)/(Pattern0110Mean-2*Pattern0101Mean+Pattern0011Mean);
	 
	//Note that I am using RatioF1SumF1F2 and not  GammaHat.
	// Indeed, in our model, we consider ony two bases (A or T, ie 1 or 0). It is not the model with
	// 4 bases  A C T G 
 	
	ABBAAndCousins[0]=DStat;
	ABBAAndCousins[1]=RatioF1F2;
	ABBAAndCousins[2]=RatioF1SumF1F2;

	//end of  Blishak paper

	// Paper Chifman and Kubatko now
	// Let us use their notations
	// Let us compute the HillTest based on F1F2
 
	// Equation (10) of Kubatko and Chifman 
	SigmaF2Square = Pattern0110Mean*(1-Pattern0110Mean)/nbCount + Pattern0101Mean*(1-Pattern0101Mean)/nbCount + 2*Pattern0110Mean*Pattern0101Mean/nbCount;

 	// Equation (9) of Kubatko and Chifman 
	SigmaF1Square = Pattern0011Mean*(1-Pattern0011Mean)/nbCount + Pattern0101Mean*(1-Pattern0101Mean)/nbCount + 2*Pattern0011Mean*Pattern0101Mean/nbCount;

	//Just above equation (11) of Kubatko and Chifman
	SigmaF1F2 = -Pattern0011Mean*Pattern0110Mean/nbCount + Pattern0011Mean*Pattern0101Mean/nbCount + Pattern0110Mean*Pattern0101Mean/nbCount + Pattern0101Mean*(1-Pattern0101Mean)/nbCount;
	
	// Equation (13) of Kubatko and Chifman for performing the test (see their paragraph below their Equation 13)
	HillTestF1F2 = (Pattern0011Mean-Pattern0101Mean) / sqrt(SigmaF2Square*RatioF1F2*RatioF1F2 - 2*SigmaF1F2*RatioF1F2 + SigmaF1Square);
 
	ABBAAndCousins[3]=SigmaF1Square;
	ABBAAndCousins[4]=SigmaF2Square;
	ABBAAndCousins[5]=SigmaF1F2;
	ABBAAndCousins[6]=HillTestF1F2;

	// Now summary statistics based on f3 and f4 ....
 
	SigmaF3Square=  Pattern0100Mean*(1-Pattern0100Mean)/nbCount + Pattern0010Mean*(1-Pattern0010Mean)/nbCount + 2*Pattern0100Mean*Pattern0010Mean/nbCount;
	  
	SigmaF4Square=  Pattern0001Mean*(1-Pattern0001Mean)/nbCount + Pattern0010Mean*(1-Pattern0010Mean)/nbCount + 2*Pattern0001Mean*Pattern0010Mean/nbCount;
 
	SigmaF3F4= -Pattern0100Mean*Pattern0001Mean/nbCount + Pattern0100Mean*Pattern0010Mean/nbCount + Pattern0001Mean*Pattern0010Mean/nbCount + Pattern0010Mean*(1-Pattern0010Mean)/nbCount;

	RatioF3F4=(Pattern0100Mean-Pattern0010Mean)/(Pattern0001Mean-Pattern0010Mean);

	RatioF3SumF3F4=(Pattern0100Mean-Pattern0010Mean)/(Pattern0100Mean-2*Pattern0010Mean+Pattern0001Mean);
	
	HillTestF3F4 = (Pattern0100Mean-Pattern0010Mean) / sqrt(SigmaF4Square*RatioF3F4*RatioF3F4 - 2*SigmaF3F4*RatioF3F4 + SigmaF3Square);

	ABBAAndCousins[7]=RatioF3F4;
	ABBAAndCousins[8]=RatioF3SumF3F4;
	ABBAAndCousins[9]=SigmaF3Square;
	ABBAAndCousins[10]=SigmaF4Square;
	ABBAAndCousins[11]=SigmaF3F4;
	ABBAAndCousins[12]=HillTestF3F4;

}
 

void simulateMultipleSitesSingleSimulation(default_random_engine  &generator, ostream& os1, phylo<basic_newick>& tree, double u, double v, bool priorOnUAndV, double tolLevelOnU, bool specificInHeritanceProbPrior, double tolLevelInHeritanceProbPrior, bool noSpecificTheta, double averageTheta, const vector<uint>& sampleSizes, int nSites, int nbSets4Var, int nbSets5Var, bool rejectConstant, bool onlyRootMutation, bool hasDominantMarkers, vector<vector<uint> >& redCounts, vector<vector<int> >& haplotypes, vector<uint>& idToSpecies, bool outputTrees,const vector<int>&  retic_id, const vector<double>&  retic_proba, uint nbSpecies, int iTree) {
	
	//iTree refers to the id of the Network in the input file,
	// e.g. iTree=0 refers to the first network in the input file
	typedef phylo<simNodeData>::iterator S_ITER;
	list<phylo<simNodeData>::iterator > myListNodesNetwork; 
	
	redCounts.resize(nSites);
	haplotypes.resize(nSites);

	//BE CAREFUL, I only deal with prior for u and v here, other prior will be handled in
	//initialiseSimTreeNetworkWithParamFromPriors
 
	double urand,vrand;

	if (priorOnUAndV){		 
		urand=randu(fmax(0,u-tolLevelOnU),u+tolLevelOnU);
		vrand=urand/(2*urand-1); 
	} else {		 
		urand=u;
		vrand=v;
	}
  

	//double rate = 2.0*u*v/(u+v);
	double rate = 1;  
	// BE CAREFUL : I set the rate to one since I want to work as in SnappNet 

	// Network initialization and also setting parameter values from priors
	phylo<simNodeData> simTree = initialiseSimTreeNetworkWithParamFromPriors(generator,tree,rate,retic_id,retic_proba,myListNodesNetwork,specificInHeritanceProbPrior,tolLevelInHeritanceProbPrior,noSpecificTheta,averageTheta);	
	 
	for (uint j = 0; j < 100; j++) {		
	//Change network branch lengths according to a Prior 
	nodeBudger(generator,myListNodesNetwork);
	}
 
	double numberAttempts;
	double numberAttemptsTotal;
	numberAttemptsTotal = 0;
	numberAttempts = 0; 

	uint i=0;

	while(i<nSites) {
 
	 	phylo<geneTreeNode> geneTree = simulateSingleSiteAndKeepGeneTree(simTree, urand, vrand, sampleSizes, redCounts[i], haplotypes[i], idToSpecies, rejectConstant, onlyRootMutation, hasDominantMarkers,numberAttempts,outputTrees,i+1,myListNodesNetwork);	 	
	 	 
	 	numberAttemptsTotal+=numberAttempts;
	 	i++;
  
		geneTree.clear();

	}

	vector<int> sumHaplo;

	sumHaplo.resize(haplotypes[1].size());
	std::fill(sumHaplo.begin(),sumHaplo.end(),0); 
	double moyHaplo=0;
	uint sumAllHaplo=0; 
 
	for(uint i=0;i<haplotypes[1].size();i++){	
		 
		for(int j=0;j<nSites;j++) {  	    	

	    	if (haplotypes[j][i]==1){
	    	sumHaplo[i]=sumHaplo[i]+haplotypes[j][i];
	    	} 

		}	
	 
		moyHaplo=double(sumHaplo[i])/nSites; 	
		sumAllHaplo=sumAllHaplo+sumHaplo[i];
 

	}
 

// Let us compute summary statistics

//First Summary Stat : PiAll 
//i.e. the average number of pairwise differences between two individuals sampled 
//from all species at a given site

	std::vector<double> PiAll(nSites,0);

	double sumPiAll=0;

	for(int j=0;j<nSites;j++) {  	 	    	
		summaryStatPiAll(haplotypes[j],PiAll[j]);
		sumPiAll=sumPiAll+PiAll[j];
	}
 

//write the summary stat in the file, we take the average over all sites 
	os1<<iTree<<" "<<sumPiAll/nSites<<" ";
// iTree refers to the index of the network in the input file (first network, index 0 ...)
 
 
//Second Summary Stat : PiWithin
//i.e. the average number of pairwise differences between two individuals sampled within 
//one given species (averaged over all sites)
 
	// nbSpecies is the true number of species, ie without the reticulations !!!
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
// I first need to compute a vector SpeciesToFirstId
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
					// I consider 625 sets of 4 varieties, cf. 625 is the last parameter below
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

	// Note that we are considering only one given order for the 5 species, ie only 
	// one quintet (cf the loops below)
	 

	for(uint z=0;z<(nbSpecies-4);z++){	
    	for(uint i=(z+1);i<(nbSpecies-3);i++){	
    		for(uint k=(i+1);k<(nbSpecies-2);k++){	
    			for(uint m=(k+1);m<(nbSpecies-1);m++){	
    				for(uint q=(m+1);q<(nbSpecies);q++){	

    				// We are considering species z, i, k, m and q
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
 
	phylo<simNodeData>::iterator TrueReticulate;

	// First we remove reticulation nodes
	std::list<phylo<simNodeData>::iterator >::iterator it=myListNodesNetwork.begin();

	for(int i=0; i< myListNodesNetwork.size(); i++){
	  	 
	  if ((*it).reticulate_node()){
	    // it is a reticulation node and not a leaf 
	    TrueReticulate=*it;
	    simTree.Remove_Reticulate_Node(TrueReticulate);	   
	  } 
	   advance(it,1);
	}
	// we have now removed reticulation nodes
	myListNodesNetwork.clear();

	// we can now erase the tree safetly since it is not a network anymore
    simTree.clear();  

		
}











