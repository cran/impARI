//#include <Rcpp.h>
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <vector>
#include <string>
//to incldue pbeta in C++
#include <functional>
#include <unordered_set>
#include <queue>
#include <boost/math/distributions/beta.hpp>

using namespace arma;
using namespace Rcpp;


// [[Rcpp::depends(RcppArmadillo)]]
// 
double lamC(double p, int rank, const std::string& family, int delta, int msize = 0) {
  std::vector<std::string> family_set = {"simes", "aorc", "beta", "higher.criticism", "numerical"};
  
  std::string family_lower = family;
  std::transform(family_lower.begin(), family_lower.end(), family_lower.begin(), ::tolower);
  auto it = std::find(family_set.begin(), family_set.end(), family_lower);
  if (it == family_set.end()) {
    throw std::invalid_argument("Invalid family argument");
  }
  
  double result;
  
  if (family_lower == "simes") {
    result = p/(rank-delta);
  } else if (family_lower == "beta") {
    boost::math::beta_distribution<double> beta_dist(rank, msize+1-rank);
    result = boost::math::cdf(beta_dist, p);
  } else if (family_lower == "aorc") {
    result = p* (msize - rank) / ((rank - delta) * (1 - p));
  } else if (family_lower == "higher.criticism") {
    const double pm = p * msize;
    const double num = (pm - rank) * (pm - rank);
    const double denom = (p - p * p) * msize;
    result = std::sqrt(num / denom);
  } else if (family_lower == "numerical") {
    result = 1e-12;
  } else {
    throw std::runtime_error("Failed to calculate lambda");
  }
  
  return result;
}

// 

double idxC(double p, double lam, const std::string& family, int delta, int msize = 0) {
  std::vector<std::string> family_set = {"simes", "aorc", "beta", "higher.criticism", "numerical"};
  std::string family_lower = family;
  std::transform(family_lower.begin(), family_lower.end(), family_lower.begin(), ::tolower);
  
  auto it = std::find(family_set.begin(), family_set.end(), family_lower);
  if (it == family_set.end()) {
    //std::cerr << "Invalid family: " << family << std::endl;
    return -1;
  }
  
  double index_value;
  
  if (family_lower == "simes") {
    index_value = p / lam + delta;
  } else if (family_lower == "beta") {
    index_value = 1.0;
  } else if (family_lower == "aorc") {
    index_value = (p * msize + lam * delta * (1 - p)) / (lam * (1 - p) + p);
  } else if (family_lower == "higher.criticism") {
    double index1 = lam * std::sqrt((p - p * p) * msize) + p * msize;
    double index2 = p * msize - lam * std::sqrt((p - p * p) * msize);
    index_value = std::max(index1, index2);
  } else if (family_lower == "numerical") {
    index_value = 1.0;
  } else {
    throw std::runtime_error("Failed to find new index");
  }
  
  return index_value;
}

// 

std::vector<double> criticalvaluesC(const std::vector<int> &pvalues, double lambda, 
                                    const std::string& family, double delta) {
  std::string family_lower = family;
  std::transform(family_lower.begin(), family_lower.end(), family_lower.begin(), ::tolower);
  
  int ssize = static_cast<int>(pvalues.size());
  std::vector<double> cv(ssize, 0.0);
  
  if(delta >= ssize) return cv;
  
  if (family_lower == "simes") {
    for (int x = 1; x <= ssize; x++) {
      cv[x-1] = (x - delta) * lambda;
    }
  }
  else if (family_lower == "beta") {
    for (int x = 1; x <= ssize; x++) {
      double qval = R::qbeta(lambda, x, ssize + 1 - x, 1, 0);
      if (std::isnan(qval)) {
        qval = R::qbeta(0.0, x, ssize + 1 - x, 1, 0);
      }
      cv[x-1] = qval;
    }
  }
  else if (family_lower == "aorc") {
    for (int x = 1; x <= ssize; x++) {
      cv[x-1] = ((x - delta) * lambda) / ((ssize - delta) - (x - delta) * (1 - lambda));
    }
  }
  else if (family_lower == "higher.criticism") {
    const double lam2 = lambda * lambda;
    for (int x = 1; x <= ssize; x++) {
      const double term1 = 2.0 * x + lam2;
      const double x2 = static_cast<double>(x) * static_cast<double>(x);
      const double term2 = std::sqrt(term1 * term1 - 4.0 * x2 * (ssize + lam2) / ssize);
      cv[x-1] = (term1 - term2) / (2.0 * (ssize + lam2));
    }
  }
  else if (family_lower == "numerical") {
    for (int x = 1; x <= ssize; x++) {
      cv[x-1] = std::pow(x / (ssize + std::sqrt(ssize)), -lambda);
    }
  }
  
  return cv;
}

// 

arma::mat getorder(const arma::mat &pmat){
  int B = pmat.n_rows;
  int m = pmat.n_cols;
  arma::mat order_pmat(B,m, arma::fill::zeros);
  for(int i = 0; i < B; ++i){
    const arma::rowvec& eachperm = pmat.row(i);
    arma::rowvec indices(eachperm.size());
    std::iota(indices.begin(), indices.end(), 0);
    
    std::sort(indices.begin(), indices.end(), [&](int a, int b) {
      return eachperm[a] < eachperm[b];
    });
    order_pmat.row(i) = indices;
  }
  return order_pmat;
}

// 

std::vector<double> getminLC(const arma::mat &pmat, const arma::mat &order_pmat, 
                             const std::string& family, int delta) {
  int B = static_cast<int>(pmat.n_rows);
  int m = static_cast<int>(pmat.n_cols);
  std::vector<double> minL(B);
  
  if (family != "simes") {
    for (int bb=0; bb<B; ++bb) {
      const arma::rowvec& eachperm = pmat.row(bb);
      arma::rowvec eachperm_order = order_pmat.row(bb);
      double minlam = INFINITY;
      for(int current_rank = delta; current_rank < m; ++current_rank){
        const double lval = lamC(eachperm[eachperm_order[current_rank]], current_rank+1, family, delta);
        if(minlam > lval) minlam = lval;
      }
      minL[bb] = minlam;
    }
  } 
  else {
    for (int bb=0; bb<B; ++bb) {
      const arma::rowvec& eachperm = pmat.row(bb);
      const arma::rowvec& eachperm_order = order_pmat.row(bb);
      int j = delta;
      double current_min = INFINITY;
      bool stop = false; 
      while(!stop){
        double this_P = eachperm[eachperm_order[j]];
        double L = lamC(this_P, j+1, family, delta, m);
        if (L <= current_min) {
          current_min = L;
          j = j + 1;
        } else {
          //j = floor(idxC(this_P, current_min, family, delta, m)) + 1 - 1;
          
          int new_j = floor(idxC(this_P, current_min, family, delta, m)) + 1 - 1;
          j = (new_j <= j) ? j + 1 : new_j;
        }
        stop = (j >= m);
      }
      minL[bb] = current_min;
    }
  }
  return minL;
}

// 

double recalc_minL2C(int i, double oldminL, 
                     const arma::mat &pmat, 
                     const arma::mat &order_pmat,
                     const std::vector<int>& exclude,
                     const std::string& family, 
                     int delta) {
  int m = pmat.n_cols;
  std::vector<bool> remove(m, false);
  for (int x : exclude) {
    remove[x-1] = true;
  }
  
  const int new_m = m - static_cast<int>(exclude.size());
  if(new_m <= delta){
    return 0.0;
  }
  
  const arma::rowvec& eachperm = pmat.row(i);
  const arma::rowvec& indices = order_pmat.row(i);
  
  int current_rank = 0;
  double new_minL = INFINITY;
  int next_rank = delta + 1;
  
  for (int j = 0; j < m; ++j) {
    int which_feat = indices[j];
    if (!remove[which_feat]) {
      ++current_rank;
      if (current_rank == next_rank) {
        double this_P = eachperm[which_feat];
        double this_L = lamC(this_P, current_rank, family, delta);
        if (this_L <= new_minL) {
          new_minL = this_L;
          next_rank = current_rank + 1;
        } else {
          next_rank = static_cast<int>(std::floor(idxC(this_P, new_minL, family, delta))) + 1;
        }
        if (new_minL == oldminL || next_rank > new_m) {
          return new_minL;
        }
      }
    }
  }
  
  return new_minL;
}

// removed custom heap helpers; using std::priority_queue for min-heap operations

// 

std::vector<int> setdiffC(const std::vector<int> &set1, const std::vector<int> &set2){
  std::vector<int> set_minus;
  for (int elem : set1) {
    if (std::find(set2.begin(), set2.end(), elem) == set2.end()) {
      set_minus.push_back(elem);
    }
  }
  return set_minus;
}

// 

std::vector<int> capC(const std::vector<int>& setA, const std::vector<int>& setB) {
  std::unordered_set<int> setA_hash(setA.begin(), setA.end());
  std::vector<int> intersection;
  
  for (int element : setB) {
    if (setA_hash.find(element) != setA_hash.end()) {
      intersection.push_back(element);
    }
  }
  
  return intersection;
}

// 

double recalc_lamC(const std::vector<double> &OldMinL, 
                   const std::vector<int>& exclude, 
                   double alpha, 
                   arma::mat &pmat, 
                   arma::mat &order_pmat,
                   const std::string& family, 
                   int delta) {
  int B = static_cast<int>(pmat.n_rows);
  int m = static_cast<int>(pmat.n_cols);
  const int q = static_cast<int>(floor(alpha * B)) + 1; 
  
  int newm = m - exclude.size();
  
  std::vector<int> minL_order(B);
  std::iota(minL_order.begin(), minL_order.end(), 0);
  std::sort(minL_order.begin(), minL_order.end(), 
            [&](int i, int j) { return OldMinL[i] < OldMinL[j]; });
  
  double new_lambda = -std::numeric_limits<double>::infinity();
  int running_q = 0;
  std::priority_queue<double, std::vector<double>, std::greater<double>> heap;
  
  if (family != "simes") {
    // if not simes family, then recalculate everything, resorting+recalculating
    arma::mat pmat2 = pmat; // avoid mutating original
    arma::uvec excludeC(exclude.size());
    for (size_t i = 0; i < exclude.size(); ++i) {
      excludeC[i] = exclude[i] - 1;
    }
    pmat2.shed_cols(excludeC);
    
    std::vector<double> mins = getminLC(pmat2, order_pmat, family, delta);
    std::sort(mins.begin(), mins.end());
    return mins[q - 1];
  } else if(delta >= newm){
    delta = newm - 1;
    std::vector<double> allminL(B);
    for (int a = 0; a < B; ++a) {
      allminL[a] = recalc_minL2C(a, OldMinL[a], pmat, order_pmat, exclude, family, delta);
    }
    
    std::sort(allminL.begin(), allminL.end());
    return allminL[q - 1];
  } else{
    for (int perm_index = 0; perm_index < B; ++perm_index) {
      int which_perm = minL_order[perm_index];
      double old_minL = OldMinL[which_perm];
      double new_minL = recalc_minL2C(which_perm, old_minL, pmat, order_pmat, exclude, family, delta);
      heap.push(new_minL);
      while (running_q < q && !heap.empty() && (perm_index == B - 1 || heap.top() <= old_minL)) {
        running_q = running_q + 1;
        new_lambda = heap.top();
        heap.pop();
      }
      
      if (running_q == q) return new_lambda;
    }
  }
  
  throw std::runtime_error("Failed to find new lambda");
}

// 

std::vector<int> uniqueC(const std::vector<int>& setA, const std::vector<int>& setB) {
  std::vector<int> combined = setA;
  combined.insert(combined.end(), setB.begin(), setB.end());
  
  std::vector<int> result;
  std::unordered_set<int> seen;
  
  for (int elem : combined) {
    if (seen.find(elem) == seen.end()) {
      seen.insert(elem);
      result.push_back(elem);
    }
  }
  
  return result;
}

// 

std::vector<double> boundC(const std::vector<int> &fullset, 
                           const std::vector<int> &set, 
                           const std::vector<int>& include,
                           const std::vector<int>& exclude, 
                           const std::vector<double> &OldMinL,
                           arma::mat &pmat,
                           arma::mat &order_pmat,
                           double alpha,
                           const std::string& family,
                           int delta,
                           double oldlamb) {
  int B = pmat.n_rows;
  arma::rowvec observed_pvalues_row = pmat.row(0);
  std::vector<double> observed_pvalues(observed_pvalues_row.size());
  std::copy(observed_pvalues_row.begin(), observed_pvalues_row.end(), observed_pvalues.begin());
  
  
  double lamvalue;
  
  if(oldlamb == -1.0){
    // -1.0 means we need to recalculate lambda
    if(exclude.empty()){
      std::vector<double> sort_oldminL = OldMinL;
      std::sort(sort_oldminL.begin(), sort_oldminL.end());
      lamvalue = sort_oldminL[floor(alpha * B)];
    }else{
      lamvalue = recalc_lamC(OldMinL, exclude, alpha, pmat, order_pmat, family, delta);
    }
  }else{// use old lambda
    lamvalue = oldlamb;
  }
  //check if the include set has already been rejected
  std::vector<double> pinc;
  pinc.reserve(include.size());
  for (int k = 0; k < include.size(); ++k) {
    pinc.push_back(observed_pvalues[include[k]-1]);
  }
  std::sort(pinc.begin(), pinc.end());
  
  std::vector<double> cinc = criticalvaluesC(include, lamvalue, family, delta);
  
  bool all_greater = true;
  for (size_t i = 0; i < pinc.size(); ++i) {
    if (pinc[i] <= cinc[i]) {
      all_greater = false;
      break;
    }
  }
  //if rejected, return set size
  if(!all_greater){
    std::vector<double> boundres(2);
    boundres[0] = set.size();
    boundres[1] = lamvalue;
    return boundres;
  } else{
    //if the bottom is not rejected
    // version 2: the updated set_up instead of set itself: 
    // set_EcapI = V \cap (S\E)
    // then use anna's method to count the discoveries = |S\capE| + d(set_EcapI) 
    std::vector<int> set_EcapI = uniqueC(include, setdiffC(set, exclude));
    
    std::vector<double> psort;
    psort.reserve(set_EcapI.size());
    for (int k = 0; k < set_EcapI.size(); ++k) {
      psort.push_back(observed_pvalues[set_EcapI[k]-1]);
    }
    std::sort(psort.begin(), psort.end());
    
    int currentmax2 = 0;
    for(size_t u = 1; u <= psort.size(); ++u) {
      int dt2 = u - ceil(idxC(psort[u-1], lamvalue, family, delta)) + 1;
      //std::cout << "print u: " << u << "current d: " << dt2 << std::endl;
      if( (dt2 - u + set_EcapI.size()) <= currentmax2){
        break;
      }
      
      if(dt2 > currentmax2) currentmax2 = dt2;
    }
    
    std::vector<double> boundres(2);
    const std::vector<int>& setcapE = capC(set, exclude);
    boundres[0] = currentmax2 + setcapE.size();
    boundres[1] = lamvalue;
    return boundres;
  }
  
  throw std::runtime_error("Failed to find the lower bound!");
}

// 

int heurC(const std::vector<int> &fullset, 
          const std::vector<int> &set, 
          const std::vector<int>& include, 
          const std::vector<int>& exclude, 
          const std::vector<double> &OldMinL,
          arma::mat &pmat, 
          arma::mat &order_pmat,
          double alpha, 
          const std::string& family, 
          int delta){
  
  std::vector<int> newset=setdiffC(set, exclude);
  if(newset.empty()){
    // if newset=0
    return set.size();
  } else{
    std::vector<int> setI = setdiffC(fullset, exclude);
    
    int B = pmat.n_rows;
    arma::rowvec observed_pvalues_row = pmat.row(0);
    std::vector<double> observed_pvalues(observed_pvalues_row.size());
    std::copy(observed_pvalues_row.begin(), observed_pvalues_row.end(), observed_pvalues.begin());
    
    
    
    bool ready = true;
    double newlam;
    std::vector<int> setI_exc;
    std::vector<double> cvI;
    bool all_greater;
    std::vector<int> newsetI;
    while (ready) {
      setI_exc = setdiffC(fullset,setI);
      
      if(setI_exc.empty()){
        std::vector<double> oldminl = OldMinL;
        std::sort(oldminl.begin(), oldminl.end());
        newlam = oldminl[floor(alpha * B)];
      } else{
        //recalculate lambda for setI
        newlam = recalc_lamC(OldMinL, setI_exc, alpha, pmat,order_pmat,family, delta);
      }
      // get the critical value for setI
      cvI = criticalvaluesC(setI, newlam, family,delta);
      // get the sorted p-value for setI
      std::sort(setI.begin(), setI.end(), [&](int a, int b) {
        return observed_pvalues[a-1] < observed_pvalues[b-1];
      }); 
      
      all_greater = true;
      newsetI = {};//initialise new setI = setI-violators
      // update newsetI = non-violators + include
      for(size_t i=0;i<setI.size();++i){
        if(observed_pvalues[setI[i]-1] <= cvI[i]){
          all_greater = false;
          // if i is a violator, we know setI is rejected, we go to the next setI,
          if (std::find(include.begin(), include.end(), setI[i]) != include.end()) {
            // if i is a violator, and i is in include, means it has to be in newsetI,we store it into new setI
            newsetI.push_back(setI[i]);
          } //else, if i is a violator, and i not in include, do nothing and go to next  
        } else{
          //i is not a violator, put it into newsetI
          newsetI.push_back(setI[i]);
        }
      }
      if(all_greater){ // if setI is not reject, return count
        int count = 0;
        for (int s : set) {
          if (std::find(setI.begin(), setI.end(), s) == setI.end()) {
            count = count +1;
          }
        }
        return count;
      } else{ // else, setI is rejected,
        //if there is no change in setI and newsetI, stop; else, update setI = newsetI
        ready = setI.size()!=newsetI.size();
        if(!ready){return set.size();} else{setI = newsetI;}
      }
    }
    
  }
  throw std::runtime_error("Failed to find heuristic bound!");
}

struct Space {
  std::vector<int> include;
  std::vector<int> exclude;
};

// [[Rcpp::export]]
Rcpp::List impARI(arma::mat& pmat, 
                  const std::vector<int> &set, 
                  int &maxit, 
                  const std::string& family, 
                  int delta, 
                  double alpha) {
  
  int m = static_cast<int>(pmat.n_cols);
  int setsize = static_cast<int>(set.size());
  
  arma::mat order_pmat = getorder(pmat);
  // get all min lams for the full p-value matrix (m*B)
  std::vector<double> fullminL = getminLC(pmat, order_pmat, family, delta);
  
  //set setF = 1:m
  std::vector<int> setfull(m);
  std::iota(setfull.begin(), setfull.end(), 1);
  const std::vector<int>& setF = setfull;
  
  arma::rowvec observed_pvalues_row = pmat.row(0);
  std::vector<double> observed_pvalues(observed_pvalues_row.size());
  std::copy(observed_pvalues_row.begin(), observed_pvalues_row.end(), observed_pvalues.begin());
  // choice to exclude/include some features: the smallest will be first
  std::vector<int> choice = setF;
  std::sort(choice.begin(), choice.end(), 
            [&observed_pvalues](int a, int b) { return observed_pvalues[a-1] < observed_pvalues[b-1]; });
  
  Space space;
  std::list<Space> queue = {space};//initialize queue = null include + nmull exclude
  
  int iter = 0;
  // get bound for the full space:
  std::vector<double> boundres = boundC(setF, set, queue.front().include, 
                                        queue.front().exclude, fullminL, pmat, 
                                        order_pmat, alpha, family, delta, -1.0);
  
  double current_bound = boundres[0];
  double bestsofar = heurC(setF, set, queue.front().include, 
                           queue.front().exclude,fullminL, 
                           pmat, order_pmat, alpha, family, delta);
  
  if(maxit==0){
    List res_list = List::create(
      Named("TD") = int(current_bound),
      Named("TD_heuristic") = int(bestsofar),
      Named("TDP") = current_bound / setsize,
      Named("iter") = iter,
      Named("Queue") = 0
    );
    return res_list;
  } else{
    // else do BAB
    // initialize the oldex and old lam 
    std::vector<int> oldex = space.exclude; // use to check if newex == oldex
    double oldlam = boundres[1]; // can it be inherited or not
    
    while (!queue.empty() && iter < maxit) {
      iter = iter + 1;
      
      Space currentspace = queue.front();
      queue.pop_front();
      
      
      if (currentspace.exclude == oldex) {// inherit oldlam
        boundres = boundC(setF, set, currentspace.include, 
                          currentspace.exclude, fullminL, pmat, 
                          order_pmat, alpha, family, delta, oldlam);
      } else { //recalculate
        boundres = boundC(setF, set, currentspace.include, 
                          currentspace.exclude, fullminL, pmat, 
                          order_pmat, alpha, family, delta, -1.0);
        //update oldlam and oldex as those in the current space
        oldlam = boundres[1]; 
        oldex = currentspace.exclude;
      }
      // get current bound
      current_bound = boundres[0];
      
      
      
      if (current_bound >= bestsofar) {
        continue; // do nothing
      } else {
        // calculate the heuristic example
        double heures = heurC(setF, set, currentspace.include, 
                              currentspace.exclude, fullminL, 
                              pmat, order_pmat, alpha, family, delta);
        bestsofar = std::min(bestsofar, heures);//update bestsofar
        
        // do branching based on next choice
        std::vector<int> next_choice;
        next_choice = setdiffC(choice, currentspace.include);//next choice should not be in include set
        next_choice = setdiffC(next_choice, currentspace.exclude);// nextchoice should not be in exclude set
        
        if (next_choice.empty()) {// if nothing to split, we skip to next space in the queue
          continue;
        } else { // struct Lspace (+) and R space (-)
          Space Lspace, Rspace;
          Lspace.include = currentspace.include;
          Lspace.include.push_back(next_choice[0]);
          Lspace.exclude = currentspace.exclude;
          
          Rspace.include = currentspace.include;
          Rspace.exclude = currentspace.exclude;
          Rspace.exclude.push_back(next_choice[0]);
          
          queue.push_front(Lspace);
          queue.push_front(Rspace);// we always go to R space
        }
      }
    }
    // calculate the queue size after the while-loop
    int qsize = queue.size();
    
    //define bestpossible
    double bestpossible;
    if (queue.empty()) {// converged BAB, so that bestpossible==bestsofar
      bestpossible = bestsofar;
    } else { // BAB not converge, bestpossible = min(bestsofar, bounds(queue))
      std::vector<double> remain_bounds;
      for (const auto& x : queue) {
        std::vector<double> bound_in_q = boundC(setF, set, x.include, 
                                                x.exclude, fullminL, pmat, 
                                                order_pmat, alpha, family, delta, -1.0);
        remain_bounds.push_back(bound_in_q[0]);
      }
      
      bestpossible = std::min(bestsofar, *std::min_element(remain_bounds.begin(), remain_bounds.end()));
    }
    
    List res_list = List::create(
      Named("TD") = int(bestpossible), // lower TD bound
      Named("TD_heuristic") = int(bestsofar), // upper TD bound
      Named("TDP") = bestpossible / setsize, // lower TDP bound
      Named("iter") = iter, // number of iterations
      Named("Queue") = qsize // how many spaces left in the queue if it is not converged?
    );
    return res_list;
  }
  
}
