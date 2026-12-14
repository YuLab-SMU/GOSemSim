#include <Rcpp.h>
#include <algorithm>
#include <unordered_map>
#include <utility>
#include <vector>

#define LOG_LEVEL 0

#if LOG_LEVEL >= 2

#define LOG_DEBUG( msg ) Rcpp::Rcout << msg << "\n";

#else

#define LOG_DEBUG( msg )

#endif

typedef double go_dist_func_t( double mica, double ic1, double ic2, double mic );

double go_dist_Resnik( double mica, double ic1, double ic2, double mic )
{
  // Resnik does not consider how distant the terms are from their common ancestor.
  return mica;
}

double go_dist_Lin( double mica, double ic1, double ic2, double mic )
{
  // Lin takes common ancestor distances into account.
  // Both terms at zero IC (e.g. root vs root) leave the ratio undefined;
  // no shared information means the smallest possible score.
  if (ic1 + ic2 == 0) return 0.0;
  return 2 * mica / (ic1+ic2);
}

double go_dist_Jiang( double mica, double ic1, double ic2, double mic )
{
  // Jiang takes common ancestor distances into account.
  return std::max( 0.0, 1.0 - ( -2 * mica + ic1 + ic2 ) );
}

double go_dist_Rel( double mica, double ic1, double ic2, double mic )
{
  // mica*mic equals to the original IC value.
  // and exp(-mica*mic) equals to the probability of the term's occurence.
  if (ic1 + ic2 == 0) return 0.0;
  return 2 * mica/(ic1+ic2) * (1-exp(-mica*mic));
}

typedef std::string term_id_t;
typedef std::map<term_id_t, double> ic_map_t;

struct PreparedIC {
  double mic;
  // The string-keyed map is only needed while preparing. At runtime every
  // term is an integer index into ic_norm, so lookups and ancestor
  // intersections allocate nothing and compare no strings.
  std::unordered_map<term_id_t, int> idx;
  std::vector<double> ic_norm;
};

// Building the normalized-IC map costs ~3 ms for the ~2.4e4 BP terms and is
// repeated on every goSim()/termSim() call with the same semData. Key the
// cache by the IC vector itself: a slot access on GOSemSimDATA returns the
// same SEXP every time, so the pointer is an exact identity with no hashing.
// The preserved object keeps that address from being reused by R's GC.
// The cache is capped so that working with many annotation sets cannot grow
// it without bound.
static std::unordered_map< SEXP, PreparedIC > IC_PREPARE_CACHE;


// [[Rcpp::export]]
Rcpp::NumericMatrix infoContentMethod_cpp(
  Rcpp::StringVector&  id1_,
  Rcpp::StringVector&  id2_,
  Rcpp::List&          anc_,
  Rcpp::NumericVector& ic_,
  const std::string&   method_,
  const std::string&   ont_
){
  go_dist_func_t* go_dist;
  // Resnik does not consider how distant the terms are from their common ancestor.
  //  Lin and Jiang take that distance into account.
  if (method_ == "Resnik") {
    go_dist = &go_dist_Resnik;
  }
  else if (method_ == "Lin") {
    go_dist = &go_dist_Lin;
  }
  else if (method_ == "Jiang") {
    go_dist = &go_dist_Jiang;
  }
  else if (method_ == "Rel") {
    go_dist = &go_dist_Rel;
  }
  else {
    throw std::runtime_error( "Unknown GO distance method" );
  }

  Rcpp::StringVector icNames( ic_.names() );
  SEXP icKey = ic_;
  PreparedIC* prep = NULL;

  auto cached = IC_PREPARE_CACHE.find(icKey);
  if (cached != IC_PREPARE_CACHE.end()) {
    prep = &(cached->second);
  } else {
    PreparedIC prepared;
    prepared.mic = NA_REAL;
    // more specific term, larger IC value; normalize by the largest finite IC.
    for (std::size_t i=0; i < ic_.size(); i++ ) {
      const double cic = ic_[i];
      if ( Rcpp::NumericVector::is_na( cic ) || cic == R_PosInf ) continue;
      if ( Rcpp::NumericVector::is_na( prepared.mic ) || prepared.mic < cic ) prepared.mic = cic;
    }
    LOG_DEBUG( "mic=" << prepared.mic );

    ic_map_t normIcMap;
    for (std::size_t i=0; i < ic_.size(); i++ ) {
      const double cic = ic_[i];
      if ( Rcpp::NumericVector::is_na( cic ) || cic == R_PosInf ) continue;
      normIcMap.insert( std::make_pair( (std::string) icNames[i], cic / prepared.mic ) );
    }
    // set root node IC to 0
    if(ont_ == "DO" || ont_ == "HDO") {
      normIcMap["DOID:4"] = 0;
    } else if(ont_ == "BP") {
      normIcMap["GO:0008150"] = 0;
    } else if(ont_ == "CC") {
      normIcMap["GO:0005575"] = 0;
    } else if(ont_ == "MF") {
      normIcMap["GO:0003674"] = 0;
    } else if(ont_ == "MPO") {
      normIcMap["MP:0000001"] = 0;
    } else if(ont_ == "HPO") {
      normIcMap["HP:0000001"] = 0;
    }
    normIcMap["all"] = 0;

    // std::map iterates in key order, so indices are stable for a given IC.
    int k = 0;
    for (ic_map_t::const_iterator it = normIcMap.begin(); it != normIcMap.end(); ++it) {
      prepared.idx.insert( std::make_pair(it->first, k) );
      prepared.ic_norm.push_back( it->second );
      k++;
    }

    if (IC_PREPARE_CACHE.size() >= 8) {
      for (auto it = IC_PREPARE_CACHE.begin(); it != IC_PREPARE_CACHE.end(); ++it)
        R_ReleaseObject(it->first);
      IC_PREPARE_CACHE.clear();
    }
    R_PreserveObject(icKey);
    auto inserted = IC_PREPARE_CACHE.insert(std::make_pair(icKey, std::move(prepared)));
    prep = &(inserted.first->second);
  }

  const double mic = prep->mic;
  const std::vector<double>& icNorm = prep->ic_norm;

  // Resolve ancestors once per queried term into sorted, deduplicated
  // integer vectors. The old code built a std::set<std::string> per term
  // and a fresh std::set for every intersection.
  Rcpp::StringVector ancNames( anc_.names() );
  std::unordered_map<std::string, int> ancPos;
  ancPos.reserve(anc_.size());
  std::vector< std::vector<int> > ancIdx(anc_.size());
  for (std::size_t a = 0; a < anc_.size(); a++) {
    const std::string term = (std::string)ancNames[a];
    ancPos[term] = (int)a;
    const std::vector<std::string> av = Rcpp::as<std::vector<std::string> >( anc_[a] );
    std::vector<int> v;
    v.reserve(av.size() + 1);
    for (std::size_t b = 0; b < av.size(); b++) {
      auto it = prep->idx.find(av[b]);
      if (it != prep->idx.end()) v.push_back(it->second);
    }
    // term itself is also considered an ancestor
    auto self = prep->idx.find(term);
    if (self != prep->idx.end()) v.push_back(self->second);
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
    ancIdx[a] = v;
  }

  const std::size_t n1 = id1_.size();
  const std::size_t n2 = id2_.size();
  std::vector<int> qIdx1(n1, -1), qIdx2(n2, -1), qAnc1(n1, -1), qAnc2(n2, -1);
  std::vector<double> qIc1(n1, NA_REAL), qIc2(n2, NA_REAL);
  for (std::size_t i = 0; i < n1; i++) {
    const std::string term = (std::string)id1_[i];
    auto it = prep->idx.find(term);
    // A term with zero IC is valid: the ontology root has IC = -log(1) = 0.
    // Only terms absent from the IC table (unknown or unannotated) are NA.
    if (it != prep->idx.end()) {
      qIdx1[i] = it->second;
      qIc1[i] = icNorm[it->second];
    }
    auto ai = ancPos.find(term);
    if (ai != ancPos.end()) qAnc1[i] = ai->second;
  }
  for (std::size_t i = 0; i < n2; i++) {
    const std::string term = (std::string)id2_[i];
    auto it = prep->idx.find(term);
    // A term with zero IC is valid: the ontology root has IC = -log(1) = 0.
    // Only terms absent from the IC table (unknown or unannotated) are NA.
    if (it != prep->idx.end()) {
      qIdx2[i] = it->second;
      qIc2[i] = icNorm[it->second];
    }
    auto ai = ancPos.find(term);
    if (ai != ancPos.end()) qAnc2[i] = ai->second;
  }

  // buildGoMatrix() asks for the same vector on both axes; computing one
  // triangle and mirroring halves the work for that common case.
  bool symmetric = (n1 == n2);
  if (symmetric) {
    for (std::size_t i = 0; i < n1; i++) {
      if ((std::string)id1_[i] != (std::string)id2_[i]) {
        symmetric = false;
        break;
      }
    }
  }
  static const std::vector<int> EMPTY_ANC;

  Rcpp::NumericMatrix res(n1, n2);
  rownames(res) = id1_;
  colnames(res) = id2_;

  for (std::size_t i = 0; i < n1; i++) {
    if (qIdx1[i] < 0) {
      for (std::size_t j = 0; j < n2; j++) res(i,j) = NA_REAL;
      // A mirrored entry above the diagonal would normally be written by
      // this row's j < i iteration; invalid rows skip that loop, so fill
      // the transposed side explicitly.
      if (symmetric) {
        for (std::size_t j = 0; j < i; j++) res(j,i) = NA_REAL;
      }
      continue;
    }
    const std::vector<int>& a1 = qAnc1[i] >= 0 ? ancIdx[qAnc1[i]] : EMPTY_ANC;
    const std::size_t jmax = symmetric ? i + 1 : n2;
    for (std::size_t j = 0; j < jmax; j++) {
      if (qIdx2[j] < 0) {
        res(i,j) = NA_REAL;
        continue;
      }
      const std::vector<int>& a2 = qAnc2[j] >= 0 ? ancIdx[qAnc2[j]] : EMPTY_ANC;

      // Most informative common ancestor: two-pointer intersection of two
      // sorted index vectors, with no per-pair allocation.
      double mica = 0;
      std::size_t x = 0, y = 0;
      while (x < a1.size() && y < a2.size()) {
        const int u = a1[x], v = a2[y];
        if (u == v) {
          if (icNorm[u] > mica) mica = icNorm[u];
          x++; y++;
        } else if (u < v) {
          x++;
        } else {
          y++;
        }
      }
      const double score = go_dist(mica, qIc1[i], qIc2[j], mic);
      res(i,j) = score;
      if (symmetric) res(j,i) = score;
    }
  }
  return res;
}
