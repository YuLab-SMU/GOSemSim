#include <Rcpp.h>
#include <cstdint>
#include <cstring>
#include <unordered_map>
#include <utility>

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
  return 2 * mica/(ic1+ic2) * (1-exp(-mica*mic));
}

typedef std::string term_id_t;
typedef std::set<term_id_t> term_set_t;
typedef std::map<term_id_t, double> ic_map_t;

struct PreparedIC {
  ic_map_t normIcMap;
  double mic;
};

// Building the normalized-IC map costs ~3 ms for the ~2.4e4 BP terms and is
// repeated on every goSim()/termSim() call with the same semData, even though
// the map depends only on the IC vector and the ontology. Cache it inside the
// compiled code, keyed by a cheap signature of those inputs. The cache is
// capped so that working with several annotation sets cannot grow it without
// bound.
static std::unordered_map< std::string, PreparedIC > IC_PREPARE_CACHE;

static std::string ic_signature(Rcpp::StringVector& names,
                                Rcpp::NumericVector& ic,
                                const std::string& ont) {
  std::uint64_t h = 14695981039346656037ULL;
  const std::uint64_t prime = 1099511628211ULL;
  const auto mix = [&](unsigned char c) { h ^= c; h *= prime; };
  for (std::size_t i = 0; i < ont.size(); i++) mix((unsigned char)ont[i]);
  mix('\0');
  // Length plus the first and last name identify the term universe well
  // enough once every IC value is folded in below; walking all names here
  // with STRING_ELT/CHAR would itself cost more than rebuilding the map.
  mix((unsigned char)(names.size() & 0xFF));
  mix((unsigned char)((names.size() >> 8) & 0xFF));
  mix((unsigned char)((names.size() >> 16) & 0xFF));
  if (names.size() > 0) {
    for (R_xlen_t k : {(R_xlen_t)0, names.size() - 1}) {
      SEXP s = STRING_ELT(names, k);
      const char* p = CHAR(s);
      const int len = LENGTH(s);
      for (int j = 0; j < len; j++) mix((unsigned char)p[j]);
      mix('\0');
    }
  }
  // One 64-bit fold per value: cheap, and the IC vector is what actually
  // determines the normalized map.
  const double* values = REAL(ic);
  for (R_xlen_t i = 0; i < ic.size(); i++) {
    std::uint64_t bits;
    std::memcpy(&bits, values + i, sizeof(bits));
    h ^= bits + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
  }
  return std::to_string(h);
}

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
  const std::string sig = ic_signature(icNames, ic_, ont_);
  ic_map_t* normIcMap = NULL;
  double mic = NA_REAL;

  auto cached = IC_PREPARE_CACHE.find(sig);
  if (cached != IC_PREPARE_CACHE.end()) {
    normIcMap = &(cached->second.normIcMap);
    mic = cached->second.mic;
  } else {
    PreparedIC prepared;
    prepared.mic = NA_REAL;
    // more specific term, larger IC value; normalize by the largest finite IC.
    for (std::size_t i=0; i < ic_.size(); i++ ) {
      const double cic = ic_[i];
      if ( Rcpp::NumericVector::is_na( cic ) || cic == R_PosInf ) continue;
      if ( Rcpp::NumericVector::is_na( prepared.mic ) || prepared.mic < cic ) prepared.mic = cic;
    }
    mic = prepared.mic;
    LOG_DEBUG( "mic=" << mic );
    for (std::size_t i=0; i < ic_.size(); i++ ) {
      const double cic = ic_[i];
      if ( Rcpp::NumericVector::is_na( cic ) || cic == R_PosInf ) continue;
      prepared.normIcMap.insert( std::make_pair( (std::string) icNames[i], cic / mic ) );
    }
    // set root node IC to 0
    if(ont_ == "DO") {
      prepared.normIcMap["DOID:4"] = 0;
    } else if(ont_ == "BP") {
      prepared.normIcMap["GO:0008150"] = 0;
    } else if(ont_ == "CC") {
      prepared.normIcMap["GO:0005575"] = 0;
    } else if(ont_ == "MF") {
      prepared.normIcMap["GO:0003674"] = 0;
    } else if(ont_ == "MPO") {
      prepared.normIcMap["MP:0000001"] = 0;
    } else {
      prepared.normIcMap["all"] = 0;
    }
    prepared.normIcMap["all"] = 0;

    if (IC_PREPARE_CACHE.size() >= 8) IC_PREPARE_CACHE.clear();
    auto inserted = IC_PREPARE_CACHE.insert(std::make_pair(sig, std::move(prepared)));
    normIcMap = &(inserted.first->second.normIcMap);
  }

  // convert anc_ into map of sets
  typedef std::map<term_id_t, term_set_t> anc_map_t;
  anc_map_t ancMap;
  {
    Rcpp::StringVector goTerms( anc_.names() );
    for (std::size_t i=0; i < anc_.size(); i++ ) {
      const std::vector<std::string> ancVec = Rcpp::as<std::vector<std::string> >( anc_[i] );
      term_set_t ancestors( ancVec.begin(), ancVec.end() );
      // term itself is also considered an ancestor
      ancestors.insert( (std::string)goTerms[i] );
      ancMap.insert( std::make_pair( (std::string) goTerms[i], ancestors ) );
    }
  }

  Rcpp::NumericMatrix res( id1_.size(), id2_.size() );
  // res.attr("dimnames") = Rcpp::Rcpp_list2( id1_, id2_ );
  rownames(res) = id1_;
  colnames(res) = id2_;
  for ( std::size_t i = 0; i < id1_.size(); i++ ) {
    const std::string id1_term = (std::string)id1_[i];
    const ic_map_t::const_iterator iIcIt = normIcMap->find( id1_term );
    if ( iIcIt != normIcMap->end() && iIcIt->second != 0 ) {
      const double iIc = iIcIt->second;
      LOG_DEBUG( "ic[" << id1_term << "]=" << iIc );
      const anc_map_t::const_iterator iAncsIt = ancMap.find( id1_term );
      for ( std::size_t j = 0; j < id2_.size(); j++ ) {
        const std::string id2_term = (std::string)id2_[j];
        const ic_map_t::const_iterator jIcIt = normIcMap->find( id2_term );
        if ( jIcIt != normIcMap->end() && jIcIt->second != 0 ) {
          const anc_map_t::const_iterator jAncsIt = ancMap.find( id2_term );
          // find common ancestors
          term_set_t commonAncs;
          if ( iAncsIt != ancMap.end() && jAncsIt != ancMap.end() ) {
            std::set_intersection( iAncsIt->second.begin(), iAncsIt->second.end(),
                            jAncsIt->second.begin(), jAncsIt->second.end(),
                            std::inserter( commonAncs, commonAncs.end() ) );
          }
          LOG_DEBUG( "n(commonAncs(" << id1_term << "," << id2_term << "))=" << commonAncs.size() );

          // Information Content of the most informative common ancestor (MICA)
          double mica = 0;
          for ( term_set_t::const_iterator termIt = commonAncs.begin(); termIt != commonAncs.end(); ++termIt ) {
            ic_map_t::const_iterator ancIcIt = normIcMap->find( *termIt );
            if ( ancIcIt != normIcMap->end() && mica < ancIcIt->second ) mica = ancIcIt->second;
          }
          LOG_DEBUG( "mica(" << id1_term << "," << id2_term << ")=" << mica );
          res(i,j) = go_dist( mica, iIc, jIcIt->second, mic );
        } else {
          res(i,j) = NA_REAL;
        }
      }
    } else {
      for ( std::size_t j = 0; j < id2_.size(); j++ ) {
        res(i,j) = NA_REAL;
      }
    }
  }
  return ( res );
}
