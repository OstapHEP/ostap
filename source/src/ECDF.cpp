// ============================================================================
// Incldue files 
// ============================================================================
// STD&STL
// ============================================================================
#include <memory>
#include <map> 
#include <cstring>
#include <numeric>
#include <algorithm>
#include <tuple>
#include <array>
// ============================================================================
// Ostap 
// ============================================================================
#include "Ostap/Hash.h"
#include "Ostap/ECDF.h"
#include "Ostap/Power.h"
#include "Ostap/MoreMath.h"
#include "Ostap/StatEntity.h"
#include "Ostap/WStatEntity.h"
#include "Ostap/Moments.h"
#include "Ostap/Quantiles.h"
#include "Ostap/StatusCode.h"
// ============================================================================
// ROOT 
// ============================================================================
#include "TH1.h"
// ============================================================================
// Local
// ============================================================================
#include "status_codes.h"
#include "local_math.h"
#include "local_hash.h"
#include "syncedcache.h"
// ============================================================================
/** @file 
 *  Implementation file for class Ostap::Math::ECDF
 *  @see Ostap::Math::ECDF
 *  @date 2024-09-16 
 *  @author Vanya BELYAEV 
 */
// ============================================================================
namespace
{
  // ==========================================================================
  /// cached version of normalized incomplete beta-function
  double beta_inc  
  ( const double alpha      ,  
    const double beta       , 
    const double z          ,
    std::size_t  N  = 50000 ) 
  {
   /// cache for normalized incomplete beta-function;
   typedef std::map<std::size_t,double>  MAP   ;
   typedef SyncedCache<MAP>              CACHE ;
   /// the actual cache
   static CACHE   s_cache {}      ; // integration cache
   ///
   const std::size_t key { Ostap::Utils::hash_combiner ( z , alpha , beta , z ) }; 
   ///
   { 
    CACHE::Lock lock { s_cache.mutex () } ;
    auto it = s_cache->find ( key ) ;
    if ( s_cache->end () != it ) { return it->second ; } 
   }
   // calcluate the result 
   const double result = Ostap::Math::beta_inc ( alpha , beta , z ) ;
   {
    CACHE::Lock lock { s_cache.mutex () } ;
    if ( N < s_cache->size() ) { s_cache->clear() ; }
    s_cache->insert ( std::make_pair ( key , result ) ) ; 
   }
   //
   return result ;
  }
  /// cached version of normalized incomplete beta-function
  double beta_log  
  ( const double alpha      ,  
    const double beta       ,
    const double t          , 
    const double dt         ,
    std::size_t  N  = 50000 ) 
  {
   /// cache for normalized incomplete beta-function;
   typedef std::map<std::size_t,double>  MAP   ;
   typedef SyncedCache<MAP>              CACHE ;
   /// the actual cache
   static CACHE   s_cache {}      ; // integration cache
   ///
   const std::size_t key { Ostap::Utils::hash_combiner ( alpha , beta , t , dt ) }; 
   ///
   { 
    CACHE::Lock lock { s_cache.mutex () } ;
    auto it = s_cache->find ( key ) ;
    if ( s_cache->end () != it ) { return it->second ; } 
   }
  // calcluate the result
  double result  = std::log  ( dt ) ; 
  result        += ( alpha - 1 ) * std::log ( t       ) ;  
  result        += ( beta  - 1 ) * std::log ( 1 - t   ) ; 
  result        -= Ostap::Math::lnbeta ( alpha , beta ) ;
  result         = std::exp ( result ) ;   
  {
    CACHE::Lock lock { s_cache.mutex () } ;
    if ( N < s_cache->size() ) { s_cache->clear() ; }
    s_cache->insert ( std::make_pair ( key , result ) ) ; 
   }
   //
   return result ;
  }
  // ==========================================================================
}
// ============================================================================

// ============================================================================
// Standard constructor from  data
// ============================================================================
Ostap::Math::ECDF::ECDF
( const Ostap::Math::ECDF::Data&  data          ,
  const bool                      complementary )
  : Ostap::Math::ECDF::ECDF ( data.begin() , data.end() , complementary )
{}
// ============================================================================
// constructor to create complementary/oridnary ECDF
// ============================================================================
Ostap::Math::ECDF::ECDF
( const Ostap::Math::ECDF & right         , 
  const bool                complementary ) 
  : ECDF ( right ) 
{
  m_complementary = complementary ; 
}
// ============================================================================
/// create empty ECDF 
// ============================================================================
Ostap::Math::ECDF::ECDF
( const bool  complementary ) 
  : m_data          ()
  , m_complementary ( complementary )
  , m_counter       () 
{}
// ============================================================================
// check that ECDF is OK: there are some entries 
// ============================================================================
Ostap::Math::ECDF&
Ostap::Math::ECDF::cleanup ()
{
  // find invalid elements 
  Data::iterator remove = this->remove_bad ( m_data.begin () , m_data.end   () ) ;
  // remove them! 
  m_data.erase ( remove , m_data.end() ) ; 
  //
  return *this ;
}
// ============================================================================
// merge two objects 
// ============================================================================
Ostap::Math::ECDF
Ostap::Math::ECDF::merge
( const Ostap::Math::ECDF& right ) const 
{ ECDF result { *this } ; result.add ( right ) ; return result  ; }
// ============================================================================
// swap two objects 
// ============================================================================
void Ostap::Math::ECDF::swap
( Ostap::Math::ECDF& right )
{
  std::swap ( m_data          , right.m_data          ) ;
  std::swap ( m_complementary , right.m_complementary ) ;
  m_counter.swap ( right.m_counter ) ;
}
// ============================================================================
// the main method 
// ============================================================================
double Ostap::Math::ECDF::evaluate   ( const double x ) const
{
  //
  if      (     m_data.empty () ) { return m_complementary ? 1.0 : 0.0 ; }              
  else if ( x < m_data.front () ) { return m_complementary ? 1.0 : 0.0 ; } 
  else if ( x > m_data.back  () ) { return m_complementary ? 0.0 : 1.0 ; } 
  //
  const double result = double ( rank ( x ) ) / m_data.size () ;
  return m_complementary ? ( 1 - result ) : result ; 
}
// ============================================================================
// the main method 
// ============================================================================
Ostap::Math::ValueWithError
Ostap::Math::ECDF::estimate
( const double x ) const
{
  static const Ostap::Math::ValueWithError s_VE_zero { 0.0 , 0.0 } ;
  static const Ostap::Math::ValueWithError s_VE_one  { 1.0 , 0.0 } ;
  //
  const std::size_t NN = m_data.size() ;
  //
  if      (     m_data.empty () ) { return m_complementary ? s_VE_one : s_VE_zero ; } 
  else if ( x < m_data.front () ) { return Ostap::Math::binomEff ( m_complementary ? NN : 0u , NN ) ; }
  else if ( x > m_data.back  () ) { return Ostap::Math::binomEff ( m_complementary ? 0u : NN , NN ) ; }
  //
  const std::size_t success  =
    std::upper_bound ( m_data.begin () , m_data.end () , x ) - m_data.begin() ;
  //
  return Ostap::Math::binomEff ( m_complementary ? NN - success : success , NN ) ;
}
// ============================================================================
// add a value to data container  
// ============================================================================
Ostap::Math::ECDF& 
Ostap::Math::ECDF::add
( const double value  )
{
  if ( !std::isfinite ( value ) ) { return *this ; } 
  auto where = std::upper_bound ( m_data.begin () , m_data.end   () , value ) ;
  m_data   .insert ( where , value ) ;
  m_counter.add    ( value ) ;
  return *this ;
}
// ============================================================================
// add values to data container  
// ============================================================================
Ostap::Math::ECDF&
Ostap::Math::ECDF::add
( const Ostap::Math::ECDF& values )
{
  /// prepare the output 
  Data tmp   ( values.size() + m_data.size () ) ;
  /// merge two sorted containers 
  std::merge ( values.m_data.begin () ,                     
               values.m_data.end   () ,
               m_data.begin        () ,
               m_data.end          () ,                     
               tmp.begin           () ) ;
  /// swap the merged result  with own data 
  std::swap ( m_data , tmp ) ;
  //
  m_counter += values.m_counter ;
  // 
  return *this ;
}
// ============================================================================
// add a value to data container  
// ============================================================================
Ostap::Math::ECDF& 
Ostap::Math::ECDF::add
( const Ostap::Math::ECDF::Data& values )
{ return add ( values.begin() , values.end() ) ; }
// ============================================================================
Ostap::Math::ECDF
Ostap::Math::ECDF::__add__  ( const double                    x ) const 
{ ECDF c { *this } ; c.add ( x ) ; return c ; }
// ============================================================================
Ostap::Math::ECDF
Ostap::Math::ECDF::__add__  ( const Ostap::Math::ECDF&        x ) const 
{ ECDF c { *this } ; c.add ( x ) ; return c ; }
// ============================================================================
Ostap::Math::ECDF
Ostap::Math::ECDF::__add__  ( const Ostap::Math::ECDF::Data&  x ) const 
{ ECDF c { *this } ; c.add ( x ) ; return c ; }
// ============================================================================
// get ranks of the elements in the (pooled) sample
// ============================================================================
Ostap::Math::ECDF::Ranks
Ostap::Math::ECDF::ranks
( const Ostap::Math::ECDF& sample ) const
{
  const Data::size_type N  = size() ;
  // fill output array with N
  Ranks result ( sample.size () ,  N ) ;
  Data::size_type NS= sample.size() ;
  for ( Data::size_type i = 0 ; i < NS ; ++i )
    {
      Data::size_type r = rank ( sample.m_data [ i ] ) ;
      result [ i ] = r ;
      // try to be a bit more efficient, the rest of array is filled with N 
      if ( N <= r ) { break ; }
    }
  return result ;
}
// ============================================================================
/*  assuming that x comes from the same distribution 
 *  return transformed value  \f$ g = f(x) \f$, such that 
 *  \f$ g \f$  has Gaussian distribution
 */
// ============================================================================
double Ostap::Math::ECDF::gauss   ( const double x ) const
{ return Ostap::Math::probit ( uniform ( x ) ) ; }
// ============================================================================
/*  assuming that x comes from the same distribution 
 *  return transformed value  \f$ u = f(x) \f$, such that 
 *  \f$ u \f$  has uniform distribution for \f$ 0 \le  u \le 1 \f$ 
 */
// ============================================================================
double Ostap::Math::ECDF::uniform ( const double x ) const
{
  return 
    ( ( x < xmin () ) ? (       1.0 / size () ) :
      ( x > xmax () ) ? ( 1.0 - 1.0 / size () ) : 
      ( std::lower_bound ( m_data.begin () , m_data.end () , x ) - m_data.begin() ) * 1.0 / size () ) ;
}
// =============================================================================
/*  get p-quantile using Hyndman-Fan estimator 
 *  @see https://arxiv.org/abs/2304.07265
 *  @see Andrey Akinshin, "Weighted quantile estimators", arXiv:2304.07265     
 */
// =============================================================================
double Ostap::Math::ECDF::quantile
( const double                               p ,
  const Ostap::QuantileTypes::HyndmanFanType t ) const 
{
  //
  if      ( !p     || s_zero  ( p     ) || p < 0 ) { return low_edge  () ; }
  else if ( 1 == p || s_equal ( p , 1 ) || p > 1 ) { return high_edge () ; }
  //
  Ostap::Assert ( 0 < p && p < 1     , 
                  "Invalid probability"                      , 
                  "Ostap::Math::ECDF::quantile"              , 
                  INVALID_PROBABILITY , __FILE__  , __LINE__ ) ;
  //
  if ( 1 == size() ) { return m_data.front() ; }
  //
  const Ostap::Math::HyndmanFan estimator { t , false } ;
  return estimator.quantile ( m_data.begin () , m_data.end   () , p ) ;
}
// =============================================================================
/*  Get Harrell-Davis estimator for quantile function
 *  @param p  (INPUT) quantile 
 *  @retiurn Harrel-Davis quantile estimator
 *  @see https://doi.org/10.1093/biomet/69.3.635
 *  @see F.E. Harrel and C.E.Davis,  "A new distribution-free quantile estimator",
 *       Biometrika 63.9 (Dec 1982), pp. 635-640
 */
// =============================================================================
double Ostap::Math::ECDF::quantile
( const double                                     p ,
  const Ostap::QuantileTypes::HarrellDavisType& /* t */ ) const
{
  //
  if      ( !p     || s_zero  ( p     ) || p < 0 ) { return low_edge  () ; }
  else if ( 1 == p || s_equal ( p , 1 ) || p > 1 ) { return high_edge () ; }
  //
  Ostap::Assert ( 0 < p && p < 1     , 
                  "Invalid probability"                      , 
                  "Ostap::Math::ECDF::quantile"              , 
                  INVALID_PROBABILITY , __FILE__  , __LINE__ ) ;
  //
  if ( 1 == size() ) { return m_data.front() ; }
  //
  
  const Ostap::Math::HarrellDavis estimator { false } ;
  return estimator.quantile ( m_data.begin () , m_data.end   () , p ) ;
}
// =============================================================================
/*  get p-quantile of distribution: \f$ 1 \le p \le1  \f$
 *  @see scipy.stats.mstats
 *
 *  Typical values for alphap, betap are:
 * 
 * - (0,1) : p(k) = k/n : linear interpolation of cdf (R type 4)
 * - (.5,.5) : p(k) = (k - 1/2.)/n : piecewise linear function (R type 5)
 * - (0,0) : p(k) = k/(n+1) : (R type 6)
 * - (1,1) : p(k) = (k-1)/(n-1): p(k) = mode[F(x[k])]. (R type 7, R default)
 * - (1/3,1/3): p(k) = (k-1/3)/(n+1/3): Then p(k) ~ median[F(x[k])].
 *   The resulting quantile estimates are approximately median-unbiased 
 *   regardless of the distribution of x. (R type 8)
 * - (3/8,3/8): p(k) = (k-3/8)/(n+1/4): Blom.
 *   The resulting quantile estimates are approximately 
 *   unbiased if x is normally distributed (R type 9)
 * - 0(.4,.4) : approximately quantile unbiased (Cunnane)
 * - (.35,.35): APL, used with PWM
 *
 *  @param p      (INPUT) quantile
 *  @param alphap (INPUT) parameter alphap \f$ 0 \le\alpha_p \le 1 \f$ 
 *  @param abetap (INPUT) parameter betap \f$ 0 \le\beta_p \le 1 \f$ 
 */    
// =============================================================================
double Ostap::Math::ECDF::quantile
( const double                                p  ,
  const Ostap::QuantileTypes::ABQuantileType& ab ) const
{
  //
  if      ( !p     || s_zero  ( p     ) || p < 0 ) { return low_edge  () ; }
  else if ( 1 == p || s_equal ( p , 1 ) || p > 1 ) { return high_edge () ; }
  //
  Ostap::Assert ( 0 < p && p < 1     , 
                  "Invalid probability"                      , 
                  "Ostap::Math::ECDF::quantile"              , 
                  INVALID_PROBABILITY , __FILE__  , __LINE__ ) ;
  //
  if ( 1 == size() ) { return m_data.front() ; }
  //
  const Ostap::Math::ABQuantile estimator { ab , false } ;
  return estimator.quantile ( m_data.begin () , m_data.end   () , p ) ;  
}
// ============================================================================
/* get quantiles of distribution: \f$ 1 \le p \le1  \f$
 *  @see scipy.stats.mstats
 *
 *  Typical values for alphap, betap are:
 * 
 * - (0,1) : p(k) = k/n : linear interpolation of cdf (R type 4)
 * - (.5,.5) : p(k) = (k - 1/2.)/n : piecewise linear function (R type 5)
 * - (0,0) : p(k) = k/(n+1) : (R type 6)
 * - (1,1) : p(k) = (k-1)/(n-1): p(k) = mode[F(x[k])]. (R type 7, R default)
 * - (1/3,1/3): p(k) = (k-1/3)/(n+1/3): Then p(k) ~ median[F(x[k])].
 *   The resulting quantile estimates are approximately median-unbiased 
 *   regardless of the distribution of x. (R type 8)
 * - (3/8,3/8): p(k) = (k-3/8)/(n+1/4): Blom.
 *   The resulting quantile estimates are approximately 
 *   unbiased if x is normally distributed (R type 9)
 * - 0(.4,.4) : approximately quantile unbiased (Cunnane)
 * - (.35,.35): APL, used with PWM
 *
 *  @param p      (INPUT) vectro of input quantile
 *  @param alphap (INPUT) parameter alphap \f$ 0 \le\alpha_p \le 1 \f$ 
 *  @param abetap (INPUT) parameter betap \f$ 0 \le\beta_p \le 1 \f$ 
 */    
// ============================================================================
std::vector<double>
Ostap::Math::ECDF::quantiles 
( const std::vector<double>&                  p  ,
  const Ostap::QuantileTypes::ABQuantileType& ab ) const
{
  //
  Ostap::Assert ( !p.empty() && std::all_of ( p .begin() , p.end() ,                                              
                                              [](double w) { return 0 <= w && w <= 1 ; } ) ,
                  "Invalid probabilities"                    , 
                  "Ostap::Math::ECDF::quantiles"             , 
                  INVALID_PROBABILITY , __FILE__  , __LINE__ ) ;
  //
  const Ostap::Math::ABQuantile estimator { ab , false } ;
  return estimator.quantiles ( m_data.begin () , m_data.end   () , p ) ;  
}
// ============================================================================
/*  Use Harrel-Davis estimator for quantile function
 *  @param p  (INPUT) vector of input probabilities quantile 
 *  @return Harrel-Davis quantile estimator
 *  @see https://doi.org/10.1093/biomet/69.3.635
 *  @see F.E. Harrel and C.E.Davis,  "A new distribution-free quantile estimator",
 *       Biometrika 63.9 (Dec 1982), pp. 635-640
 *  @attention It could be rather CPU expensive 
 */
// ============================================================================
std::vector<double>
Ostap::Math::ECDF::quantiles 
( const std::vector<double>&                       p    ,
  const Ostap::QuantileTypes::HarrellDavisType& /* t */ ) const
{
  //
  Ostap::Assert ( !p.empty() && std::all_of ( p .begin() , p.end() ,                                              
                                              [] ( double w ) { return 0 <= w && w <= 1 ; } ) ,
                  "Invalid probabilities"                    , 
                  "Ostap::Math::ECDF::quantiles"             , 
                  INVALID_PROBABILITY , __FILE__  , __LINE__ ) ;
  //
  const Ostap::Math::HarrellDavis estimator { false } ;
  return estimator.quantiles ( m_data.begin () , m_data.end   () , p ) ;
}
// ============================================================================
/*  get p-quantile using Hyndman-Fan estimator 
 *  @see https://arxiv.org/abs/2304.07265
 *  @see Andrey Akinshin, "Weighted quantile estimators", arXiv:2304.07265     
 */
// ============================================================================
std::vector<double>
Ostap::Math::ECDF::quantiles 
( const std::vector<double>&                 p ,
  const Ostap::QuantileTypes::HyndmanFanType t ) const
{
  //
  Ostap::Assert ( !p.empty() && std::all_of ( p .begin() , p.end() ,                                              
                                              [] ( double w ) { return 0 <= w && w <= 1 ; } ) ,
                  "Invalid probabilities"                    , 
                  "Ostap::Math::ECDF::quantiles"             , 
                  INVALID_PROBABILITY , __FILE__  , __LINE__ ) ;
  //
  const Ostap::Math::HyndmanFan estimator { t , false } ;
  return estimator.quantiles ( m_data.begin () , m_data.end   () , p ) ;
}
// ============================================================================
/* statistics (as statistics)
 * @param stat (UPDATE) input statistic object
 * @return updated statistics object
 */
// =============================================================================
Ostap::Math::Statistic& 
Ostap::Math::ECDF::statistics
( Ostap::Math::Statistic& stat ) 
{
  for ( auto v : m_data ) { stat.update ( v ) ; } 
  return stat ;
}
// ============================================================================
// project data content into 1D histogram
// ============================================================================
void Ostap::Math::ECDF::project 
( TH1& histo ) const 
{
  Ostap::Assert ( 1 == histo.GetDimension()      , 
                  "Invalild histogram dimension" , 
                  "Ostap::Math::ECDF::project"   , 
                  INVALID_TH1                    ) ; 
  histo.Reset() ;
  if ( !histo.GetSumw2() ) { histo.Sumw2() ; }
  histo.FillN ( m_data.size () , m_data.data () , nullptr ) ;
}
// ============================================================================
// low_edge <= xmin 
// ============================================================================
double Ostap::Math::ECDF::low_edge  () const
{ return m_data.empty() ? 
  -std::numeric_limits<double>::max () : 
  Ostap::Math::low_edge ( xmin () ) ; } 
// ============================================================================
///  xmax < high_edge 
// ============================================================================
double Ostap::Math::ECDF::high_edge () const
{
  return m_data.empty() ?
  +std::numeric_limits<double>::max () :
  Ostap::Math::high_edge ( xmax () ) ;
}
// =============================================================================
// Get  empirical characteristic function 
// ============================================================================
std::complex<double> Ostap::Math::ECDF::ecf 
( const double t ) const
{
  const auto& s = data () ;
  if ( s.empty () ) { return { 0.0, 0.0 } ; }

  const double n  = static_cast<double> ( s.size () ) ;
  const double mu = this -> mean () ; 

  double cos_sum = 0.0 ;
  double sin_sum = 0.0 ;

  for ( const auto& val : s )
  {
    const double angle = t * ( val - mu ) ;
    cos_sum += std::cos ( angle ) ;
    sin_sum += std::sin ( angle ) ;
  }

  const double inv_n = 1.0 / n ;
  const std::complex<double> centered_ecf ( cos_sum * inv_n, sin_sum * inv_n ) ;

  // recostruct the phase : e^{i * t * mu}
  const double phase = t * mu ;
  const std::complex<double> phase_factor ( std::cos ( phase ), std::sin ( phase ) ) ;
  //
  return centered_ecf * phase_factor ;
}
// ============================================================================
// For weighted data 
// ============================================================================
/*  check that WECDF is OK: 
 *  - there are some entries
 *  - sum of weigths is positive 
 *  - sum of squaed weigths is positive 
 *  - remove elments <code>!std::isfinite</code>
 */
// ============================================================================
Ostap::Math::WECDF&
Ostap::Math::WECDF::cleanup ()
{
  // find invalid elements 
  Data::iterator remove = this->remove_bad ( m_data.begin () , m_data.end   () ) ;
  // remove them! 
  m_data.erase ( remove , m_data.end() ) ; 
  //
  return *this ;
}
// ============================================================================
// constructor 
// ============================================================================
Ostap::Math::WECDF::WECDF
( const bool                      complementary )
  : m_data          ( )
  , m_complementary ( complementary ) 
  , m_counter       ( ) 
{} 
// ============================================================================
/* Constructor from  data
 *  data must be non-empty!
 */ 
// ============================================================================
Ostap::Math::WECDF::WECDF
( const Ostap::Math::WECDF::Data& data          ,
  const bool                      complementary )
  : m_data          ( data )
  , m_complementary ( complementary ) 
  , m_counter       ( ) 
{
  // (1) remove bad elements 
  cleanup () ;
  // (2) sort it
  std::sort ( m_data.begin() , m_data.end() , COMPARE () ) ;  
  // (3) update counter
  for ( const auto& v : m_data ) { m_counter.add  ( v ) ; } 
}
// ============================================================================
/*  Constructor from data
 *  data must be non-empty!
 */ 
// ============================================================================
Ostap::Math::WECDF::WECDF
( const Ostap::Math::ECDF::Data&  data          ,
  const Ostap::Math::ECDF::Data&  weights       ,
  const double                    weight        , 
  const bool                      complementary )
  : WECDF ( complementary ) 
{
  //
  add ( data , weights , weight ) ;
}
// ============================================================================
// Standard constructor from  data
// ============================================================================
Ostap::Math::WECDF::WECDF
( const Ostap::Math::ECDF::Data&  data          ,
  const double                    weight        , 
  const bool                      complementary )
  : WECDF ( complementary ) 
{
  add ( data , weight ) ;
}
// ============================================================================
Ostap::Math::WECDF::WECDF
( const Ostap::Math::ECDF& right         ,
  const double             weight        , 
  const bool               complementary )
  : WECDF ( complementary ) 
{
  add ( right , weight ) ;
}
// ============================================================================
Ostap::Math::WECDF::WECDF
( const Ostap::Math::WECDF& right         ,
  const double              weight        , 
  const bool                complementary )
  : WECDF ( complementary ) 
{
  ///
  if ( std::isfinite ( weight ) && weight )
  {
    /// copy data 
    m_data = right.m_data ;
    /// scale data 
    if ( 1 == weight || s_equal ( 1 , weight ) ) { m_counter = right.m_counter ; }
    else
    {
      for ( auto& entry : m_data )
      {
        const double ww  = weight * entry.weight()      ;
        entry            = Entry ( entry.value() , ww ) ; 
        m_counter.add ( entry ) ;
      }
    }
  }
}
// ============================================================================
// merge two objects 
// ============================================================================
Ostap::Math::WECDF
Ostap::Math::WECDF::merge
( const Ostap::Math::WECDF& right ) const 
{ WECDF result { *this } ; result.add ( right ) ; return result  ; }
// ============================================================================
// merge two objects 
// ============================================================================
Ostap::Math::WECDF
Ostap::Math::WECDF::merge
( const Ostap::Math::ECDF&  right ) const 
{ WECDF result { *this } ; result.add ( right ) ; return result  ; }
// ============================================================================
// swap two objects 
// ============================================================================
void Ostap::Math::WECDF::swap
( Ostap::Math::WECDF& right )
{
  std::swap ( m_data          , right.m_data          ) ;
  std::swap ( m_complementary , right.m_complementary ) ;
  m_counter.swap ( right.m_counter ) ;
}
// ============================================================================
/** scale all weights by a factor s
 *  - no action is s if not finite or one 
 *  - reset if s is zero
 */
// ============================================================================
Ostap::Math::WECDF&
Ostap::Math::WECDF::scale
( const double s )
{
  /// no action 
  if ( !std::isfinite ( s ) || 1 == s || s_equal ( s , 1 ) ) { return *this ; }
  //
  /// clear/reset/erase 
  if ( !s ) { m_data.clear () ; m_counter.reset() ; return *this ; }
  //
  /// scale
  m_counter.reset () ;
  for ( auto& entry : m_data )
  {
    const double ww = entry.weight() * s  ; 
    entry = Entry ( entry.value () , ww ) ; 
    m_counter.add ( entry ) ;
  }
  //
  return *this ;
}
// ============================================================================

// ============================================================================
// add a value to data container  
// ============================================================================
Ostap::Math::WECDF&
Ostap::Math::WECDF::add
( const Ostap::Math::WECDF::Entry& entry ) 
{
  if ( !entry.valid() ) { return *this ; }
  //
  const double value  = entry.value  ()  ;
  const double weight = entry.weight ()  ;
  //
  auto where = std::upper_bound ( m_data.begin () , m_data.end () , entry , COMPARE () ) ;
  m_data.insert ( where , entry  ) ;
  // update the counter 
  m_counter.add ( value , weight ) ;
  return *this ;
}
// ============================================================================
// add values to data container  
// ============================================================================
Ostap::Math::WECDF&
Ostap::Math::WECDF::add
( const Ostap::Math::WECDF& values , 
  const double              weight )    
{
  if ( !std::isfinite ( weight ) || !weight ) { return *this ; }
  
  // allocate temporary storage 
  Data tmp ( m_data.size() + values.size() ) ;
  //
  /// apply additional weight?
  if ( 1 != weight && !s_equal ( 1 , weight ) )
  { 
    Data scaled_data { values.m_data } ;
    for ( auto& v : scaled_data )
    {
      const double ww = weight * v.weight() ;
      v = Entry ( v.value() , ww ) ;
    }
    //
    std::merge ( m_data.begin      () ,
                 m_data.end        () ,
                 scaled_data.begin () ,
                 scaled_data.end   () ,
                 tmp.begin         () ,
                 COMPARE           () ) ;
    // update counter 
    for ( const auto& v : scaled_data) { m_counter.add ( v ) ; }
    //
    std::swap ( m_data , tmp  ) ;
    return *this ; 
  }
  //
  /// simple merge 
  std::merge ( m_data.begin        () ,
               m_data.end          () ,
               values.m_data.begin () ,
               values.m_data.end   () ,
               tmp.begin           () ,
               COMPARE             () ) ;
  // update counter 
  m_counter += values.m_counter ; 
  ///
  std::swap ( m_data , tmp  ) ;
  return *this ;
}

// ============================================================================
// add values to data container  
// ============================================================================
Ostap::Math::WECDF&
Ostap::Math::WECDF::add
( const Ostap::Math::ECDF& values , 
  const double             weight )  
{
  if ( !std::isfinite ( weight ) || !weight ) { return *this ; } 
  //  
  Data aux {} ; aux.reserve ( values.size() ) ; 
  for ( auto d : values.data() ) { aux.emplace_back ( d , weight ) ; }
  //
  Data tmp   ( m_data.size() + aux.size() ) ;
  /// merge two sorted containers 
  std::merge ( m_data.begin () ,
               m_data.end   () ,
               aux.begin    () ,
               aux.end      () ,
               tmp.begin    () ,
               COMPARE      () ) ;
  ///
  std::swap ( m_data , tmp  ) ;
  ///
  /// update counter 
  for ( const auto& v : aux ) { m_counter.add ( v ) ; }
  return *this ;
}
// ============================================================================
// add values to data container  
// ============================================================================
Ostap::Math::WECDF&
Ostap::Math::WECDF::add
( const Ostap::Math::ECDF::Data& values ,
  const double                   weight ) 
{
  if ( !std::isfinite ( weight ) || !weight ) { return *this ; }
  //
  /// (1) create temporary array 
  Data values2 {} ; values2.reserve ( values.size() ) ;
  /// (2) fill it with on-fly removal of bad values  
  for ( auto d : values ) { if ( std::isfinite ( d ) ) { values2.emplace_back ( d , weight ) ; } }
  /// (3) sort it 
  std::sort  ( values2.begin() , values2.end  () , COMPARE () ) ;        
  /// (4) one more temporary  dataset 
  Data tmp   ( m_data.size() + values2.size() ) ;  
  /// (5) merge two sorted containers 
  std::merge ( m_data.begin  () ,
               m_data.end    () ,
               values2.begin () ,
               values2.end   () ,
               tmp.begin     () ,
               COMPARE       () ) ;
  /// (6) swap containers 
  std::swap ( m_data , tmp ) ;
  /// (7) update counters 
  for ( const auto& v : values2 ) { m_counter.add ( v ) ; }
  return *this ;
}  
// ============================================================================
// add values to data container  
// ============================================================================
Ostap::Math::WECDF&
Ostap::Math::WECDF::add
( const Ostap::Math::WECDF::Data& values ,
  const double                    weight ) 
{
  // ATTENTION!
  if ( !std::isfinite ( weight ) || !weight ) { return *this ; } 
  //
  /// (1) make local copy 
  Data values2 { values } ;
  /// (2) scale it if needed
  if ( 1 != weight && !s_equal ( 1 , weight ) )
  {
    for ( auto& entry : values2 )
    {
      const double ww = weight * entry.weight () ;
      entry = Entry ( entry.value () , ww ) ;
    }
  }
  ///
  /// (3) remove bad elements 
  Data::iterator remove = remove_bad ( values2.begin () , values2.end   () ) ; 
  if ( values2.end() != remove ) { values2.erase ( remove , values2.end() ) ; } 
  /// (4) sort it 
  std::sort ( values2.begin() , values2.end  () , COMPARE () ) ;      
  ///
  /// (5) temporary  dataset 
  Data tmp   ( m_data.size() + values2.size() ) ;  
  /// (6) merge two sorted containers 
  std::merge ( m_data.begin  () ,
               m_data.end    () ,
               values2.begin () ,
               values2.end   () ,
               tmp.begin     () ,
               COMPARE       () ) ;
  /// (7) swap containers 
  std::swap ( m_data , tmp ) ;
  /// (8) update counters 
  for ( const auto& v : values2 ) { m_counter.add ( v ) ; }
  return *this ;
}
// ============================================================================
// add values to data container  
// ============================================================================
Ostap::Math::WECDF&
Ostap::Math::WECDF::add
( const Ostap::Math::ECDF::Data& values  ,
  const Ostap::Math::ECDF::Data& weights , 
  const double                   weight  ) 
{
  //
  // ATTENTION!
  if ( !std::isfinite ( weight ) || !weight ) { return *this ; } 
  //
  Ostap::Assert ( values.size() == weights.size() , 
                  "Mismatch values/weights size"  , 
                  "Ostap::Math::WECDF::add"       ,
                  INVALID_VALUES_WEIGHTS_MATCH    , __FILE__ , __LINE__ ) ;
  //
  /// (1)  merge/zip two containers 
  Data values2 ( values.size () ) ;
  std::transform ( values .begin () ,
                   values .end   () ,
                   weights.begin () ,
                   values2.begin () ,
                   [weight] ( const double v , const double w )
                   { return std::make_pair ( v , w * weight ) ; } ) ;

  /// (2) remove bad elements 
  Data::iterator remove = remove_bad  ( values2.begin () , values2.end   () ) ;
  if ( values2.end() != remove ) { values2.erase ( remove , values2.end() ) ; } 
  ///
  /// (4) sort it 
  std::sort ( values2.begin() , values2.end  () , COMPARE () ) ;      
  /// (5) temporary  dataset 
  Data tmp   ( m_data.size() + values2.size() ) ;  
  /// (6) merge two sorted containers 
  std::merge ( m_data.begin  () ,
               m_data.end    () ,
               values2.begin () ,
               values2.end   () ,
               tmp.begin     () ,
               COMPARE       () ) ;
  /// (7) swap containers 
  std::swap ( m_data , tmp ) ;
  /// (8) update counters 
  for ( const auto& v : values2 ) { m_counter.add ( v ) ; }
  return *this ;
}
// ============================================================================
// the main method 
// ============================================================================
double Ostap::Math::WECDF::evaluate   ( const double x ) const
{
  //
  if      ( m_data.empty () ) { return m_complementary ? 1.0 : 0.0 ; }              
  else if ( x < xmin ()     ) { return m_complementary ? 1.0 : 0.0 ; } 
  else if ( x > xmax ()     ) { return m_complementary ? 0.0 : 1.0 ; } 
  //
  const Entry entry { x , 1.0 } ;
  // NB: note the comparison criteria! 
  auto found = std::upper_bound ( m_data.begin () , m_data.end () , entry , COMPARE () ) ;
  //
  const double wsum   = ( found == m_data.end() ) ? sumw() : sumw ( found - m_data.begin() ) ;
  const double result = wsum / sumw ()  ;
  //
  return m_complementary ? ( 1 - result ) : result ; 
}
// ============================================================================
// the main method 
// ============================================================================
Ostap::Math::ValueWithError
Ostap::Math::WECDF::estimate ( const double x ) const
{
  //
  static const Ostap::Math::ValueWithError s_VE_zero { 0.0 , 0.0 } ;
  static const Ostap::Math::ValueWithError s_VE_one  { 1.0 , 0.0 } ;
  //
  if  ( m_data.empty () ) { return m_complementary ? s_VE_one : s_VE_zero ; } 
  //
  const std::size_t NN = m_data.size() ;
  //
  typedef Ostap::Math::ValueWithError  VE ;
  //
  const VE all  { sumw () , sumw2 () } ;
  //
  if      ( x < xmin () )
  {
    const VE none { 0 , m_data.front().weight2 () } ;
    return m_complementary ?
      Ostap::Math::binomEff2 ( all  , none ) :
      Ostap::Math::binomEff2 ( none , all  ) ; }
  else if ( x > xmax () )
  {
    const VE none { 0 , m_data.back().weight2 () } ;
    return m_complementary ?
      Ostap::Math::binomEff2 ( none , all  ) :
      Ostap::Math::binomEff2 ( all  , none ) ;
  }
  //
  const Entry entry { x , 1.0 } ;
  // NB: note the comparison criteria! 
  auto found = std::upper_bound ( m_data.begin () , m_data.end () , entry , COMPARE () ) ;
  //
  const double wsum  = ( found == m_data.end() ) ? sumw  () : sumw  ( found - m_data.begin() ) ;
  const double w2sum = ( found == m_data.end() ) ? sumw2 () : sumw2 ( found - m_data.begin() ) ;
  //  
  const VE acc {           wsum ,           w2sum } ;
  const VE rej { sumw () - wsum , sumw2() - w2sum } ;
  //
  return m_complementary ?
    Ostap::Math::binomEff2 ( acc , rej ) : 
    Ostap::Math::binomEff2 ( rej , acc ) ;
}
// ============================================================================


namespace
{
  // Helper to convert tie-block weights into a rank for the requested mode:
  // - Lower: w_less              (strictly < x, weighted lower_bound)
  // - Mid:   w_less + 0.5 * w_eq (midrank, symmetric tie handling)
  // - Upper: w_less + w_eq       (<= x, weighted upper_bound / default)
  inline double rank_from_weights
  ( const double                        w_less ,
    const double                        w_eq   ,
    const Ostap::Math::WECDF::RankMode  mode   )
  {
    switch ( mode )
    {
      case Ostap::Math::WECDF::RankMode::Lower : return w_less ;
      case Ostap::Math::WECDF::RankMode::Mid   : return w_less + 0.5 * w_eq ;
      case Ostap::Math::WECDF::RankMode::Upper : return w_less +       w_eq ;
      default                                  : return w_less +       w_eq ;
    }
  }
}

// ============================================================================
// Weighted rank of a single abscissa x according to the selected RankMode
// ============================================================================
double Ostap::Math::WECDF::rank
( const double   x    ,
  const RankMode mode ) const
{
  if ( m_data.empty() ) { return 0.0 ; }

  const Entry entry { x , 1.0 } ;
  // Locate the tie range [it_lo, it_hi) by abscissa x
  const auto  it_lo = std::lower_bound ( m_data.begin() , m_data.end() , entry , COMPARE() ) ;
  const auto  it_hi = std::upper_bound ( it_lo          , m_data.end() , entry , COMPARE() ) ;

  // Sum weights strictly less than x
  double w_less = 0.0 ;
  for ( auto it = m_data.begin() ; it != it_lo ; ++it ) { w_less += it->weight() ; }

  // Tie-block weight is only needed for Mid and Upper; Lower stays 0.0
  double w_eq = 0.0 ;
  if ( mode != RankMode::Lower )
  {
    for ( auto it = it_lo ; it != it_hi ; ++it ) { w_eq += it->weight() ; }
  }

  return rank_from_weights ( w_less , w_eq , mode ) ;
}

// ============================================================================
// Weighted ranks for all entries of a WECDF in a single O(N + M) pass
// ============================================================================
Ostap::Math::WECDF::Ranks
Ostap::Math::WECDF::ranks
( const Ostap::Math::WECDF& sample ,
  const RankMode            mode   ) const
{
  const std::size_t NS = sample.size() ;
  Ranks result ( NS , 0.0 ) ;
  if ( 0 == NS || m_data.empty() ) { return result ; }

  const double      w_tot = sumw() ;
  const std::size_t ND    = m_data.size() ;
  std::size_t       i     = 0 ;     // current index in sorted reference m_data
  double            cum_w = 0.0 ;   // cumulative weight strictly before m_data[i]

  for ( std::size_t j = 0 ; j < NS ; )
  {
    const double x = sample.data( j ) ;

    // Advance cumulative weight up to the first entry >= x
    while ( i < ND && m_data[i].data() < x )
    {
      cum_w += m_data[i].weight() ;
      ++i ;
    }

    // All reference entries are below the remaining queries -> total weight
    if ( i == ND )
    {
      for ( ; j < NS ; ++j ) { result[j] = w_tot ; }
      break ;
    }

    // Accumulate weight of all reference entries tied at x
    std::size_t k = i ;
    double block_w = 0.0 ;
    while ( k < ND && m_data[k].data() == x )
    {
      block_w += m_data[k].weight() ;
      ++k ;
    }

    const double r = rank_from_weights ( cum_w , block_w , mode ) ;
    // Assign the rank to all duplicate queries at x in sample
    while ( j < NS && sample.data( j ) == x )
    {
      result[j] = r ;
      ++j ;
    }
  }
  return result ;
}

// ============================================================================
// Weighted ranks for all entries of an unweighted ECDF in one O(N + M) pass
// ============================================================================
Ostap::Math::WECDF::Ranks
Ostap::Math::WECDF::ranks
( const Ostap::Math::ECDF& sample ,
  const RankMode           mode   ) const
{
  const std::size_t NS = sample.size() ;
  Ranks result ( NS , 0.0 ) ;
  if ( 0 == NS || m_data.empty() ) { return result ; }

  const double      w_tot = sumw() ;
  const std::size_t ND    = m_data.size() ;
  std::size_t       i     = 0 ;     // current index in sorted reference m_data
  double            cum_w = 0.0 ;   // cumulative weight strictly before m_data[i]

  for ( std::size_t j = 0 ; j < NS ; )
  {
    const double x = sample.data( j ) ;

    // Advance cumulative weight up to the first entry >= x
    while ( i < ND && m_data[i].data() < x )
    {
      cum_w += m_data[i].weight() ;
      ++i ;
    }

    // All reference entries are below the remaining queries -> total weight
    if ( i == ND )
    {
      for ( ; j < NS ; ++j ) { result[j] = w_tot ; }
      break ;
    }

    // Accumulate weight of all reference entries tied at x
    std::size_t k = i ;
    double block_w = 0.0 ;
    while ( k < ND && m_data[k].data() == x )
    {
      block_w += m_data[k].weight() ;
      ++k ;
    }

    const double r = rank_from_weights ( cum_w , block_w , mode ) ;
    // Assign the rank to all duplicate queries at x in sample
    while ( j < NS && sample.data( j ) == x )
    {
      result[j] = r ;
      ++j ;
    }
  }
  return result ;
}

// ============================================================================  
/* statistics (as statistics)
 * @param stat (UPDATE) input statistic object
 * @return updated statistics object
 */
// =============================================================================
Ostap::Math::WStatistic& 
Ostap::Math::WECDF::statistics
( Ostap::Math::WStatistic& stat ) 
{
  for ( const auto& v : m_data ) { stat.update ( v ) ; } 
  return stat ;
}
// ============================================================================
/* Get Harrel-Davis estimator for quantile function
 *  @param p  (INPUT) quantile 
 *  @retiurn Harrel-Davis quantile estimator
 *
 *  @see https://arxiv.org/abs/2304.07265
 *  @see Andrey Akinshin, "Weighted quantile estimators", arXiv:2304.07265
 *   
 *  @see https://doi.org/10.1093/biomet/69.3.635
 *  @see F.E. Harrel and C.E.Davis,  "A new distribution-free quantile estimator",
 *       Biometrika 63.9 (Dec 1982), pp. 635-640
 */
// ============================================================================
double Ostap::Math::WECDF::quantile
( const double                                     p    ,
  const Ostap::QuantileTypes::HarrellDavisType& /* t */ ) const 
{
  //
  if      ( !p     || s_zero  ( p     ) || p < 0 ) { return low_edge  () ; }
  else if ( 1 == p || s_equal ( p , 1 ) || p > 1 ) { return high_edge () ; }
  //
  Ostap::Assert ( 0 < p && p < 1     , 
                  "Invalid probability"                      , 
                  "Ostap::Math::WECDF::quantile"             , 
                  INVALID_PROBABILITY , __FILE__  , __LINE__ ) ;
  //
  const double w  = sumw  () ;
  const double w2 = sumw2 () ;
  //
  Ostap::Assert (  0 < w   , 
                   "Invalid sum of weights!"            , 
                   "Ostap::Math::WECDF::quantile"       , 
                   INVALID_SUMW  , __FILE__  , __LINE__ ) ;
  //
  Ostap::Assert (  0 < w2  , 
                   "Invalid sum of squared weights!"    , 
                   "Ostap::Math::WECDF::quantile"       , 
                   INVALID_SUMW2 , __FILE__  , __LINE__ ) ;
  //
  if ( 1 == size() ) { return m_data.front().value () ; }
  //
  const Ostap::Math::WHarrellDavis estimator { false } ;
  return estimator.quantile ( m_data.begin () , m_data.end () , p , w , w2 ) ;
}
// ============================================================================
/*  Get Harrel-Davis estimator for quantile function
 *  @param p  (INPUT) quantile 
 *  @retiurn Harrel-Davis quantile estimator
 *
 *  @see https://arxiv.org/abs/2304.07265
 *  @see Andrey Akinshin, "Weighted quantile estimators", arXiv:2304.07265
 *   
 *  @see https://doi.org/10.1093/biomet/69.3.635
 *  @see F.E. Harrel and C.E.Davis,  "A new distribution-free quantile estimator",
 *       Biometrika 63.9 (Dec 1982), pp. 635-640
 */
// ============================================================================
double Ostap::Math::WECDF::quantile
( const double                                    p     ) const
{
  const Ostap::QuantileTypes::HarrellDavisType t {} ;
  return quantile ( p , t ) ;
}
// ============================================================================
/*  Get (weighted) Harrel-Davis estimator for quantiles 
 *  @param ps  (INPUT) input vector of quantiles
 *  @retiurn Harrel-Davis quantile estimator
 *  @see https://doi.org/10.1093/biomet/69.3.635
 *  @see F.E. Harrel and C.E.Davis,  "A new distribution-free quantile estimator",
 *       Biometrika 63.9 (Dec 1982), pp. 635-640
 *  @attention It could be rather CPU expensive 
 */
// ============================================================================
std::vector<double>
Ostap::Math::WECDF::quantiles
( const std::vector<double>&   p ) const
{
  //
  Ostap::Assert ( !p.empty() && std::all_of ( p .begin() , p.end() ,                                              
                                              [](double w) { return 0 <= w && w <= 1 ; } ) ,
                  "Invalid probabilities"                    , 
                  "Ostap::Math::ECDF::quantiles"             , 
                  INVALID_PROBABILITY , __FILE__  , __LINE__ ) ;
  //
  const double w  = sumw  () ;
  const double w2 = sumw2 () ;
  //
  Ostap::Assert (  0 < w   , 
                   "Invalid sum of weights!"            , 
                   "Ostap::Math::WECDF::quantiles"       , 
                   INVALID_SUMW  , __FILE__  , __LINE__ ) ;
  //
  Ostap::Assert (  0 < w2  , 
                   "Invalid sum of squared weights!"    , 
                   "Ostap::Math::WECDF::quantiles"       , 
                   INVALID_SUMW2 , __FILE__  , __LINE__ ) ;
  //
  const Ostap::Math::WHarrellDavis estimator { false } ;
  return estimator.quantiles ( m_data.begin () , m_data.end () , p , w , w2 ) ;
}
// ============================================================================
// project data content into 1D histogram[
// ============================================================================
void Ostap::Math::WECDF::project 
( TH1& histo ) const 
{
  Ostap::Assert ( 1 == histo.GetDimension()      , 
                  "Invalid histogram dimension" , 
                  "Ostap::Math::ECDF::project"   , 
                  INVALID_TH1                    ) ; 
  histo.Reset() ;
  if ( !histo.GetSumw2() ) { histo.Sumw2() ; }
  for ( const auto& item : m_data ) { histo.Fill ( item.value () , item.weight () ) ; }
}
// ============================================================================
// low_edge <= xmin 
// ============================================================================
double Ostap::Math::WECDF::low_edge  () const
{ return m_data.empty() ? -std::numeric_limits<double>::max () : xmin () ; } 
// ============================================================================
//  xmax < high_edge 
// ============================================================================
double Ostap::Math::WECDF::high_edge () const
{
  return m_data.empty() ?
    +std::numeric_limits<double>::max () :
    Ostap::Math::high_edge ( xmax () ) ;
}
// ============================================================================
// Get empirical characteristic function
// ============================================================================
std::complex<double> Ostap::Math::WECDF::ecf ( const double t ) const
{
  const auto& s = data () ;
  if ( s.empty () ) { return { 0.0, 0.0 } ; }

  const double sumw = this->sumw () ;
  if ( sumw <= 0.0 ) { return { 0.0, 0.0 } ; }

  const double mu = this->mean () ; // 

  double cos_sum = 0.0 ;
  double sin_sum = 0.0 ;

  for ( const auto& v : s )
  {
    //
    const double val = v.value  () ;
    const double w   = v.weight () ;
    //
    const double angle = t * ( val - mu ) ;
    cos_sum += w * std::cos ( angle ) ;
    sin_sum += w * std::sin ( angle ) ;
  }

  const double inv_sumw = 1.0 / sumw ;
  const std::complex<double> centered_ecf ( cos_sum * inv_sumw, sin_sum * inv_sumw ) ;

  // reconstruct the phase : e^{i * t * mu}
  const double phase = t * mu ;
  const std::complex<double> phase_factor ( std::cos ( phase ), std::sin ( phase ) ) ;

  return centered_ecf * phase_factor ;
}
// ============================================================================
//                                                                      The END 
// ============================================================================

