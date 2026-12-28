
// ============================================================================
// Include files
// ============================================================================
// STD & STL
// ============================================================================
#include <memory>
#include <map>
#include <cstring>
#include <numeric>
#include <algorithm>
#include <tuple>
#include <array>
#include <cmath>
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
  /// +/-1sigma quantile intervals 
  const std::vector<double> s_pm1SIGMA_quantiles { { Ostap::Math::gauss_cdf ( -1.0 ) , Ostap::Math::gauss_cdf ( +1.0 ) } } ;
  // ==========================================================================

  /// cached version of normalized incomplete beta-function
  double beta_inc
  ( const double alpha      ,
    const double beta       ,
    const double z          ,
    std::size_t  N  = 50000 )
  {
    typedef std::map<std::size_t,double> MAP   ;
    typedef SyncedCache<MAP>             CACHE ;
    static CACHE s_cache {} ;

    const std::size_t key { Ostap::Utils::hash_combiner ( z , alpha , beta ) } ;
    {
      CACHE::Lock lock { s_cache.mutex () } ;
      auto it = s_cache->find ( key ) ;
      if ( s_cache->end () != it ) { return it->second ; }
    }
    const double result = Ostap::Math::beta_inc ( alpha , beta , z ) ;
    {
      CACHE::Lock lock { s_cache.mutex () } ;
      if ( N < s_cache->size() ) { s_cache->clear() ; }
      s_cache->insert ( std::make_pair ( key , result ) ) ;
    }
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
    typedef std::map<std::size_t,double> MAP   ;
    typedef SyncedCache<MAP>             CACHE ;
    static CACHE s_cache {} ;

    const std::size_t key { Ostap::Utils::hash_combiner ( alpha , beta , t , dt ) } ;
    {
      CACHE::Lock lock { s_cache.mutex () } ;
      auto it = s_cache->find ( key ) ;
      if ( s_cache->end () != it ) { return it->second ; }
    }
    double result  = std::log  ( dt ) ;
    result        += ( alpha - 1 ) * std::log ( t     ) ;
    result        += ( beta  - 1 ) * std::log ( 1 - t ) ;
    result        -= Ostap::Math::lnbeta ( alpha , beta ) ;
    result         = std::exp ( result ) ;
    {
      CACHE::Lock lock { s_cache.mutex () } ;
      if ( N < s_cache->size() ) { s_cache->clear() ; }
      s_cache->insert ( std::make_pair ( key , result ) ) ;
    }
    return result ;
  }

  // ==========================================================================
  template <typename SampleContainer, typename GetSampleVal>
  Ostap::Math::ECDF::Ranks ecdf_ranks_two_pointer
  ( const Ostap::Math::ECDF::Data&     ref        ,
    const SampleContainer&             sample     ,
    const GetSampleVal&                sample_val ,
    const Ostap::Math::ECDF::RankMode  mode       )
  {
    using Rank = Ostap::Math::ECDF::Rank ;
    const std::size_t NS = sample.size() ;
    Ostap::Math::ECDF::Ranks result ( NS , 0 ) ;
    if ( 0 == NS || ref.empty() ) { return result ; }

    const std::size_t ND    = ref.size() ;
    std::size_t       i     = 0 ;
    Rank              cum_n = 0 ;

    for ( std::size_t j = 0 ; j < NS ; )
    {
      const double x = sample_val ( sample , j ) ;

      while ( i < ND && ref[i] < x )
      {
        ++cum_n ;
        ++i ;
      }

      if ( i == ND )
      {
        std::fill ( result.begin() + j , result.end() , static_cast<Rank>( ND ) ) ;
        break ;
      }

      std::size_t k       = i ;
      Rank        block_n = 0 ;
      while ( k < ND && ref[k] == x )
      {
        ++block_n ;
        ++k ;
      }

      const Rank r =
        ( Ostap::Math::ECDF::RankMode::Left == mode ) ? cum_n : ( cum_n + block_n ) ;

      while ( j < NS && sample_val ( sample , j ) == x )
      {
        result[j] = r ;
        ++j ;
      }

      i      = k ;
      cum_n += block_n ;
    }

    return result ;
  }

  template <typename SampleContainer, typename GetSampleVal>
  Ostap::Math::ECDF::MidRanks ecdf_midranks_two_pointer
  ( const Ostap::Math::ECDF::Data& ref        ,
    const SampleContainer&         sample     ,
    const GetSampleVal&            sample_val )
  {
    const std::size_t NS = sample.size() ;
    Ostap::Math::ECDF::MidRanks result ( NS , 0.0 ) ;
    if ( 0 == NS || ref.empty() ) { return result ; }

    const std::size_t ND       = ref.size() ;
    const double      total_nd = static_cast<double>( ND ) ;
    std::size_t       i        = 0 ;
    std::size_t       cum_n    = 0 ;

    for ( std::size_t j = 0 ; j < NS ; )
    {
      const double x = sample_val ( sample , j ) ;

      while ( i < ND && ref[i] < x )
      {
        ++cum_n ;
        ++i ;
      }

      if ( i == ND )
      {
        std::fill ( result.begin() + j , result.end() , total_nd ) ;
        break ;
      }

      std::size_t k       = i ;
      std::size_t block_n = 0 ;
      while ( k < ND && ref[k] == x )
      {
        ++block_n ;
        ++k ;
      }

      const double r =
        static_cast<double>( cum_n ) + 0.5 * static_cast<double>( block_n ) ;

      while ( j < NS && sample_val ( sample , j ) == x )
      {
        result[j] = r ;
        ++j ;
      }

      i      = k ;
      cum_n += block_n ;
    }

    return result ;
  }

  template <typename SampleContainer, typename GetSampleVal>
  std::vector<double> wecdf_ranks_two_pointer
  ( const Ostap::Math::WECDF::Data&    ref        ,
    const double                       total_w    ,
    const SampleContainer&             sample     ,
    const GetSampleVal&                sample_val ,
    const bool                         is_mid     ,
    const Ostap::Math::ECDF::RankMode  mode       )
  {
    const std::size_t NS = sample.size() ;
    std::vector<double> result ( NS , 0.0 ) ;
    if ( 0 == NS || ref.empty() ) { return result ; }

    const std::size_t ND    = ref.size() ;
    std::size_t       i     = 0 ;
    double            cum_w = 0.0 ;

    for ( std::size_t j = 0 ; j < NS ; )
    {
      const double x = sample_val ( sample , j ) ;

      while ( i < ND && ref[i].data() < x )
      {
        cum_w += ref[i].weight() ;
        ++i ;
      }

      if ( i == ND )
      {
        std::fill ( result.begin() + j , result.end() , total_w ) ;
        break ;
      }

      std::size_t k       = i ;
      double      block_w = 0.0 ;
      while ( k < ND && ref[k].data() == x )
      {
        block_w += ref[k].weight() ;
        ++k ;
      }

      const double r = is_mid
        ? ( cum_w + 0.5 * block_w )
        : ( ( Ostap::Math::ECDF::RankMode::Left == mode ) ? cum_w : ( cum_w + block_w ) ) ;

      while ( j < NS && sample_val ( sample , j ) == x )
      {
        result[j] = r ;
        ++j ;
      }

      i      = k ;
      cum_w += block_w ;
    }

    return result ;
  }
  // ==========================================================================
}
// ============================================================================
// Ostap::Math::ECDF
// ============================================================================
Ostap::Math::ECDF::ECDF
( const Ostap::Math::ECDF::Data&  data          ,
  const bool                      complementary )
  : Ostap::Math::ECDF::ECDF ( data.begin() , data.end() , complementary )
{}
// ============================================================================
Ostap::Math::ECDF::ECDF
( const Ostap::Math::ECDF& right         ,
  const bool               complementary )
  : ECDF ( right )
{
  m_complementary = complementary ;
}
// ============================================================================
Ostap::Math::ECDF::ECDF
( const bool complementary )
  : m_data          ()
  , m_complementary ( complementary )
  , m_counter       ()
{}
// ============================================================================
Ostap::Math::ECDF&
Ostap::Math::ECDF::cleanup ()
{
  Data::iterator remove = this->remove_bad ( m_data.begin () , m_data.end () ) ;
  m_data.erase ( remove , m_data.end() ) ;
  return *this ;
}
// ============================================================================
Ostap::Math::ECDF
Ostap::Math::ECDF::merge
( const Ostap::Math::ECDF& right ) const
{ ECDF result { *this } ; result.add ( right ) ; return result ; }
// ============================================================================
void Ostap::Math::ECDF::swap
( Ostap::Math::ECDF& right )
{
  std::swap ( m_data          , right.m_data          ) ;
  std::swap ( m_complementary , right.m_complementary ) ;
  m_counter.swap ( right.m_counter ) ;
}
// ============================================================================
double Ostap::Math::ECDF::evaluate ( const double x ) const
{
  if ( m_data.empty() ) { return m_complementary ? 1.0 : 0.0 ; }
  if ( x < xmin    () ) { return m_complementary ? 1.0 : 0.0 ; }
  if ( x > xmax    () ) { return m_complementary ? 0.0 : 1.0 ; }
  const double f = static_cast<double>( rank ( x , RankMode::Right ) ) /
                   static_cast<double>( m_data.size() ) ;
  return m_complementary ? ( 1.0 - f ) : f ;
}
// ============================================================================
Ostap::Math::ValueWithError
Ostap::Math::ECDF::estimate
( const double x ) const
{
  static const Ostap::Math::ValueWithError s_VE_zero { 0.0 , 0.0 } ;
  static const Ostap::Math::ValueWithError s_VE_one  { 1.0 , 0.0 } ;

  const std::size_t NN = m_data.size() ;
  if      (     m_data.empty () ) { return m_complementary ? s_VE_one : s_VE_zero ; }
  else if ( x < m_data.front () ) { return Ostap::Math::binomEff ( m_complementary ? NN : 0u , NN ) ; }
  else if ( x > m_data.back  () ) { return Ostap::Math::binomEff ( m_complementary ? 0u : NN , NN ) ; }

  const std::size_t success =
    std::upper_bound ( m_data.begin () , m_data.end () , x ) - m_data.begin() ;
  return Ostap::Math::binomEff ( m_complementary ? NN - success : success , NN ) ;
}
// ============================================================================
Ostap::Math::ECDF&
Ostap::Math::ECDF::add
( const double value )
{
  if ( !std::isfinite ( value ) ) { return *this ; }
  auto where = std::upper_bound ( m_data.begin () , m_data.end () , value ) ;
  m_data   .insert ( where , value ) ;
  m_counter.add    ( value ) ;
  return *this ;
}
// ============================================================================
Ostap::Math::ECDF&
Ostap::Math::ECDF::add
( const Ostap::Math::ECDF& values )
{
  Data tmp ( values.size() + m_data.size () ) ;
  std::merge ( values.m_data.begin () ,
               values.m_data.end   () ,
               m_data.begin        () ,
               m_data.end          () ,
               tmp.begin           () ) ;
  std::swap ( m_data , tmp ) ;
  m_counter += values.m_counter ;
  return *this ;
}
// ============================================================================
Ostap::Math::ECDF&
Ostap::Math::ECDF::add
( const Ostap::Math::ECDF::Data& values )
{ return add ( values.begin() , values.end() ) ; }
// ============================================================================
Ostap::Math::ECDF
Ostap::Math::ECDF::__add__ ( const double x ) const
{ ECDF c { *this } ; c.add ( x ) ; return c ; }
Ostap::Math::ECDF
Ostap::Math::ECDF::__add__ ( const Ostap::Math::ECDF& x ) const
{ ECDF c { *this } ; c.add ( x ) ; return c ; }
Ostap::Math::ECDF
Ostap::Math::ECDF::__add__ ( const Ostap::Math::ECDF::Data& x ) const
{ ECDF c { *this } ; c.add ( x ) ; return c ; }
// ============================================================================
Ostap::Math::ECDF::Rank
Ostap::Math::ECDF::rank
( const double                      x    ,
  const Ostap::Math::ECDF::RankMode mode ) const
{
  if ( m_data.empty() ) { return 0 ; }
  const auto it_lo = std::lower_bound ( m_data.begin() , m_data.end() , x ) ;
  if ( RankMode::Left == mode )
  {
    return static_cast<Rank> ( it_lo - m_data.begin() ) ;
  }
  const auto it_hi = std::upper_bound ( it_lo , m_data.end() , x ) ;
  return static_cast<Rank> ( it_hi - m_data.begin() ) ;
}
// ============================================================================
Ostap::Math::ECDF::MidRank
Ostap::Math::ECDF::mid_rank
( const double x ) const
{
  if ( m_data.empty() ) { return 0.0 ; }
  const auto it_lo = std::lower_bound ( m_data.begin() , m_data.end() , x ) ;
  const auto it_hi = std::upper_bound ( it_lo          , m_data.end() , x ) ;
  return 0.5 * static_cast<double>
    ( ( it_lo - m_data.begin() ) + ( it_hi - m_data.begin() ) ) ;
}
// ============================================================================
Ostap::Math::ECDF::Ranks
Ostap::Math::ECDF::ranks
( const Ostap::Math::ECDF&          sample ,
  const Ostap::Math::ECDF::RankMode mode   ) const
{
  return ecdf_ranks_two_pointer
    ( m_data , sample.data() ,
      [] ( const Data& c , std::size_t idx ) { return c[idx] ; } ,
      mode ) ;
}
// ============================================================================
Ostap::Math::ECDF::Ranks
Ostap::Math::ECDF::ranks
( const Ostap::Math::WECDF&         sample ,
  const Ostap::Math::ECDF::RankMode mode   ) const
{
  return ecdf_ranks_two_pointer
    ( m_data , sample.data() ,
      [] ( const WECDF::Data& c , std::size_t idx ) { return c[idx].data() ; } ,
      mode ) ;
}
// ============================================================================
Ostap::Math::ECDF::MidRanks
Ostap::Math::ECDF::mid_ranks 
( const Ostap::Math::ECDF& sample ) const
{
  return ecdf_midranks_two_pointer
    ( m_data , sample.data() ,
      [] ( const Data& c , std::size_t idx ) { return c[idx] ; } ) ;
}
// ============================================================================
Ostap::Math::ECDF::MidRanks
Ostap::Math::ECDF::mid_ranks
( const Ostap::Math::WECDF& sample ) const
{
  return ecdf_midranks_two_pointer
    ( m_data , sample.data() ,
      [] ( const WECDF::Data& c , std::size_t idx ) { return c[idx].data() ; } ) ;
}
// ============================================================================
double Ostap::Math::ECDF::gauss ( const double x ) const
{ return Ostap::Math::probit ( uniform ( x ) ) ; }
// ============================================================================
double Ostap::Math::ECDF::uniform ( const double x ) const
{
  if ( m_data.empty() ) { return 0.0 ; }
  const Rank lo = rank ( x , RankMode::Left  ) ;
  const Rank hi = rank ( x , RankMode::Right ) ;
  return 0.5 * static_cast<double>( lo + hi ) / static_cast<double>( m_data.size() ) ;
}
// ============================================================================
double Ostap::Math::ECDF::quantile
( const double                               p ,
  const Ostap::QuantileTypes::HyndmanFanType t ) const
{
  //
  Ostap::Assert ( !empty() ,
		  "ECDF is empty!"                      ,
                  "Ostap::Math::ECDF::quantile"         ,
		  EMPTY_CONTAINER , __FILE__ , __LINE__ ) ;
		  
  Ostap::Assert ( 0 < p && p < 1 ,
                  "Invalid probability" ,
                  "Ostap::Math::ECDF::quantile" ,
                  INVALID_PROBABILITY , __FILE__ , __LINE__ ) ;
  //
  if      ( !p     || s_zero  ( p     ) || p < 0 ) { return low_edge  () ; }
  if      ( !p     || s_zero  ( p     ) || p < 0 ) { return low_edge  () ; }
  else if ( 1 == p || s_equal ( p , 1 ) || p > 1 ) { return high_edge () ; }

  Ostap::Assert ( 0 < p && p < 1 ,
                  "Invalid probability" ,
                  "Ostap::Math::ECDF::quantile" ,
                  INVALID_PROBABILITY , __FILE__ , __LINE__ ) ;
  if ( 1 == size() ) { return m_data.front() ; }
  const Ostap::Math::HyndmanFan estimator { t , false } ;
  return estimator.quantile ( m_data.begin () , m_data.end () , p ) ;
}
// ============================================================================
double Ostap::Math::ECDF::quantile
( const double                                     p ,
  const Ostap::QuantileTypes::HarrellDavisType& /* t */ ) const
{
  //
  Ostap::Assert ( !empty() ,
		  "ECDF is empty!"                      ,
                  "Ostap::Math::ECDF::quantile"         ,
		  EMPTY_CONTAINER , __FILE__ , __LINE__ ) ;
  //
  Ostap::Assert ( 0 < p && p < 1 ,
                  "Invalid probability" ,
                  "Ostap::Math::ECDF::quantile" ,
                  INVALID_PROBABILITY , __FILE__ , __LINE__ ) ;
  //
  if      ( !p     || s_zero  ( p     ) || p < 0 ) { return low_edge  () ; }
  else if ( 1 == p || s_equal ( p , 1 ) || p > 1 ) { return high_edge () ; }

  if ( 1 == size() ) { return m_data.front() ; }
  const Ostap::Math::HarrellDavis estimator { false } ;
  return estimator.quantile ( m_data.begin () , m_data.end () , p ) ;
}
// ============================================================================
double Ostap::Math::ECDF::quantile
( const double                                p  ,
  const Ostap::QuantileTypes::ABQuantileType& ab ) const
{
  //
  Ostap::Assert ( !empty() ,
		  "ECDF is empty!"                      ,
                  "Ostap::Math::ECDF::quantile"         ,
		  EMPTY_CONTAINER , __FILE__ , __LINE__ ) ;
  //
  Ostap::Assert ( 0 < p && p < 1 ,
                  "Invalid probability" ,
                  "Ostap::Math::ECDF::quantile" ,
                  INVALID_PROBABILITY , __FILE__ , __LINE__ ) ;
  //
  if      ( !p     || s_zero  ( p     ) || p < 0 ) { return low_edge  () ; }
  else if ( 1 == p || s_equal ( p , 1 ) || p > 1 ) { return high_edge () ; }
  //
  Ostap::Assert ( 0 < p && p < 1 ,
                  "Invalid probability" ,
                  "Ostap::Math::ECDF::quantile" ,
                  INVALID_PROBABILITY , __FILE__ , __LINE__ ) ;
  if ( 1 == size() ) { return m_data.front() ; }
  const Ostap::Math::ABQuantile estimator { ab , false } ;
  return estimator.quantile ( m_data.begin () , m_data.end () , p ) ;
}
// ============================================================================
/*  Estimates the uncertainty on the position of quantile @p p directly
 *        in units of coordinate @c x using order statistics.
 *
 * - Avoids both local density estimation and bootstrapping.
 * - Automatically accounts for asymmetry and heavy tails 
 *
 * @par Algorithm
 * 1. Sort the sample of @c N events (e.g., @c N = 1000 toys):
 *    @f$ x_{(0)} \le x_{(1)} \le \dots \le x_{(N-1)} @f$.
 * 2. Locate the nominal quantile near index @f$ k_0 = p(N - 1) @f$.
 * 3. Because the count below the threshold is binomial, the rank (index)
 *    standard deviation is:
 *    @f[
 *      \Delta k = \sqrt{N p (1 - p)}
 *    @f]
 *    For @c N = 1000 and @c p = 0.16 (or @c 0.84), @f$ \Delta k \approx 11.6 @f$
 *    (about 12 events).
 * 4. Read off the @f$\pm 1\sigma@f$ band directly in coordinate @c x:
 *    @f$ x_{\text{lo}} = x_{(k_0 - \Delta k)} @f$,
 *    @f$ x_{\text{hi}} = x_{(k_0 + \Delta k)} @f$.
 *    For @c N = 1000, @c p = 0.16 corresponds roughly to indices 148 and 172,
 *    and @c p = 0.84 to 828 and 852.
 */
// ============================================================================
Ostap::Math::ValueRange
Ostap::Math::ECDF::quantile_estimate
( const double                                     p     , 
  const Ostap::QuantileTypes::ABQuantileType&      ab    ) const
{
  const double          q     = quantile ( p , ab ) ;  
  const Data::size_type n     = size () ;
  //
  const double          k2    = n * p * ( 1 - p )  ;
  const Data::size_type k     = Ostap::Math::round ( std::ceil ( std::sqrt ( k2 ) ) ) ;
  const Data::size_type i     = Ostap::Math::round ( std::ceil ( p *  ( n - 1 ) ) ) ;
  //
  const double          low   =       k <= i ?  m_data [ i - k ] : xmin () ;
  const double          high  =  i + k  <  n ?  m_data [ i + k ] : xmax () ;
  //
  return ValueRange ( q , low , high ) ;
}
// ============================================================================
/* Estimates the uncertainty on the position of quantile @p p directly
 *        in units of coordinate @c x using order statistics.
 *
 * - Avoids both local density estimation and bootstrapping.
 * - Automatically accounts for asymmetry and heavy tails (
 *
 * @par Algorithm
 * 1. Sort the sample of @c N events (e.g., @c N = 1000 toys):
 *    @f$ x_{(0)} \le x_{(1)} \le \dots \le x_{(N-1)} @f$.
 * 2. Locate the nominal quantile near index @f$ k_0 = p(N - 1) @f$.
 * 3. Because the count below the threshold is binomial, the rank (index)
 *    standard deviation is:
 *    @f[
 *      \Delta k = \sqrt{N p (1 - p)}
 *    @f]
 *    For @c N = 1000 and @c p = 0.16 (or @c 0.84), @f$ \Delta k \approx 11.6 @f$
 *    (about 12 events).
 * 4. Read off the @f$\pm 1\sigma@f$ band directly in coordinate @c x:
 *    @f$ x_{\text{lo}} = x_{(k_0 - \Delta k)} @f$,
 *    @f$ x_{\text{hi}} = x_{(k_0 + \Delta k)} @f$.
 *    For @c N = 1000, @c p = 0.16 corresponds roughly to indices 148 and 172,
 *    and @c p = 0.84 to 828 and 852.
 */
// ============================================================================
Ostap::Math::ValueRange
Ostap::Math::ECDF::quantile_estimate
( const double                                  p     , 
  const Ostap::QuantileTypes::HarrellDavisType& t ) const
{
  const double          q     = quantile ( p , t  ) ;  
  const Data::size_type n     = size () ;
  //
  const double          k2    = n * p * ( 1 - p )  ;
  const Data::size_type k     = Ostap::Math::round ( std::ceil ( std::sqrt ( k2 ) ) ) ;
  const Data::size_type i     = Ostap::Math::round ( std::ceil ( p *  ( n - 1 ) ) ) ;
  //
  const double          low   =       k <= i ?  m_data [ i - k ] : xmin () ;
  const double          high  =  i + k  <  n ?  m_data [ i + k ] : xmax () ;
  //
  return ValueRange ( q , low , high ) ;
}
// ============================================================================
/*  Estimates the uncertainty on the position of quantile @p p directly
 *        in units of coordinate @c x using order statistics.
 *
 * - Avoids both local density estimation and bootstrapping.
 * - Automatically accounts for asymmetry and heavy tails (
 *
 * @par Algorithm
 * 1. Sort the sample of @c N events (e.g., @c N = 1000 toys):
 *    @f$ x_{(0)} \le x_{(1)} \le \dots \le x_{(N-1)} @f$.
 * 2. Locate the nominal quantile near index @f$ k_0 = p(N - 1) @f$.
 * 3. Because the count below the threshold is binomial, the rank (index)
 *    standard deviation is:
 *    @f[
 *      \Delta k = \sqrt{N p (1 - p)}
 *    @f]
 *    For @c N = 1000 and @c p = 0.16 (or @c 0.84), @f$ \Delta k \approx 11.6 @f$
 *    (about 12 events).
 * 4. Read off the @f$\pm 1\sigma@f$ band directly in coordinate @c x:
 *    @f$ x_{\text{lo}} = x_{(k_0 - \Delta k)} @f$,
 *    @f$ x_{\text{hi}} = x_{(k_0 + \Delta k)} @f$.
 *    For @c N = 1000, @c p = 0.16 corresponds roughly to indices 148 and 172,
 *    and @c p = 0.84 to 828 and 852.
 */
// ============================================================================
Ostap::Math::ValueRange
Ostap::Math::ECDF::quantile_estimate
( const double                                     p     , 
  const Ostap::QuantileTypes::HyndmanFanType       t ) const
{
  const double          q     = quantile ( p , t  ) ;  
  const Data::size_type n     = size () ;
  //
  const double          k2    = n * p * ( 1 - p )  ;
  const Data::size_type k     = Ostap::Math::round ( std::ceil ( std::sqrt ( k2 ) ) ) ;
  const Data::size_type i     = Ostap::Math::round ( std::ceil ( p *  ( n - 1 ) ) ) ;
  //
  const double          low   =       k <= i ?  m_data [ i - k ] : xmin () ;
  const double          high  =  i + k  <  n ?  m_data [ i + k ] : xmax () ;
  //
  return ValueRange ( q , low , high ) ;
}
// ============================================================================
  
// ============================================================================
std::vector<double>
Ostap::Math::ECDF::quantiles
( const std::vector<double>&                  p  ,
  const Ostap::QuantileTypes::ABQuantileType& ab ) const
{
  Ostap::Assert ( !p.empty() && std::all_of ( p.begin() , p.end() ,
                                              [] ( double w ) { return 0 <= w && w <= 1 ; } ) ,
                  "Invalid probabilities" ,
                  "Ostap::Math::ECDF::quantiles" ,
                  INVALID_PROBABILITY , __FILE__ , __LINE__ ) ;
  const Ostap::Math::ABQuantile estimator { ab , false } ;
  return estimator.quantiles ( m_data.begin () , m_data.end () , p ) ;
}
// ============================================================================
std::vector<double>
Ostap::Math::ECDF::quantiles
( const std::vector<double>&                       p ,
  const Ostap::QuantileTypes::HarrellDavisType& /* t */ ) const
{
  Ostap::Assert ( !p.empty() && std::all_of ( p.begin() , p.end() ,
                                              [] ( double w ) { return 0 <= w && w <= 1 ; } ) ,
                  "Invalid probabilities" ,
                  "Ostap::Math::ECDF::quantiles" ,
                  INVALID_PROBABILITY , __FILE__ , __LINE__ ) ;
  const Ostap::Math::HarrellDavis estimator { false } ;
  return estimator.quantiles ( m_data.begin () , m_data.end () , p ) ;
}
// ============================================================================
std::vector<double>
Ostap::Math::ECDF::quantiles
( const std::vector<double>&                 p ,
  const Ostap::QuantileTypes::HyndmanFanType t ) const
{
  Ostap::Assert ( !p.empty() && std::all_of ( p.begin() , p.end() ,
                                              [] ( double w ) { return 0 <= w && w <= 1 ; } ) ,
                  "Invalid probabilities" ,
                  "Ostap::Math::ECDF::quantiles" ,
                  INVALID_PROBABILITY , __FILE__ , __LINE__ ) ;
  const Ostap::Math::HyndmanFan estimator { t , false } ;
  return estimator.quantiles ( m_data.begin () , m_data.end () , p ) ;
}
// ============================================================================
Ostap::Math::Statistic&
Ostap::Math::ECDF::statistics
( Ostap::Math::Statistic& stat )
{
  for ( auto v : m_data ) { stat.update ( v ) ; }
  return stat ;
}
// ============================================================================
void Ostap::Math::ECDF::project
( TH1& histo ) const
{
  Ostap::Assert ( 1 == histo.GetDimension() ,
                  "Invalild histogram dimension" ,
                  "Ostap::Math::ECDF::project" ,
                  INVALID_TH1 ) ;
  histo.Reset() ;
  if ( !histo.GetSumw2() ) { histo.Sumw2() ; }
  histo.FillN ( m_data.size () , m_data.data () , nullptr ) ;
}
// ============================================================================
double Ostap::Math::ECDF::low_edge () const
{
  return m_data.empty() ?
    -std::numeric_limits<double>::max () :
    Ostap::Math::low_edge ( xmin () ) ;
}
// ============================================================================
double Ostap::Math::ECDF::high_edge () const
{
  return m_data.empty() ?
    +std::numeric_limits<double>::max () :
    Ostap::Math::high_edge ( xmax () ) ;
}
// ============================================================================
std::complex<double> Ostap::Math::ECDF::ecf
( const double t ) const
{
  const auto& s = data () ;
  if ( s.empty () ) { return { 0.0, 0.0 } ; }

  const double n  = static_cast<double> ( s.size () ) ;
  const double mu = this->mean () ;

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
  const double phase = t * mu ;
  const std::complex<double> phase_factor ( std::cos ( phase ), std::sin ( phase ) ) ;
  return centered_ecf * phase_factor ;
}
// ============================================================================
// Ostap::Math::WECDF
// ============================================================================
Ostap::Math::WECDF&
Ostap::Math::WECDF::cleanup ()
{
  Data::iterator remove = this->remove_bad ( m_data.begin () , m_data.end () ) ;
  m_data.erase ( remove , m_data.end() ) ;
  return *this ;
}
// ============================================================================
Ostap::Math::WECDF::WECDF
( const bool complementary )
  : m_data          ()
  , m_complementary ( complementary )
  , m_counter       ()
{}
// ============================================================================
Ostap::Math::WECDF::WECDF
( const Ostap::Math::WECDF::Data& data          ,
  const bool                      complementary )
  : m_data          ( data )
  , m_complementary ( complementary )
  , m_counter       ()
{
  cleanup () ;
  std::sort ( m_data.begin() , m_data.end() , COMPARE () ) ;
  for ( const auto& v : m_data ) { m_counter.add ( v ) ; }
}
// ============================================================================
Ostap::Math::WECDF::WECDF
( const Ostap::Math::ECDF::Data&  data          ,
  const Ostap::Math::ECDF::Data&  weights       ,
  const double                    weight        ,
  const bool                      complementary )
  : WECDF ( complementary )
{
  add ( data , weights , weight ) ;
}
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
  if ( std::isfinite ( weight ) && weight )
  {
    m_data = right.m_data ;
    if ( 1 == weight || s_equal ( 1 , weight ) ) { m_counter = right.m_counter ; }
    else
    {
      for ( auto& entry : m_data )
      {
        const double ww = weight * entry.weight() ;
        entry           = Entry ( entry.value() , ww ) ;
        m_counter.add ( entry ) ;
      }
    }
  }
}
// ============================================================================
Ostap::Math::WECDF
Ostap::Math::WECDF::merge
( const Ostap::Math::WECDF& right ) const
{ WECDF result { *this } ; result.add ( right ) ; return result ; }
Ostap::Math::WECDF
Ostap::Math::WECDF::merge
( const Ostap::Math::ECDF& right ) const
{ WECDF result { *this } ; result.add ( right ) ; return result ; }
// ============================================================================
void Ostap::Math::WECDF::swap
( Ostap::Math::WECDF& right )
{
  std::swap ( m_data          , right.m_data          ) ;
  std::swap ( m_complementary , right.m_complementary ) ;
  m_counter.swap ( right.m_counter ) ;
  // std::swap ( m_sumw          , right.m_sumw          ) ;
  // std::swap ( m_sumw2         , right.m_sumw2         ) ;
}
// ============================================================================
Ostap::Math::WECDF&
Ostap::Math::WECDF::scale
( const double s )
{
  if ( !std::isfinite ( s ) || 1 == s || s_equal ( s , 1 ) ) { return *this ; }
  if ( !s ) { m_data.clear () ; m_counter.reset() ; return *this ; }

  m_counter.reset () ;
  for ( auto& entry : m_data )
  {
    const double ww = entry.weight() * s ;
    entry = Entry ( entry.value () , ww ) ;
    m_counter.add ( entry ) ;
  }
  return *this ;
}
// ============================================================================
Ostap::Math::WECDF&
Ostap::Math::WECDF::add
( const Ostap::Math::WECDF::Entry& entry )
{
  if ( !entry.valid() ) { return *this ; }
  const double value  = entry.value  () ;
  const double weight = entry.weight () ;
  auto where = std::upper_bound ( m_data.begin () , m_data.end () , entry , COMPARE () ) ;
  m_data.insert ( where , entry ) ;
  m_counter.add ( value , weight ) ;
  return *this ;
}
// ============================================================================
Ostap::Math::WECDF&
Ostap::Math::WECDF::add
( const Ostap::Math::WECDF& values ,
  const double              weight )
{
  if ( !std::isfinite ( weight ) || !weight ) { return *this ; }
  Data tmp ( m_data.size() + values.size() ) ;

  if ( 1 != weight && !s_equal ( 1 , weight ) )
  {
    Data scaled_data { values.m_data } ;
    for ( auto& v : scaled_data )
    {
      const double ww = weight * v.weight() ;
      v = Entry ( v.value() , ww ) ;
    }
    std::merge ( m_data.begin      () ,
                 m_data.end        () ,
                 scaled_data.begin () ,
                 scaled_data.end   () ,
                 tmp.begin         () ,
                 COMPARE           () ) ;
    for ( const auto& v : scaled_data ) { m_counter.add ( v ) ; }
    std::swap ( m_data , tmp ) ;
    return *this ;
  }

  std::merge ( m_data.begin        () ,
               m_data.end          () ,
               values.m_data.begin () ,
               values.m_data.end   () ,
               tmp.begin           () ,
               COMPARE             () ) ;
  m_counter += values.m_counter ;
  std::swap ( m_data , tmp ) ;
  return *this ;
}
// ============================================================================
Ostap::Math::WECDF&
Ostap::Math::WECDF::add
( const Ostap::Math::ECDF& values ,
  const double             weight )
{
  if ( !std::isfinite ( weight ) || !weight ) { return *this ; }
  Data aux {} ; aux.reserve ( values.size() ) ;
  for ( auto d : values.data() ) { aux.emplace_back ( d , weight ) ; }

  Data tmp ( m_data.size() + aux.size() ) ;
  std::merge ( m_data.begin () ,
               m_data.end   () ,
               aux.begin    () ,
               aux.end      () ,
               tmp.begin    () ,
               COMPARE      () ) ;
  std::swap ( m_data , tmp ) ;
  for ( const auto& v : aux ) { m_counter.add ( v ) ; }
  return *this ;
}
// ============================================================================
Ostap::Math::WECDF&
Ostap::Math::WECDF::add
( const Ostap::Math::ECDF::Data& values ,
  const double                   weight )
{
  if ( !std::isfinite ( weight ) || !weight ) { return *this ; }
  Data values2 {} ; values2.reserve ( values.size() ) ;
  for ( auto d : values ) { if ( std::isfinite ( d ) ) { values2.emplace_back ( d , weight ) ; } }
  std::sort  ( values2.begin() , values2.end () , COMPARE () ) ;
  Data tmp   ( m_data.size() + values2.size() ) ;
  std::merge ( m_data.begin  () ,
               m_data.end    () ,
               values2.begin () ,
               values2.end   () ,
               tmp.begin     () ,
               COMPARE       () ) ;
  std::swap ( m_data , tmp ) ;
  for ( const auto& v : values2 ) { m_counter.add ( v ) ; }
  return *this ;
}
// ============================================================================
Ostap::Math::WECDF&
Ostap::Math::WECDF::add
( const Ostap::Math::WECDF::Data& values ,
  const double                    weight )
{
  if ( !std::isfinite ( weight ) || !weight ) { return *this ; }
  Data values2 { values } ;
  if ( 1 != weight && !s_equal ( 1 , weight ) )
  {
    for ( auto& entry : values2 )
    {
      const double ww = weight * entry.weight () ;
      entry = Entry ( entry.value () , ww ) ;
    }
  }
  Data::iterator remove = remove_bad ( values2.begin () , values2.end () ) ;
  if ( values2.end() != remove ) { values2.erase ( remove , values2.end() ) ; }
  std::sort  ( values2.begin() , values2.end () , COMPARE () ) ;
  Data tmp   ( m_data.size() + values2.size() ) ;
  std::merge ( m_data.begin  () ,
               m_data.end    () ,
               values2.begin () ,
               values2.end   () ,
               tmp.begin     () ,
               COMPARE       () ) ;
  std::swap ( m_data , tmp ) ;
  for ( const auto& v : values2 ) { m_counter.add ( v ) ; }
  return *this ;
}
// ============================================================================
Ostap::Math::WECDF&
Ostap::Math::WECDF::add
( const Ostap::Math::ECDF::Data& values  ,
  const Ostap::Math::ECDF::Data& weights ,
  const double                   weight  )
{
  if ( !std::isfinite ( weight ) || !weight ) { return *this ; }
  Ostap::Assert ( values.size() == weights.size() ,
                  "Mismatch values/weights size" ,
                  "Ostap::Math::WECDF::add" ,
                  INVALID_VALUES_WEIGHTS_MATCH , __FILE__ , __LINE__ ) ;

  Data values2 ( values.size () ) ;
  std::transform ( values .begin () ,
                   values .end   () ,
                   weights.begin () ,
                   values2.begin () ,
                   [weight] ( const double v , const double w )
                   { return std::make_pair ( v , w * weight ) ; } ) ;

  Data::iterator remove = remove_bad ( values2.begin () , values2.end () ) ;
  if ( values2.end() != remove ) { values2.erase ( remove , values2.end() ) ; }
  std::sort  ( values2.begin() , values2.end () , COMPARE () ) ;
  Data tmp   ( m_data.size() + values2.size() ) ;
  std::merge ( m_data.begin  () ,
               m_data.end    () ,
               values2.begin () ,
               values2.end   () ,
               tmp.begin     () ,
               COMPARE       () ) ;
  std::swap ( m_data , tmp ) ;
  for ( const auto& v : values2 ) { m_counter.add ( v ) ; }
  return *this ;
}
// ============================================================================
double Ostap::Math::WECDF::evaluate ( const double x ) const
{
  const double tot = sumw() ;
  if ( m_data.empty() || 0.0 >= tot ) { return m_complementary ? 1.0 : 0.0 ; }
  if ( x < xmin    ()               ) { return m_complementary ? 1.0 : 0.0 ; }
  if ( x > xmax    ()               ) { return m_complementary ? 0.0 : 1.0 ; }
  const double f = rank ( x , RankMode::Right ) / tot ;
  return m_complementary ? ( 1.0 - f ) : f ;
}
// ============================================================================
Ostap::Math::ValueWithError
Ostap::Math::WECDF::estimate ( const double x ) const
{
  static const Ostap::Math::ValueWithError s_VE_zero { 0.0 , 0.0 } ;
  static const Ostap::Math::ValueWithError s_VE_one  { 1.0 , 0.0 } ;
  if ( m_data.empty () || sumw() <= 0 ) { return m_complementary ? s_VE_one : s_VE_zero ; }

  typedef Ostap::Math::ValueWithError VE ;
  const VE all { sumw () , sumw2 () } ;

  if ( x < xmin () )
  {
    const VE none { 0 , m_data.front().weight2 () } ;
    return m_complementary ?
      Ostap::Math::binomEff2 ( all  , none ) :
      Ostap::Math::binomEff2 ( none , all  ) ;
  }
  else if ( x > xmax () )
  {
    const VE none { 0 , m_data.back().weight2 () } ;
    return m_complementary ?
      Ostap::Math::binomEff2 ( none , all  ) :
      Ostap::Math::binomEff2 ( all  , none ) ;
  }

  const Entry entry { x , 1.0 } ;
  auto found = std::upper_bound ( m_data.begin () , m_data.end () , entry , COMPARE () ) ;

  const double wsum  = ( found == m_data.end() ) ? sumw  () : sumw  ( found - m_data.begin() ) ;
  const double w2sum = ( found == m_data.end() ) ? sumw2 () : sumw2 ( found - m_data.begin() ) ;

  const VE acc {           wsum ,           w2sum } ;
  const VE rej { sumw () - wsum , sumw2() - w2sum } ;

  return m_complementary ?
    Ostap::Math::binomEff2 ( rej , acc ) :
    Ostap::Math::binomEff2 ( acc , rej ) ;
}
// ============================================================================
Ostap::Math::WECDF::Rank
Ostap::Math::WECDF::rank
( const double                       x    ,
  const Ostap::Math::WECDF::RankMode mode ) const
{
  if ( m_data.empty() ) { return 0.0 ; }
  const Entry entry { x , 1.0 } ;
  const auto  it_lo = std::lower_bound ( m_data.begin() , m_data.end() , entry , COMPARE() ) ;
  //
  double w_less = 0.0 ;
  for ( auto it = m_data.begin() ; it != it_lo ; ++it ) { w_less += it->weight() ; }
  if ( RankMode::Left == mode ) { return w_less ; }
  //
  const auto it_hi = std::upper_bound ( it_lo , m_data.end() , entry , COMPARE() ) ;
  double w_eq = 0.0 ;
  for ( auto it = it_lo ; it != it_hi ; ++it ) { w_eq += it->weight() ; }
  //
  return w_less + w_eq ;
}
// ============================================================================
Ostap::Math::WECDF::MidRank
Ostap::Math::WECDF::mid_rank 
( const double x ) const
{
  if ( m_data.empty() ) { return 0.0 ; }
  const Entry entry { x , 1.0 } ;
  const auto  it_lo = std::lower_bound ( m_data.begin() , m_data.end() , entry , COMPARE() ) ;
  const auto  it_hi = std::upper_bound ( it_lo          , m_data.end() , entry , COMPARE() ) ;

  double w_less = 0.0 ;
  for ( auto it = m_data.begin() ; it != it_lo ; ++it ) { w_less += it->weight() ; }
  double w_eq = 0.0 ;
  for ( auto it = it_lo ; it != it_hi ; ++it ) { w_eq += it->weight() ; }
  return w_less + 0.5 * w_eq ;
}
// ============================================================================
Ostap::Math::WECDF::Ranks
Ostap::Math::WECDF::ranks
( const Ostap::Math::ECDF&           sample ,
  const Ostap::Math::WECDF::RankMode mode   ) const
{
  return wecdf_ranks_two_pointer
    ( m_data , sumw() , sample.data() ,
      [] ( const ECDF::Data& c , std::size_t idx ) { return c[idx] ; } ,
      false , mode ) ;
}
// ============================================================================
Ostap::Math::WECDF::Ranks
Ostap::Math::WECDF::ranks
( const Ostap::Math::WECDF&          sample ,
  const Ostap::Math::WECDF::RankMode mode   ) const
{
  return wecdf_ranks_two_pointer
    ( m_data , sumw() , sample.data() ,
      [] ( const Data& c , std::size_t idx ) { return c[idx].data() ; } ,
      false , mode ) ;
}
// ============================================================================
Ostap::Math::WECDF::MidRanks
Ostap::Math::WECDF::mid_ranks 
( const Ostap::Math::ECDF& sample ) const
{
  return wecdf_ranks_two_pointer
    ( m_data , sumw() , sample.data() ,
      [] ( const ECDF::Data& c , std::size_t idx ) { return c[idx] ; } ,
      true , RankMode::Left ) ;
}
// ============================================================================
Ostap::Math::WECDF::MidRanks
Ostap::Math::WECDF::mid_ranks 
( const Ostap::Math::WECDF& sample ) const
{
  return wecdf_ranks_two_pointer
    ( m_data , sumw() , sample.data() ,
      [] ( const Data& c , std::size_t idx ) { return c[idx].data() ; } ,
      true , RankMode::Left ) ;
}
// ===========================================================================
/* Compute integer rank of @p x in this @c ECDF.
 *
 *  - @c RankMode::Left  : count strictly less than @p x (@c std::lower_bound).
 *  - @c RankMode::Right : count less than or equal to @p x (@c std::upper_bound).
 *
 *  @param x    (INPUT) query abscissa
 *  @param mode (INPUT) tie-handling mode (default: @c RankMode::Right)
 *  @return integer rank in \f$[0, N]\f$
 */
// =========================================================================== 
Ostap::Math::ECDF::Rank
Ostap::Math::WECDF::irank
( const double                       x    ,
  const Ostap::Math::WECDF::RankMode mode ) const
{
  if ( m_data.empty() ) { return 0 ; }
  const Entry entry { x , 1.0 } ; 
  const auto it_lo = std::lower_bound ( m_data.begin() , m_data.end() , entry , COMPARE ()  ) ;
  if ( RankMode::Left == mode )
  {
    return static_cast<Ostap::Math::ECDF::Rank> ( it_lo - m_data.begin() ) ;
  }
  const auto it_hi = std::upper_bound ( it_lo , m_data.end() , entry , COMPARE ()  ) ;
  return static_cast<Ostap::Math::ECDF::Rank> ( it_hi - m_data.begin() ) ;
}


// ============================================================================
Ostap::Math::WStatistic&
Ostap::Math::WECDF::statistics
( Ostap::Math::WStatistic& stat )
{
  for ( const auto& v : m_data ) { stat.update ( v ) ; }
  return stat ;
}
// ============================================================================
double Ostap::Math::WECDF::quantile
( const double                                     p ,
  const Ostap::QuantileTypes::HarrellDavisType& /* t */ ) const
{
  //
  Ostap::Assert ( !empty() && 0 < sumw ()                              ,
		  "WECDF is empty or sume of weights is non-positive!" ,
                  "Ostap::Math::WECDF::quantile"                       ,
		  EMPTY_CONTAINER , __FILE__ , __LINE__                ) ;
		  
  //
  Ostap::Assert ( 0 < p && p < 1 ,
                  "Invalid probability" ,
                  "Ostap::Math::WECDF::quantile" ,
                  INVALID_PROBABILITY , __FILE__ , __LINE__ ) ;

  if      ( !p     || s_zero  ( p     ) || p < 0 ) { return low_edge  () ; }
  else if ( 1 == p || s_equal ( p , 1 ) || p > 1 ) { return high_edge () ; }

  const double w  = sumw  () ;
  const double w2 = sumw2 () ;
  Ostap::Assert ( 0 < w  , "Invalid sum of weights!"         , "Ostap::Math::WECDF::quantile" , INVALID_SUMW  , __FILE__ , __LINE__ ) ;
  Ostap::Assert ( 0 < w2 , "Invalid sum of squared weights!" , "Ostap::Math::WECDF::quantile" , INVALID_SUMW2 , __FILE__ , __LINE__ ) ;

  if ( 1 == size() ) { return m_data.front().value () ; }
  const Ostap::Math::WHarrellDavis estimator { false } ;
  return estimator.quantile ( m_data.begin () , m_data.end () , p , w , w2 ) ;
}
// ============================================================================
double Ostap::Math::WECDF::quantile ( const double p ) const
{
  const Ostap::QuantileTypes::HarrellDavisType t {} ;
  return quantile ( p , t ) ;
}
// ============================================================================
std::vector<double>
Ostap::Math::WECDF::quantiles
( const std::vector<double>& p ) const
{
  Ostap::Assert ( !p.empty() && std::all_of ( p.begin() , p.end() ,
                                              [] ( double w ) { return 0 <= w && w <= 1 ; } ) ,
                  "Invalid probabilities" ,
                  "Ostap::Math::ECDF::quantiles" ,
                  INVALID_PROBABILITY , __FILE__ , __LINE__ ) ;
  const double w  = sumw  () ;
  const double w2 = sumw2 () ;
  Ostap::Assert ( 0 < w  , "Invalid sum of weights!"         , "Ostap::Math::WECDF::quantiles" , INVALID_SUMW  , __FILE__ , __LINE__ ) ;
  Ostap::Assert ( 0 < w2 , "Invalid sum of squared weights!" , "Ostap::Math::WECDF::quantiles" , INVALID_SUMW2 , __FILE__ , __LINE__ ) ;

  const Ostap::Math::WHarrellDavis estimator { false } ;
  return estimator.quantiles ( m_data.begin () , m_data.end () , p , w , w2 ) ;
}
// ============================================================================
/* Estimates the weighted quantile @p p and its approximate
 *         @f$\pm 1\sigma@f$ range in data units using the effective sample
 *         size @c nEff() and cumulative-weight rank shift.
 *
 * Weighted counterpart of @c ECDF::quantile_estimate(): instead of shifting
 * a raw index by @f$\pm\Delta k@f$, shifts the probability by
 * @f$\Delta p = \sqrt{p(1 - p) / N_{\text{eff}}}@f$ and evaluates
 * @c quantile() at the clamped boundaries.
 *
 * @param p  Quantile probability in @f$[0, 1]@f$.
 * @return @c ValueRange containing the nominal quantile and lower/upper bounds.
 */
// ============================================================================
Ostap::Math::ValueRange
Ostap::Math::WECDF::quantile_estimate
( const double                                     p  ,
  const Ostap::QuantileTypes::HarrellDavisType&    t  ) const
{
  const double q     = quantile ( p , t ) ;
  const double n_eff = nEff () ;
  
  const double dp    = std::sqrt ( p * ( 1.0 - p ) / n_eff ) ;
  const double p_lo  = std::max ( 0.0 , p - dp ) ;
  const double p_hi  = std::min ( 1.0 , p + dp ) ;

  const double low   = ( p_lo > 0.0 ) ? quantile ( p_lo , t ) : xmin () ;
  const double high  = ( p_hi < 1.0 ) ? quantile ( p_hi , t ) : xmax () ;

  return ValueRange ( q , low , high ) ;
}
// ============================================================================
// ============================================================================
/* Estimates the weighted quantile @p p and its approximate
 *         @f$\pm 1\sigma@f$ range in data units using the effective sample
 *         size @c nEff() and cumulative-weight rank shift.
 *
 * Weighted counterpart of @c ECDF::quantile_estimate(): instead of shifting
 * a raw index by @f$\pm\Delta k@f$, shifts the probability by
 * @f$\Delta p = \sqrt{p(1 - p) / N_{\text{eff}}}@f$ and evaluates
 * @c quantile() at the clamped boundaries.
 *
 * @param p  Quantile probability in @f$[0, 1]@f$.
 * @return @c ValueRange containing the nominal quantile and lower/upper bounds.
 */
// ============================================================================
Ostap::Math::ValueRange
Ostap::Math::WECDF::quantile_estimate
( const double                                     p  ) const 
{
  const Ostap::QuantileTypes::HarrellDavisType t {} ;
  return quantile_estimate ( p , t ) ;
}
// ============================================================================
// project weighted data into a 1D ROOT histogram
// ============================================================================
void Ostap::Math::WECDF::project
( TH1& histo ) const
{
  Ostap::Assert ( 1 == histo.GetDimension() ,
                  "Invalid histogram dimension" ,
                  "Ostap::Math::ECDF::project" ,
                  INVALID_TH1 ) ;
  histo.Reset() ;
  if ( !histo.GetSumw2() ) { histo.Sumw2() ; }
  for ( const auto& item : m_data ) { histo.Fill ( item.value () , item.weight () ) ; }
}
// ============================================================================
double Ostap::Math::WECDF::low_edge () const
{ return m_data.empty() ? -std::numeric_limits<double>::max () : xmin () ; }
// ============================================================================
double Ostap::Math::WECDF::high_edge () const
{
  return m_data.empty() ?
    +std::numeric_limits<double>::max () :
    Ostap::Math::high_edge ( xmax () ) ;
}
// ============================================================================
std::complex<double> Ostap::Math::WECDF::ecf ( const double t ) const
{
  const auto& s = data () ;
  if ( s.empty () ) { return { 0.0, 0.0 } ; }

  const double sumw = this->sumw () ;
  if ( sumw <= 0.0 ) { return { 0.0, 0.0 } ; }

  const double mu = this->mean () ;
  double cos_sum = 0.0 ;
  double sin_sum = 0.0 ;

  for ( const auto& v : s )
  {
    const double val = v.value  () ;
    const double w   = v.weight () ;
    const double angle = t * ( val - mu ) ;
    cos_sum += w * std::cos ( angle ) ;
    sin_sum += w * std::sin ( angle ) ;
  }

  const double inv_sumw = 1.0 / sumw ;
  const std::complex<double> centered_ecf ( cos_sum * inv_sumw, sin_sum * inv_sumw ) ;
  const double phase = t * mu ;
  const std::complex<double> phase_factor ( std::cos ( phase ), std::sin ( phase ) ) ;
  return centered_ecf * phase_factor ;
}
// ============================================================================

// ============================================================================
/* "sigma" 
 *  - rms if weighted variance positive 
 *  - esle half length between 16% an 84% quantiles
 */ 
// ============================================================================
double Ostap::Math::WECDF::sigma    () const 
{
  if ( 2  > size () || !ok() || s_equal ( xmin () , xmax () ) ) { return 0      ; }
  
  // all weights are non-negative 
  if ( 0 <= wmin () ) { return rms () ; }

  // weighted variance 
  const  double var2 = variance () ;
  if ( 0 < var2  ) { return std::sqrt ( var2 ) ; }
  //
  const std::vector<double> qs { quantiles ( s_pm1SIGMA_quantiles ) } ;
  Ostap::Assert ( 2 == qs.size() &&  ( qs [ 0 ] <= qs [ 1 ] || s_equal ( qs [ 0 ] , qs [ 1 ] ) ) ,  
                 "Invalid +/-1sigma quantiles" ,
                  "Ostap::Math::WECDF::sigma"  ,
                  INVALID_QUANTILES , __FILE__ , __LINE__ ) ;

  const double result = 0.5 * std::max ( qs [ 1 ] - qs [ 0 ] , 0.0 ) ;
  return result ;
} 
// ============================================================================
/* "sigma2" 
 * - variance if weighted variance positive  
 * - else 1/4 of squared length between 16% and 84% quantiles
 */  
// ============================================================================
double Ostap::Math::WECDF::sigma2  () const 
{
  if ( 2  > size () || !ok () || s_equal ( xmin () , xmax () ) ) { return 0 ; }

  // weighted variance 
  const  double var2 = variance () ;
  if ( 0 <= wmin () || 0 < var2 ) { return var2 ; }

  const std::vector<double> qs { quantiles ( s_pm1SIGMA_quantiles ) } ;
  Ostap::Assert ( 2 == qs.size() &&  ( qs [ 0 ] <= qs [ 1 ] || s_equal ( qs [ 0 ] , qs [ 1 ] ) ) ,  
                 "Invalid +/-1sigma quantiles" ,
                  "Ostap::Math::WECDF::sigma2" ,
                  INVALID_QUANTILES , __FILE__ , __LINE__ ) ;

  const double half = 0.5 * std::max ( qs [ 1 ] - qs [ 0 ] , 0.0 ) ;
  return half * half  ;
} 




// ============================================================================
// The END
// ============================================================================
