// ============================================================================
// Include files
// ============================================================================
// STD & STL
// ============================================================================
#include <vector>
#include <algorithm>
#include <complex>
#include <cmath>
#include <limits>
// ============================================================================
// Ostap
// ============================================================================
#include "Ostap/ECDF.h"
#include "Ostap/TwoSamples.h"
#include "Ostap/MoreMath.h"
#include "Ostap/StatusCode.h"
// ============================================================================
// local
// ============================================================================
#include "status_codes.h"
// ============================================================================
/** @file
 *  Implementation of two-sample (weighted and unweighted) test statistics
 *  and distribution distances.
 *
 *  All exported functions follow the sign convention declared in
 *  @c Ostap/TwoSamples.h: smaller values indicate closer / matching samples,
 *  whereas larger values indicate stronger discrepancy. In particular, Zhang–Wu
 *  (2007) @c ZA and @c ZC are sign-flipped relative to their original
 *  left-tailed definitions, and @c ZK is sign-flipped relative to its original
 *  right-tailed @c max(u - W) definition so that smaller values always indicate
 *  smaller discrepancy.
 *
 *  @author Vanya BELYAEV Ivan.Belyaev@cern.ch
 *  @date   2026-02-22
 */
// ============================================================================
namespace
{
  // ==========================================================================
  using namespace Ostap::Math ;
  // ==========================================================================
  /// Internal structure storing cumulative probability state at pooled points.
  struct PooledPoint
  {
    double x    { 0.0 } ;
    double cdf1 { 0.0 } ;
    double cdf2 { 0.0 } ;
    double H    { 0.0 } ;
    double dH   { 0.0 } ;
    double dx   { 0.0 } ;
  } ;

  /// Internal helper to calculate interval widths dx for integration.
  inline void _fill_dx ( std::vector<PooledPoint>& pts )
  {
    if ( pts.size() < 2 ) { return ; }
    for ( std::size_t i = 0 ; i + 1 < pts.size() ; ++i )
    {
      pts[i].dx = pts[i + 1].x - pts[i].x ;
    }
    pts.back().dx = 0.0 ;
  }

  // ==========================================================================
  /// Internal helper for clipped binary Kullback-Leibler divergence (used by AD/BJ).
  inline double kl_div
  ( const double p   ,
    const double q   ,
    const double eps )
  {
    const double lo  = std::min ( std::max ( eps , 0.0 ) , 0.499999 ) ;
    const double p_c = std::min ( std::max ( p , lo ) , 1.0 - lo ) ;
    const double q_c = std::min ( std::max ( q , lo ) , 1.0 - lo ) ;
    return p_c * std::log ( p_c / q_c )
         + ( 1.0 - p_c ) * std::log ( ( 1.0 - p_c ) / ( 1.0 - q_c ) ) ;
  }

  // ==========================================================================
  /// Safe computation of p * log(p) using the standard limit 0 * log(0) = 0.
  inline double x_log_x ( const double p )
  {
    return ( p > 0.0 ) ? ( p * std::log ( p ) ) : 0.0 ;
  }

  // ==========================================================================
  /// Negative binary entropy: p * log(p) + (1 - p) * log(1 - p).
  /// Returns 0 at exact boundaries p <= 0 or p >= 1.
  inline double binary_entropy_term ( const double p )
  {
    if ( p <= 0.0 || p >= 1.0 ) { return 0.0 ; }
    return x_log_x ( p ) + x_log_x ( 1.0 - p ) ;
  }

  // ==========================================================================
  /// Two-pointer sweep for unweighted ECDF, complexity O(N1 + N2).
  std::vector<PooledPoint> _prepare_ecdfs
  ( const ECDF& ecdf1 ,
    const ECDF& ecdf2 )
  {
    Ostap::Assert ( ecdf1.ok () && ecdf2.ok () ,
                    "Invalid ECDF(s)"          ,
                    "Ostap::Math::TwoSamples::prepare_ecdfs" ,
                    INVALID_ECDF , __FILE__ , __LINE__       ) ;

    std::vector<PooledPoint> result ;
    if ( !ecdf1.ok() || !ecdf2.ok() ) { return result ; }

    const double N1    = static_cast<double>( ecdf1.size() ) ;
    const double N2    = static_cast<double>( ecdf2.size() ) ;
    const double W_tot = N1 + N2 ;

    result.reserve ( ecdf1.size() + ecdf2.size() ) ;

    auto it1 = ecdf1.begin () , end1 = ecdf1.end () ;
    auto it2 = ecdf2.begin () , end2 = ecdf2.end () ;

    std::size_t cnt1 = 0 , cnt2 = 0 ;

    while ( it1 != end1 || it2 != end2 )
    {
      const double x = ( it1 == end1 ) ? *it2 :
                       ( it2 == end2 ) ? *it1 :
                       std::min ( *it1 , *it2 ) ;

      std::size_t c1 = 0 , c2 = 0 ;
      while ( it1 != end1 && *it1 == x ) { ++c1 ; ++it1 ; }
      while ( it2 != end2 && *it2 == x ) { ++c2 ; ++it2 ; }

      cnt1 += c1 ;
      cnt2 += c2 ;

      PooledPoint pt ;
      pt.x    = x ;
      pt.cdf1 = cnt1 / N1 ;
      pt.cdf2 = cnt2 / N2 ;
      pt.dH   = static_cast<double>( c1 + c2 ) / W_tot ;
      pt.H    = static_cast<double>( cnt1 + cnt2 ) / W_tot ;

      result.push_back ( pt ) ;
    }
    _fill_dx ( result ) ;
    return result ;
  }

  // ==========================================================================
  /// Two-pointer sweep for weighted WECDF, complexity O(N1 + N2).
  std::vector<PooledPoint> _prepare_ecdfs
  ( const WECDF& ecdf1 ,
    const WECDF& ecdf2 )
  {
    Ostap::Assert ( ecdf1.ok () && ecdf2.ok () ,
                    "Invalid WECDF(s)"         ,
                    "Ostap::Math::TwoSamples::prepare_ecdfs" ,
                    INVALID_WECDF , __FILE__ , __LINE__      ) ;

    std::vector<PooledPoint> result ;
    if ( !ecdf1.ok() || !ecdf2.ok() ) { return result ; }

    const double sum_w1 = ecdf1.sumw() ;
    const double sum_w2 = ecdf2.sumw() ;
    const double W_tot  = sum_w1 + sum_w2 ;
    if ( W_tot <= 0.0 || sum_w1 <= 0.0 || sum_w2 <= 0.0 ) { return result ; }

    result.reserve ( ecdf1.size() + ecdf2.size() ) ;

    auto it1 = ecdf1.begin () , end1 = ecdf1.end () ;
    auto it2 = ecdf2.begin () , end2 = ecdf2.end () ;

    double acc_w1 = 0.0 , acc_w2 = 0.0 ;

    while ( it1 != end1 || it2 != end2 )
    {
      const double x = ( it1 == end1 ) ? it2->data () :
                       ( it2 == end2 ) ? it1->data () :
                       std::min ( it1->data() , it2->data () ) ;

      double step_w1 = 0.0 , step_w2 = 0.0 ;
      while ( it1 != end1 && it1->data() == x ) { step_w1 += it1->weight() ; ++it1 ; }
      while ( it2 != end2 && it2->data() == x ) { step_w2 += it2->weight() ; ++it2 ; }

      acc_w1 += step_w1 ;
      acc_w2 += step_w2 ;

      PooledPoint pt ;
      pt.x    = x ;
      pt.cdf1 = acc_w1 / sum_w1 ;
      pt.cdf2 = acc_w2 / sum_w2 ;
      pt.dH   = ( step_w1 + step_w2 ) / W_tot ;
      pt.H    = ( acc_w1 + acc_w2 ) / W_tot ;

      result.push_back ( pt ) ;
    }
    _fill_dx ( result ) ;
    return result ;
  }

  // ==========================================================================
  // EDF-based distance computation engines
  // ==========================================================================

  double compute_ks ( const std::vector<PooledPoint>& pts )
  {
    double max_diff = 0.0 ;
    for ( const auto& pt : pts )
    { max_diff = std::max ( max_diff , std::abs ( pt.cdf1 - pt.cdf2 ) ) ; }
    return max_diff ;
  }

  double compute_kuiper ( const std::vector<PooledPoint>& pts )
  {
    double d_plus  = 0.0 ;
    double d_minus = 0.0 ;
    for ( const auto& pt : pts )
    {
      const double diff = pt.cdf1 - pt.cdf2 ;
      d_plus  = std::max ( d_plus  ,  diff ) ;
      d_minus = std::max ( d_minus , -diff ) ;
    }
    return std::max ( 0.0 , d_plus ) + std::max ( 0.0 , d_minus ) ;
  }

  double compute_cvm ( const std::vector<PooledPoint>& pts )
  {
    double cvm = 0.0 ;
    for ( const auto& pt : pts )
    {
      const double diff = pt.cdf1 - pt.cdf2 ;
      cvm += diff * diff * std::abs ( pt.dH ) ;
    }
    return cvm ;
  }

  double compute_ad ( const std::vector<PooledPoint>& pts , const double eps )
  {
    double ad = 0.0 ;
    for ( const auto& pt : pts )
    {
      const double H_c  = std::min ( std::max ( pt.H , eps ) , 1.0 - eps ) ;
      const double var  = H_c * ( 1.0 - H_c ) ;
      const double diff = pt.cdf1 - pt.cdf2 ;
      ad += ( diff * diff / var ) * std::abs ( pt.dH ) ;
    }
    return ad ;
  }

  double compute_bj ( const std::vector<PooledPoint>& pts , const double eps )
  {
    double bj = 0.0 ;
    for ( const auto& pt : pts )
    {
      const double kl1 = kl_div ( pt.cdf1 , pt.H , eps ) ;
      const double kl2 = kl_div ( pt.cdf2 , pt.H , eps ) ;
      bj = std::max ( bj , std::max ( kl1 , kl2 ) ) ;
    }
    return bj ;
  }

  // ==========================================================================
  // Zhang-Wu (2007) likelihood-ratio rank statistics
  // Reference: J. Zhang & Y. Wu, Computational Statistics & Data Analysis
  //            51 (2007) 4682-4691, Equations (2.1*), (2.2*), (2.3*)
  //            and Appendix Programs 1-3.
  // ==========================================================================

// ==========================================================================
  // Zhang-Wu (2007) likelihood-ratio rank statistics
  // Reference: J. Zhang & Y. Wu, Computational Statistics & Data Analysis
  //            51 (2007) 4682-4691, Equations (2.1*), (2.2*), (2.3*)
  //            and Appendix Programs 1-3.
  // ==========================================================================

  /** Build the normalized group profile vector p / n of length N in a single
   *  O(N + n) pass from non-decreasing 1-based pooled ranks returned by
   *  @c ECDF::ranks(..., ECDF::RankMode::Right).
   *
   *  Equivalent to the Zhang & Wu (2007) Programs 2 & 3 run-length profile
   *  over D = [1, r_(1), ..., r_(n), N + 1] with the S-plus tie/rank
   *  adjustment p[r - 1] -= 0.5, divided by n.
   *
   *  @param ranks (INPUT) non-decreasing 1-based ranks of one group in [1, N]
   *  @param N     (INPUT) total pooled sample size
   *  @return normalized profile vector p / n of length N
   */
  std::vector<double> zw_p_vector
  ( const ECDF::Ranks& ranks ,
    const std::size_t  N     )
  {
    const std::size_t n      = ranks.size () ;
    const double      inv_nd = 1.0 / static_cast<double>( n ) ;

    std::vector<double> p ( N , 0.0 ) ;
    std::size_t idx = 0 ;
    std::size_t cum = 0 ;

    for ( std::size_t m = 0 ; m < N ; ++m )
    {
      const std::size_t target = m + 1 ;
      std::size_t ties = 0 ;
      while ( idx < n && ranks[idx] == target )
      {
        ++ties ;
        ++idx ;
      }
      // Elements strictly before target contribute `cum`; `ties` sit at `target`
      // and receive the S-plus -0.5 rank adjustment.
      cum += ties ;
      p[m] = ( static_cast<double>( cum ) - 0.5 * static_cast<double>( ties ) ) * inv_nd ;
      //
    }
    return p ;
  }

  /** Compute Zhang–Wu (2007) Program 1 statistic @c Z_C (Eq. 2.3*),
   *  sign-flipped so that smaller values indicate smaller discrepancy.
   *
   *  Uses @c ECDF::ranks(..., ECDF::RankMode::Right) directly on the merged
   *  @c ECDF without re-implementing rank computation.
   *
   *  @param e1 (INPUT) first unweighted @c ECDF
   *  @param e2 (INPUT) second unweighted @c ECDF
   *  @return sign-flipped @c Z_C statistic (smaller = closer)
   */
  double compute_zc_zw ( const ECDF& e1 , const ECDF& e2 )
  {
    const ECDF pooled = e1.merge ( e2 ) ;
    const double Nd   = static_cast<double>( pooled.size () ) ;
    double       sum  = 0.0 ;

    auto add_group = [&] ( const ECDF& sample )
    {
      const auto r = pooled.ranks ( sample , ECDF::RankMode::Right ) ;
      const double nd = static_cast<double>( r.size () ) ;
      for ( std::size_t j = 0 ; j < r.size () ; ++j )
      {
        const double j_mid = static_cast<double>( j + 1 ) - 0.5 ;
        const double r_mid = static_cast<double>( r[j] )  - 0.5 ;
        sum += std::log ( nd / j_mid - 1.0 ) * std::log ( Nd / r_mid - 1.0 ) ;
      }
    } ;

    add_group ( e1 ) ;
    add_group ( e2 ) ;
    return -( sum / Nd ) ;
  }

  /** Compute Zhang–Wu (2007) Program 2 statistic @c Z_A (Eq. 2.2*),
   *  negated so that smaller values indicate smaller discrepancy.
   *
   *  Uses the literal S-plus @c + 1e-9 shift inside the log-likelihood terms
   *  and ranks from @c ECDF::ranks(..., ECDF::RankMode::Right).
   *
   *  @param e1 (INPUT) first unweighted @c ECDF
   *  @param e2 (INPUT) second unweighted @c ECDF
   *  @return negated @c Z_A statistic (smaller = closer)
   */
  double compute_za_zw ( const ECDF& e1 , const ECDF& e2 )
  {
    const ECDF pooled = e1.merge ( e2 ) ;
    const std::size_t N = pooled.size () ;

    constexpr double eps = 1e-9 ;
    const auto r1 = pooled.ranks ( e1 , ECDF::RankMode::Right ) ;
    const auto r2 = pooled.ranks ( e2 , ECDF::RankMode::Right ) ;
    const auto p1 = zw_p_vector ( r1 , N ) ;
    const auto p2 = zw_p_vector ( r2 , N ) ;

    const double n1 = static_cast<double>( r1.size () ) ;
    const double n2 = static_cast<double>( r2.size () ) ;
    const double Nd = static_cast<double>( N ) ;

    double za = 0.0 ;
    for ( std::size_t m = 0 ; m < N ; ++m )
    {
      const double u1 = -n1 * ( p1[m] * std::log ( p1[m] + eps )
                              + ( 1.0 - p1[m] ) * std::log ( 1.0 - p1[m] + eps ) ) ;
      const double u2 = -n2 * ( p2[m] * std::log ( p2[m] + eps )
                              + ( 1.0 - p2[m] ) * std::log ( 1.0 - p2[m] + eps ) ) ;
      const double md = static_cast<double>( m + 1 ) ;
      za += ( u1 + u2 ) / ( ( md - 0.5 ) * ( Nd - md + 0.5 ) ) ;
    }
    return -za ;
  }

  /** Compute Zhang–Wu (2007) Program 3 statistic @c Z_K (Eq. 2.1*),
   *  negated so that smaller values indicate smaller discrepancy.
   *
   *  Uses the literal S-plus @c + 1e-9 shift inside the log-likelihood terms
   *  and ranks from @c ECDF::ranks(..., ECDF::RankMode::Right).
   *
   *  @param e1 (INPUT) first unweighted @c ECDF
   *  @param e2 (INPUT) second unweighted @c ECDF
   *  @return negated @c Z_K statistic (smaller = closer)
   */
  double compute_zk_zw ( const ECDF& e1 , const ECDF& e2 )
  {
    const ECDF pooled = e1.merge ( e2 ) ;
    const std::size_t N = pooled.size () ;

    constexpr double eps = 1e-9 ;
    const auto r1 = pooled.ranks ( e1 , ECDF::RankMode::Right ) ;
    const auto r2 = pooled.ranks ( e2 , ECDF::RankMode::Right ) ;
    const auto p1 = zw_p_vector ( r1 , N ) ;
    const auto p2 = zw_p_vector ( r2 , N ) ;

    const double n1 = static_cast<double>( r1.size () ) ;
    const double n2 = static_cast<double>( r2.size () ) ;
    const double Nd = static_cast<double>( N ) ;

    double best = -std::numeric_limits<double>::max () ;
    for ( std::size_t m = 0 ; m < N ; ++m )
    {
      const double Pm = ( static_cast<double>( m + 1 ) - 0.5 ) / Nd ;
      const double Wm = Nd * ( Pm * std::log ( Pm + eps )
                             + ( 1.0 - Pm ) * std::log ( 1.0 - Pm + eps ) ) ;
      const double u1 = n1 * ( p1[m] * std::log ( p1[m] + eps )
                             + ( 1.0 - p1[m] ) * std::log ( 1.0 - p1[m] + eps ) ) ;
      const double u2 = n2 * ( p2[m] * std::log ( p2[m] + eps )
                             + ( 1.0 - p2[m] ) * std::log ( 1.0 - p2[m] + eps ) ) ;
      best = std::max ( best , ( u1 + u2 ) - Wm ) ;
    }
    return best ;
  }



  // ==========================================================================
  // Wasserstein, Rosenblatt, and Watson distances
  // ==========================================================================

  double compute_w1 ( const std::vector<PooledPoint>& pts )
  {
    double w1 = 0.0 ;
    for ( const auto& pt : pts )
    {
      if ( pt.dx <= 0.0 ) { continue ; }
      w1 += std::abs ( pt.cdf1 - pt.cdf2 ) * pt.dx ;
    }
    return w1 ;
  }

  double compute_w2 ( const std::vector<PooledPoint>& pts )
  {
    double w2_sq = 0.0 ;
    for ( const auto& pt : pts )
    {
      if ( pt.dx <= 0.0 ) { continue ; }
      const double diff = pt.cdf1 - pt.cdf2 ;
      w2_sq += ( diff * diff ) * pt.dx ;
    }
    return std::sqrt ( w2_sq ) ;
  }

  double compute_rosenblatt ( const std::vector<PooledPoint>& pts )
  {
    double result = 0.0 ;
    for ( const auto& pt : pts )
    {
      const double diff = pt.cdf1 - pt.cdf2 ;
      result += diff * diff ;
    }
    return result ;
  }

  double compute_watson_u2 ( const std::vector<PooledPoint>& pts )
  {
    if ( pts.empty() ) { return 0.0 ; }

    double d_bar = 0.0 ;
    for ( const auto& pt : pts )
    { d_bar += ( pt.cdf1 - pt.cdf2 ) * std::abs ( pt.dH ) ; }

    double u2 = 0.0 ;
    for ( const auto& pt : pts )
    {
      const double diff = ( pt.cdf1 - pt.cdf2 ) - d_bar ;
      u2 += diff * diff * std::abs ( pt.dH ) ;
    }
    return u2 ;
  }

  // ==========================================================================
  // Weighted rank-based estimators helpers
  // ==========================================================================
  struct WeightedRankItem
  {
    double value    { 0.0 } ;
    double weight   { 0.0 } ;
    bool   is_first { false } ;
  } ;

  inline std::vector<WeightedRankItem> merge_weighted_ecdfs
  ( const WECDF& ecdf1 ,
    const WECDF& ecdf2 )
  {
    const auto&       s1 = ecdf1.data () ;
    const auto&       s2 = ecdf2.data () ;
    const std::size_t n1 = s1.size () ;
    const std::size_t n2 = s2.size () ;

    std::vector<WeightedRankItem> pooled ;
    pooled.reserve ( n1 + n2 ) ;

    std::size_t i1 = 0 , i2 = 0 ;
    while ( i1 < n1 && i2 < n2 )
    {
      if ( s1[i1].data() <= s2[i2].data() )
      {
        pooled.push_back ( { s1[i1].data() , s1[i1].weight() , true  } ) ;
        ++i1 ;
      }
      else
      {
        pooled.push_back ( { s2[i2].data() , s2[i2].weight() , false } ) ;
        ++i2 ;
      }
    }
    while ( i1 < n1 )
    {
      pooled.push_back ( { s1[i1].data() , s1[i1].weight() , true  } ) ;
      ++i1 ;
    }
    while ( i2 < n2 )
    {
      pooled.push_back ( { s2[i2].data() , s2[i2].weight() , false } ) ;
      ++i2 ;
    }
    return pooled ;
  }

  inline double standardize_weighted_rank_stat
  ( const double W      ,
    const double sum_a  ,
    const double sum_a2 ,
    const double sumw1  ,
    const double sumw2  )
  {
    const double W_tot = sumw1 + sumw2 ;
    if ( W_tot <= 1.0 ) { return 0.0 ; }

    const double mean_W = ( sumw1 / W_tot ) * sum_a ;
    const double var_W  = ( sumw1 * sumw2 / ( W_tot * ( W_tot - 1.0 ) ) )
                        * ( sum_a2 - ( sum_a * sum_a ) / W_tot ) ;

    return ( var_W > 0.0 ) ? std::abs ( W - mean_W ) / std::sqrt ( var_W ) : 0.0 ;
  }

  template <typename ScoreFn>
  double compute_midrank_score_stat
  ( const WECDF& e1 ,
    const WECDF& e2 ,
    ScoreFn&&   score_fn )
  {
    const auto pooled = merge_weighted_ecdfs ( e1 , e2 ) ;
    const std::size_t N = pooled.size () ;
    if ( 0 == N ) { return 0.0 ; }

    double total_sumw = 0.0 ;
    for ( const auto& item : pooled ) { total_sumw += item.weight ; }
    if ( total_sumw <= 0.0 ) { return 0.0 ; }

    double W = 0.0 , sum_a = 0.0 , sum_a2 = 0.0 , cumulative_w = 0.0 ;

    std::size_t i = 0 ;
    while ( i < N )
    {
      std::size_t j = i + 1 ;
      while ( j < N && pooled[j].value == pooled[i].value ) { ++j ; }

      double block_w = 0.0 ;
      for ( std::size_t k = i ; k < j ; ++k ) { block_w += pooled[k].weight ; }

      const double weighted_midrank = cumulative_w + 0.5 * block_w ;
      cumulative_w += block_w ;

      const double score = score_fn ( weighted_midrank , total_sumw ) ;
      sum_a  += block_w * score ;
      sum_a2 += block_w * score * score ;

      for ( std::size_t k = i ; k < j ; ++k )
      {
        if ( pooled[k].is_first ) { W += pooled[k].weight * score ; }
      }
      i = j ;
    }

    return standardize_weighted_rank_stat ( W , sum_a , sum_a2 , e1.sumw() , e2.sumw() ) ;
  }

  double compute_ansari_bradley ( const WECDF& e1 , const WECDF& e2 )
  {
    return compute_midrank_score_stat
      ( e1 , e2 , [] ( const double midrank , const double total_sumw )
      {
        const double half_Wp1 = 0.5 * ( total_sumw + 1.0 ) ;
        return half_Wp1 - std::abs ( midrank - half_Wp1 ) ;
      } ) ;
  }

  double compute_mood ( const WECDF& e1 , const WECDF& e2 )
  {
    return compute_midrank_score_stat
      ( e1 , e2 , [] ( const double midrank , const double total_sumw )
      {
        const double diff = midrank - 0.5 * ( total_sumw + 1.0 ) ;
        return diff * diff ;
      } ) ;
  }

  double compute_van_der_waerden ( const WECDF& e1 , const WECDF& e2 )
  {
    return compute_midrank_score_stat
      ( e1 , e2 , [] ( const double midrank , const double total_sumw )
      {
        const double p = midrank / ( total_sumw + 1.0 ) ;
        return ( p > 0.0 && p < 1.0 ) ? Ostap::Math::probit ( p ) : 0.0 ;
      } ) ;
  }

  double compute_siegel_tukey ( const WECDF& e1 , const WECDF& e2 )
  {
    const auto pooled = merge_weighted_ecdfs ( e1 , e2 ) ;
    const std::size_t N = pooled.size () ;
    if ( 0 == N ) { return 0.0 ; }

    std::vector<double> st_base ( N , 0.0 ) ;
    std::size_t left = 0 , right = N - 1 ;
    double rank_val = 1.0 ;
    while ( left <= right )
    {
      st_base[left++] = rank_val++ ;
      if ( left > right ) { break ; }
      st_base[right--] = rank_val++ ;
      if ( left > right ) { break ; }
      st_base[right--] = rank_val++ ;
      if ( left > right ) { break ; }
      st_base[left++] = rank_val++ ;
    }

    double W = 0.0 , sum_a = 0.0 , sum_a2 = 0.0 ;
    std::size_t i = 0 ;
    while ( i < N )
    {
      std::size_t j = i + 1 ;
      while ( j < N && pooled[j].value == pooled[i].value ) { ++j ; }

      double block_w = 0.0 , block_score_sum = 0.0 ;
      for ( std::size_t k = i ; k < j ; ++k )
      {
        block_w         += pooled[k].weight ;
        block_score_sum += pooled[k].weight * st_base[k] ;
      }

      const double avg_score = ( block_w > 0.0 ) ? ( block_score_sum / block_w ) : 0.0 ;
      sum_a  += block_w * avg_score ;
      sum_a2 += block_w * avg_score * avg_score ;

      for ( std::size_t k = i ; k < j ; ++k )
      {
        if ( pooled[k].is_first ) { W += pooled[k].weight * avg_score ; }
      }
      i = j ;
    }

    return standardize_weighted_rank_stat ( W , sum_a , sum_a2 , e1.sumw() , e2.sumw() ) ;
  }

  /** Compute the standardized weighted Mann–Whitney (Wilcoxon rank-sum)
   *  statistic |z| for two @c WECDF samples using weighted mid-rank scores
   *  and tie-corrected variance via @c compute_midrank_score_stat.
   *
   *  @param e1 (INPUT) first weighted empirical CDF
   *  @param e2 (INPUT) second weighted empirical CDF
   *  @return standardized |z| statistic (smaller = closer)
   */
  double compute_mann_whitney ( const WECDF& e1 , const WECDF& e2 )
  {
    if ( !e1.ok () || !e2.ok () ) { return 0.0 ; }
    if ( e1.sumw () <= 0.0 || e2.sumw () <= 0.0 ) { return 0.0 ; }

    return compute_midrank_score_stat
      ( e1 , e2 , [] ( const double midrank , const double /* total_sumw */ )
      { return midrank ; } ) ;
  }



  double compute_brunner_munzel ( const WECDF& e1 , const WECDF& e2 )
  {
    if ( !e1.ok () || !e2.ok () ) { return 0.0 ; }

    const double sumw1 = e1.sumw () , sumw2 = e2.sumw () ;
    const double neff1 = e1.nEff () , neff2 = e2.nEff () ;
    if ( sumw1 <= 0.0 || sumw2 <= 0.0 || neff1 <= 1.0 || neff2 <= 1.0 ) { return 0.0 ; }

    const auto&       s1 = e1.data () , s2 = e2.data () ;
    const std::size_t n1 = s1.size () , n2 = s2.size () ;

    double cum_w1 = 0.0 , cum_w2 = 0.0 ;
    double sum_u  = 0.0 , sum_u2 = 0.0 ;
    double sum_v  = 0.0 , sum_v2 = 0.0 ;

    std::size_t i1 = 0 , i2 = 0 ;
    while ( i1 < n1 || i2 < n2 )
    {
      const double x = ( i1 == n1 ) ? s2[i2].data () :
                       ( i2 == n2 ) ? s1[i1].data () :
                       std::min ( s1[i1].data () , s2[i2].data () ) ;

      double block_w1 = 0.0 ;
      while ( i1 < n1 && s1[i1].data () == x ) { block_w1 += s1[i1].weight () ; ++i1 ; }
      double block_w2 = 0.0 ;
      while ( i2 < n2 && s2[i2].data () == x ) { block_w2 += s2[i2].weight () ; ++i2 ; }

      const double f1_mid = ( cum_w1 + 0.5 * block_w1 ) / sumw1 ;
      const double f2_mid = ( cum_w2 + 0.5 * block_w2 ) / sumw2 ;

      if ( block_w1 > 0.0 )
      {
        const double u = 1.0 - f2_mid ;
        sum_u  += block_w1 * u ;
        sum_u2 += block_w1 * u * u ;
      }
      if ( block_w2 > 0.0 )
      {
        const double v = f1_mid ;
        sum_v  += block_w2 * v ;
        sum_v2 += block_w2 * v * v ;
      }

      cum_w1 += block_w1 ;
      cum_w2 += block_w2 ;
    }

    const double p_hat1 = sum_u / sumw1 ;
    const double p_hat2 = sum_v / sumw2 ;
    const double p_hat  = 0.5 * ( p_hat1 + p_hat2 ) ;

    const double raw_var1 = std::max ( 0.0 , ( sum_u2 / sumw1 ) - ( p_hat1 * p_hat1 ) ) ;
    const double raw_var2 = std::max ( 0.0 , ( sum_v2 / sumw2 ) - ( p_hat2 * p_hat2 ) ) ;

    const double var1  = raw_var1 * ( neff1 / ( neff1 - 1.0 ) ) ;
    const double var2  = raw_var2 * ( neff2 / ( neff2 - 1.0 ) ) ;
    const double var_p = ( var1 / neff1 ) + ( var2 / neff2 ) ;
    if ( var_p <= 0.0 ) { return 0.0 ; }

    return std::abs ( ( p_hat - 0.5 ) / std::sqrt ( var_p ) ) ;
  }

  double compute_epps_singleton
  ( const WECDF&               e1    ,
    const WECDF&               e2    ,
    const std::vector<double>& freqs )
  {
    if ( freqs.empty() && !Ostap::Math::EPPS_SINGLETON_FREQUENCIES.empty () )
    { return compute_epps_singleton ( e1 , e2 , Ostap::Math::EPPS_SINGLETON_FREQUENCIES ) ; } 
    //
    Ostap::Assert ( !freqs.empty()  && std::all_of ( freqs.begin(), freqs.end() , [] ( double f ) -> bool { return 0 < f ; } ) , 
                    "Invalid collection of frequencies" , 
                    "Ostap::Math::epps_singleton"       , 
                    INVALID_PARAMETERS  , __FILE__ , __LINE__ ) ;

    const double w1 = e1.sumw () , w2 = e2.sumw () ;
    if ( w1 <= 0.0 || w2 <= 0.0 ) { return 0.0 ; }

    const double mu1      = e1.mean  () , mu2 = e2.mean  () ;
    // const double s1    = e1.rms   () , s2  = e2.rms   () ;
    const double s1       = e1.sigma () , s2  = e2.sigma () ;

    const double w_tot    = w1 + w2 ;
    const double mu_pool  = ( w1 * mu1 + w2 * mu2 ) / w_tot ;
    const double var_pool = ( w1 * ( s1 * s1 + mu1 * mu1 ) + w2 * ( s2 * s2 + mu2 * mu2 ) ) / w_tot
                            - mu_pool * mu_pool ;
    const double rms_pool = ( var_pool > 0.0 ) ? std::sqrt ( var_pool ) : 1.0 ;

    double stat_sum = 0.0 ;
    const double inv_rms_pool = 1.0 / rms_pool ;
    const double w_factor     = ( w1 * w2 ) / w_tot ;

    for ( double t_base : freqs )
    {
      const double t_eff = t_base * inv_rms_pool ;
      const std::complex<double> ecf1 = e1.ecf ( t_eff ) ;
      const std::complex<double> ecf2 = e2.ecf ( t_eff ) ;

      const double diff_re = ecf1.real () - ecf2.real () ;
      const double diff_im = ecf1.imag () - ecf2.imag () ;
      stat_sum += w_factor * ( diff_re * diff_re + diff_im * diff_im ) ;
    }
    return stat_sum ;
  }
  // =========================================================================
} // namespace
// ===========================================================================

// ===========================================================================
// Public Ostap::Math API
// ===========================================================================
namespace Ostap
{
  namespace Math
  {
#define IMPLEMENT_TWOSAMPLE_NO_EPS( NAME , ENGINE )                           \
    double NAME ( const  ECDF& e1 , const  ECDF& e2 )                         \
    { return ENGINE ( _prepare_ecdfs ( e1 , e2 ) ) ; }                        \
    double NAME ( const WECDF& e1 , const WECDF& e2 )                         \
    { return ENGINE ( _prepare_ecdfs ( e1 , e2 ) ) ; }                        \
    double NAME ( const  ECDF& e1 , const WECDF& e2 )                         \
    { return NAME ( WECDF ( e1 ) , e2 ) ; }                                   \
    double NAME ( const WECDF& e1 , const  ECDF& e2 )                         \
    { return NAME ( e1 , WECDF ( e2 ) ) ; }

#define IMPLEMENT_TWOSAMPLE_EPS( NAME , ENGINE )                              \
    double NAME ( const  ECDF& e1 , const  ECDF& e2 , const double eps )      \
    { return ENGINE ( _prepare_ecdfs ( e1 , e2 ) , eps ) ; }                  \
    double NAME ( const WECDF& e1 , const WECDF& e2 , const double eps )      \
    { return ENGINE ( _prepare_ecdfs ( e1 , e2 ) , eps ) ; }                  \
    double NAME ( const  ECDF& e1 , const WECDF& e2 , const double eps )      \
    { return NAME ( WECDF ( e1 ) , e2 , eps ) ; }                             \
    double NAME ( const WECDF& e1 , const  ECDF& e2 , const double eps )      \
    { return NAME ( e1 , WECDF ( e2 ) , eps ) ; }

    IMPLEMENT_TWOSAMPLE_NO_EPS ( kolmogorov_smirnov , compute_ks )
    IMPLEMENT_TWOSAMPLE_NO_EPS ( kuiper             , compute_kuiper )
    IMPLEMENT_TWOSAMPLE_NO_EPS ( cramer_von_mises   , compute_cvm )
    IMPLEMENT_TWOSAMPLE_EPS    ( anderson_darling   , compute_ad )
    IMPLEMENT_TWOSAMPLE_EPS    ( berk_jones         , compute_bj )
    IMPLEMENT_TWOSAMPLE_NO_EPS ( wasserstein1       , compute_w1 )
    IMPLEMENT_TWOSAMPLE_NO_EPS ( wasserstein2       , compute_w2 )
    IMPLEMENT_TWOSAMPLE_NO_EPS ( rosenblatt         , compute_rosenblatt )
    IMPLEMENT_TWOSAMPLE_NO_EPS ( watson_u2          , compute_watson_u2 )

#undef IMPLEMENT_TWOSAMPLE_NO_EPS
#undef IMPLEMENT_TWOSAMPLE_EPS

    // Zhang-Wu (2007) statistics (unweighted ECDF only; smaller = closer)
    double ZA ( const ECDF& e1 , const ECDF& e2 ) { return compute_za_zw ( e1 , e2 ) ; }
    double ZC ( const ECDF& e1 , const ECDF& e2 ) { return compute_zc_zw ( e1 , e2 ) ; }
    double ZK ( const ECDF& e1 , const ECDF& e2 ) { return compute_zk_zw ( e1 , e2 ) ; }

#define IMPLEMENT_RANK_TEST( NAME , ENGINE )                                  \
    double NAME ( const  ECDF& e1 , const  ECDF& e2 )                         \
    { return ENGINE ( WECDF ( e1 ) , WECDF ( e2 ) ) ; }                       \
    double NAME ( const WECDF& e1 , const WECDF& e2 )                         \
    { return ENGINE ( e1 , e2 ) ; }                                           \
    double NAME ( const  ECDF& e1 , const WECDF& e2 )                         \
    { return ENGINE ( WECDF ( e1 ) , e2 ) ; }                                 \
    double NAME ( const WECDF& e1 , const  ECDF& e2 )                         \
    { return ENGINE ( e1 , WECDF ( e2 ) ) ; }

    IMPLEMENT_RANK_TEST ( mann_whitney    , compute_mann_whitney )
    IMPLEMENT_RANK_TEST ( ansari_bradley  , compute_ansari_bradley )
    IMPLEMENT_RANK_TEST ( siegel_tukey    , compute_siegel_tukey )
    IMPLEMENT_RANK_TEST ( mood            , compute_mood )
    IMPLEMENT_RANK_TEST ( van_der_waerden , compute_van_der_waerden )
    IMPLEMENT_RANK_TEST ( brunner_munzel  , compute_brunner_munzel )

#undef IMPLEMENT_RANK_TEST

    double epps_singleton ( const  ECDF& e1 , const  ECDF& e2 , const std::vector<double>& freqs )
    { return compute_epps_singleton ( WECDF ( e1 ) , WECDF ( e2 ) , freqs ) ; }
    double epps_singleton ( const  ECDF& e1 , const WECDF& e2 , const std::vector<double>& freqs )
    { return compute_epps_singleton ( WECDF ( e1 ) , e2           , freqs ) ; }
    double epps_singleton ( const WECDF& e1 , const  ECDF& e2 , const std::vector<double>& freqs )
    { return compute_epps_singleton ( e1           , WECDF ( e2 ) , freqs ) ; }
    double epps_singleton ( const WECDF& e1 , const WECDF& e2 , const std::vector<double>& freqs )
    { return compute_epps_singleton ( e1           , e2           , freqs ) ; }

    // =======================================================================
  } //                                        The end of namespace Ostap::Math
  // =========================================================================
} //                                                The end of namespace Ostap
// ===========================================================================

// ============================================================================
// Rank-based estimators (unweighted ECDF only)
// ============================================================================

// Compute the two-sample Savage exponential-scores rank statistic:
//   | f2 * S1 - f1 * S2 |, where f_i = n_i / N and S_i is the sum of
// tie-averaged Savage scores for sample i.
double Ostap::Math::savage
( const Ostap::Math::ECDF& e1 ,
  const Ostap::Math::ECDF& e2 )
{
  if ( !e1.ok () || !e2.ok () ) { return 0.0 ; }
  const std::size_t n1 = e1.size () ;
  const std::size_t n2 = e2.size () ;
  const std::size_t N  = n1 + n2 ;
  if ( 0 == n1 || 0 == n2 || 0 == N ) { return 0.0 ; }

  const ECDF pooled = e1.merge ( e2 ) ;

  // Build 1-based prefix sums of Savage scores S_j = sum_{t=j}^{N} 1/t in a
  // single buffer: first fill S_j in reverse, then compute forward prefix sums.
  std::vector<long double> prefix ( N + 1 , 0.0L ) ;
  long double tail = 0.0L ;
  for ( std::size_t j = N ; 1 <= j ; --j )
  {
    tail      += 1.0L / static_cast<long double>( j ) ;
    prefix[j]  = tail ;
  }
  for ( std::size_t j = 1 ; j <= N ; ++j )
  {
    prefix[j] += prefix[j - 1] ;
  }

  auto sum_scores = [&] ( const ECDF& sample ) -> long double
  {
    const auto r_lo = pooled.ranks ( sample , ECDF::RankMode::Left  ) ;
    const auto r_hi = pooled.ranks ( sample , ECDF::RankMode::Right ) ;

    long double total = 0.0L ;
    const std::size_t n = std::min ( sample.size () , std::min ( r_lo.size () , r_hi.size () ) ) ;
    for ( std::size_t i = 0 ; i < n ; ++i )
    {
      const std::size_t lo = r_lo[i] + 1 ;
      const std::size_t hi = r_hi[i] ;
      if ( hi < lo || hi > N ) { continue ; }
      total += ( prefix[hi] - prefix[lo - 1] ) /
               static_cast<long double>( hi - lo + 1 ) ;
    }
    return total ;
  } ;

  const long double s1 = sum_scores ( e1 ) ;
  const long double s2 = sum_scores ( e2 ) ;

  const long double f1 = static_cast<long double>( n1 ) / static_cast<long double>( N ) ;
  const long double f2 = static_cast<long double>( n2 ) / static_cast<long double>( N ) ;

  return static_cast<double>( std::abs ( f2 * s1 - f1 * s2 ) ) ;
}
// ============================================================================
//                                                                      The END
// ============================================================================