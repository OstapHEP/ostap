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
 *  Implement Two-Samples (weighted) Test statistics and distances.
 *  @author Vanya BELYAEV Ivan.Belyaev@cern.ch
 *  @date 2026-02-22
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
  /// Two-pointer sweep for unweighted ECDF O(N1 + N2).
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
  /// Two-pointer sweep for weighted WECDF O(N1 + N2).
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
  // Computation engines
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
  // Zhang-Wu (2007) Programs 1-3 (CSDA 51, 4682-4691, Appendix)
  // ==========================================================================
  namespace
  {
    // Pooled ranks r[0..N-1] in order [e1..., e2...] using ceiling of mid-ranks
    // for ties, matching r <- ceiling(rank(X)) in Programs 1-3.
    std::vector<std::size_t> zw_pooled_ceil_ranks
    ( const ECDF& e1 ,
      const ECDF& e2 )
    {
      const std::size_t n1 = e1.size () ;
      const std::size_t n2 = e2.size () ;
      const std::size_t N  = n1 + n2 ;

      struct Item
      {
        double      val ;
        std::size_t idx ;
      } ;

      std::vector<Item> items ;
      items.reserve ( N ) ;
      std::size_t k = 0 ;
      for ( const double x : e1 ) { items.push_back ( { x , k++ } ) ; }
      for ( const double x : e2 ) { items.push_back ( { x , k++ } ) ; }

      std::sort ( items.begin () , items.end () ,
                 [] ( const Item& a , const Item& b ) { return a.val < b.val ; } ) ;

      std::vector<std::size_t> ranks ( N , 1 ) ;
      std::size_t i = 0 ;
      while ( i < N )
      {
        std::size_t j = i + 1 ;
        while ( j < N && items[j].val == items[i].val ) { ++j ; }
        const std::size_t r_ceil = j ;
        for ( std::size_t t = i ; t < j ; ++t ) { ranks[items[t].idx] = r_ceil ; }
        i = j ;
      }
      return ranks ;
    }

    // Stepwise p[0..N-1] matching D = c(1, d, N+1), p = rep(0:n_i, diff(D)),
    // p[d] = p[d] - 0.5, p = p / n_i from Programs 2-3.
    std::vector<double> zw_sample_p
    ( const std::size_t               N         ,
      const std::vector<std::size_t>& ranks_all ,
      const std::size_t               offset    ,
      const std::size_t               n_i       )
    {
      std::vector<std::size_t> d ( ranks_all.begin () + offset ,
                                   ranks_all.begin () + offset + n_i ) ;
      std::sort ( d.begin () , d.end () ) ;

      std::vector<double> p ( N , 0.0 ) ;
      const double n_d = static_cast<double>( n_i ) ;

      std::size_t pos = 0 ;
      for ( std::size_t j = 0 ; j < n_i ; ++j )
      {
        const std::size_t rj = ( d[j] == 0 ) ? 1 : std::min ( d[j] , N ) ;
        while ( pos + 1 < rj )
        {
          p[pos] = static_cast<double>( j ) / n_d ;
          ++pos ;
        }
        p[rj - 1] = ( static_cast<double>( j ) + 0.5 ) / n_d ;
        pos = rj ;
      }
      while ( pos < N )
      {
        p[pos] = 1.0 ;
        ++pos ;
      }
      return p ;
    }
  } // namespace

  /// Zhang-Wu (2007) Program 2 (Z_A), lower-tail statistic.
  double compute_za_exact ( const ECDF& e1 , const ECDF& e2 )
  {
    if ( !e1.ok () || !e2.ok () ) { return 0.0 ; }
    const std::size_t n1 = e1.size () , n2 = e2.size () ;
    const std::size_t N  = n1 + n2 ;
    if ( 0 == n1 || 0 == n2 || N <= 1 ) { return 0.0 ; }

    constexpr double eps = 1e-9 ;
    const auto ranks = zw_pooled_ceil_ranks ( e1 , e2 ) ;
    std::vector<double> u ( N , 0.0 ) ;

    auto add_group = [&] ( const std::size_t offset , const std::size_t ni )
    {
      const auto p = zw_sample_p ( N , ranks , offset , ni ) ;
      const double nid = static_cast<double>( ni ) ;
      for ( std::size_t k = 0 ; k < N ; ++k )
      {
        const double pk = p[k] ;
        u[k] -= nid * ( pk * std::log ( pk + eps ) + ( 1.0 - pk ) * std::log ( 1.0 - pk + eps ) ) ;
      }
    } ;

    add_group ( 0  , n1 ) ;
    add_group ( n1 , n2 ) ;

    const double Nd = static_cast<double>( N ) ;
    double za = 0.0 ;
    for ( std::size_t k = 0 ; k < N ; ++k )
    {
      const double kd = static_cast<double>( k + 1 ) ;
      za += u[k] / ( kd - 0.5 ) / ( Nd - kd + 0.5 ) ;
    }
    return za ;
  }

  /// Zhang-Wu (2007) Program 1 (Z_C), lower-tail statistic.
  double compute_zc_exact ( const ECDF& e1 , const ECDF& e2 )
  {
    if ( !e1.ok () || !e2.ok () ) { return 0.0 ; }
    const std::size_t n1 = e1.size () , n2 = e2.size () ;
    const std::size_t N  = n1 + n2 ;
    if ( 0 == n1 || 0 == n2 || N <= 1 ) { return 0.0 ; }

    const auto ranks = zw_pooled_ceil_ranks ( e1 , e2 ) ;
    const double Nd = static_cast<double>( N ) ;
    double u = 0.0 ;

    auto add_group = [&] ( const std::size_t offset , const std::size_t ni )
    {
      std::vector<std::size_t> d ( ranks.begin () + offset , ranks.begin () + offset + ni ) ;
      std::sort ( d.begin () , d.end () ) ;
      const double nid = static_cast<double>( ni ) ;
      for ( std::size_t j = 0 ; j < ni ; ++j )
      {
        const double jd = static_cast<double>( j + 1 ) ;
        const double rd = static_cast<double>( d[j] ) ;
        const double a  = nid / ( jd - 0.5 ) - 1.0 ;
        const double b  = Nd  / ( rd - 0.5 ) - 1.0 ;
        if ( a > 0.0 && b > 0.0 ) { u += std::log ( a ) * std::log ( b ) ; }
      }
    } ;

    add_group ( 0  , n1 ) ;
    add_group ( n1 , n2 ) ;
    return u / Nd ;
  }

  /// Zhang-Wu (2007) Program 3 (Z_K), upper-tail statistic.
  double compute_zk_exact ( const ECDF& e1 , const ECDF& e2 )
  {
    if ( !e1.ok () || !e2.ok () ) { return 0.0 ; }
    const std::size_t n1 = e1.size () , n2 = e2.size () ;
    const std::size_t N  = n1 + n2 ;
    if ( 0 == n1 || 0 == n2 || N <= 1 ) { return 0.0 ; }

    constexpr double eps = 1e-9 ;
    const auto ranks = zw_pooled_ceil_ranks ( e1 , e2 ) ;
    std::vector<double> u ( N , 0.0 ) ;

    auto add_group = [&] ( const std::size_t offset , const std::size_t ni )
    {
      const auto p = zw_sample_p ( N , ranks , offset , ni ) ;
      const double nid = static_cast<double>( ni ) ;
      for ( std::size_t k = 0 ; k < N ; ++k )
      {
        const double pk = p[k] ;
        u[k] += nid * ( pk * std::log ( pk + eps ) + ( 1.0 - pk ) * std::log ( 1.0 - pk + eps ) ) ;
      }
    } ;

    add_group ( 0  , n1 ) ;
    add_group ( n1 , n2 ) ;

    const double Nd   = static_cast<double>( N ) ;
    double       best = -std::numeric_limits<double>::infinity () ;
    for ( std::size_t k = 0 ; k < N ; ++k )
    {
      const double P = ( static_cast<double>( k + 1 ) - 0.5 ) / Nd ;
      const double W = Nd * ( P * std::log ( P ) + ( 1.0 - P ) * std::log ( 1.0 - P ) ) ;
      best = std::max ( best , u[k] - W ) ;
    }
    return best ;
  }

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
    if ( freqs.empty () )
    { return compute_epps_singleton ( e1 , e2 , Ostap::Math::EPPS_SINGLETON_FREQUENCIES ) ; }

    const double w1 = e1.sumw () , w2 = e2.sumw () ;
    if ( w1 <= 0.0 || w2 <= 0.0 ) { return 0.0 ; }

    const double mu1      = e1.mean () , mu2 = e2.mean () ;
    const double s1       = e1.rms  () , s2  = e2.rms  () ;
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
} // namespace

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

    // Zhang's ZA, ZC, ZK (unweighted ECDF only)
    double ZA ( const ECDF& e1 , const ECDF& e2 ) { return compute_za_exact ( e1 , e2 ) ; }
    double ZC ( const ECDF& e1 , const ECDF& e2 ) { return compute_zc_exact ( e1 , e2 ) ; }
    double ZK ( const ECDF& e1 , const ECDF& e2 ) { return compute_zk_exact ( e1 , e2 ) ; }

#define IMPLEMENT_RANK_TEST( NAME , ENGINE )                                  \
    double NAME ( const  ECDF& e1 , const  ECDF& e2 )                         \
    { return ENGINE ( WECDF ( e1 ) , WECDF ( e2 ) ) ; }                       \
    double NAME ( const WECDF& e1 , const WECDF& e2 )                         \
    { return ENGINE ( e1 , e2 ) ; }                                           \
    double NAME ( const  ECDF& e1 , const WECDF& e2 )                         \
    { return ENGINE ( WECDF ( e1 ) , e2 ) ; }                                 \
    double NAME ( const WECDF& e1 , const  ECDF& e2 )                         \
    { return ENGINE ( e1 , WECDF ( e2 ) ) ; }

    IMPLEMENT_RANK_TEST ( ansari_bradley  , compute_ansari_bradley )
    IMPLEMENT_RANK_TEST ( siegel_tukey    , compute_siegel_tukey )
    IMPLEMENT_RANK_TEST ( mood            , compute_mood )
    IMPLEMENT_RANK_TEST ( van_der_waerden , compute_van_der_waerden )
    IMPLEMENT_RANK_TEST ( brunner_munzel  , compute_brunner_munzel )

#undef IMPLEMENT_RANK_TEST

    double epps_singleton ( const  ECDF& e1 , const  ECDF& e2 , const std::vector<double>& freqs )
    { return compute_epps_singleton ( WECDF ( e1 ) , WECDF ( e2 ) , freqs ) ; }
    double epps_singleton ( const WECDF& e1 , const  ECDF& e2 , const std::vector<double>& freqs )
    { return compute_epps_singleton ( e1 , WECDF ( e2 ) , freqs ) ; }
    double epps_singleton ( const  ECDF& e1 , const WECDF& e2 , const std::vector<double>& freqs )
    { return compute_epps_singleton ( WECDF ( e1 ) , e2 , freqs ) ; }
    double epps_singleton ( const WECDF& e1 , const WECDF& e2 , const std::vector<double>& freqs )
    { return compute_epps_singleton ( e1 , e2 , freqs ) ; }
    // ========================================================================
  } // namespace Math
} // namespace Ostap

// ============================================================================
// Rank-based estimators
// ============================================================================
double Ostap::Math::mann_whitney
( const Ostap::Math::ECDF& e1 ,
  const Ostap::Math::ECDF& e2 )
{
  if ( !e1.ok() || !e2.ok() ) { return 0.0 ; }

  const bool               e1_shorter   = ( e1.size() <= e2.size() ) ;
  const Ostap::Math::ECDF& short_sample = e1_shorter ? e1 : e2 ;
  const Ostap::Math::ECDF& long_sample  = e1_shorter ? e2 : e1 ;

  double u_short = 0.0 ;
  for ( const double x : short_sample )
  { u_short += long_sample.rank ( x ) ; }

  const double n1     = static_cast<double>( e1.size() ) ;
  const double n2     = static_cast<double>( e2.size() ) ;
  const double u_long = n1 * n2 - u_short ;
  const double u_mean = ( n1 * n2 ) / 2.0 ;

  return std::abs ( std::min ( u_short , u_long ) - u_mean ) ;
}

double Ostap::Math::savage
( const Ostap::Math::ECDF& e1 ,
  const Ostap::Math::ECDF& e2 )
{
  if ( !e1.ok() || !e2.ok() ) { return 0.0 ; }

  const Ostap::Math::ECDF e_pool = e1.merge ( e2 ) ;
  const std::size_t       N      = e_pool.size () ;
  if ( 0 == N ) { return 0.0 ; }

  std::vector<long double> savage_scores ( N + 1 , 0.0L ) ;
  long double running_sum = 0.0L ;
  for ( std::size_t j = N ; 1 <= j ; --j )
  {
    running_sum += 1.0L / static_cast<long double>( j ) ;
    savage_scores[j] = running_sum ;
  }

  long double s1 = 0.0L ;
  for ( const double x : e1 )
  {
    const std::size_t r = e_pool.rank ( x ) ;
    if ( 1 <= r && r <= N ) { s1 += savage_scores[r] ; }
  }

  long double s2 = 0.0L ;
  for ( const double x : e2 )
  {
    const std::size_t r = e_pool.rank ( x ) ;
    if ( 1 <= r && r <= N ) { s2 += savage_scores[r] ; }
  }

  const long double n1 = static_cast<long double>( e1.size() ) ;
  const long double n2 = static_cast<long double>( e2.size() ) ;
  const long double nn = n1 + n2 ;
  const long double f1 = n1 / nn ;
  const long double f2 = n2 / nn ;

  return std::abs ( f2 * s1 - f1 * s2 ) ;
}
// ============================================================================
//                                                                      The END
// ============================================================================