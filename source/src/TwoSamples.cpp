
// ============================================================================
// Include files
// ============================================================================
// STD & STL
// ============================================================================
#include <vector>
#include <algorithm>
#include <complex>
#include <cmath>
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
  /// Internal numerical guard for log(0) / boundary division protection
  /// (analogous to the small offset used in Zhang & Wu 2007 Appendix programs,
  /// kept internal because eps is not part of the public Zhang-Wu API).
  constexpr double zhang_eps = 1e-12 ;

  inline double safe_log ( const double x )
  {
    return ( x > zhang_eps ) ? std::log ( x ) : std::log ( zhang_eps ) ;
  }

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

  /// Internal safe binary KL divergence for Zhang-Wu share-based extensions.
  inline double safe_kl_div ( const double p , const double q )
  {
    const double pc   = std::min ( std::max ( p , zhang_eps ) , 1.0 - zhang_eps ) ;
    const double qc   = std::min ( std::max ( q , zhang_eps ) , 1.0 - zhang_eps ) ;
    const double om_p = 1.0 - pc ;
    const double om_q = 1.0 - qc ;
    const double t1   = ( pc   > 0.0 ) ? pc   * ( safe_log ( pc )   - safe_log ( qc ) )   : 0.0 ;
    const double t2   = ( om_p > 0.0 ) ? om_p * ( safe_log ( om_p ) - safe_log ( om_q ) ) : 0.0 ;
    return t1 + t2 ;
  }

  /// Internal safe binary entropy h(p) = p*log(p) + (1-p)*log(1-p).
  inline double safe_bernoulli_h ( const double p )
  {
    if ( p <= 0.0 || p >= 1.0 ) { return 0.0 ; }
    const double pc   = std::min ( std::max ( p , zhang_eps ) , 1.0 - zhang_eps ) ;
    const double om_p = 1.0 - pc ;
    return pc * safe_log ( pc ) + om_p * safe_log ( om_p ) ;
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
  // Zhang-Wu Z_A (Eq. 2.2*): unweighted exact & share-based WECDF extension.
  //
  // Original formula (Zhang & Wu 2007, Eq. 2.2*, small values reject H_0):
  //   Z_A^orig = - sum_{m=1}^N sum_{i=1}^k n_i
  //                * [F_{im} log F_{im} + (1 - F_{im}) log(1 - F_{im})]
  //                / [(m - 0.5)(N - m + 0.5)]
  // Sign convention here: returns -Z_A^orig (= +acc) so smaller values mean
  // closer distributions and larger values mean stronger departure.
  //
  // Weighted WECDF extension (not in paper; scale-invariant under w -> c*w):
  //   uses weight shares s_i = W_i / W, midrank shares u_{i,b}, u_{P,b},
  //   and safe_bernoulli_h() / denominator floor to prevent log(0) & div/0.
  // ==========================================================================
  double compute_za_exact ( const ECDF& e1 , const ECDF& e2 )
  {
    if ( !e1.ok () || !e2.ok () ) { return 0.0 ; }
    const std::size_t n1 = e1.size () ;
    const std::size_t n2 = e2.size () ;
    const std::size_t N  = n1 + n2 ;
    if ( 0 == n1 || 0 == n2 || N <= 1 ) { return 0.0 ; }

    const double n1d = static_cast<double>( n1 ) ;
    const double n2d = static_cast<double>( n2 ) ;
    const double Nd  = static_cast<double>( N  ) ;

    std::size_t i1 = 0 , i2 = 0 ;
    double cum1 = 0.0 , cum2 = 0.0 , cumP = 0.0 ;
    double acc  = 0.0 ;

    while ( i1 < n1 || i2 < n2 )
    {
      const double x = ( i1 == n1 ) ? e2.data ( i2 ) :
                       ( i2 == n2 ) ? e1.data ( i1 ) :
                       std::min ( e1.data ( i1 ) , e2.data ( i2 ) ) ;

      std::size_t c1 = 0 , c2 = 0 ;
      while ( i1 < n1 && e1.data ( i1 ) == x ) { ++c1 ; ++i1 ; }
      while ( i2 < n2 && e2.data ( i2 ) == x ) { ++c2 ; ++i2 ; }

      const double cP    = static_cast<double>( c1 + c2 ) ;
      const double f1    = ( cum1 + 0.5 * static_cast<double>( c1 ) ) / n1d ;
      const double f2    = ( cum2 + 0.5 * static_cast<double>( c2 ) ) / n2d ;
      const double m_mid = cumP + 0.5 * cP ;
      const double denom = ( m_mid - 0.5 ) * ( Nd - m_mid + 0.5 ) ;

      if ( denom > 0.0 )
      {
        const double num = n1d * safe_bernoulli_h ( f1 )
                         + n2d * safe_bernoulli_h ( f2 ) ;
        acc += ( num / denom ) * cP ;
      }

      cum1 += static_cast<double>( c1 ) ;
      cum2 += static_cast<double>( c2 ) ;
      cumP += cP ;
    }
    return acc ;
  }

  double compute_za_shares ( const WECDF& e1 , const WECDF& e2 )
  {
    if ( !e1.ok () || !e2.ok () ) { return 0.0 ; }
    const double w1 = e1.sumw () , w2 = e2.sumw () , W = w1 + w2 ;
    if ( w1 <= 0.0 || w2 <= 0.0 || W <= 0.0 ) { return 0.0 ; }

    const auto&       s1 = e1.data () , s2 = e2.data () ;
    const std::size_t n1 = s1.size () , n2 = s2.size () ;
    std::size_t i1 = 0 , i2 = 0 ;
    double cum1 = 0.0 , cum2 = 0.0 , cumP = 0.0 ;
    double acc  = 0.0 ;

    const double s1_share = w1 / W ;
    const double s2_share = w2 / W ;

    while ( i1 < n1 || i2 < n2 )
    {
      const double x = ( i1 == n1 ) ? s2[i2].data () :
                       ( i2 == n2 ) ? s1[i1].data () :
                       std::min ( s1[i1].data () , s2[i2].data () ) ;

      double bw1 = 0.0 , bw2 = 0.0 ;
      while ( i1 < n1 && s1[i1].data () == x ) { bw1 += s1[i1].weight () ; ++i1 ; }
      while ( i2 < n2 && s2[i2].data () == x ) { bw2 += s2[i2].weight () ; ++i2 ; }

      const double bwP   = bw1 + bw2 ;
      const double u1    = ( cum1 + 0.5 * bw1 ) / w1 ;
      const double u2    = ( cum2 + 0.5 * bw2 ) / w2 ;
      const double uP    = ( cumP + 0.5 * bwP ) / W  ;
      const double denom = std::max ( uP * ( 1.0 - uP ) , zhang_eps * zhang_eps ) ;
      const double num   = s1_share * safe_bernoulli_h ( u1 )
                         + s2_share * safe_bernoulli_h ( u2 ) ;

      acc += ( num / denom ) * ( bwP / W ) ;

      cum1 += bw1 ;
      cum2 += bw2 ;
      cumP += bwP ;
    }
    return acc ;
  }

  // ==========================================================================
  // Zhang-Wu Z_K (Eq. 2.1*): unweighted exact & share-based WECDF extension.
  //
  // Original formula (Zhang & Wu 2007, Eq. 2.1*, large values reject H_0):
  //   Z_K = max_{1 <= m <= N} { sum_{i=1}^k n_i
  //         * [F_{im} log(F_{im}/F_m) + (1 - F_{im}) log((1 - F_{im})/(1 - F_m))] }
  //
  // Weighted WECDF extension (not in paper; scale-invariant under w -> c*w):
  //   max_b sum_{i in {1,2}} (W_i / W) * D_KL(u_{i,b} || u_{P,b}) using midrank
  //   shares and safe_kl_div() to protect against log(0).
  // ==========================================================================
  double compute_zk_exact ( const ECDF& e1 , const ECDF& e2 )
  {
    if ( !e1.ok () || !e2.ok () ) { return 0.0 ; }
    const std::size_t n1 = e1.size () ;
    const std::size_t n2 = e2.size () ;
    const std::size_t N  = n1 + n2 ;
    if ( 0 == n1 || 0 == n2 ) { return 0.0 ; }

    const double n1d = static_cast<double>( n1 ) ;
    const double n2d = static_cast<double>( n2 ) ;
    const double Nd  = static_cast<double>( N  ) ;

    std::size_t i1 = 0 , i2 = 0 ;
    double cum1 = 0.0 , cum2 = 0.0 , cumP = 0.0 ;
    double zk   = 0.0 ;

    while ( i1 < n1 || i2 < n2 )
    {
      const double x = ( i1 == n1 ) ? e2.data ( i2 ) :
                       ( i2 == n2 ) ? e1.data ( i1 ) :
                       std::min ( e1.data ( i1 ) , e2.data ( i2 ) ) ;

      std::size_t c1 = 0 , c2 = 0 ;
      while ( i1 < n1 && e1.data ( i1 ) == x ) { ++c1 ; ++i1 ; }
      while ( i2 < n2 && e2.data ( i2 ) == x ) { ++c2 ; ++i2 ; }

      const double cP   = static_cast<double>( c1 + c2 ) ;
      const double f1   = ( cum1 + 0.5 * static_cast<double>( c1 ) ) / n1d ;
      const double f2   = ( cum2 + 0.5 * static_cast<double>( c2 ) ) / n2d ;
      const double fP   = ( cumP + 0.5 * cP ) / Nd ;
      const double term = n1d * safe_kl_div ( f1 , fP )
                        + n2d * safe_kl_div ( f2 , fP ) ;

      zk = std::max ( zk , term ) ;

      cum1 += static_cast<double>( c1 ) ;
      cum2 += static_cast<double>( c2 ) ;
      cumP += cP ;
    }
    return zk ;
  }

  double compute_zk_shares ( const WECDF& e1 , const WECDF& e2 )
  {
    if ( !e1.ok () || !e2.ok () ) { return 0.0 ; }
    const double w1 = e1.sumw () , w2 = e2.sumw () , W = w1 + w2 ;
    if ( w1 <= 0.0 || w2 <= 0.0 || W <= 0.0 ) { return 0.0 ; }

    const auto&       s1 = e1.data () , s2 = e2.data () ;
    const std::size_t n1 = s1.size () , n2 = s2.size () ;
    std::size_t i1 = 0 , i2 = 0 ;
    double cum1 = 0.0 , cum2 = 0.0 , cumP = 0.0 ;
    double zk   = 0.0 ;

    const double s1_share = w1 / W ;
    const double s2_share = w2 / W ;

    while ( i1 < n1 || i2 < n2 )
    {
      const double x = ( i1 == n1 ) ? s2[i2].data () :
                       ( i2 == n2 ) ? s1[i1].data () :
                       std::min ( s1[i1].data () , s2[i2].data () ) ;

      double bw1 = 0.0 , bw2 = 0.0 ;
      while ( i1 < n1 && s1[i1].data () == x ) { bw1 += s1[i1].weight () ; ++i1 ; }
      while ( i2 < n2 && s2[i2].data () == x ) { bw2 += s2[i2].weight () ; ++i2 ; }

      const double bwP  = bw1 + bw2 ;
      const double u1   = ( cum1 + 0.5 * bw1 ) / w1 ;
      const double u2   = ( cum2 + 0.5 * bw2 ) / w2 ;
      const double uP   = ( cumP + 0.5 * bwP ) / W  ;
      const double term = s1_share * safe_kl_div ( u1 , uP )
                        + s2_share * safe_kl_div ( u2 , uP ) ;

      zk = std::max ( zk , term ) ;

      cum1 += bw1 ;
      cum2 += bw2 ;
      cumP += bwP ;
    }
    return zk ;
  }

  // ==========================================================================
  // Zhang-Wu Z_C (Eq. 2.3*): unweighted exact & share-based WECDF extension.
  //
  // Original formula (Zhang & Wu 2007, Eq. 2.3*, small values reject H_0):
  //   Z_C^orig = (1 / N) sum_{i=1}^k sum_{j=1}^{n_i}
  //                log(n_i / (j - 0.5) - 1) * log(N / (R_ij - 0.5) - 1)
  // Sign convention here: returns -Z_C^orig so smaller values correspond to
  // smaller departure from H_0 and larger values to stronger departure.
  //
  // Weighted WECDF extension (not in paper; scale-invariant under w -> c*w):
  //   replaces raw ranks with dimensionless midrank shares u_{i,b} in (0,1)
  //   and u_{P,b} in (0,1), accumulating b_i * log(1/u_{i,b} - 1) * log(1/u_{P,b} - 1) / W.
  // ==========================================================================
  double compute_zc_unweighted ( const ECDF& e1 , const ECDF& e2 )
  {
    if ( !e1.ok () || !e2.ok () ) { return 0.0 ; }

    const std::size_t n1 = e1.size () ;
    const std::size_t n2 = e2.size () ;
    const std::size_t N  = n1 + n2 ;
    if ( 0 == n1 || 0 == n2 ) { return 0.0 ; }

    double      cum1   = 0.0 , cum2   = 0.0 , cumP   = 0.0 , acc_zc = 0.0 ;
    std::size_t i1     = 0   , i2     = 0 ;

    const double n1d = static_cast<double>( n1 ) ;
    const double n2d = static_cast<double>( n2 ) ;
    const double Nd  = static_cast<double>( N  ) ;

    while ( i1 < n1 || i2 < n2 )
    {
      const double x = ( i1 == n1 ) ? e2.data ( i2 ) :
                       ( i2 == n2 ) ? e1.data ( i1 ) :
                       std::min ( e1.data ( i1 ) , e2.data ( i2 ) ) ;

      std::size_t c1 = 0 ;
      while ( i1 < n1 && e1.data ( i1 ) == x ) { ++c1 ; ++i1 ; }
      std::size_t c2 = 0 ;
      while ( i2 < n2 && e2.data ( i2 ) == x ) { ++c2 ; ++i2 ; }

      const double cP    = static_cast<double>( c1 + c2 ) ;
      const double r_mid = cumP + 0.5 * cP ;
      const double oddsP = ( r_mid > 0.0 && r_mid < Nd ) ? ( Nd / r_mid - 1.0 ) : 0.0 ;

      if ( c1 > 0 && oddsP > 0.0 )
      {
        const double g_mid1 = cum1 + 0.5 * static_cast<double>( c1 ) ;
        const double odds1  = ( g_mid1 > 0.0 && g_mid1 < n1d ) ? ( n1d / g_mid1 - 1.0 ) : 0.0 ;
        if ( odds1 > 0.0 )
        {
          acc_zc += static_cast<double>( c1 ) * std::log ( odds1 ) * std::log ( oddsP ) ;
        }
      }

      if ( c2 > 0 && oddsP > 0.0 )
      {
        const double g_mid2 = cum2 + 0.5 * static_cast<double>( c2 ) ;
        const double odds2  = ( g_mid2 > 0.0 && g_mid2 < n2d ) ? ( n2d / g_mid2 - 1.0 ) : 0.0 ;
        if ( odds2 > 0.0 )
        {
          acc_zc += static_cast<double>( c2 ) * std::log ( odds2 ) * std::log ( oddsP ) ;
        }
      }

      cum1 += static_cast<double>( c1 ) ;
      cum2 += static_cast<double>( c2 ) ;
      cumP += cP ;
    }

    return -( acc_zc / Nd ) ;
  }

  double compute_zc ( const WECDF& e1 , const WECDF& e2 )
  {
    if ( !e1.ok () || !e2.ok () ) { return 0.0 ; }

    const auto&       s1    = e1.data () ;
    const auto&       s2    = e2.data () ;
    const std::size_t n1    = s1.size () ;
    const std::size_t n2    = s2.size () ;
    const double      sumw1 = e1.sumw () ;
    const double      sumw2 = e2.sumw () ;
    const double      N_tot = sumw1 + sumw2 ;

    if ( 0 == n1 || 0 == n2 || sumw1 <= 0.0 || sumw2 <= 0.0 || N_tot <= 0.0 )
    { return 0.0 ; }

    double      cum_w1   = 0.0 , cum_w2   = 0.0 , cum_pool = 0.0 , acc_zc = 0.0 ;
    std::size_t i1       = 0   , i2       = 0 ;

    while ( i1 < n1 || i2 < n2 )
    {
      const double x = ( i1 == n1 ) ? s2[i2].data () :
                       ( i2 == n2 ) ? s1[i1].data () :
                       std::min ( s1[i1].data () , s2[i2].data () ) ;

      double block_w1 = 0.0 ;
      while ( i1 < n1 && s1[i1].data () == x ) { block_w1 += s1[i1].weight () ; ++i1 ; }
      double block_w2 = 0.0 ;
      while ( i2 < n2 && s2[i2].data () == x ) { block_w2 += s2[i2].weight () ; ++i2 ; }

      const double block_pool = block_w1 + block_w2 ;
      const double u_pool     = ( cum_pool + 0.5 * block_pool ) / N_tot ;
      const double oddsP      = ( u_pool > 0.0 && u_pool < 1.0 ) ? ( 1.0 / u_pool - 1.0 ) : 0.0 ;

      if ( block_w1 > 0.0 && oddsP > 0.0 )
      {
        const double u1    = ( cum_w1 + 0.5 * block_w1 ) / sumw1 ;
        const double odds1 = ( u1 > 0.0 && u1 < 1.0 ) ? ( 1.0 / u1 - 1.0 ) : 0.0 ;
        if ( odds1 > 0.0 )
        {
          acc_zc += block_w1 * std::log ( odds1 ) * std::log ( oddsP ) ;
        }
      }

      if ( block_w2 > 0.0 && oddsP > 0.0 )
      {
        const double u2    = ( cum_w2 + 0.5 * block_w2 ) / sumw2 ;
        const double odds2 = ( u2 > 0.0 && u2 < 1.0 ) ? ( 1.0 / u2 - 1.0 ) : 0.0 ;
        if ( odds2 > 0.0 )
        {
          acc_zc += block_w2 * std::log ( odds2 ) * std::log ( oddsP ) ;
        }
      }

      cum_w1   += block_w1 ;
      cum_w2   += block_w2 ;
      cum_pool += block_pool ;
    }

    return -( acc_zc / N_tot ) ;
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
} // namespace

// ============================================================================
// Public API Implementation
// ============================================================================
namespace Ostap
{
  namespace Math
  {
#define IMPLEMENT_TWOSAMPLE_NO_EPS( NAME , ENGINE )                           \
    double NAME ( const ECDF&  e1 , const ECDF&  e2 )                         \
    { return ENGINE ( _prepare_ecdfs ( e1 , e2 ) ) ; }                        \
    double NAME ( const WECDF& e1 , const WECDF& e2 )                         \
    { return ENGINE ( _prepare_ecdfs ( e1 , e2 ) ) ; }                        \
    double NAME ( const ECDF&  e1 , const WECDF& e2 )                         \
    { return NAME ( WECDF ( e1 ) , e2 ) ; }                                   \
    double NAME ( const WECDF& e1 , const ECDF&  e2 )                         \
    { return NAME ( e1 , WECDF ( e2 ) ) ; }

#define IMPLEMENT_TWOSAMPLE_EPS( NAME , ENGINE )                              \
    double NAME ( const ECDF&  e1 , const ECDF&  e2 , const double eps )      \
    { return ENGINE ( _prepare_ecdfs ( e1 , e2 ) , eps ) ; }                  \
    double NAME ( const WECDF& e1 , const WECDF& e2 , const double eps )      \
    { return ENGINE ( _prepare_ecdfs ( e1 , e2 ) , eps ) ; }                  \
    double NAME ( const ECDF&  e1 , const WECDF& e2 , const double eps )      \
    { return NAME ( WECDF ( e1 ) , e2 , eps ) ; }                             \
    double NAME ( const WECDF& e1 , const ECDF&  e2 , const double eps )      \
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

    // Zhang's ZA
    double ZA ( const ECDF&  e1 , const ECDF&  e2 ) { return compute_za_exact  ( e1 , e2 ) ; }
    double ZA ( const WECDF& e1 , const WECDF& e2 ) { return compute_za_shares ( e1 , e2 ) ; }
    double ZA ( const ECDF&  e1 , const WECDF& e2 ) { return compute_za_shares ( WECDF ( e1 ) , e2 ) ; }
    double ZA ( const WECDF& e1 , const ECDF&  e2 ) { return compute_za_shares ( e1 , WECDF ( e2 ) ) ; }

    // Zhang's ZC
    double ZC ( const ECDF&  e1 , const ECDF&  e2 ) { return compute_zc_unweighted ( e1 , e2 ) ; }
    double ZC ( const WECDF& e1 , const WECDF& e2 ) { return compute_zc ( e1 , e2 ) ; }
    double ZC ( const ECDF&  e1 , const WECDF& e2 ) { return compute_zc ( WECDF ( e1 ) , e2 ) ; }
    double ZC ( const WECDF& e1 , const ECDF&  e2 ) { return compute_zc ( e1 , WECDF ( e2 ) ) ; }

    // Zhang's ZK
    double ZK ( const ECDF&  e1 , const ECDF&  e2 ) { return compute_zk_exact  ( e1 , e2 ) ; }
    double ZK ( const WECDF& e1 , const WECDF& e2 ) { return compute_zk_shares ( e1 , e2 ) ; }
    double ZK ( const ECDF&  e1 , const WECDF& e2 ) { return compute_zk_shares ( WECDF ( e1 ) , e2 ) ; }
    double ZK ( const WECDF& e1 , const ECDF&  e2 ) { return compute_zk_shares ( e1 , WECDF ( e2 ) ) ; }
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

namespace
{
  struct WeightedRankItem
  {
    double      value    { 0.0 } ;
    double      weight   { 0.0 } ;
    bool        is_first { false } ;
    std::size_t orig_idx { 0 } ;
  } ;

  inline std::vector<WeightedRankItem> merge_weighted_ecdfs
  ( const Ostap::Math::WECDF& ecdf1 ,
    const Ostap::Math::WECDF& ecdf2 )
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
        pooled.push_back ( { s1[i1].data() , s1[i1].weight() , true  , i1 } ) ;
        ++i1 ;
      }
      else
      {
        pooled.push_back ( { s2[i2].data() , s2[i2].weight() , false , i2 } ) ;
        ++i2 ;
      }
    }
    while ( i1 < n1 )
    {
      pooled.push_back ( { s1[i1].data() , s1[i1].weight() , true  , i1 } ) ;
      ++i1 ;
    }
    while ( i2 < n2 )
    {
      pooled.push_back ( { s2[i2].data() , s2[i2].weight() , false , i2 } ) ;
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

  double compute_ansari_bradley ( const Ostap::Math::WECDF& e1 , const Ostap::Math::WECDF& e2 )
  {
    const auto pooled = merge_weighted_ecdfs ( e1 , e2 ) ;
    const std::size_t N = pooled.size () ;
    if ( 0 == N ) { return 0.0 ; }

    double total_sumw = 0.0 ;
    for ( const auto& item : pooled ) { total_sumw += item.weight ; }
    if ( total_sumw <= 0.0 ) { return 0.0 ; }

    const double half_Wp1 = 0.5 * ( total_sumw + 1.0 ) ;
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

      const double score = half_Wp1 - std::abs ( weighted_midrank - half_Wp1 ) ;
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

  double compute_siegel_tukey ( const Ostap::Math::WECDF& e1 , const Ostap::Math::WECDF& e2 )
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

  double compute_mood ( const Ostap::Math::WECDF& e1 , const Ostap::Math::WECDF& e2 )
  {
    const auto pooled = merge_weighted_ecdfs ( e1 , e2 ) ;
    const std::size_t N = pooled.size () ;
    if ( 0 == N ) { return 0.0 ; }

    double total_sumw = 0.0 ;
    for ( const auto& item : pooled ) { total_sumw += item.weight ; }
    if ( total_sumw <= 0.0 ) { return 0.0 ; }

    const double mid = 0.5 * ( total_sumw + 1.0 ) ;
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

      const double diff  = weighted_midrank - mid ;
      const double score = diff * diff ;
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

  double compute_van_der_waerden ( const Ostap::Math::WECDF& e1 , const Ostap::Math::WECDF& e2 )
  {
    const auto pooled = merge_weighted_ecdfs ( e1 , e2 ) ;
    const std::size_t N = pooled.size () ;
    if ( 0 == N ) { return 0.0 ; }

    double total_sumw = 0.0 ;
    for ( const auto& item : pooled ) { total_sumw += item.weight ; }
    if ( total_sumw <= 0.0 ) { return 0.0 ; }

    const double dWp1 = total_sumw + 1.0 ;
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

      const double p     = weighted_midrank / dWp1 ;
      const double score = ( p > 0.0 && p < 1.0 ) ? Ostap::Math::probit ( p ) : 0.0 ;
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

  double compute_brunner_munzel ( const Ostap::Math::WECDF& e1 , const Ostap::Math::WECDF& e2 )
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
  ( const Ostap::Math::WECDF&  e1    ,
    const Ostap::Math::WECDF&  e2    ,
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
#define IMPLEMENT_RANK_TEST( NAME , ENGINE )                                  \
    double NAME ( const ECDF&  e1 , const ECDF&  e2 )                         \
    { return ENGINE ( WECDF ( e1 ) , WECDF ( e2 ) ) ; }                       \
    double NAME ( const WECDF& e1 , const WECDF& e2 )                         \
    { return ENGINE ( e1 , e2 ) ; }                                           \
    double NAME ( const ECDF&  e1 , const WECDF& e2 )                         \
    { return ENGINE ( WECDF ( e1 ) , e2 ) ; }                                 \
    double NAME ( const WECDF& e1 , const ECDF&  e2 )                         \
    { return ENGINE ( e1 , WECDF ( e2 ) ) ; }

    IMPLEMENT_RANK_TEST ( ansari_bradley  , compute_ansari_bradley )
    IMPLEMENT_RANK_TEST ( siegel_tukey    , compute_siegel_tukey )
    IMPLEMENT_RANK_TEST ( mood            , compute_mood )
    IMPLEMENT_RANK_TEST ( van_der_waerden , compute_van_der_waerden )
    IMPLEMENT_RANK_TEST ( brunner_munzel  , compute_brunner_munzel )

#undef IMPLEMENT_RANK_TEST

    double epps_singleton ( const Ostap::Math::ECDF&   e1    ,
                            const Ostap::Math::ECDF&   e2    ,
                            const std::vector<double>& freqs )
    { return compute_epps_singleton ( Ostap::Math::WECDF ( e1 ) , Ostap::Math::WECDF ( e2 ) , freqs ) ; }

    double epps_singleton ( const Ostap::Math::WECDF&  e1    ,
                            const Ostap::Math::ECDF&   e2    ,
                            const std::vector<double>& freqs )
    { return compute_epps_singleton ( e1 , Ostap::Math::WECDF ( e2 ) , freqs ) ; }

    double epps_singleton ( const Ostap::Math::ECDF&   e1    ,
                            const Ostap::Math::WECDF&  e2    ,
                            const std::vector<double>& freqs )
    { return compute_epps_singleton ( Ostap::Math::WECDF ( e1 ) , e2 , freqs ) ; }

    double epps_singleton ( const Ostap::Math::WECDF&  e1    ,
                            const Ostap::Math::WECDF&  e2    ,
                            const std::vector<double>& freqs )
    { return compute_epps_singleton ( e1 , e2 , freqs ) ; }
    
    // ========================================================================
  } // namespace Math
  // ==========================================================================
} // namespace Ostap
// ============================================================================
//                                                                      The END  
// ============================================================================
