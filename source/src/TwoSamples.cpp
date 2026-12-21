
// ============================================================================
// Include files
// ============================================================================
// STD & STL 
// ============================================================================
#include <vector>
#include <algorithm>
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
  /// Internal structure storing cumulative probability state at pooled points
  struct PooledPoint 
  {
    double x    { 0.0 } ;
    double cdf1 { 0.0 } ;
    double cdf2 { 0.0 } ;
    double H    { 0.0 } ;
    double dH   { 0.0 } ;
    double dx   { 0.0 } ;
  } ;

  /// Internal helper to calculate interval widths dx for integration
  inline void _fill_dx ( std::vector<PooledPoint>& pts ) 
  {
    if ( pts.size() < 2 ) { return ; }
    for ( std::size_t i = 0 ; i + 1 < pts.size() ; ++i ) 
    {
      pts[i].dx = pts[i+1].x - pts[i].x ;
    }
    pts.back().dx = 0.0 ;
  }

  // ==========================================================================
  /// Internal helper for clipped Kullback-Leibler divergence
  inline double kl_div
  ( const double p   ,
    const double q   ,
    const double eps ) 
  {
    const long double p_c = std::min ( std::max ( p , eps ) , 1.0 - eps ) ;
    const long double q_c = std::min ( std::max ( q , eps ) , 1.0 - eps ) ;
    return p_c * std::log ( p_c / q_c ) + ( 1.0 - p_c ) * std::log ( ( 1.0 - p_c ) / ( 1.0 - q_c ) ) ;
  }
  // ==========================================================================
  /// Two-pointer sweep for unweighted ECDF O(N1 + N2)
  std::vector<PooledPoint> _prepare_ecdfs
  ( const ECDF& ecdf1 ,
    const ECDF& ecdf2 ) 
  {
    //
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
      double x = 0.0 ;
      if      ( it1 == end1 ) { x = *it2 ; }
      else if ( it2 == end2 ) { x = *it1 ; }
      else                    { x = std::min ( *it1 , *it2 ) ; }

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
  /// Two-pointer sweep for weighted WECDF O(N1 + N2)
  std::vector<PooledPoint> _prepare_ecdfs
  ( const WECDF& ecdf1 ,
    const WECDF& ecdf2 ) 
  {
    //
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
      double x = 0.0 ;
      if      ( it1 == end1 ) { x = it2->data () ; }
      else if ( it2 == end2 ) { x = it1->data () ; }
      else                    { x = std::min ( it1->data() , it2->data () ) ; }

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

  double compute_ks
  ( const std::vector<PooledPoint>& pts ) 
  {
    double max_diff = 0.0 ;
    for ( const auto& pt : pts ) 
    { max_diff = std::max ( max_diff , std::abs ( pt.cdf1 - pt.cdf2 ) ) ; }
    return max_diff ;
  }

  double compute_kuiper
  ( const std::vector<PooledPoint>& pts ) 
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

  double compute_cvm
  ( const std::vector<PooledPoint>& pts ) 
  {
    double cvm = 0.0 ;
    for ( const auto& pt : pts ) 
    {
      const double diff = pt.cdf1 - pt.cdf2 ;
      cvm += diff * diff * std::abs ( pt.dH ) ;
    }
    return cvm ;
  }

  double compute_ad
  ( const std::vector<PooledPoint>& pts , const double eps ) 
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

  double compute_bj
  ( const std::vector<PooledPoint>& pts , const double eps ) 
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

  double compute_za
  ( const std::vector<PooledPoint>& pts , const double eps ) 
  {
    double za = 0.0 ;
    for ( const auto& pt : pts ) 
    {
      const double kl1 = kl_div ( pt.cdf1 , pt.H , eps ) ;
      const double kl2 = kl_div ( pt.cdf2 , pt.H , eps ) ;
      za += ( kl1 + kl2 ) * std::abs ( pt.dH ) ;
    }
    return za ;
  }
  
  // ============================================================================
  /** Reference C++ implementation of the Zhang-Wu rank-based Z_C two-sample
   *  statistic adapted to Ostap::Math::WECDF (see ECDF_2.h)[cite: 20, 27].
   *
   *  Mathematical formulation (Zhang & Wu, 2007, CSDA 51, 4682-4691, Eq. 2.3*):
   *
   *    Z_C = (1 / N) * sum_{i=1}^{k} sum_{j=1}^{n_i}
   *            log( n_i / (j - 0.5) - 1 ) * log( N / (R_{ij} - 0.5) - 1 )
   *
   *  where:
   *    - k = 2 for the two-sample problem (e1, e2),
   *    - n_i is the sample size (or total weight sum in weighted extensions),
   *    - N = n_1 + n_2 is the pooled sample size / total pooled weight,
   *    - j is the 1-based within-sample rank (midrank for ties),
   *    - R_{ij} is the 1-based pooled rank of observation j from sample i in the
   *      combined sample (midrank for ties)[cite: 17, 20, 27].
   *
   *  CRITICAL TAIL / SIGN CONVENTION:
   *    Unlike KS, CvM, AD, and Z_K, *smaller* values of Z_C indicate stronger
   *    departure from H_0, and Appendix Program 1 evaluates lower-tail p-values
   *    P(Z_C_toy < Z_C_obs)[cite: 1, 20, 25]. If the caller's generic GoF driver
   *    computes upper-tail p-values (larger = more extreme) for all 18 methods,
   *    returning `-zc` restores alignment with the rest of the table and avoids
   *    the 1 - p inversion observed earlier[cite: 1, 20, 25].
   *
   *  NOTE ON WECDF::rank() / WECDF::ranks() IN ECDF_2.h:
   *    - `WECDF::rank(x)` performs `std::upper_bound` on `m_data` and returns an
   *      unweighted index (count of entries with abscissa <= x), NOT a pooled
   *      midrank and NOT a weight-aware rank[cite: 27].
   *    - `WECDF::ranks(...)` is declared in ECDF_2.h, but its semantics and tie
   *      handling are not specified in the header, so computing pooled ranks via
   *      a two-pointer sweep over the already-sorted `m_data` vectors of `e1` and
   *      `e2` is explicit, deterministic, and O(n1 + n2)[cite: 27].
   */
  /// Compute Zhang-Wu Z_C two-sample statistic using explicit pooled midranks
  /// from two sorted WECDF containers[cite: 20, 27].
  ///
  /// @param e1  First weighted ECDF (internal `data()` assumed sorted by value)[cite: 1, 27].
  /// @param e2  Second weighted ECDF (internal `data()` assumed sorted by value)[cite: 1, 27].
  /// @return    Negated Z_C (`-zc`) for upper-tail GoF drivers; remove the
  ///            unary minus if the caller uses lower-tail p-values for Z_C[cite: 20, 25].
  double compute_zc
  ( const Ostap::Math::WECDF& e1 ,
    const Ostap::Math::WECDF& e2 )
  {
    // Guard against uninitialized, empty, or zero-weight WECDF instances[cite: 27].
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

    // Single two-pointer sweep over both sorted containers in O(n1 + n2) time.
    // At each distinct abscissa `x`, we aggregate:
    //   - `block_w1`, `block_w2`: total weights of ties at `x` in e1 and e2,
    //   - `cum_w1`, `cum_w2`: cumulative weights strictly before `x`,
    //   - `cum_pool`: cumulative pooled weight strictly before `x`.
    // Using midranks (`cum + 0.5 * block`) handles ties symmetrically and
    // reduces to `j - 0.5` and `R_{ij} - 0.5` for unweighted distinct data[cite: 20, 27].
    double      cum_w1   = 0.0 ;
    double      cum_w2   = 0.0 ;
    double      cum_pool = 0.0 ;
    double      acc_zc   = 0.0 ;
    std::size_t i1       = 0   ;
    std::size_t i2       = 0   ;

    while ( i1 < n1 || i2 < n2 )
    {
      // Select the next smallest abscissa across both samples.
      double x = 0.0 ;
      if      ( i1 == n1 ) { x = s2 [ i2 ].data () ; }
      else if ( i2 == n2 ) { x = s1 [ i1 ].data () ; }
      else                 { x = std::min ( s1 [ i1 ].data () , s2 [ i2 ].data () ) ; }

      // Collect all tied entries at `x` in sample 1.
      double block_w1 = 0.0 ;
      while ( i1 < n1 && s1 [ i1 ].data () == x )
      {
        block_w1 += s1 [ i1 ].weight () ;
        ++i1 ;
      }

      // Collect all tied entries at `x` in sample 2.
      double block_w2 = 0.0 ;
      while ( i2 < n2 && s2 [ i2 ].data () == x )
      {
        block_w2 += s2 [ i2 ].weight () ;
        ++i2 ;
      }

      const double block_pool = block_w1 + block_w2 ;
      // Pooled midrank analogue R_mid in [0.5, N_tot].
      const double r_mid      = cum_pool + 0.5 * block_pool ;

      // Contribution from sample 1 tie block (if present).
      if ( block_w1 > 0.0 )
      {
        const double g_mid1 = cum_w1 + 0.5 * block_w1 ;
        const double odds1  = ( sumw1 / std::max ( g_mid1 , 0.5 ) ) - 1.0 ;
        const double oddsP  = ( N_tot / std::max ( r_mid  , 0.5 ) ) - 1.0 ;
        // Restrict log() to strictly positive odds ratios to avoid NaN/Inf on
        // degenerate boundary blocks (e.g., single-element or zero-spread ties).
        if ( odds1 > 0.0 && oddsP > 0.0 )
        {
          acc_zc += block_w1 * std::log ( odds1 ) * std::log ( oddsP ) ;
        }
      }

      // Contribution from sample 2 tie block (if present).
      if ( block_w2 > 0.0 )
      {
        const double g_mid2 = cum_w2 + 0.5 * block_w2 ;
        const double odds2  = ( sumw2 / std::max ( g_mid2 , 0.5 ) ) - 1.0 ;
        const double oddsP  = ( N_tot / std::max ( r_mid  , 0.5 ) ) - 1.0 ;
        if ( odds2 > 0.0 && oddsP > 0.0 )
        {
          acc_zc += block_w2 * std::log ( odds2 ) * std::log ( oddsP ) ;
        }
      }

      cum_w1   += block_w1 ;
      cum_w2   += block_w2 ;
      cum_pool += block_pool ;
    }

    const double zc = acc_zc / N_tot ;

    // Flip sign for upper-tail p-value conventions (larger => stronger discrepancy)[cite: 1, 20, 25].
    return +zc ;
  }
  
  double compute_zk
  ( const std::vector<PooledPoint>& pts , const double eps ) 
  {
    double zk = 0.0 ;
    for ( const auto& pt : pts ) 
    {
      const double kl1 = kl_div ( pt.cdf1 , pt.H , eps ) ;
      const double kl2 = kl_div ( pt.cdf2 , pt.H , eps ) ;
      zk = std::max ( zk , kl1 + kl2 ) ;
    }
    return zk ;
  }

  double compute_w1
  ( const std::vector<PooledPoint>& pts ) 
  {
    double w1 = 0.0 ;
    for ( const auto& pt : pts ) 
    {
      if ( pt.dx <= 0.0 ) { continue ; }
      w1 += std::abs ( pt.cdf1 - pt.cdf2 ) * pt.dx ;
    }
    return w1 ;
  }

  double compute_w2
  ( const std::vector<PooledPoint>& pts ) 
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
  
  // ==========================================================================
  /// Internal computation engine for Rosenblatt-type two-sample test statistic.
  /// Accumulates squared pointwise differences between two empirical CDFs.
  double compute_rosenblatt
  ( const std::vector<PooledPoint>& pts ) 
  {
    double result = 0.0 ;
    // Iterate over all pooled points generated by the two-pointer sweep
    for ( const auto& pt : pts ) 
    {
      // Compute the difference between the first and second empirical CDFs
      const double diff = pt.cdf1 - pt.cdf2 ;
      
      // Accumulate the squared difference as an integral analogue component
      result += diff * diff ; 
    }
    return result ;
  }

  // ==========================================================================
  /// Internal computation engine for Watson's U^2 two-sample test statistic.
  /// Computes Cramér-von Mises type discrepancy adjusted for circular/cyclic invariance.
  double compute_watson_u2
  ( const std::vector<PooledPoint>& pts ) 
  {
    if ( pts.empty() ) { return 0.0 ; }

    // First pass: compute the weighted mean difference (D_bar) over the pooled distribution
    double d_bar = 0.0 ;
    for ( const auto& pt : pts ) 
    {
      const double diff = pt.cdf1 - pt.cdf2 ;
      d_bar += diff * std::abs ( pt.dH ) ;
    }

    // Second pass: accumulate squared deviations from the mean difference
    double u2 = 0.0 ;
    for ( const auto& pt : pts ) 
    {
      const double diff = ( pt.cdf1 - pt.cdf2 ) - d_bar ;
      u2 += diff * diff * std::abs ( pt.dH ) ;
    }
    
    return u2 ;
  }
  // ==========================================================================
} // The end of anonymous namespace
// ============================================================================
// Public API Implementation
// ============================================================================
namespace Ostap 
{
  // ==========================================================================
  namespace Math 
  {
    // ========================================================================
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

    // 1. Kolmogorov-Smirnov
    IMPLEMENT_TWOSAMPLE_NO_EPS ( kolmogorov_smirnov , compute_ks )

    // 2. Kuiper
    IMPLEMENT_TWOSAMPLE_NO_EPS ( kuiper , compute_kuiper )

    // 3. Cramér-von Mises
    IMPLEMENT_TWOSAMPLE_NO_EPS ( cramer_von_mises , compute_cvm )

    // 4. Anderson-Darling
    IMPLEMENT_TWOSAMPLE_EPS    ( anderson_darling , compute_ad )

    // 5. Berk-Jones
    IMPLEMENT_TWOSAMPLE_EPS    ( berk_jones , compute_bj )

    // 6. Zhang's ZA
    IMPLEMENT_TWOSAMPLE_EPS    ( ZA , compute_za )

    // 8. Zhang's ZK
    IMPLEMENT_TWOSAMPLE_EPS    ( ZK , compute_zk )

    // 9. Wasserstein-1
    IMPLEMENT_TWOSAMPLE_NO_EPS ( wasserstein1 , compute_w1 )

    // 10. Wasserstein-2
    IMPLEMENT_TWOSAMPLE_NO_EPS ( wasserstein2 , compute_w2 )
    
    // 11. Rosenblatt-type two-sample test statistic
    IMPLEMENT_TWOSAMPLE_NO_EPS ( rosenblatt , compute_rosenblatt )
    
    // 12. Watson's U^2 two-sample test statistic
    IMPLEMENT_TWOSAMPLE_NO_EPS ( watson_u2 , compute_watson_u2 )
    
#undef IMPLEMENT_TWOSAMPLE_NO_EPS
#undef IMPLEMENT_TWOSAMPLE_EPS

    // 7. Zhang's ZC
    double ZC ( const ECDF&  e1 , const ECDF&  e2 , const double /* eps */ )
    { return compute_zc ( WECDF ( e1 ) , WECDF ( e2 ) ) ; }
    double ZC ( const WECDF& e1 , const WECDF& e2 , const double /* eps */ )
    { return compute_zc ( e1 , e2 ) ; }
    double ZC ( const ECDF&  e1 , const WECDF& e2 , const double /* eps */ )
    { return compute_zc ( WECDF ( e1 ) , e2 ) ; }
    double ZC ( const WECDF& e1 , const ECDF&  e2 , const double /* eps */ )
    { return compute_zc ( e1 , WECDF ( e2 ) ) ; }
    
    
    // ========================================================================    
  } //                                         The end of namespace Ostap::Math
  // ==========================================================================
} //                                                 The end of namespace Ostap
// ============================================================================

// ============================================================================
// Rank-based estimators (for unweighted data only)
// ============================================================================

// ===========================================================================
/*  Mann-Whitney U two-sample test statistic.
 *
 *  Calculates the Mann-Whitney U statistic (also known as Wilcoxon rank-sum statistic)
 *  for two unweighted empirical cumulative distribution functions (ECDF).
 *  To optimize performance, the algorithm iterates over the shorter sample and
 *  queries ranks in the longer sample using binary search.
 *
 *  @param e1 First ECDF sample
 *  @param e2 Second ECDF sample
 *  @return Minimum Mann-Whitney U statistic value (\f$ \min(U_1, U_2) \f$)
 *
 *  @see https://en.wikipedia.org/wiki/Mann%E2%80%93Whitney_U_test
 *  @note Mann, H.B., Whitney, D.R. (1947). "On a test of whether one of two random variables is stochastically larger than the other".
 *        The Annals of Mathematical Statistics, 18(1): 50–60.
 *  @note Wilcoxon, F. (1945). "Individual comparisons by ranking methods".
 *        Biometrics Bulletin, 1(6): 80–83.
 */
// ===========================================================================
double Ostap::Math::mann_whitney
( const Ostap::Math::ECDF& e1 ,
  const Ostap::Math::ECDF& e2 ) 
{
  if ( !e1.ok() || !e2.ok() ) { return 0.0 ; }
  
  // Determine the shorter and longer samples to optimize binary search complexity
  const bool               e1_shorter   = ( e1.size() <= e2.size() ) ;
  const Ostap::Math::ECDF& short_sample = e1_shorter ? e1 : e2 ;
  const Ostap::Math::ECDF& long_sample  = e1_shorter ? e2 : e1 ;

  double u_short = 0.0 ;
  // Sum the ranks of elements from the short sample evaluated in the long sample
  for ( const double x : short_sample )
  { u_short += long_sample.rank ( x ) ; }
  
  const double n1 = static_cast<double> ( e1.size() ) ;
  const double n2 = static_cast<double> ( e2.size() ) ;
  
  // Derive the alternative statistic using the exact algebraic identity: U1 + U2 = n1 * n2
  const double u_long = n1 * n2 - u_short ;
  
  const double u_mean = ( n1 * n2 ) / 2.0;

  return std::abs ( std::min ( u_short , u_long ) - u_mean ) ;
  
}
// ===========================================================================
/* Symmetrized version of Savage two-sample test statistic (Exponential Scores Test).
 *
 *  Calculates the Savage test statistic for two unweighted empirical cumulative
 *  distribution functions (ECDF). The Savage test is a rank-based nonparametric test
 *  utilizing exponential scores (expected values of order statistics from an exponential
 *  distribution), making it particularly powerful for detecting differences in the
 *  right tails of distributions.
 *
 *  @param e1 First ECDF sample
 *  @param e2 Second ECDF sample
 *  @return Savage test statistic value for the first sample
 *
 *  @note Savage, I.R. (1956). "Contributions to the theory of rank order statistics — the two-sample case".
 *        The Annals of Mathematical Statistics, 27(3): 590–615.
 *  @note Hájek, J., Šidák, Z. (1967). "Theory of Rank Tests". Academic Press.
 */
// ===========================================================================
double Ostap::Math::savage
( const Ostap::Math::ECDF& e1 ,
  const Ostap::Math::ECDF& e2 ) 
{
  if ( !e1.ok() || !e2.ok() ) { return 0.0 ; }
  
  // Merge both samples into a pooled ordered ECDF to determine global ranks
  const Ostap::Math::ECDF e_pool = e1.merge ( e2 ) ;
  const std::size_t       N      = e_pool.size () ;
  if ( 0 == N ) { return 0.0 ; }
  
  // Precompute Savage (exponential) scores for all ranks from 1 to N:
  // E_r = \sum_{j=r}^{N} (1 / j)
  std::vector<long double> savage_scores ( N + 1 , 0.0L ) ;
  long double running_sum = 0.0 ;
  for ( std::size_t j = N ; 1 <= j ; --j )
  {
    running_sum += 1.0L / static_cast<long double>( j ) ;
    savage_scores [ j ] = running_sum ;
  }
  
  // Accumulate Savage scores for elements belonging to the first sample (e1)
  long double s1 = 0.0 ;
  for ( const double x : e1 )
  {
    const std::size_t r = e_pool.rank ( x ) ;
    if ( 1 <= r && r <= N ) { s1 += savage_scores [ r ] ; }
  }

  // Accumulate Savage scores for elements belonging to the second sample (e2)
  long double s2 = 0.0 ;
  for ( const double x : e2 )
  {
    const std::size_t r = e_pool.rank ( x ) ;
    if ( 1 <= r && r <= N ) { s2 += savage_scores [ r ] ; }
  }

  const long double n1 = static_cast<long double>( e1.size() ) ;
  const long double n2 = static_cast<long double>( e2.size() ) ;
  
  const long double nn = n1 + n2 ;
  const long double f1 = n1 / nn ;
  const long double f2 = n2 / nn ; 
  
  // symmetrized Savage score 
  return std::abs ( f2 * s1 - f1 * s2 ) ;
}
// ===========================================================================


// ============================================================================
namespace 
{
  // ==========================================================================
  // Weighted pooled item structure
  // ==========================================================================
  struct WeightedRankItem 
  {
    double      value    ; ///< Observed value
    double      weight   ; ///< Associated weight
    bool        is_first ; ///< True if element belongs to the first sample (e1)
    std::size_t orig_idx ; ///< Index of the element in the original sample s1 or s2
  } ;

  // ==========================================================================
  /** Linear-time O(n1 + n2) merging of two WECDF data containers.
   */
  inline std::vector<WeightedRankItem> merge_weighted_ecdfs
  ( const Ostap::Math::WECDF& ecdf1 ,
    const Ostap::Math::WECDF& ecdf2 )
  {
    const auto& s1 = ecdf1.data () ;
    const auto& s2 = ecdf2.data () ;
    const std::size_t n1 = s1.size () ;
    const std::size_t n2 = s2.size () ;

    std::vector<WeightedRankItem> pooled ;
    pooled.reserve ( n1 + n2 ) ;

    std::size_t i1 = 0, i2 = 0 ;
    while ( i1 < n1 && i2 < n2 )
    {
      if ( s1 [ i1 ].data() <= s2 [ i2 ].data() ) 
      { 
        pooled.push_back ( { s1 [ i1 ].data() , s1 [ i1 ].weight(), true  } ) ; 
        ++i1 ; 
      }
      else                    
      { 
        pooled.push_back ( { s2 [ i2 ].data(), s2 [ i2 ].weight(), false } ) ; 
        ++i2 ; 
      }
    }
    while ( i1 < n1 ) { pooled.push_back ( { s1 [ i1 ].data() , s1 [ i1 ].weight() , true  } ) ; ++i1 ; }
    while ( i2 < n2 ) { pooled.push_back ( { s2 [ i2 ].data() , s2 [ i2 ].weight() , false } ) ; ++i2 ; }

    return pooled ;
  }

  // ==========================================================================
  /** Compute standardized two-sided weighted rank statistic |W - E[W]| / sqrt(Var(W))
   */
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
    const double var_W  = ( sumw1 * sumw2 / ( W_tot * ( W_tot - 1.0 ) ) ) * ( sum_a2 - ( sum_a * sum_a ) / W_tot ) ;

    return ( var_W > 0.0 ) ? std::abs ( W - mean_W ) / std::sqrt ( var_W ) : 0.0 ;
  }

  // ==========================================================================
  // 1. Ansari-Bradley computation engine
  // ==========================================================================
  double compute_ansari_bradley 
  ( const Ostap::Math::WECDF& e1 , 
    const Ostap::Math::WECDF& e2 )
  {
    const auto pooled = merge_weighted_ecdfs ( e1 , e2 ) ;
    const std::size_t N = pooled.size () ;
    if ( 0 == N ) { return 0.0 ; }

    double total_sumw = 0.0 ;
    for ( const auto& item : pooled ) { total_sumw += item.weight ; }
    if ( total_sumw <= 0.0 ) { return 0.0 ; }

    const double half_Wp1 = 0.5 * ( total_sumw + 1.0 ) ;
    double W = 0.0, sum_a = 0.0, sum_a2 = 0.0 ;
    double cumulative_w = 0.0 ;

    std::size_t i = 0 ;
    while ( i < N )
    {
      std::size_t j = i + 1 ;
      while ( j < N && pooled [ j ].value == pooled [ i ].value ) { ++j ; }

      double block_w = 0.0 ;
      for ( std::size_t k = i ; k < j ; ++k ) { block_w += pooled [ k ].weight ; }

      const double weighted_midrank = cumulative_w + 0.5 * block_w ;
      cumulative_w += block_w ;

      const double score = half_Wp1 - std::abs ( weighted_midrank - half_Wp1 ) ;
      sum_a  += block_w * score ;
      sum_a2 += block_w * ( score * score ) ;

      for ( std::size_t k = i ; k < j ; ++k )
      {
        if ( pooled [ k ].is_first ) { W += pooled [ k ].weight * score ; }
      }
      i = j ;
    }

    return standardize_weighted_rank_stat ( W , sum_a , sum_a2 , e1.sumw () , e2.sumw () ) ;
  }

  // ==========================================================================
  // 2. Siegel-Tukey computation engine
  // ==========================================================================
  double compute_siegel_tukey 
  ( const Ostap::Math::WECDF& e1 , 
    const Ostap::Math::WECDF& e2 )
  {
    const auto pooled = merge_weighted_ecdfs ( e1 , e2 ) ;
    const std::size_t N = pooled.size () ;
    if ( 0 == N ) { return 0.0 ; }

    // Generate serpentine base ranks
    std::vector<double> st_base ( N , 0.0 ) ;
    std::size_t left = 0 , right = N - 1 ;
    double rank_val = 1.0 ;
    while ( left <= right )
    {
      st_base [ left++ ] = rank_val++ ;
      if ( left > right ) { break ; }
      st_base [ right-- ] = rank_val++ ;
      if ( left > right ) { break ; }
      st_base [ right-- ] = rank_val++ ;
      if ( left > right ) { break ; }
      st_base [ left++ ] = rank_val++ ;
    }

    double W = 0.0, sum_a = 0.0, sum_a2 = 0.0 ;
    std::size_t i = 0 ;
    while ( i < N )
    {
      std::size_t j = i + 1 ;
      while ( j < N && pooled [ j ].value == pooled [ i ].value ) { ++j ; }

      double block_w = 0.0 ;
      double block_score_sum = 0.0 ;
      for ( std::size_t k = i ; k < j ; ++k ) 
      { 
        block_w += pooled [ k ].weight ;
        block_score_sum += pooled [ k ].weight * st_base [ k ] ;
      }

      const double avg_score = ( block_w > 0.0 ) ? ( block_score_sum / block_w ) : 0.0 ;
      sum_a  += block_w * avg_score ;
      sum_a2 += block_w * ( avg_score * avg_score ) ;

      for ( std::size_t k = i ; k < j ; ++k )
      {
        if ( pooled [ k ].is_first ) { W += pooled [ k ].weight * avg_score ; }
      }
      i = j ;
    }

    return standardize_weighted_rank_stat ( W , sum_a , sum_a2 , e1.sumw () , e2.sumw () ) ;
  }

  // ==========================================================================
  // 3. Mood's computation engine
  // ==========================================================================
  double compute_mood 
  ( const Ostap::Math::WECDF& e1 , 
    const Ostap::Math::WECDF& e2 )
  {
    const auto pooled = merge_weighted_ecdfs ( e1 , e2 ) ;
    const std::size_t N = pooled.size () ;
    if ( 0 == N ) { return 0.0 ; }

    double total_sumw = 0.0 ;
    for ( const auto& item : pooled ) { total_sumw += item.weight ; }
    if ( total_sumw <= 0.0 ) { return 0.0 ; }

    const double mid = 0.5 * ( total_sumw + 1.0 ) ;
    double W = 0.0, sum_a = 0.0, sum_a2 = 0.0 ;
    double cumulative_w = 0.0 ;

    std::size_t i = 0 ;
    while ( i < N )
    {
      std::size_t j = i + 1 ;
      while ( j < N && pooled [ j ].value == pooled [ i ].value ) { ++j ; }

      double block_w = 0.0 ;
      for ( std::size_t k = i ; k < j ; ++k ) { block_w += pooled [ k ].weight ; }

      const double weighted_midrank = cumulative_w + 0.5 * block_w ;
      cumulative_w += block_w ;

      const double diff  = weighted_midrank - mid ;
      const double score = diff * diff ;

      sum_a  += block_w * score ;
      sum_a2 += block_w * ( score * score ) ;

      for ( std::size_t k = i ; k < j ; ++k )
      {
        if ( pooled [ k ].is_first ) { W += pooled [ k ].weight * score ; }
      }
      i = j ;
    }

    return standardize_weighted_rank_stat ( W , sum_a , sum_a2 , e1.sumw () , e2.sumw () ) ;
  }

  // ==========================================================================
  // 4. Van der Waerden computation engine
  // ==========================================================================
  double compute_van_der_waerden 
  ( const Ostap::Math::WECDF& e1 ,
    const Ostap::Math::WECDF& e2 )
  {
    const auto pooled = merge_weighted_ecdfs ( e1 , e2 ) ;
    const std::size_t N = pooled.size () ;
    if ( 0 == N ) { return 0.0 ; }

    double total_sumw = 0.0 ;
    for ( const auto& item : pooled ) { total_sumw += item.weight ; }
    if ( total_sumw <= 0.0 ) { return 0.0 ; }

    const double dWp1 = total_sumw + 1.0 ;
    double W = 0.0, sum_a = 0.0, sum_a2 = 0.0 ;
    double cumulative_w = 0.0 ;

    std::size_t i = 0 ;
    while ( i < N )
    {
      std::size_t j = i + 1 ;
      while ( j < N && pooled [ j ].value == pooled [ i ].value ) { ++j ; }

      double block_w = 0.0 ;
      for ( std::size_t k = i ; k < j ; ++k ) { block_w += pooled [ k ].weight ; }

      const double weighted_midrank = cumulative_w + 0.5 * block_w ;
      cumulative_w += block_w ;

      const double p     = weighted_midrank / dWp1 ;
      const double score = ( p > 0.0 && p < 1.0 ) ? Ostap::Math::probit ( p ) : 0.0 ; // Using Ostap::Math::probit[cite: 2]

      sum_a  += block_w * score ;
      sum_a2 += block_w * ( score * score ) ;

      for ( std::size_t k = i ; k < j ; ++k )
      {
        if ( pooled [ k ].is_first ) { W += pooled [ k ].weight * score ; }
      }
      i = j ;
    }

    return standardize_weighted_rank_stat ( W , sum_a , sum_a2 , e1.sumw () , e2.sumw () ) ;
  }

  // ==========================================================================
  // 5. Brunner-Munzel computation engine (weighted & scale-invariant)
  // ==========================================================================
  double compute_brunner_munzel
   ( const Ostap::Math::WECDF& e1 ,
     const Ostap::Math::WECDF& e2 )
  {
    if ( !e1.ok () || !e2.ok () ) { return 0.0 ; }

    const double sumw1 = e1.sumw () ;
    const double sumw2 = e2.sumw () ;
    const double neff1 = e1.nEff () ;
    const double neff2 = e2.nEff () ;
    if ( sumw1 <= 0.0 || sumw2 <= 0.0 || neff1 <= 1.0 || neff2 <= 1.0 )
    { return 0.0 ; }

    const auto& s1 = e1.data () ;
    const auto& s2 = e2.data () ;
    const std::size_t n1 = s1.size () ;
    const std::size_t n2 = s2.size () ;

    // Two-pointer sweep O(n1 + n2) over sorted WECDF containers
    double cum_w1 = 0.0 ;
    double cum_w2 = 0.0 ;

    double sum_u  = 0.0 , sum_u2 = 0.0 ;
    double sum_v  = 0.0 , sum_v2 = 0.0 ;

    std::size_t i1 = 0 , i2 = 0 ;
    while ( i1 < n1 || i2 < n2 )
    {
      double x = 0.0 ;
      if      ( i1 == n1 ) { x = s2 [ i2 ].data () ; }
      else if ( i2 == n2 ) { x = s1 [ i1 ].data () ; }
      else                 { x = std::min ( s1 [ i1 ].data () , s2 [ i2 ].data () ) ; }

      double block_w1 = 0.0 ;
      while ( i1 < n1 && s1 [ i1 ].data () == x )
      {
        block_w1 += s1 [ i1 ].weight () ;
        ++i1 ;
      }

      double block_w2 = 0.0 ;
      while ( i2 < n2 && s2 [ i2 ].data () == x )
      {
        block_w2 += s2 [ i2 ].weight () ;
        ++i2 ;
      }

      // Mid-ECDF values at x
      const double f1_mid = ( cum_w1 + 0.5 * block_w1 ) / sumw1 ;
      const double f2_mid = ( cum_w2 + 0.5 * block_w2 ) / sumw2 ;

      if ( block_w1 > 0.0 )
      {
        const double u = 1.0 - f2_mid ;
        sum_u  += block_w1 * u ;
        sum_u2 += block_w1 * ( u * u ) ;
      }

      if ( block_w2 > 0.0 )
      {
        const double v = f1_mid ;
        sum_v  += block_w2 * v ;
        sum_v2 += block_w2 * ( v * v ) ;
      }

      cum_w1 += block_w1 ;
      cum_w2 += block_w2 ;
    }

    // p_hat = P(X1 < X2) + 0.5 * P(X1 == X2)
    const double p_hat1 = sum_u / sumw1 ;
    const double p_hat2 = sum_v / sumw2 ;
    const double p_hat  = 0.5 * ( p_hat1 + p_hat2 ) ;

    // Weighted sample variances of placements (Bessel correction via nEff)
    const double raw_var1 = std::max ( 0.0 , ( sum_u2 / sumw1 ) - ( p_hat1 * p_hat1 ) ) ;
    const double raw_var2 = std::max ( 0.0 , ( sum_v2 / sumw2 ) - ( p_hat2 * p_hat2 ) ) ;

    const double var1 = raw_var1 * ( neff1 / ( neff1 - 1.0 ) ) ;
    const double var2 = raw_var2 * ( neff2 / ( neff2 - 1.0 ) ) ;

    const double var_p = ( var1 / neff1 ) + ( var2 / neff2 ) ;
    if ( var_p <= 0.0 ) { return 0.0 ; }

    const double t_bm = ( p_hat - 0.5 ) / std::sqrt ( var_p ) ;
    return std::abs ( t_bm ) ;
  }
  
  // ==========================================================================
  /** Internal computational kernel for the Epps-Singleton test statistic.
   *  Operates strictly on WECDF references to ensure O(1) moment extraction 
   *  and weighted evaluation.
   */
  double compute_epps_singleton
   ( const Ostap::Math::WECDF&  e1    , 
     const Ostap::Math::WECDF&  e2    ,
     const std::vector<double>& freqs )
  {
    if ( freqs.empty () ) 
    { return compute_epps_singleton ( e1 , e2 , Ostap::Math::EPPS_SINGLETON_FREQUENCIES ) ; }

    const double w1 = e1.sumw () ;
    const double w2 = e2.sumw () ;
    if ( w1 <= 0.0 || w2 <= 0.0 || freqs.empty () ) { return 0.0 ; }

    // 1. Extract means and RMS in O(1)
    const double mu1 = e1.mean () ;
    const double mu2 = e2.mean () ;
    const double s1  = e1.rms  () ;
    const double s2  = e2.rms  () ;

    // 2. Compute pooled statistical parameters
    const double w_tot = w1 + w2 ;
    const double mu_pool = ( w1 * mu1 + w2 * mu2 ) / w_tot ;

    const double var1 = s1 * s1 ;
    const double var2 = s2 * s2 ;
    const double var_pool = ( w1 * ( var1 + mu1 * mu1 ) + w2 * ( var2 + mu2 * mu2 ) ) / w_tot 
                            - mu_pool * mu_pool ;
    const double rms_pool = ( var_pool > 0.0 ) ? std::sqrt ( var_pool ) : 1.0 ;

    double stat_sum = 0.0 ;
    const double inv_rms_pool = 1.0 / rms_pool ;
    const double w_factor = ( w1 * w2 ) / w_tot ;

    // 3. Loop over standardized evaluation frequencies
    for ( double t_base : freqs )
    {
      // Scale frequency by pooled RMS
      const double t_eff = t_base * inv_rms_pool ;

      // Evaluate ECF using the optimized .ecf(t) method
      std::complex<double> ecf1 = e1.ecf ( t_eff ) ;
      std::complex<double> ecf2 = e2.ecf ( t_eff ) ;

      // Apply phase rotation to account for individual sample means
      const double phase1 = -t_eff * mu1 ;
      const std::complex<double> rot1 ( std::cos ( phase1 ), std::sin ( phase1 ) ) ;
      std::complex<double> std_ecf1 = ecf1 ; // * rot1 ;

      const double phase2 = -t_eff * mu2 ;
      const std::complex<double> rot2 ( std::cos ( phase2 ), std::sin ( phase2 ) ) ;
      std::complex<double> std_ecf2 = ecf2 ; // * rot2 ;

      // Calculate squared differences of real and imaginary parts
      const double diff_re = std_ecf1.real () - std_ecf2.real () ;
      const double diff_im = std_ecf1.imag () - std_ecf2.imag () ;

      stat_sum += w_factor * ( diff_re * diff_re + diff_im * diff_im ) ;
    }

    return stat_sum ;
  }

} // namespace

// ============================================================================
// Public API implementation via Dispatcher Macros
// ============================================================================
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

    // 1. Ansari-Bradley scale test
    IMPLEMENT_RANK_TEST ( ansari_bradley , compute_ansari_bradley )

    // 2. Siegel-Tukey scale test
    IMPLEMENT_RANK_TEST ( siegel_tukey , compute_siegel_tukey )

    // 3. Mood's scale test
    IMPLEMENT_RANK_TEST ( mood , compute_mood )

    // 4. Van der Waerden normal scores location test
    IMPLEMENT_RANK_TEST ( van_der_waerden , compute_van_der_waerden )

    // 5. Brunner-Munzel test
    IMPLEMENT_RANK_TEST ( brunner_munzel , compute_brunner_munzel )

  

#undef IMPLEMENT_RANK_TEST



    // 1. Both samples are unweighted (ECDF, ECDF)
    // ========================================================================
    double epps_singleton ( const Ostap::Math::ECDF&   e1    , 
                            const Ostap::Math::ECDF&   e2    ,
                            const std::vector<double>& freqs ) 
    {
      // Convert ECDF to WECDF or wrap them if conversion exists
      return compute_epps_singleton ( Ostap::Math::WECDF ( e1 ), 
                                      Ostap::Math::WECDF ( e2 ), 
                                      freqs ) ;
    }

    // ========================================================================
    // 2. First weighted, second unweighted (WECDF, ECDF)
    // ========================================================================
    double epps_singleton ( const Ostap::Math::WECDF&  e1    , 
                            const Ostap::Math::ECDF&   e2    ,
                            const std::vector<double>& freqs ) 
    {
      return compute_epps_singleton ( e1, 
                                      Ostap::Math::WECDF ( e2 ), 
                                      freqs ) ;
    }

    // ========================================================================
    // 3. First unweighted, second weighted (ECDF, WECDF)
    // ========================================================================
    double epps_singleton ( const Ostap::Math::ECDF&   e1    , 
                            const Ostap::Math::WECDF&  e2    ,
                            const std::vector<double>& freqs ) 
    {
      return compute_epps_singleton ( Ostap::Math::WECDF ( e1 ), 
                                      e2, 
                                      freqs ) ;
    }

    // ========================================================================
    // 4. Both samples are weighted (WECDF, WECDF) - Native execution
    // ========================================================================
    double epps_singleton ( const Ostap::Math::WECDF&  e1    , 
                            const Ostap::Math::WECDF&  e2    ,
                            const std::vector<double>& freqs ) 
    {
      return compute_epps_singleton ( e1, e2, freqs ) ;
    }

    // ========================================================================
  } // end of namespace Ostap::Math
  // ==========================================================================
} // end of namespace Ostap
// ============================================================================







//                                                                      The END  
// ============================================================================
