// ============================================================================
#ifndef OSTAP_TWOSAMPLES_H
#define OSTAP_TWOSAMPLES_H 1
// ============================================================================
// Include files
// ============================================================================
// STD & STL
// ============================================================================
#include <vector>
// ============================================================================
// Ostap
// ============================================================================
#include "Ostap/ECDF.h"
// ============================================================================
/** @file Ostap/TwoSamples.h
 *  Two-sample test statistics, distances, and rank-based estimators for
 *  unweighted (@c Ostap::Math::ECDF) and weighted (@c Ostap::Math::WECDF)
 *  empirical cumulative distribution functions.
 *
 *  @par Sign convention:
 *  All functions in this header are aligned so that @b smaller values indicate
 *  closer / matching samples, while @b larger values indicate stronger
 *  discrepancy. In particular, Zhang–Wu @c ZA and @c ZC are sign-flipped
 *  relative to their original left-tailed convention in Zhang & Wu (2007).
 *
 *  @author Vanya BELYAEV Ivan.Belyaev@cern.ch
 *  @date   2026-02-22
 */
// ============================================================================
namespace Ostap
{
  // ==========================================================================
  namespace Math
  {
    // ========================================================================
    /// Default clipping floor for denominator / KL regularization in AD and BJ.
    inline constexpr double DEFAULT_EPS { 1e-6 } ;

    // default list of frequencies for Epps-Singleton estimator
    inline std::vector<double> EPPS_SINGLETON_FREQUENCIES
    { 0.20 ,  0.25 ,  0.32 ,  0.40 , 0.50 , 0.63 , 0.80 , 1.00 ,
      1.26 ,  1.59 ,  2.00 ,  2.52 , 3.17 , 3.99 , 5.02 , 6.32 ,
      7.96 , 10.02 , 12.62 , 15.89 , 20 } ;

    // ========================================================================
    // Distribution distances / EDF-based two-sample statistics
    // ========================================================================
    /** Two-sample Kolmogorov–Smirnov statistic:
     *  \f$D = \sup_x |F_1(x) - F_2(x)|\f$.
     *  @param e1 (INPUT) first sample ECDF / WECDF
     *  @param e2 (INPUT) second sample ECDF / WECDF
     *  @return KS distance (smaller = closer)
     */
    double kolmogorov_smirnov ( const  ECDF& e1 , const  ECDF& e2 ) ;
    double kolmogorov_smirnov ( const WECDF& e1 , const WECDF& e2 ) ;
    double kolmogorov_smirnov ( const  ECDF& e1 , const WECDF& e2 ) ;
    double kolmogorov_smirnov ( const WECDF& e1 , const  ECDF& e2 ) ;
    // =======================================================================
    /** Two-sample Kuiper statistic:
     *  \f$V = \max(0, \sup_x(F_1 - F_2)) + \max(0, \sup_x(F_2 - F_1))\f$.
     *  @param e1 (INPUT) first sample ECDF / WECDF
     *  @param e2 (INPUT) second sample ECDF / WECDF
     *  @return Kuiper statistic (smaller = closer)
     */
    double kuiper             ( const  ECDF& e1 , const  ECDF& e2 ) ;
    double kuiper             ( const WECDF& e1 , const WECDF& e2 ) ;
    double kuiper             ( const  ECDF& e1 , const WECDF& e2 ) ;
    double kuiper             ( const WECDF& e1 , const  ECDF& e2 ) ;
    // =======================================================================
    /** Two-sample Cramér–von Mises distance integrated with respect to pooled
     *  empirical measure \f$H\f$.
     *  @param e1 (INPUT) first sample ECDF / WECDF
     *  @param e2 (INPUT) second sample ECDF / WECDF
     *  @return CvM distance (smaller = closer)
     */
    double cramer_von_mises   ( const  ECDF& e1 , const  ECDF& e2 ) ;
    double cramer_von_mises   ( const WECDF& e1 , const WECDF& e2 ) ;
    double cramer_von_mises   ( const  ECDF& e1 , const WECDF& e2 ) ;
    double cramer_von_mises   ( const WECDF& e1 , const  ECDF& e2 ) ;
    // =======================================================================
    /** Two-sample Anderson–Darling statistic with pooled-CDF clipping @p eps.
     *  @param e1  (INPUT) first sample ECDF / WECDF
     *  @param e2  (INPUT) second sample ECDF / WECDF
     *  @param eps (INPUT) clipping threshold in \f$(0, 0.5)\f$
     *  @return AD statistic (smaller = closer)
     */
    double anderson_darling   ( const  ECDF& e1 , const  ECDF& e2 , const double eps = DEFAULT_EPS ) ;
    double anderson_darling   ( const WECDF& e1 , const WECDF& e2 , const double eps = DEFAULT_EPS ) ;
    double anderson_darling   ( const  ECDF& e1 , const WECDF& e2 , const double eps = DEFAULT_EPS ) ;
    double anderson_darling   ( const WECDF& e1 , const  ECDF& e2 , const double eps = DEFAULT_EPS ) ;
    // =======================================================================
    /** Two-sample Berk–Jones statistic based on clipped binary KL divergence
     *  against the pooled ECDF \f$H\f$.
     *  @param e1  (INPUT) first sample ECDF / WECDF
     *  @param e2  (INPUT) second sample ECDF / WECDF
     *  @param eps (INPUT) clipping threshold in \f$(0, 0.5)\f$
     *  @return BJ statistic (smaller = closer)
     */
    double berk_jones         ( const  ECDF& e1 , const  ECDF& e2 , const double eps = DEFAULT_EPS ) ;
    double berk_jones         ( const WECDF& e1 , const WECDF& e2 , const double eps = DEFAULT_EPS ) ;
    double berk_jones         ( const  ECDF& e1 , const WECDF& e2 , const double eps = DEFAULT_EPS ) ;
    double berk_jones         ( const WECDF& e1 , const  ECDF& e2 , const double eps = DEFAULT_EPS ) ;
    // =======================================================================
    /** First Wasserstein (Earth Mover's / \f$L_1\f$) distance between two ECDFs.
     *  @param e1 (INPUT) first sample ECDF / WECDF
     *  @param e2 (INPUT) second sample ECDF / WECDF
     *  @return \f$W_1\f$ distance (smaller = closer)
     */
    double wasserstein1       ( const  ECDF& e1 , const  ECDF& e2 ) ;
    double wasserstein1       ( const WECDF& e1 , const WECDF& e2 ) ;
    double wasserstein1       ( const  ECDF& e1 , const WECDF& e2 ) ;
    double wasserstein1       ( const WECDF& e1 , const  ECDF& e2 ) ;
    // =======================================================================
    /** Second Wasserstein (\f$L_2\f$) distance between two ECDFs.
     *  @param e1 (INPUT) first sample ECDF / WECDF
     *  @param e2 (INPUT) second sample ECDF / WECDF
     *  @return \f$W_2\f$ distance (smaller = closer)
     */
    double wasserstein2       ( const  ECDF& e1 , const  ECDF& e2 ) ;
    double wasserstein2       ( const WECDF& e1 , const WECDF& e2 ) ;
    double wasserstein2       ( const  ECDF& e1 , const WECDF& e2 ) ;
    double wasserstein2       ( const WECDF& e1 , const  ECDF& e2 ) ;
    // =======================================================================
    /** Rosenblatt-type integrated squared CDF difference over pooled points.
     *  @param e1 (INPUT) first sample ECDF / WECDF
     *  @param e2 (INPUT) second sample ECDF / WECDF
     *  @return Rosenblatt statistic (smaller = closer)
     */
    double rosenblatt         ( const  ECDF& e1 , const  ECDF& e2 ) ;
    double rosenblatt         ( const WECDF& e1 , const WECDF& e2 ) ;
    double rosenblatt         ( const  ECDF& e1 , const WECDF& e2 ) ;
    double rosenblatt         ( const WECDF& e1 , const  ECDF& e2 ) ;
    // =======================================================================
    /** Watson \f$U^2\f$ two-sample statistic (centered CvM over pooled measure).
     *  @param e1 (INPUT) first sample ECDF / WECDF
     *  @param e2 (INPUT) second sample ECDF / WECDF
     *  @return Watson \f$U^2\f$ statistic (smaller = closer)
     */
    double watson_u2          ( const  ECDF& e1 , const  ECDF& e2 ) ;
    double watson_u2          ( const WECDF& e1 , const WECDF& e2 ) ;
    double watson_u2          ( const  ECDF& e1 , const WECDF& e2 ) ;
    double watson_u2          ( const WECDF& e1 , const  ECDF& e2 ) ;
    // =======================================================================

    // =======================================================================
    // Zhang–Wu (2007) statistics (unweighted ECDF only)
    // =======================================================================
    /** Sign-flipped Zhang–Wu \f$Z_A\f$ statistic (Eq. 2.2* / Program 2) for
     *  unweighted @c ECDF inputs using pooled mid-ranks via @c ECDF::merge()
     *  and @c ECDF::mid_ranks().
     *
     *  Original \f$Z_A\f$ is left-tailed (small values reject \f$H_0\f$);
     *  here the sign is negated so smaller values correspond to closer /
     *  matching samples. Note: as a rank statistic, it is not identically
     *  zero for equal samples.
     *
     *  @param e1 (INPUT) first unweighted ECDF
     *  @param e2 (INPUT) second unweighted ECDF
     *  @return sign-flipped \f$-Z_A\f$ (smaller = closer)
     *  @see J. Zhang and Y. Wu, Computational Statistics & Data Analysis 51 (2007)
     */
    double ZA ( const ECDF& e1 , const ECDF& e2 ) ;
    // =======================================================================
    /** Sign-flipped Zhang–Wu \f$Z_C\f$ statistic (Eq. 2.3* / Program 1) for
     *  unweighted @c ECDF inputs using pooled mid-ranks via @c ECDF::merge()
     *  and @c ECDF::mid_ranks().
     *
     *  Original \f$Z_C\f$ is left-tailed (small values reject \f$H_0\f$);
     *  here the sign is negated so smaller values correspond to closer /
     *  matching samples. Note: as a rank statistic, it is not identically
     *  zero for equal samples.
     *
     *  @param e1 (INPUT) first unweighted ECDF
     *  @param e2 (INPUT) second unweighted ECDF
     *  @return sign-flipped \f$-Z_C\f$ (smaller = closer)
     *  @see J. Zhang and Y. Wu, Computational Statistics & Data Analysis 51 (2007)
     */
    double ZC ( const ECDF& e1 , const ECDF& e2 ) ;
    // =======================================================================
    /** Zhang–Wu \f$Z_K\f$ statistic (Eq. 2.1* / Program 3) for unweighted
     *  @c ECDF inputs using pooled mid-ranks via @c ECDF::merge() and
     *  @c ECDF::mid_ranks().
     *
     *  Already right-tailed in Zhang & Wu (2007): smaller values correspond
     *  to closer / matching samples. Note: as a rank statistic, it is not
     *  identically zero for equal samples.
     *
     *  @param e1 (INPUT) first unweighted ECDF
     *  @param e2 (INPUT) second unweighted ECDF
     *  @return \f$Z_K\f$ statistic (smaller = closer)
     *  @see J. Zhang and Y. Wu, Computational Statistics & Data Analysis 51 (2007)
     */
    double ZK ( const ECDF& e1 , const ECDF& e2 ) ;
    // ========================================================================
    // Rank-based two-sample tests
    // ========================================================================
    /** Standardized Ansari–Bradley scale test using weighted mid-rank scores.
     *  @param e1 (INPUT) first sample ECDF / WECDF
     *  @param e2 (INPUT) second sample ECDF / WECDF
     *  @return standardized \f$|z|\f$ statistic (smaller = closer)
     */
    double ansari_bradley  ( const  ECDF& e1 , const  ECDF& e2 ) ;
    double ansari_bradley  ( const WECDF& e1 , const WECDF& e2 ) ;
    double ansari_bradley  ( const  ECDF& e1 , const WECDF& e2 ) ;
    double ansari_bradley  ( const WECDF& e1 , const  ECDF& e2 ) ;
    // =======================================================================
    /** Standardized Siegel–Tukey scale test using alternating rank scores.
     *  @param e1 (INPUT) first sample ECDF / WECDF
     *  @param e2 (INPUT) second sample ECDF / WECDF
     *  @return standardized \f$|z|\f$ statistic (smaller = closer)
     */
    double siegel_tukey    ( const  ECDF& e1 , const  ECDF& e2 ) ;
    double siegel_tukey    ( const WECDF& e1 , const WECDF& e2 ) ;
    double siegel_tukey    ( const  ECDF& e1 , const WECDF& e2 ) ;
    double siegel_tukey    ( const WECDF& e1 , const  ECDF& e2 ) ;
    // =======================================================================
    /** Standardized Mood scale test using squared centered mid-ranks.
     *  @param e1 (INPUT) first sample ECDF / WECDF
     *  @param e2 (INPUT) second sample ECDF / WECDF
     *  @return standardized \f$|z|\f$ statistic (smaller = closer)
     */
    double mood            ( const  ECDF& e1 , const  ECDF& e2 ) ;
    double mood            ( const WECDF& e1 , const WECDF& e2 ) ;
    double mood            ( const  ECDF& e1 , const WECDF& e2 ) ;
    double mood            ( const WECDF& e1 , const  ECDF& e2 ) ;
    // =======================================================================
    /** Standardized van der Waerden normal-scores test.
     *  @param e1 (INPUT) first sample ECDF / WECDF
     *  @param e2 (INPUT) second sample ECDF / WECDF
     *  @return standardized \f$|z|\f$ statistic (smaller = closer)
     */
    double van_der_waerden ( const  ECDF& e1 , const  ECDF& e2 ) ;
    double van_der_waerden ( const WECDF& e1 , const WECDF& e2 ) ;
    double van_der_waerden ( const  ECDF& e1 , const WECDF& e2 ) ;
    double van_der_waerden ( const WECDF& e1 , const  ECDF& e2 ) ;
    // =======================================================================
    /** Standardized Brunner–Munzel nonparametric relative-effect test.
     *  @param e1 (INPUT) first sample ECDF / WECDF
     *  @param e2 (INPUT) second sample ECDF / WECDF
     *  @return standardized \f$|z|\f$ statistic (smaller = closer)
     */
    double brunner_munzel  ( const  ECDF& e1 , const  ECDF& e2 ) ;
    double brunner_munzel  ( const WECDF& e1 , const WECDF& e2 ) ;
    double brunner_munzel  ( const  ECDF& e1 , const WECDF& e2 ) ;
    double brunner_munzel  ( const WECDF& e1 , const  ECDF& e2 ) ;
    // =======================================================================
    /** Mann–Whitney \f$U\f$ deviation from null expectation \f$n_1 n_2 / 2\f$.
     *  @param e1 (INPUT) first unweighted ECDF
     *  @param e2 (INPUT) second unweighted ECDF
     *  @return \f$|\min(U_1, U_2) - n_1 n_2 / 2|\f$ (smaller = closer)
     */
    double mann_whitney    ( const  ECDF& e1 , const  ECDF& e2 ) ;
    double mann_whitney    ( const WECDF& e1 , const WECDF& e2 ) ;
    double mann_whitney    ( const  ECDF& e1 , const WECDF& e2 ) ;
    double mann_whitney    ( const WECDF& e1 , const  ECDF& e2 ) ;
    // =======================================================================
    /** Savage exponential-scores two-sample rank statistic.
     *  @param e1 (INPUT) first unweighted ECDF
     *  @param e2 (INPUT) second unweighted ECDF
     *  @return \f$|f_2 S_1 - f_1 S_2|\f$ (smaller = closer)
     */
    double savage          ( const  ECDF& e1 , const  ECDF& e2 ) ;
    // ========================================================================

    // ========================================================================
    // Empirical characteristic function test
    // ========================================================================
    /** Epps–Singleton two-sample test comparing empirical characteristic
     *  functions \f$\hat{\varphi}(t)\f$ (via @c ECDF::ecf() / @c WECDF::ecf())
     *  over a pooled-scale-normalized frequency grid @p freqs.
     *  @param e1    (INPUT) first sample ECDF / WECDF
     *  @param e2    (INPUT) second sample ECDF / WECDF
     *  @param freqs (INPUT) dimensionless frequencies (default: @c EPPS_SINGLETON_FREQUENCIES)
     *  @return weighted squared ECF difference (smaller = closer)
     */
    double epps_singleton
    ( const  ECDF&               e1    ,
      const  ECDF&               e2    ,
      const std::vector<double>& freqs = EPPS_SINGLETON_FREQUENCIES ) ; 
    double epps_singleton
    ( const WECDF&               e1    ,
      const  ECDF&               e2    ,
      const std::vector<double>& freqs = EPPS_SINGLETON_FREQUENCIES ) ;  
    double epps_singleton
    ( const  ECDF&               e1    ,
      const WECDF&               e2    ,
      const std::vector<double>& freqs = EPPS_SINGLETON_FREQUENCIES ) ; 
    double epps_singleton
    ( const WECDF&               e1    ,
      const WECDF&               e2    ,
      const std::vector<double>& freqs = EPPS_SINGLETON_FREQUENCIES ) ; 
 
    // =======================================================================
  } //                                        The end of namespace Ostap::Math
  // =========================================================================
} //                                               The end of  namespace Ostap
// ===========================================================================
#endif // OSTAP_TWOSAMPLES_H
// ===========================================================================