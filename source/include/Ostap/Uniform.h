// ============================================================================
#ifndef OSTAP_UNIFORM_H 
#define OSTAP_UNIFORM_H 1
// ============================================================================
// Include files
// ============================================================================
// STD & STL 
// ============================================================================
#include <vector>
// ============================================================================
/** @file Uniform.h  Ostap/Uniform.h
 *  Collection of function to estimate
 *  "uniformity" of distribution  of u-values \f$ 0 \le u le 1 \f$
 *  @see Ostap/Uniformity.h
 */
namespace Ostap
{
  // ==========================================================================
  namespace Math
  {
    // ========================================================================    
    namespace Uniform
    {
      // ========================================================================
      /** Calculate standardized t-value (Stephens-adjusted) for Kolmogorov-Smirnov test.
       *  Measures maximum absolute deviation between empirical and theoretical CDFs.
       *  @param uvalues Vector of u-values in range [0, 1].
       *  @return Standardized KS statistic (~ 0 for uniform, > 1.358 for p < 0.05).
       */
      double kolmogorov_smirnov
      ( std::vector<double> uvalues ) ;
      // ======================================================================
      /** Calculates Kuiper's V statistic to test whether u-values are uniformly
       *  distributed on [0, 1].
       *
       *  Invariant to cyclic shifts on the circle and sensitive to both upward and
       *  downward deviations of the empirical CDF from u.
       *
       *  @param uvalues Vector of u-values in range [0, 1].
       *  @return Kuiper V statistic in [0, 1] (larger values indicate departure from
       *          uniformity).
       */
      double kuiper
      ( std::vector<double> uvalues ) ;
      // ======================================================================
      /** Calculates standardized t-value (z-score) using the classical Anderson-Darling
       *  A^2 statistic to test whether u-values are uniformly distributed on [0, 1].
       *
       *  Sensitive to deviations across the entire [0, 1] interval with enhanced weight
       *  on the tails via order-statistic weighting.
       *
       *  @param uvalues Vector of u-values in range [0, 1].
       *  @return Standardized t-value (~ 0 for uniform on [0, 1]; positive values
       *          indicate departures from uniformity).
       */
      double anderson_darling
      ( std::vector<double> uvalues ) ;
      // ======================================================================
      /** Calculate standardized t-value using the Cramér–von Mises statistic (W^2).
       *  Excellent all-round Goodness-of-Fit test for general shape deviations.
       *
       *  @param uvalues Vector of u-values in range [0, 1].
       *  @return Standardized t-value (~ N(0,1) under H0).
       */
      double cramer_von_mises
      ( std::vector<double> uvalues ) ;
      // ======================================================================
      /** Calculates Watson's U^2 statistic to test whether u-values are uniformly
       *  distributed on [0, 1].
       *
       *  Rotationally invariant modification of the Cramer-von Mises criterion with a
       *  mean-centering correction term.
       *
       *  @param uvalues Vector of u-values in range [0, 1].
       *  @return Watson U^2 statistic (larger values indicate departure from
       *          uniformity).
       */
      double watson_u2
      ( std::vector<double> uvalues ) ;
      // ======================================================================
      /** Calculates Rosenblatt's integral statistic to test whether u-values are
       *  uniformly distributed on [0, 1].
       *
       *  Evaluates cumulative quadratic discrepancies against expected uniform order
       *  statistics.
       *
       *  @param uvalues Vector of u-values in range [0, 1].
       *  @return Rosenblatt statistic (larger values indicate departure from
       *          uniformity).
       */
      double rosenblatt
      ( std::vector<double> uvalues ) ;
      // ======================================================================
      /** Calculates Zhang's Z_A statistic to test whether u-values are uniformly
       *  distributed on [0, 1].
       *
       *  @see https://doi.org/10.1111/1467-9868.00337
       *  @param uvalues Vector of u-values in range [0, 1].
       *  @return Zhang Z_A statistic.
       */
      double ZA
      ( std::vector<double> uvalues ) ;
      // ======================================================================
      /** Calculates Zhang's Z_C statistic to test whether u-values are uniformly
       *  distributed on [0, 1].
       *
       *  @see https://doi.org/10.1111/1467-9868.00337
       *  @param uvalues Vector of u-values in range [0, 1].
       *  @return Zhang Z_C statistic.
       */
      double ZC
      ( std::vector<double> uvalues ) ;
      // ======================================================================
      /** Calculates Zhang's Z_K statistic to test whether u-values are uniformly
       *  distributed on [0, 1].
       *
       *  @see https://doi.org/10.1111/1467-9868.00337
       *  @param uvalues Vector of u-values in range [0, 1].
       *  @return Zhang Z_K statistic.
       */
      double ZK
      ( std::vector<double> uvalues ) ;
      // ======================================================================
      /** Calculates the classic (two-sided) Berk-Jones statistic to test whether
       *  u-values are uniformly distributed on [0, 1].
       *
       *  @see https://en.wikipedia.org/wiki/Berk-Jones_test
       *  @param uvalues Vector of u-values in range [0, 1].
       *  @return Berk-Jones statistic.
       */
      double berk_jones
      ( std::vector<double> uvalues ) ;
      // ======================================================================
      /** Calculates Moran's log-spacing statistic (-sum ln D_i) across the N + 1
       *  spacings on [0, 1] (including boundaries 0 and 1) to test uniformity.
       *
       *  Highly sensitive to tight local clustering (very small spacings); clamped by
       *  min_spacing to avoid -inf when duplicate values occur.
       *
       *  @param uvalues     Vector of u-values in range [0, 1].
       *  @param min_spacing Lower clamp for spacing width D_i to prevent log(0).
       *  @return Moran log-spacing statistic (larger values indicate clustering).
       */
      double moran_spacing
      ( std::vector<double> uvalues                 ,
        const double        min_spacing = 1.e-12 ) ;
      // ======================================================================
      /** Calculates the Maximum Spacing (max_i D_i) across the N + 1 spacings on
       *  [0, 1] (including boundaries 0 and 1) to test uniformity.
       *
       *  Sensitive to unusually wide gaps or empty regions in the distribution.
       *
       *  @param uvalues Vector of u-values in range [0, 1].
       *  @return Largest spacing width D_i in [0, 1].
       */
      double maximum_spacing
      ( std::vector<double> uvalues ) ;
      // ======================================================================
      /** Calculate the standardized t-value (z-score) using Greenwood's Spacing Statistic 
       *  to test if the u-values are Uniformly distributed on [0, 1].
       *
       *  Ideal for Distance-to-Nearest-Neighbor (DNN) Goodness-of-Fit tests, 
       *  as it has maximum power against local clustering and density flaws.
       *
       *  @see Greenwood, P. E. (1946).
       *       "The Statistical Inspection of Series of Consecutive Random Occurrence"
       *       Annals of Mathematical Statistics, 17(2), 257–259.
       * 
       *  @param uvalues Vector of u-values in range [0, 1].
       *  @return Standardized t-value (~ N(0,1) under H0). Values near 0 indicate good fit,
       *          large positive values (|t| >> 2) indicate rejection of uniformity.
       */
      double greenwood
      ( std::vector<double> uvalues ) ;
      // ======================================================================
      /** Calculate standardized t-value using Logarithmic Tail Mean (-E[ln(u) + ln(1-u)]).
       *  Extremely sensitive to tail behavior (u -> 0 or u -> 1).
       *  Fast O(N) performance — does NOT require sorting.
       *
       *  @param uvalues Vector of u-values in range [0, 1].
       *  @param delta Safety margin to avoid log(0).
       *  @return Standardized t-value (~ N(0,1) under H0).
       */
      double logarithmic_tail
      ( const std::vector<double>& uvalues       ,
        const double               delta = 1.e-8 ) ;
      // ======================================================================
    } //                              The end of namespace Ostap::Math::Uniform
    // ========================================================================
  } //                                         The end of namespace Ostap::Math
  // ==========================================================================
} //                                                 The end of namespace Ostap
// ============================================================================
//                                                                      The END 
// ============================================================================
#endif // OSTAP_UNIFORM_H
// ============================================================================
