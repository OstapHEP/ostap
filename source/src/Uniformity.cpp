
// $Id$
// ============================================================================
// Include files 
// ============================================================================
// STD & STL 
// ============================================================================
#include <cmath>
#include <vector>
#include <algorithm>
#include <limits>
// ============================================================================
// Ostap
// ============================================================================
#include "Ostap/Math.h"
#include "Ostap/GoF.h"
#include "Ostap/Uniformity.h"
// ============================================================================
// Local
// ============================================================================
#include "local_math.h"
// ============================================================================
/** @file
 *  Implementation file for uniformity goodness-of-fit tests on [0, 1].
 *  @see Ostap::Math::Uniform
 *  @date 2021-09-27 
 *  @author Vanya BELYAEV Ivan.Belyaev@cern.ch
 */
// ============================================================================
/*  Calculate standardized t-value (Stephens-adjusted) for the
 *  Kolmogorov-Smirnov test of uniformity on [0, 1].
 *  @param uvalues Vector of u-values in [0, 1].
 *  @return Stephens-adjusted standardized KS statistic.
 */
// ============================================================================
double Ostap::Math::Uniform::kolmogorov_smirnov
( std::vector<double> uvalues )
{
  const size_t N = uvalues.size();
  if ( N < 2 ) { return 0.0; }

  std::stable_sort ( uvalues.begin() , uvalues.end() );

  const double max_d  = Ostap::GoF::kolmogorov_smirnov ( uvalues.begin() , uvalues.end() );
  const double n_dbl  = static_cast<double>( N );
  const double sqrt_n = std::sqrt ( n_dbl );

  return max_d * ( sqrt_n + 0.12 + 0.11 / sqrt_n );
}
// ============================================================================
/*  Calculate Kuiper's V statistic for uniformity on [0, 1].
 *  @param uvalues Vector of u-values in [0, 1].
 *  @return Kuiper V statistic.
 */
// ============================================================================
double Ostap::Math::Uniform::kuiper
( std::vector<double> uvalues )
{
  if ( uvalues.empty() ) { return 0.0; }

  std::stable_sort ( uvalues.begin() , uvalues.end() );
  return Ostap::GoF::kuiper ( uvalues.begin() , uvalues.end() );
}
// ============================================================================
/* Calculate standardized t-value (z-score) from the classical Anderson-Darling
 *  A^2 statistic for uniformity on [0, 1].
 *  @param uvalues Vector of u-values in [0, 1].
 *  @return Standardized Anderson-Darling t-value (~ N(0, 1) under H0).
 */
// ============================================================================
double Ostap::Math::Uniform::anderson_darling
( std::vector<double> uvalues )
{
  const size_t N = uvalues.size();
  if ( N < 2 ) { return 0.0; }

  std::stable_sort ( uvalues.begin() , uvalues.end() );

  const long double a2      = static_cast<long double>( Ostap::GoF::anderson_darling ( uvalues.begin() , uvalues.end() ) );
  const long double pi_ld   = static_cast<long double>( s_pi );
  const long double mean_A2 = 1.0L;
  const long double var_A2  = ( 2.0L * pi_ld * pi_ld / 3.0L ) - 6.0L;

  return static_cast<double>( ( a2 - mean_A2 ) / std::sqrt ( var_A2 ) );
}
// ============================================================================
/*  Calculate standardized t-value from the finite-sample Cramer-von Mises W^2
 *  statistic for uniformity on [0, 1].
 *  @param uvalues Vector of u-values in [0, 1].
 *  @return Standardized Cramer-von Mises t-value (~ N(0, 1) under H0).
 */
// ============================================================================
double Ostap::Math::Uniform::cramer_von_mises
( std::vector<double> uvalues )
{
  const size_t N = uvalues.size();
  if ( N < 2 ) { return 0.0; }

  std::stable_sort ( uvalues.begin() , uvalues.end() );

  const long double w2      = static_cast<long double>( Ostap::GoF::cramer_von_mises ( uvalues.begin() , uvalues.end() ) );
  const long double n_ld    = static_cast<long double>( N );
  const long double mean_W2 = ( n_ld + 1.0L ) / ( 6.0L * n_ld );
  const long double var_W2  = ( ( 4.0L * n_ld - 3.0L ) * ( n_ld + 1.0L ) ) / ( 180.0L * n_ld * n_ld * n_ld );

  return static_cast<double>( ( w2 - mean_W2 ) / std::sqrt ( var_W2 ) );
}
// ============================================================================
/*  Calculate Watson's U^2 statistic for uniformity on [0, 1].
 *  @param uvalues Vector of u-values in [0, 1].
 *  @return Watson U^2 statistic.
 */
// ============================================================================
double Ostap::Math::Uniform::watson_u2
( std::vector<double> uvalues )
{
  if ( uvalues.empty() ) { return 0.0; }

  std::stable_sort ( uvalues.begin() , uvalues.end() );
  return Ostap::GoF::watson_u2 ( uvalues.begin() , uvalues.end() );
}
// ============================================================================
/*  Calculate Rosenblatt's integral statistic for uniformity on [0, 1].
 *  @param uvalues Vector of u-values in [0, 1].
 *  @return Rosenblatt statistic.
 */
double Ostap::Math::Uniform::rosenblatt
( std::vector<double> uvalues )
{
  if ( uvalues.empty() ) { return 0.0; }

  std::stable_sort ( uvalues.begin() , uvalues.end() );
  return Ostap::GoF::rosenblatt ( uvalues.begin() , uvalues.end() );
}
// ============================================================================
/*  Calculate Zhang's Z_A statistic for uniformity on [0, 1].
 *  @see https://doi.org/10.1111/1467-9868.00337
 *  @param uvalues Vector of u-values in [0, 1].
 *  @return Zhang Z_A statistic.
 */
// ============================================================================
double Ostap::Math::Uniform::ZA
( std::vector<double> uvalues )
{
  if ( uvalues.empty() ) { return 0.0; }

  std::stable_sort ( uvalues.begin() , uvalues.end() );
  return Ostap::GoF::ZA ( uvalues.begin() , uvalues.end() );
}
// ============================================================================
/* Calculate Zhang's Z_C statistic for uniformity on [0, 1].
 *  @see https://doi.org/10.1111/1467-9868.00337
 *  @param uvalues Vector of u-values in [0, 1].
 *  @return Zhang Z_C statistic.
 */
// ============================================================================
double Ostap::Math::Uniform::ZC
( std::vector<double> uvalues )
{
  if ( uvalues.empty() ) { return 0.0; }

  std::stable_sort ( uvalues.begin() , uvalues.end() );
  return Ostap::GoF::ZC ( uvalues.begin() , uvalues.end() );
}
// ============================================================================
/*  Calculate Zhang's Z_K statistic for uniformity on [0, 1].
 *  @see https://doi.org/10.1111/1467-9868.00337
 *  @param uvalues Vector of u-values in [0, 1].
 *  @return Zhang Z_K statistic.
 */
// ============================================================================
double Ostap::Math::Uniform::ZK
( std::vector<double> uvalues )
{
  if ( uvalues.empty() ) { return 0.0; }

  std::stable_sort ( uvalues.begin() , uvalues.end() );
  return Ostap::GoF::ZK ( uvalues.begin() , uvalues.end() );
}
// ============================================================================
/* Calculate the classic two-sided Berk-Jones statistic for uniformity on [0, 1].
 *  @see https://en.wikipedia.org/wiki/Berk-Jones_test
 *  @param uvalues Vector of u-values in [0, 1].
 *  @return Berk-Jones statistic.
 */
// ============================================================================
double Ostap::Math::Uniform::berk_jones
( std::vector<double> uvalues )
{
  if ( uvalues.empty() ) { return 0.0; }

  std::stable_sort ( uvalues.begin() , uvalues.end() );
  return Ostap::GoF::berk_jones ( uvalues.begin() , uvalues.end() );
}
// ============================================================================
/*  Calculate Moran's negative log-spacing statistic across the N + 1 spacings
 *  on [0, 1] (including boundaries 0 and 1).
 *  @param uvalues     Vector of u-values in [0, 1].
 *  @param min_spacing Lower bound clamping each spacing width to avoid log(0).
 *  @return Moran log-spacing statistic.
 */
// ============================================================================
double Ostap::Math::Uniform::moran_spacing
( std::vector<double> uvalues     ,
  const double        min_spacing )
{
  if ( uvalues.empty() ) { return 0.0; }

  std::stable_sort ( uvalues.begin() , uvalues.end() );

  const long double min_d = std::clamp ( static_cast<long double>( min_spacing ) ,
                                         4.0L * std::numeric_limits<long double>::epsilon() ,
                                         1.0L );
  long double prev    = 0.0L;
  long double sum_neg = 0.0L;

  for ( const double u_raw : uvalues )
  {
    const long double u = static_cast<long double>( u_raw );
    const long double d = std::max ( u - prev , min_d );
    sum_neg -= std::log ( d );
    prev = u;
  }

  const long double last_d = std::max ( 1.0L - prev , min_d );
  sum_neg -= std::log ( last_d );

  return static_cast<double>( sum_neg );
}
// ============================================================================
/*  Calculate the maximum spacing across the N + 1 intervals on [0, 1]
 *  (including boundaries 0 and 1).
 *  @param uvalues Vector of u-values in [0, 1].
 *  @return Largest spacing width in [0, 1].
 */
// ============================================================================
double Ostap::Math::Uniform::maximum_spacing
( std::vector<double> uvalues )
{
  if ( uvalues.empty() ) { return 0.0; }

  std::stable_sort ( uvalues.begin() , uvalues.end() );

  long double prev  = 0.0L;
  long double max_d = 0.0L;

  for ( const double u_raw : uvalues )
  {
    const long double u = static_cast<long double>( u_raw );
    const long double d = u - prev;
    max_d = std::max ( max_d , d );
    prev = u;
  }

  const long double last_d = 1.0L - prev;
  max_d = std::max ( max_d , last_d );

  return static_cast<double>( max_d );
}
// ============================================================================
/*  Calculate standardized t-value from Greenwood's spacing statistic
 *  (sum of squared spacings across [0, 1], including boundaries 0 and 1).
 *  @see Greenwood, P. E. (1946), Ann. Math. Statist. 17(2), 257-259.
 *  @param uvalues Vector of u-values in [0, 1].
 *  @return Standardized Greenwood t-value (~ N(0, 1) under H0).
 */
// ============================================================================
double Ostap::Math::Uniform::greenwood
( std::vector<double> uvalues )
{
  const size_t N = uvalues.size();
  if ( N < 2 ) { return 0.0; }

  std::stable_sort ( uvalues.begin() , uvalues.end() );

  long double sum_sq_spacings = 0.0L;
  long double prev            = 0.0L;

  for ( const double u_raw : uvalues )
  {
    const long double u = static_cast<long double>( u_raw );
    const long double d = u - prev;
    sum_sq_spacings += d * d;
    prev = u;
  }

  const long double last_d = 1.0L - prev;
  sum_sq_spacings += last_d * last_d;

  const long double n_ld   = static_cast<long double>( N );
  const long double mean_S = 2.0L / ( n_ld + 2.0L );
  const long double var_S  = ( 4.0L * n_ld ) / ( ( n_ld + 2.0L ) * ( n_ld + 2.0L ) * ( n_ld + 3.0L ) );

  return static_cast<double>( ( sum_sq_spacings - mean_S ) / std::sqrt ( var_S ) );
}
// ============================================================================
/*  Calculate standardized t-value from the logarithmic tail mean
 *  -mean(ln(u) + ln(1 - u)) for uniformity on [0, 1].
 *  @param uvalues Vector of u-values in [0, 1].
 *  @param delta   Safety margin clamping u to [delta, 1 - delta].
 *  @return Standardized logarithmic-tail t-value (~ N(0, 1) under H0).
 */
// ============================================================================
double Ostap::Math::Uniform::logarithmic_tail
( const std::vector<double>& uvalues ,
  const double               delta   )
{
  const size_t N = uvalues.size();
  if ( N < 2 ) { return 0.0; }

  const long double n_ld     = static_cast<long double>( N );
  const long double delta_ld = std::clamp ( static_cast<long double>( delta ) , 0.0L , 0.5L );
  long double sum_log = 0.0L;

  for ( const double u_raw : uvalues )
  {
    const long double u = std::clamp ( static_cast<long double>( u_raw ) , delta_ld , 1.0L - delta_ld );
    sum_log += std::log ( u ) + std::log1pl ( -u );
  }

  const long double mean_log_stat = -sum_log / n_ld;
  const long double pi_ld         = static_cast<long double>( s_pi );
  const long double mean_H0       = 2.0L;
  const long double var_H0        = ( 2.0L * pi_ld * pi_ld / 3.0L - 4.0L ) / n_ld;

  return static_cast<double>( ( mean_log_stat - mean_H0 ) / std::sqrt ( var_H0 ) );
}
// ============================================================================

// ============================================================================
//                                                                     The END 
// ============================================================================
