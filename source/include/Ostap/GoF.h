// ============================================================================
#ifndef OSTAP_GOF_H 
#define OSTAP_GOF_H 1
// ============================================================================
// Include files
// ============================================================================
// STD & STL 
// ============================================================================
#include <iterator>
#include <algorithm>
#include <cmath>
#include <limits>
#include <type_traits>
// ============================================================================
// Ostap
// ============================================================================
#include "Ostap/Buffer.h"
// ============================================================================
namespace Ostap
{
  // ==========================================================================
  /** @namespace GoF
   *  Collection of utilities for Goodness-of-Fit estimators 
   *  @see https://doi.org/10.1111/1467-9868.00337
   *  @author Vanya BELYAEV Ivan.Belyaev@cern.ch 
   */
  namespace GoF
  {
    // ========================================================================
    /** Kolmogorov-Smirnov estimator for input sorted array \f$ F( x_i) \f$ 
     * - (sorted) input array of CDF ( x_i ) 
     *  @see https://doi.org/10.1111/1467-9868.00337
     *  @param begin begin-iterator for input sorted array of CDF( x(i) ) 
     *  @param end   end-iterator for input sorted array of CDF( x(i) ) 
     *  @return value of Kolmogorov-Smirnov estimator 
     */
    template <class ITERATOR ,
              typename VALUE = typename std::iterator_traits<ITERATOR>::value_type    ,
              typename       = std::enable_if_t<std::is_convertible_v<VALUE, double>> >
    inline double
    kolmogorov_smirnov
    ( ITERATOR begin , 
      ITERATOR end   )
      {
        const std::size_t N = std::distance ( begin , end ) ;
        if ( 0 == N ) { return 0.0 ; }
        const double n_d = static_cast<double>( N ) ;
        double result = 0.0 ;
        for ( std::size_t i = 0 ; begin != end ; ++i , ++begin )
        {
          const double f = *begin ;
          result = std::max ( result , std::max ( ( i + 1.0 ) / n_d - f , f - i / n_d ) ) ;
        }
        return result ;
      } ;
    // ========================================================================
    /** Kuiper estimator for input sorted array \f$ F( x_i) \f$ 
     * - (sorted) input array of CDF ( x_i ) 
     *  @see https://doi.org/10.1111/1467-9868.00337
     *  @param begin begin-iterator for input sorted array of CDF( x(i) ) 
     *  @param end   end-iterator for input sorted array of CDF( x(i) ) 
     *  @return value of Kuiper estimator 
     */
    template <class ITERATOR ,
              typename VALUE = typename std::iterator_traits<ITERATOR>::value_type    ,
              typename       = std::enable_if_t<std::is_convertible_v<VALUE, double>> >
    inline double
    kuiper
    ( ITERATOR begin , 
      ITERATOR end   )
      {
        const std::size_t N = std::distance ( begin , end ) ;
        if ( 0 == N ) { return 0.0 ; }
        const double n_d = static_cast<double>( N ) ;
        double d1 = 0.0 ;
        double d2 = 0.0 ;
        for ( std::size_t i = 0 ; begin != end ; ++i , ++begin )
        {
          const double f = *begin ;
          d1 = std::max ( d1 , ( i + 1.0 ) / n_d - f ) ;
          d2 = std::max ( d2 , f - i / n_d           ) ;
        }
        return d1 + d2 ;
      } ;
    // ========================================================================
    /** Anderson-Darling estimator for input sorted array \f$ F( x_i) \f$ 
     * - (sorted) input array of CDF ( x_i ) 
     *  @see https://doi.org/10.1111/1467-9868.00337
     *  @param begin begin-iterator for input sorted array of CDF( x(i) ) 
     *  @param end   end-iterator for input sorted array of CDF( x(i) ) 
     *  @return value of Anderson-Darling estimator 
     */
    template <class ITERATOR ,
              typename VALUE = typename std::iterator_traits<ITERATOR>::value_type    ,
              typename       = std::enable_if_t<std::is_convertible_v<VALUE, double>> >
    inline double
    anderson_darling
    ( ITERATOR begin , 
      ITERATOR end   )
      {
        const std::size_t N = std::distance ( begin , end ) ;
        if ( 0 == N ) { return 0.0 ; }

        constexpr long double eps = 4.0L * std::numeric_limits<long double>::epsilon () ;
        const long double n_ld = static_cast<long double>( N ) ;

        long double result = 0.0L ;
        for ( std::size_t i = 0 ; begin != end ; ++i , ++begin )
        {
          const long double f  = std::clamp ( static_cast<long double>( *begin ) , eps , 1.0L - eps ) ;
          const long double w1 = static_cast<long double>( 2 * i + 1 ) ;
          const long double w2 = static_cast<long double>( 2 * ( N - i ) - 1 ) ;
          result += w1 * std::log ( f ) + w2 * std::log1pl ( -f ) ;
        }
        return static_cast<double>( -n_ld - result / n_ld ) ;
      } ;
    // ========================================================================
    /** Cramer-von Mises estimator for input sorted array \f$ F( x_i) \f$ 
     * - (sorted) input array of CDF ( x_i ) 
     *  @see https://doi.org/10.1111/1467-9868.00337
     *  @param begin begin-iterator for input sorted array of CDF( x(i) ) 
     *  @param end   end-iterator for input sorted array of CDF( x(i) ) 
     *  @return value of Cramer-von Mises estimator 
     */
    template <class ITERATOR ,
              typename VALUE = typename std::iterator_traits<ITERATOR>::value_type    ,
              typename       = std::enable_if_t<std::is_convertible_v<VALUE, double>> >
    inline double
    cramer_von_mises
    ( ITERATOR begin , 
      ITERATOR end   )
      {
        const std::size_t N = std::distance ( begin , end ) ;
        if ( 0 == N ) { return 0.0 ; }
        const long double n_ld = static_cast<long double>( N ) ;
        long double result = 0.0L ;
        for ( std::size_t i = 0 ; begin != end ; ++i , ++begin )
        {
          const long double d = static_cast<long double>( *begin ) - ( i + 0.5L ) / n_ld ;
          result += d * d ;
        }
        return static_cast<double>( result + 1.0L / ( 12.0L * n_ld ) ) ;
      } ;
    // ========================================================================
    /** Watson's U^2 estimator for input sorted array \f$ F( x_i) \f$ 
     *  - Rotationally invariant modification of the Cramer-von Mises test, 
     *    incorporating a centering term based on the mean of the evaluated CDF values.
     *  @param begin begin-iterator for input sorted array of CDF( x(i) ) 
     *  @param end   end-iterator for input sorted array of CDF( x(i) ) 
     *  @return value of Watson's U^2 estimator 
     */
    template <class ITERATOR ,
              typename VALUE = typename std::iterator_traits<ITERATOR>::value_type    ,
              typename       = std::enable_if_t<std::is_convertible_v<VALUE, double>> >
    inline double
    watson_u2
    ( ITERATOR begin , 
      ITERATOR end   )
    {
      const std::size_t N = std::distance ( begin , end ) ;
      if ( 0 == N ) { return 0.0 ; }
      const long double n_ld = static_cast<long double>( N ) ;
      long double sum1  = 0.0L ;
      long double sum_f = 0.0L ;
      for ( std::size_t i = 0 ; begin != end ; ++i , ++begin )
      {
        const long double f = static_cast<long double>( *begin ) ;
        const long double d = f - ( i + 0.5L ) / n_ld ;
        sum_f += f ;
        sum1  += d * d ;
      }
      const long double f_bar = sum_f / n_ld ;
      const long double df    = f_bar - 0.5L ;
      // Watson's U^2 statistic calculation including mean-centering correction
      return static_cast<double>( sum1 + 1.0L / ( 12.0L * n_ld ) - n_ld * df * df ) ;
    } ;
    // ========================================================================
    /** Rosenblatt's integral estimator for input sorted array \f$ F( x_i) \f$ 
     *  - Evaluates cumulative quadratic discrepancies against expected uniform order statistics.
     *  @param begin begin-iterator for input sorted array of CDF( x(i) ) 
     *  @param end   end-iterator for input sorted array of CDF( x(i) ) 
     *  @return value of Rosenblatt estimator 
     */
    template <class ITERATOR ,
              typename VALUE = typename std::iterator_traits<ITERATOR>::value_type    ,
              typename       = std::enable_if_t<std::is_convertible_v<VALUE, double>> >
    inline double
    rosenblatt
    ( ITERATOR begin , 
      ITERATOR end   )
    {
      const std::size_t N = std::distance ( begin , end ) ;
      if ( 0 == N ) { return 0.0 ; }
      const long double n_ld = static_cast<long double>( N ) ;
      long double result = 0.0L ;
      for ( std::size_t i = 0 ; begin != end ; ++i , ++begin )
      {
        const long double d = static_cast<long double>( *begin ) - ( i + 1.0L ) / ( n_ld + 1.0L ) ;
        result += d * d ;
      }
      return static_cast<double>( result ) ;
    } ;
    // ========================================================================
    /** Zhang's Z_K estimator for input sorted array \f$ F( x_i) \f$ 
     * - (sorted) input array of CDF ( x_i ) 
     *  @see https://doi.org/10.1111/1467-9868.00337
     *  @param begin begin-iterator for input sorted array of CDF( x(i) ) 
     *  @param end   end-iterator for input sorted array of CDF( x(i) ) 
     *  @return value of Zhang's Z_K estimator 
     */
    template <class ITERATOR ,
              typename VALUE = typename std::iterator_traits<ITERATOR>::value_type    ,
              typename       = std::enable_if_t<std::is_convertible_v<VALUE, double>> >
    inline double
    ZK 
    ( ITERATOR begin , 
      ITERATOR end   )
      {
        const std::size_t N = std::distance ( begin , end ) ;
        if ( 0 == N ) { return 0.0 ; }

        constexpr long double eps = 4.0L * std::numeric_limits<long double>::epsilon () ;
        const long double n_ld = static_cast<long double>( N ) ;

        long double result = -std::numeric_limits<long double>::max() ;
        for ( std::size_t i = 0 ; begin != end ; ++i , ++begin )
        {
          const long double f    = std::clamp ( static_cast<long double>( *begin ) , eps , 1.0L - eps ) ;
          const long double i_ld = static_cast<long double>( i ) ;
          const long double i1   = i_ld + 0.5L ;
          const long double i2   = n_ld - i_ld - 0.5L ;
          const long double r1   = i1 * std::log ( i1 / ( n_ld * f ) ) ;
          const long double r2   = i2 * ( std::log ( i2 / n_ld ) - std::log1pl ( -f ) ) ;
          result = std::max ( result , r1 + r2 ) ;
        }
        return static_cast<double>( result ) ;
      } ;
    // ========================================================================
    /** Zhang's Z_A estimator for input sorted array \f$ F( x_i) \f$ 
     * - (sorted) input array of CDF ( x_i ) 
     *  @see https://doi.org/10.1111/1467-9868.00337
     *  @param begin begin-iterator for input sorted array of CDF( x(i) ) 
     *  @param end   end-iterator for input sorted array of CDF( x(i) ) 
     *  @return value of Zhang's Z_A estimator 
     */
    template <class ITERATOR ,
              typename VALUE = typename std::iterator_traits<ITERATOR>::value_type    ,
              typename       = std::enable_if_t<std::is_convertible_v<VALUE, double>> >
    inline double
    ZA 
    ( ITERATOR begin , 
      ITERATOR end   )
      {
        const std::size_t N = std::distance ( begin , end ) ;
        if ( 0 == N ) { return 0.0 ; }

        constexpr long double eps = 4.0L * std::numeric_limits<long double>::epsilon () ;
        const long double n_ld = static_cast<long double>( N ) ;

        long double result = 0.0L ;
        for ( std::size_t i = 0 ; begin != end ; ++i , ++begin )
        {
          const long double f    = std::clamp ( static_cast<long double>( *begin ) , eps , 1.0L - eps ) ;
          const long double i_ld = static_cast<long double>( i ) ;
          const long double i1   = i_ld + 0.5L ;
          const long double i2   = n_ld - i_ld - 0.5L ;
          result -= std::log ( f ) / i2 + std::log1pl ( -f ) / i1 ;
        }
        return static_cast<double>( result ) ;
      } ;
    // ========================================================================
    /** Zhang's Z_C estimator for input sorted array \f$ F( x_i) \f$ 
     * - (sorted) input array of CDF ( x_i ) 
     *  @see https://doi.org/10.1111/1467-9868.00337
     *  @param begin begin-iterator for input sorted array of CDF( x(i) ) 
     *  @param end   end-iterator for input sorted array of CDF( x(i) ) 
     *  @return value of Zhang's Z_C estimator
     */
    template <class ITERATOR ,
              typename VALUE = typename std::iterator_traits<ITERATOR>::value_type    ,
              typename       = std::enable_if_t<std::is_convertible_v<VALUE, double>> >
    inline double
    ZC 
    ( ITERATOR begin , 
      ITERATOR end   )
      {
        const std::size_t N = std::distance ( begin , end ) ;
        if ( 0 == N ) { return 0.0 ; }

        constexpr long double eps = 4.0L * std::numeric_limits<long double>::epsilon () ;
        const long double n_ld = static_cast<long double>( N ) ;

        long double result = 0.0L ;
        for ( std::size_t i = 0 ; begin != end ; ++i , ++begin )
        {
          const long double f     = std::clamp ( static_cast<long double>( *begin ) , eps , 1.0L - eps ) ;
          const long double i_ld  = static_cast<long double>( i ) ;
          const long double ni    = ( n_ld - 0.5L ) / ( i_ld + 0.25L ) - 1.0L ;
          const long double logit = std::log1pl ( -f ) - std::log ( f ) ;
          const long double diff  = logit - std::log ( ni ) ;
          result += diff * diff ;
        }
        return static_cast<double>( result ) ;
      } ;
    // ========================================================================
    /** K+ function for Berk&Jones estimator
     *  @see https://en.wikipedia.org/wiki/Berk-Jones_test
     */
    double K_plus 
    ( const double t , 
      const double x ) ;
    // ========================================================================
    /** K- function for Berk&Jones estimator
     *  @see https://en.wikipedia.org/wiki/Berk-Jones_test
     */
    inline double K_minus 
    ( const double t , 
      const double x )
    { return K_plus ( 1 - t , 1 - x ) ; } 
    // =======================================================================
    /** Classic (Two-Sided) Berk-Jones goodness-of-fit estimator.
     *  Berk-Jones estimator
     *  @see https://en.wikipedia.org/wiki/Berk-Jones_test
     *  @see Berk, R. H., & Jones, D. H. (1979). Relatively Optimal Combinations of Test Statistics.
     *  
     *  @param begin Begin-iterator for the sorted input array of theoretical CDF values F_0(x_i).
     *  @param end   End-iterator for the sorted input array of theoretical CDF values F_0(x_i).
     *  @return Value of the classical two-sided Berk-Jones statistic.
     */
    template <class ITERATOR ,
              typename VALUE = typename std::iterator_traits<ITERATOR>::value_type    ,
              typename       = std::enable_if_t<std::is_convertible_v<VALUE, double>> >
    inline double
    berk_jones
    ( ITERATOR begin , 
      ITERATOR end   )
    {
      const std::size_t N = std::distance ( begin , end ) ;
      if ( 0 == N ) { return 0.0 ; }
      
      double result = -std::numeric_limits<double>::max() ;
      
      for ( std::size_t i = 0 ; begin != end ; ++i , ++begin )
      {
        // Define the empirical distribution function (EDF) boundaries for the i-th cell.
        const double p_high = ( i + 1.0 ) / N ; // Top of the EDF step
        const double p_low  = static_cast<double>( i ) / N ; // Bottom of the EDF step
        const double q      = *begin ;          // Theoretical CDF value F_0(x_i)
        
        // 1. Upward Deviation (F_n > F_0)
        const double bj_plus  = K_plus ( p_high , q ) ;
        
        // 2. Downward Deviation (F_n < F_0) using the symmetry property:
        // K_minus(t, x) == K_plus(1 - t, 1 - x)
        const double bj_minus = K_minus ( p_low , q ) ;
        
        // Filter out safe boundary penalties (infinity flags) and accumulate the supremum
        if ( std::isfinite (  bj_plus ) ) { result = std::max ( result , bj_plus  ) ; }
        if ( std::isfinite ( bj_minus ) ) { result = std::max ( result , bj_minus ) ; }
      }
      return result ;
    } ;
      
    // ========================================================================
    // overloads with buffers 
    // ========================================================================
    
    // ========================================================================
    /** Kolmogorov-Smirnov estimator for input sorted array \f$ F( x_i) \f$ 
     * - (sorted) input array of CDF ( x_i ) 
     *  @see https://doi.org/10.1111/1467-9868.00337
     *  @param buffer (sorted) input array of CDF ( x_i ) 
     *  @return value of Kolmogorov-Smirnov estimator
     */
    template <class DATA>
    inline double
    kolmogorov_smirnov  
    ( const Ostap::Utils::Buffer<DATA>& buffer )
    { return kolmogorov_smirnov ( buffer.begin() , buffer.end () ) ; }
    // ========================================================================
    /** Kuiper estimator for input sorted array \f$ F( x_i) \f$ 
     * - (sorted) input array of CDF ( x_i ) 
     *  @see https://doi.org/10.1111/1467-9868.00337
     *  @param buffer (sorted) input array of CDF ( x_i ) 
     *  @return value of Kuiper estimator 
     */
    template <class DATA>
    inline double
    kuiper
    ( const Ostap::Utils::Buffer<DATA>& buffer )
    { return kuiper ( buffer.begin() , buffer.end () ) ; }
    // ========================================================================    
    /** Anderson-Darling estimator for input sorted array \f$ F( x_i) \f$ 
     * - (sorted) input array of CDF ( x_i ) 
     *  @see https://doi.org/10.1111/1467-9868.00337
     *  @param buffer (sorted) input array of CDF ( x_i ) 
     *  @return value of Anderson-Darling estimator
     */
    template <class DATA>
    inline double
    anderson_darling
    ( const Ostap::Utils::Buffer<DATA>& buffer )
    { return anderson_darling ( buffer.begin() , buffer.end () ) ; }
    // =========================================================================
    /** Cramer-von Mises estimator for input sorted array \f$ F( x_i) \f$ 
     * - (sorted) input array of CDF ( x_i ) 
     *  @see https://doi.org/10.1111/1467-9868.00337
     *  @param buffer (sorted) input array of CDF ( x_i ) 
     *  @return value of Cramer-von Mises estimator 
     */
    template <class DATA>
    inline double
    cramer_von_mises
    ( const Ostap::Utils::Buffer<DATA>& buffer )
    { return cramer_von_mises ( buffer.begin() , buffer.end () ) ; }
    // ========================================================================
    /** Watson's U^2 estimator for input sorted array \f$ F( x_i) \f$ 
     *  - Rotationally invariant modification of the Cramer-von Mises test, 
     *    incorporating a centering term based on the mean of the evaluated CDF values.
     *  @param buffer (sorted) input array of CDF ( x_i ) 
     *  @return value of Watson's U^2 estimator 
     */
    template <class DATA>
    inline double
    watson_u2
    ( const Ostap::Utils::Buffer<DATA>& buffer )
    { return watson_u2 ( buffer.begin() , buffer.end () ) ; }
    // ========================================================================    
    /** Rosenblatt's integral estimator for input sorted array \f$ F( x_i) \f$ 
     *  - Evaluates cumulative quadratic discrepancies against expected uniform order statistics.
     *  @param buffer (sorted) input array of CDF ( x_i ) 
     *  @return value of Rosenblatt estimator 
     */
    template <class DATA>
    inline double
    rosenblatt
    ( const Ostap::Utils::Buffer<DATA>& buffer )
    { return rosenblatt ( buffer.begin() , buffer.end () ) ; }    
    // =========================================================================
    /** Zhang's Z_A estimator for input sorted array \f$ F( x_i) \f$ 
     * - (sorted) input array of CDF ( x_i ) 
     *  @see https://doi.org/10.1111/1467-9868.00337
     *  @param buffer (sorted) input array of CDF ( x_i ) 
     *  @return value of Zhang's Z_A estimator 
     */
    template <class DATA>
    inline double
    ZA 
    ( const Ostap::Utils::Buffer<DATA>& buffer )
    { return ZA ( buffer.begin() , buffer.end () ) ; }
    // =========================================================================
    /** Zhang's Z_K estimator for input sorted array \f$ F( x_i) \f$ 
     * - (sorted) input array of CDF ( x_i ) 
     *  @see https://doi.org/10.1111/1467-9868.00337
     *  @param buffer (sorted) input array of CDF ( x_i ) 
     *  @return value of Zhang's Z_K estimator 
     */
    template <class DATA>
    inline double
    ZK 
    ( const Ostap::Utils::Buffer<DATA>& buffer )
    { return ZK ( buffer.begin() , buffer.end () ) ; }
    // =========================================================================
    /** Zhang's Z_C estimator for input sorted array \f$ F( x_i) \f$ 
     * - (sorted) input array of CDF ( x_i ) 
     *  @see https://doi.org/10.1111/1467-9868.00337
     *  @param buffer (sorted) input array of CDF ( x_i ) 
     *  @return value of Zhang's Z_C estimator
     */
    template <class DATA>
    inline double
    ZC 
    ( const Ostap::Utils::Buffer<DATA>& buffer )
    { return ZC ( buffer.begin() , buffer.end () ) ; }
    // ========================================================================
    /** Berk-Jones estimator
     *  @see https://en.wikipedia.org/wiki/Berk-Jones_test
     *  @param buffer (sorted) input array of CDF ( x_i ) 
     *  @return value of Berk-Jones estimator
     */
    template <class DATA>
    inline double
    berk_jones 
    ( const Ostap::Utils::Buffer<DATA>& buffer )
    { return berk_jones ( buffer.begin() , buffer.end () ) ; }
    // ========================================================================
  } //                                          The END of namespace Ostap::GoF 
  // ==========================================================================
} //                                                 The END of namespace Ostap 
// ============================================================================
//                                                                      The END 
// ============================================================================
#endif // OSTAP_GOF_H
// ============================================================================
