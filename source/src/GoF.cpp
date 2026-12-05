// ===========================================================================
// Include files
// ===========================================================================
#include <limits>
#include <cmath>
// ===========================================================================
// Ostap
// ===========================================================================
#include "Ostap/GoF.h"
// ===========================================================================
// Local 
// ===========================================================================
#include "local_math.h"
// ===========================================================================
/* K+ function for Berk&Jones estimator
 * @see https://en.wikipedia.org/wiki/Berk-Jones_test
 */
// ============================================================================
double Ostap::GoF::K_plus
( const double t , 
  const double x ) 
{
  // 1. Null region: t <= x (accounting for floating-point tolerance)
  if ( ( 0.0 <= t || s_zero  ( t       ) ) && 
       ( t <= x   || s_equal ( t , x   ) ) && 
       ( x <= 1.0 || s_equal ( x , 1.0 ) ) )
  { 
    return 0.0 ; 
  }

  // 2. Boundary case t == 1 (last EDF step: p_high = 1.0)
  if ( ( 1.0 == t || s_equal ( t , 1.0 ) ) && 0.0 < x && x < 1.0 )
  {
    const long double xl { x } ;
    return static_cast<double>( -std::log ( xl ) ) ;
  }

  // 3. Main region: 0 < x < t < 1
  if ( 0.0 < x && x < t && t < 1.0 )
  {
    const long double xl { x } ;
    const long double tl { t } ;
    const long double term1 = tl * std::log ( tl / xl ) ;
    const long double term2 = ( 1.0L - tl ) * ( std::log1pl ( -tl ) - std::log1pl ( -xl ) ) ;
    return static_cast<double>( term1 + term2 ) ;
  }

  // 4. Invalid/singular boundaries (e.g. x <= 0 for t > 0, or t > 1)
  return std::numeric_limits<double>::infinity () ;
}
// ===========================================================================
//                                                                     The END
// ===========================================================================
