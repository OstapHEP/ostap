// ============================================================================
// include files
// ============================================================================
// STD & STL
// ============================================================================
#include <cmath>
// ============================================================================
// Ostap
// ============================================================================
// Ostap
// ============================================================================
#include "Ostap/ValueRange.h"
#include "Ostap/StatusCode.h"
// ============================================================================
// Local 
// ============================================================================
#include "status_codes.h"
// ============================================================================
/** @file
 *  Implementation file for class Ostap::Math::ValueRange 
 *  @date 26/06/2001
 *  @author Vanya BELYAEV Ivan.Belyaev@cern.ch
 */
// ============================================================================

// ============================================================================
// constructor from value,  low and high edges 
// ============================================================================
Ostap::Math::ValueRange::ValueRange  
( const double value , 
  const double low   ,
  const double high  )
  : m_value ( value  ) 
  , m_range ( low    , high ) 
{
  //
  Ostap::Assert ( std::isfinite ( m_value )
		  && this->low ()  <= m_value
		  && m_value <= this->high  () , 
		  "Invalid value&range!"       ,
		  "Ostap::Math::ValueRange"    ,
		  INVALID_VALUE_RANGE          , __FILE__ , __LINE__ ) ;
}
// ============================================================================
// constructor from value & range 
// ============================================================================
Ostap::Math::ValueRange::ValueRange  
( const double                 value ,
  const Ostap::Math::Interval& range ) 
  : m_value ( value  ) 
  , m_range ( range ) 
{
  //
  Ostap::Assert ( std::isfinite ( m_value )
		  && this->low ()  <= m_value
		  && m_value <= this->high  () , 
		  "Invalid value&range!"       ,
		  "Ostap::Math::ValueRange"    ,
		  INVALID_VALUE_RANGE          , __FILE__ , __LINE__ ) ;
  
}
// ============================================================================
//                                                                      The END 
// ============================================================================
