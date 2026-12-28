// ==========================================================================
#ifndef OSTAP_VALUERANGE_H
#define OSTAP_VALUERANGE_H 1
// ==========================================================================
// Include files
// ==========================================================================
// STD & STL
// ==========================================================================
#include <utility>
#include <iosfwd>
#include <cstdint>
// ==========================================================================
// Ostap
// ==========================================================================
#include "Ostap/Interval.h"
// ==========================================================================
namespace Ostap
{
  // ========================================================================
  namespace Math
  {
    // ======================================================================
    /** @class ValueRange
     *  Trival class to keep value and the range
     */
    class ValueRange
    {
    public :
      // ====================================================================
      /// constructor from value & low/high edges	  
      ValueRange
      ( const double value ,
	const double low   ,
	const double high  ) ;
      /// constructor from value & range 
      ValueRange
      ( const double    value ,
	const Interval& range ) ;
      /// default constructor is disables
      ValueRange () = delete ;	  	  	  
      // ====================================================================      
    public : 
      // ===================================================================
      /// get the value 
      inline double value () const { return m_value         ; }
      /// get low edge 
      inline double low   () const { return m_range.low  () ; }
      /// get high  edge 
      inline double high  () const { return m_range.high () ; }
      /// get the interval 
      inline const Interval& interval () const { return m_range ; }
      /// convert to the interval
      inline operator const Interval& () const { return m_range ; }
      // ====================================================================      
    private :
      // ====================================================================
      /// the value
      double   m_value ; // the value 
      /// interval 
      Interval m_range ; // interval 
      // ====================================================================      
    } ; 
    // ======================================================================    
  } //                                       The end of namespace Ostap::Math 
  // ========================================================================
} //                                               The end of namespace Ostap 
// ==========================================================================
//                                                                    The END 
// ==========================================================================
#endif // OSTAP_VALUERANGE_H
// ==========================================================================
