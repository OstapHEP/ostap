// ============================================================================
// include files
// ============================================================================
// STD & STL
// ============================================================================
#include <sstream>
#include <string>
#include <cmath>
#include <limits>
// ============================================================================
// Ostap
// ============================================================================
// Ostap
// ============================================================================
#include "Ostap/ValueWithError.h"
#include "Ostap/WEffEntity.h"
#include "Ostap/StatusCode.h"
// ============================================================================
// Local
// ============================================================================
#include "format.h"
#include "status_codes.h"
// ============================================================================
/** @file
 *  Implementation file for class Ostap::WEffEntity
 *  @date 26/06/2001
 *  @author Vanya BELYAEV Ivan.Belyaev@cern.ch
 */
// ============================================================================
/** constructor
 *  @param accepted number of accepted events
 *  @param rejected number of rejected events
 */
// ============================================================================
Ostap::WEffEntity::WEffEntity 
( const double accepted ,
  const double rejected )
  : m_accepted ( ) 
  , m_rejected ( )
{
    add ( true  , accepted ) ;
    add ( false , rejected ) ;
}
// ============================================================================
/** constructor
 *  @param accepted number of accepted events
 *  @param rejected number of rejected events
 */
// ============================================================================
Ostap::WEffEntity::WEffEntity 
( const Ostap::WEffEntity::Counter& accepted ,
  const Ostap::WEffEntity::Counter& rejected )
  : m_accepted ( accepted) 
  , m_rejected ( rejected )
{}
// ============================================================================
/** constructor
 *  @param accepted number of accepted events
 *  @param rejected number of rejected events
 */
// ============================================================================
Ostap::WEffEntity::WEffEntity 
( const Ostap::WEffEntity::size_type accepted ,
  const Ostap::WEffEntity::size_type rejected )
  : m_accepted () 
  , m_rejected () 
{
    add ( true  , static_cast<double> ( accepted ) ) ;
    add ( false , static_cast<double> ( rejected ) ) ;
}
// ============================================================================
// reset  the context
// ============================================================================
void Ostap::WEffEntity::reset  () 
{
    m_accepted.reset () ;
    m_rejected.reset () ;
}
// ============================================================================
/* convert counter to binomial efficiency
 *  - evaluate the binomial efficiency for Bernulli scheme    
 *  @see Ostap::Math::ValueWithError 
 *  @see Ostap::Math::binomEff2
 */
// ============================================================================
Ostap::Math::ValueWithError Ostap::WEffEntity::binomEff  () const 
{
    const  Ostap::Math::ValueWithError asum { m_accepted.sum () , m_accepted.sum2 () } ;
    const  Ostap::Math::ValueWithError rsum { m_rejected.sum () , m_rejected.sum2 () } ;
    return Ostap::Math::exclusiveEff ( asum , rsum ) ;  
}   
// ============================================================================
//                                                                      The END
// ============================================================================