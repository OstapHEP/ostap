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
/*  constructor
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
/*  constructor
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
  if ( accepted ) { m_accepted = Counter ( accepted , 1.0 , 0.0 , 1.0 , 1.0 ) ; }
  if ( rejected ) { m_rejected = Counter ( rejected , 1.0 , 0.0 , 1.0 , 1.0 ) ; } 
}
// ============================================================================
/// contructor from efficiency counter
// ============================================================================
Ostap::WEffEntity::WEffEntity
( const Ostap::EffEntity& counter )
  : WEffEntity ( counter.accepted () , counter.rejected () )
{}
// ============================================================================
// reset the counter
// ============================================================================
void Ostap::WEffEntity::reset  () 
{
  m_accepted.reset () ;
  m_rejected.reset () ;
}
// ============================================================================
// swap two counters
// ============================================================================
void Ostap::WEffEntity::swap
( Ostap::WEffEntity& right )
{
  m_accepted.swap ( right. m_accepted ) ;
  m_rejected.swap ( right. m_rejected ) ;  
}
// ============================================================================
// sum of accepted weights with error
// ============================================================================
Ostap::Math::ValueWithError
Ostap::WEffEntity::accepted_sum () const
{ return Ostap::Math::ValueWithError ( m_accepted.sum () , m_accepted.sum2 () ) ; } 
// ============================================================================
// sum of rejected weights with error
// ============================================================================
Ostap::Math::ValueWithError
Ostap::WEffEntity::rejected_sum () const
{ return Ostap::Math::ValueWithError ( m_rejected.sum () , m_rejected.sum2 () ) ; }
// ============================================================================
// sum of all weights with error
// ============================================================================
Ostap::Math::ValueWithError
Ostap::WEffEntity::total_sum () const
{ return Ostap::Math::ValueWithError
    ( m_accepted.sum  () + m_rejected.sum  () ,
      m_accepted.sum2 () + m_rejected.sum2 () ) ; }
// ============================================================================
/* convert counter to binomial efficiency
 *  - evaluate the binomial efficiency for Bernulli scheme    
 *  @see Ostap::Math::ValueWithError 
 *  @see Ostap::Math::binomEff2
 *  @see Ostap::Math::exclusiveEff
 */
// ============================================================================
Ostap::Math::ValueWithError
Ostap::WEffEntity::efficiency () const 
{
  const  Ostap::Math::ValueWithError asum { m_accepted.sum () , m_accepted.sum2 () } ;
  const  Ostap::Math::ValueWithError rsum { m_rejected.sum () , m_rejected.sum2 () } ;
  return Ostap::Math::exclusiveEff ( asum , rsum ) ;  
}
// ============================================================================
/* update the counter
 *  @attention zero or invalid weights are ignotred
 */
// ============================================================================
Ostap::WEffEntity&
Ostap::WEffEntity::add
( const bool   value  , 
  const double weight )
{
  if ( !weight || !std::isfinite ( weight ) ) { return *this ; }
  //
  if ( value ) { m_accepted.add ( weight ) ; }
  else         { m_rejected.add ( weight ) ; }
  //
  return *this ;
}
// ============================================================================
// update the counter 
// ============================================================================
Ostap::WEffEntity&
Ostap::WEffEntity::add
( const Ostap::WEffEntity& right  )
{
  m_accepted += right.m_accepted ;
  m_rejected += right.m_rejected ;
  return *this ;
}
// ============================================================================
// update the counter 
// ============================================================================
Ostap::WEffEntity&
Ostap::WEffEntity::add
( const Ostap::EffEntity& right  )
{
  const Ostap::EffEntity::size_type accepted = right.accepted () ;
  const Ostap::EffEntity::size_type rejected = right.rejected () ;
  //
  if ( accepted ) { m_accepted += Counter ( accepted , 1.0 , 0.0 , 1.0 , 1.0 ) ; }
  if ( rejected ) { m_rejected += Counter ( rejected , 1.0 , 0.0 , 1.0 , 1.0 ) ; } 
  //
  return *this ;
}
// ============================================================================
/* Is it ok ?
 *  - counter is not empty
 *  - <code>accepted.ok()</code>
 *  - <code>rejected.ok()</code>
 *  - \f$ 0 \le \sum w_{accepted}\f$
 *  - \f$ 0 \le \sum w_{rejected}\f$
 *  - \f$ 0 <   \sum w_{accepted}+\sum w_{rejected}\f$     
 */
// ============================================================================
bool Ostap::WEffEntity::ok () const
{
  if ( empty() || !m_accepted.ok() || !m_rejected.ok() ) { return false ; }
  //
  const double asum = m_accepted.sum () ;
  const double rsum = m_rejected.sum () ;
  //
  return 0 <= asum && 0 <= rsum && 0 < ( asum + rsum ) ;
}
// ============================================================================

// ============================================================================
//                                                                      The END
// ============================================================================
