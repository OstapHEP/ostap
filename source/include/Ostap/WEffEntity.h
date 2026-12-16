// ============================================================================
#ifndef OSTAP_WEFFENTITY_H
#define OSTAP_WEFFENTITY_H 1
// ============================================================================
// Include files
// ============================================================================
// STD & STL
// ============================================================================
#include <utility>
#include <iosfwd>
#include <cstdint>
// ============================================================================
// Ostap
// ============================================================================
#include "Ostap/Statistic.h"
#include "Ostap/StatEntity.h"
#include "Ostap/EffEntity.h"
#include "Ostap/ValueWithError.h"
// ============================================================================
namespace Ostap
{
  // ========================================================================
  /** @class WEffEntity Ostap/WEffEntity.h
   *  Trivial weighted efficiency counter 
   */
  class WEffEntity : public Ostap::Math::WStatistic 
  {
  public:
    // ======================================================================
    /// accumulator of weights 
    typedef  Ostap::StatEntity  Counter   ;
   /// the  content type: Number of entries  
    typedef  Counter::size_type size_type ;
     // ======================================================================
  public:
    // ======================================================================
    /** constructor
     *  @param accepted number of accepted events 
     *  @param rejected number of rejected events 
     */
    WEffEntity
    ( const size_type accepted ,
	    const size_type rejected = 0 ) ;
    // ======================================================================
    /** constructor
     *  @param accepted number of accepted events 
     *  @param rejected number of rejected events 
     */
    WEffEntity
    ( const double accepted = 0 ,
	    const double rejected = 0 ) ;
    // ======================================================================
    /** constructor
     *  @param accepted number of accepted events 
     *  @param rejected number of rejected events 
     */
    WEffEntity
    ( const Counter& accepted ,
	    const Counter& rejected = Counter() ) ;
    // ======================================================================
  public: // the basic accessors 
    // ======================================================================
    /// sum of weights for accepted events 
    inline double accepted    () const { return m_accepted.sum () ; }
    /// sum of weights for rejected events 
    inline double rejected    () const { return m_rejected.sum () ; }
    /// weights for accepted events
    inline const Counter& accepted_counter () const { return m_accepted ; }
    /// weights for rejected events
    inline const Counter& rejected_counter () const { return m_rejected ; }
    /// total sum of weights: accepted + rejected 
    inline double total       () const { return m_accepted.sum () + m_rejected.sum () ; }   
    /// total number of events:
    inline size_type nEntries () const { return m_accepted.nEntries () + m_rejected.nEntries () ; }   
    // ======================================================================
    /// empty counter? No entries 
    inline bool      empty    () const 
    { return m_accepted.empty () && m_rejected.empty () ; }
    // ======================================================================
  public: // the main method 
    // ======================================================================
    /** convert counter to binomial efficiency
     *  - evaluate the binomial efficiency for Bernulli scheme    
     *  @see Ostap::Math::ValueWithError 
     *  @see Ostap::Math::binomEff 
     *  @see Ostap::EffEntity::binomEff 
     */
    inline Ostap::Math::ValueWithError efficiency () const
    { return binomEff () ; }
    // ======================================================================
    /** convert counter to binomial efficiency
     *  - evaluate the binomial efficiency for Bernulli scheme    
     *  @see Ostap::Math::ValueWithError 
     *  @see Ostap::Math::binomEff 
     */
    Ostap::Math::ValueWithError binomEff         () const ;
    // ======================================================================
  public:
    // ======================================================================
    /// update the counter 
    inline WEffEntity& add
    ( const bool   value      , 
      const double weight = 1 )
    {
      if ( value ) { m_accepted.add ( weight ) ; }
      else         { m_rejected.add ( weight ) ; }
      return *this ;
    }
    /// update the counter 
    inline WEffEntity& add ( const WEffEntity& right  )
    {
      m_accepted += right.m_accepted ;
      m_rejected += right.m_rejected ;
      return *this ;
    }
    // ======================================================================
    /// update the counter 
    inline WEffEntity& operator+= ( const bool        value ) { return add ( value ) ; }
    /// update the counter 
    inline WEffEntity& operator+= ( const WEffEntity& value ) { return add ( value ) ; }
    // ======================================================================   
  public: // Statistics interface
    // ======================================================================
    /// add new value to the counter
    void update 
    ( const double x          , 
      const double weight = 1 ) override { add ( 0 != x , weight ) ; }
    /// reset  the context
    void reset  () override ;
    // ======================================================================  
  private :
    // ======================================================================
    /// weights for accepted events 
    Counter m_accepted {} ; // weights for accepted events 
    /// weights for rejected events 
    Counter m_rejected {} ; // weights for rejected events 
    // ======================================================================
  }; //                                     The end of class Ostap::WEffEntity
  // ========================================================================
  /// add two counters 
  inline WEffEntity operator+( const WEffEntity& a , const WEffEntity& b )
  { WEffEntity c{ a } ; c+= b ; return c ; }
  // ========================================================================
  /// add two counters 
  inline WEffEntity operator+( const WEffEntity& a , const bool       b )
  { WEffEntity c { a } ; c+= b ; return c ; }
  // ========================================================================
  /// add two counters 
  inline WEffEntity operator+( const bool       b , const WEffEntity& a ) 
  { WEffEntity c { a } ; c+= b ; return c ; }
  // ========================================================================
} //                                               The end of namespace Ostap 
// ==========================================================================
//                                                                    The END 
// ==========================================================================
#endif // OSTAP_WEFFENTITY_H
// ==========================================================================
