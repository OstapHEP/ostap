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
     *  @param accepted accepted events 
     *  @param rejected rejected events 
     */
    WEffEntity
    ( const Counter& accepted = Counter () ,
      const Counter& rejected = Counter () ) ;
    // ======================================================================
    /** constructor
     *  @param accepted number of accepted events 
     *  @param rejected number of rejected events 
     */
    WEffEntity
    ( const size_type accepted     ,
      const size_type rejected = 0 ) ;
    // ======================================================================
    /// contructor from efficiency counter 
    WEffEntity ( const EffEntity& counter ) ;
    // ======================================================================
  public: // the basic accessors 
    // ======================================================================
    /// sum of weights for accepted events 
    inline double    accepted         () const { return m_accepted.sum () ; }
    /// sum of weights for rejected events 
    inline double    rejected         () const { return m_rejected.sum () ; }
    /// total number of events:
    inline size_type nEntries         () const { return m_accepted.nEntries () + m_rejected.nEntries () ; }   
    /// total sum of weights: accepted + rejected 
    inline double    total            () const { return m_accepted.sum () + m_rejected.sum () ; }   
    /// empty counter? No entries 
    inline bool      empty    () const 
    { return m_accepted.empty () && m_rejected.empty () ; }
    // ======================================================================
  public: // as counters 
    // ======================================================================
    /// weights for accepted events
    inline const Counter&       accepted_counter () const { return m_accepted ; }
    /// weights for rejected events
    inline const Counter&       rejected_counter () const { return m_rejected ; }
    // ======================================================================
  public: // as sums
    // ======================================================================
    /// sum of accepted weights with error 
    Ostap::Math::ValueWithError accepted_sum     () const ;
    /// sum of rejected weights with error 
    Ostap::Math::ValueWithError rejected_sum     () const ;
    /// total sum of weights with error 
    Ostap::Math::ValueWithError total_sum        () const ;
    // ======================================================================
  public: // the main method 
    // ======================================================================
    /** Get the efficiency as
     *  \f[ \epsilon = \left ( 1 + \frac{\sum w_{accepted}}{\sum w_{rejected} }\right)^{-1} \f]
     *  @see Ostap::Math::ValueWithError 
     *  @see Ostap::Math::exclusiveEff
     */
    Ostap::Math::ValueWithError efficiency () const ;
    // ======================================================================
  public:
    // ======================================================================
    /** update the counter
     *  @attention zero or invalid weights are ignored
     */
    WEffEntity& add
    ( const bool   value      , 
      const double weight = 1 ) ;
    // ======================================================================
    /// update the counter 
    WEffEntity& add ( const WEffEntity& right ) ;
    // ======================================================================
    /// update the counter 
    WEffEntity& add ( const  EffEntity& right ) ;
    // ======================================================================
  public :
    // ======================================================================
    /// update the counter 
    inline WEffEntity& operator+= ( const bool        value ) { return add ( value ) ; }
    /// update the counter 
    inline WEffEntity& operator+= ( const WEffEntity& value ) { return add ( value ) ; }
    /// update the counter 
    inline WEffEntity& operator+= ( const  EffEntity& value ) { return add ( value ) ; }
    // ======================================================================   
  public: // WStatistics interface
    // ======================================================================
    /// add new value to the counter
    void update 
    ( const double x          , 
      const double weight = 1 ) override { add ( 0 != x , weight ) ; }
    /// reset  the counter 
    void reset  () override ;
    // ======================================================================  
  public : 
    // ======================================================================
    /** Is it ok ?
     *  - counter is not empty
     *  - <code>accepted.ok()</code>
     *  - <code>rejected.ok()</code>
     *  - \f$ 0 \le \sum w_{accepted}\f$
     *  - \f$ 0 \le \sum w_{rejected}\f$
     *  - \f$ 0 <   \sum w_{accepted}+\sum w_{rejected}\f$     
     */
    bool ok () const ;
    // ======================================================================
  public:
    // ======================================================================
    /// swap two counters
    void swap ( WEffEntity& right ) ;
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
  { WEffEntity c { a } ; c += b ; return c ; }
  // ========================================================================
  /// add two counters 
  inline WEffEntity operator+( const WEffEntity& a , const bool       b )
  { WEffEntity c { a } ; c += b ; return c ; }
  // ========================================================================
  /// add two counters 
  inline WEffEntity operator+( const bool       b , const WEffEntity& a ) 
  { WEffEntity c { a } ; c += b ; return c ; }
  // ========================================================================
  /// add two counters 
  inline WEffEntity operator+( const WEffEntity& a , const  EffEntity& b )
  { WEffEntity c { a } ; c += b ; return c ; }
  // ========================================================================
  /// add two counters 
  inline WEffEntity operator+( const  EffEntity& b , const WEffEntity& a )
  { WEffEntity c { a } ; c += b ; return c ; }
  // ========================================================================
  /// swap two counters 
  inline void swap ( WEffEntity&  a , WEffEntity&  b  ) { a.swap ( b ) ; }
  // ========================================================================
} //                                               The end of namespace Ostap 
// ==========================================================================
//                                                                    The END 
// ==========================================================================
#endif // OSTAP_WEFFENTITY_H
// ==========================================================================
