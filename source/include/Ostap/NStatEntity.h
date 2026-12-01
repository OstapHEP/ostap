// $Id$ 
// ============================================================================
#ifndef OSTAP_NSTATENTITY_H 
#define OSTAP_NSTATENTITY_H 1
// ============================================================================
// Include files
// ============================================================================
// Ostap
// ============================================================================
#include "Ostap/StatEntity.h"
// ============================================================================
namespace Ostap
{
  // ========================================================================
  /** @class NStatEntity Ostap/NStatEntity.h
   *  A good and efficient approximation to the running
   *  statistic for last N-events.Actually statiustic is calcualetd for 
   *  last n-events, where   N<= n < 2*N.
   *  Implemeneted as two sliding counters, each of them is reset 
   *  for every 2*N events.
   *  Something similar I've written long time ago for Velo.
   *  It can be useful for e.g. "current rate" counters 
   *  @see Ostap::StatEntity 
   *  Coplied from LHCbMath 
   *  @author Vanya Belyaev Ivan.Belyaev@itep.ru
   *  @date   2015-04-03
   */
  class NStatEntity : public Ostap::Math::Statistic
  {
    // ======================================================================
 public:
    // ======================================================================
    /// actual size_type 
    typedef  Ostap::StatEntity::size_type size_type ;
    // ======================================================================
 public:
    // ======================================================================
    /// constructor with N-parameter  
    NStatEntity
    ( const std::size_t N = 1000 ) ;
    // ======================================================================
    /// constructor from two counters and sliding window
    NStatEntity
    ( const std::size_t   N    ,
      const StatEntity&   cnt1 ,
      const StatEntity&   cnt2 ) ;
    // ======================================================================
  public:
    // ======================================================================
    /// get N, such that statistic is calculated for n-events  N <= n < 2*N 
    inline std::size_t       N       () const { return m_N ; }
    // ======================================================================
  public: // conversion to the counter with longer history: N<= n < 2*N 
    // ======================================================================
    /// get the counter with longer history 
    inline const StatEntity& counter () const 
    { return m_cnt1.nEntries() > m_cnt2.nEntries() ? m_cnt1 : m_cnt2 ; }
    /// implicit cast to counters 
    inline operator const StatEntity&() const { return counter () ; }
    // ======================================================================
  public: // mimic regular counter interface, the basic quantities
    // ======================================================================
    /// number of entries (  N <= n < 2*N ) 
    inline size_type     nEntries      () const { return counter().nEntries     () ; }
    /// number of entries (  N <= n < 2*N ) 
    inline size_type     n             () const { return counter().nEntries     () ; }
    /// empty?
    inline bool          empty         () const { return counter().empty        () ; } 
    /// accumulated value
    inline double        sum           () const { return counter().sum          () ; }
    /// accumulated value**2
    inline  double       sum2          () const { return counter().sum2         () ; }
    /// mean value of counter
    inline double        mean          () const { return counter().mean         () ; }
    /// r.m.s of value
    inline double        rms           () const { return counter().rms          () ; }
    /// error in mean value of counter
    inline double        meanErr       () const { return counter().meanErr      () ; }
    /// minimal value
    inline double        min           () const { return counter().min          () ; }
    /// maximal value
    inline double        max           () const { return counter().max          () ; }
    // efficiency 
    inline double        efficiency    () const { return counter().efficiency   () ; }
    // efficiency error
    inline double        efficiencyErr () const { return counter().efficiencyErr() ; }
    // ======================================================================
  public: // increment and decrement 
    // ======================================================================
    /// pre-increment
    inline NStatEntity& operator++ ()    { return add (  1 ) ; }
    /// post-increment (actually udentical to pre-increment 
    inline NStatEntity& operator++ (int) { return add (  1 ) ; }
    /// pre-decrement
    inline NStatEntity& operator-- ()    { return add ( -1 ) ; }
    /// post-decrement (actually udentical to pre-decrement 
    inline NStatEntity& operator-- (int) { return add ( -1 ) ; }
    // ======================================================================
  public: // another form of increment/decrement 
    // ======================================================================
    /// another form of increment 
    inline NStatEntity& operator+= ( const double   f ) { return add (  f ) ; }
    /// another form of decrement 
    inline NStatEntity& operator-= ( const double   f ) { return add ( -f ) ; }
    // ======================================================================
  public:
    // ======================================================================
    /// printout  to std::ostream
    std::ostream& fillStream ( std::ostream& o ) const ;
    // =====================================================================
    /// conversion to string
    std::string toString() const ;
    // =====================================================================
    // all finite values ?
    bool isfinite () const ;
    // =====================================================================    
    // all OK ?
    bool ok       () const ;
    // =====================================================================    
  public: // the main method without decorations  
    // ======================================================================
    /// the main method without decorations  
    NStatEntity& add ( const double f ) ;
    // ======================================================================
  public:
    // ======================================================================
    /// Ostap::Math::Statistic
    void update ( const double value ) override { this->add ( value) ; } ;
    /// reset method 
    void reset  () override ;  
    // ======================================================================
  private:
    // ======================================================================
    /// the first  counter 
    StatEntity    m_cnt1 {} ;                          // the first  counter 
    /// the second counter 
    StatEntity    m_cnt2 {} ;                          // the second counter 
    /// the sliding window 
    std::size_t   m_N       ;                          // the sliding window 
    // ======================================================================
  };
  // ========================================================================
  /// printout operator to std::ostream
  inline std::ostream& operator<<
  ( std::ostream&      stream ,
    const NStatEntity& entity )
  { return entity.fillStream ( stream ) ; }
  // ========================================================================
  /// operator for addition of NStatEntity and a number
  inline NStatEntity operator+( NStatEntity        e , 
                                const double       v ) { return e.add ( v ) ; }
  /// operator for addition of NStatEntity and a number
  inline NStatEntity operator+( const double       v , 
                                const NStatEntity& e ) { return e + v       ; }
  /// operator for addition of NStatEntity and a number
  inline NStatEntity operator-( const NStatEntity& e , 
                                const double       v ) { return e + (-1*v)  ; }
  // ==========================================================================
  /// conversion to string 
  inline std::string to_string ( const NStatEntity& e ) { return e.toString() ;}
  // ==========================================================================
} //                                                     end of namespace Ostap 
// ============================================================================
//                                                                      The END 
// ============================================================================
#endif // OSTAP_NSTATENTITY_H
// ============================================================================
