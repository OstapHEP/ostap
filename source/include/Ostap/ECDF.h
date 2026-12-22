// ============================================================================
#ifndef OSTAP_ECDF_H 
#define OSTAP_ECDF_H 1
// ============================================================================
// Include files
// ============================================================================
// STD& STD
// ============================================================================
#include <type_traits>
#include <algorithm>
#include <numeric>
#include <vector>
#include <complex>
// ============================================================================
// Ostap
// ============================================================================
#include "Ostap/ValueWithError.h"
#include "Ostap/Statistic.h"
#include "Ostap/StatEntity.h"
#include "Ostap/WStatEntity.h"
#include "Ostap/WeightedEntry.h"
#include "Ostap/Moments.h"
#include "Ostap/QuantileTypes.h"
#include "Ostap/IsContainerOf.h"
// ============================================================================
// Forward declarations 
// ============================================================================
class TH1 ; // ROOT 
// ============================================================================
namespace Ostap
{
  // ==========================================================================
  namespace Math
  {
    // ========================================================================
    class  ECDF ;
    class WECDF ;    
    // ========================================================================
    /** @class ECDF Ostap/ECDF.h
     *  Empirical cumulative distribution function 
     *  @author Vanya Belyaev
     *  @date   2023-09-17
     */
    class ECDF : public Statistic 
    {
    public: 
      // ======================================================================
      /// the actual type of data 
      typedef std::vector<double>           Data     ;
      /// iterator type
      typedef Data::const_iterator          iterator ;
      /// actual type of ranks  
      typedef Data::size_type               Rank    ;
      /// the actual type of ranks 
      typedef std::vector<Rank>             Ranks   ;
      // ======================================================================
    public: 
      // ======================================================================
      /** Constructor from  data
       *  data must be non-empty!
       */ 
      ECDF
      ( const Data&  data                  ,
        const bool   complementary = false ) ;
      // =======================================================================
      /** Constructor from data
       *  data must be non-empty!
       */ 
      template <class ITERATOR,
                typename value_type = typename std::iterator_traits<ITERATOR>::value_type,
                typename std::enable_if<std::is_convertible<value_type,double>::value,bool>::type = true >
      ECDF
      ( ITERATOR   begin                 ,
        ITERATOR   end                   ,
        const bool complementary = false ) 
        : m_data          ( begin , end   )
        , m_complementary ( complementary )
        , m_counter       () 
      {
        /// (1) adjust the content 
        this -> cleanup () ;
        /// (2) sort it 
        std::sort ( m_data.begin () , m_data.end () ) ;
        /// (3) update counters 
        for ( auto v : m_data ) { m_counter.add ( v ) ; }
      }
      /// constructor to create complementary/ordinary ECDF
      ECDF
      ( const ECDF&  right         ,
        const bool   complementary ) ;
      /// copy constructor
      ECDF ( const ECDF&  right ) = default ;
      /// move constructor 
      ECDF (       ECDF&& right ) = default ;
      /// create EMPTY ECDF 
      ECDF ( const bool complementary = false ) ;
      // ======================================================================
    public: 
      // ======================================================================
      /// copy assignement 
      ECDF& operator=( const ECDF&  right ) = default ;
      /// move assignement 
      ECDF& operator=(       ECDF&& right ) = default ;
      // ======================================================================
    public: // the main method 
      // ======================================================================
      /// the main method 
      double        evaluate   ( const double x ) const ;
      /// the main method 
      inline double operator() ( const double x ) const
      { return evaluate ( x ) ; }
      // ======================================================================
      /** get the value with binomial estimate for uncertainty
       *  @see Ostap::Math::binomEff 
       */ 
      Ostap::Math::ValueWithError estimate ( const double x ) const ; 
      // ======================================================================
    public:
      // ======================================================================
      /// add a value to data container  
      ECDF& add ( const double value  ) ;
      /// add more values to data constainer 
      ECDF& add ( const Data&  values ) ; 
      /// add more values to data container 
      ECDF& add ( const ECDF&  values ) ;
      /// add a bunch of values 
      template <class ITERATOR,
                typename value_type = typename std::iterator_traits<ITERATOR>::value_type,
                typename std::enable_if<std::is_convertible<value_type,double>::value,bool>::type = true >
      ECDF& add
      ( ITERATOR begin ,
        ITERATOR end   )
      {
        /// copy input data into temporary container 
        Data tmp ( begin, end ) ;
        /// move bad elements to the end of the sequence 
        Data::iterator remove = this -> remove_bad ( tmp.begin() , tmp.end() ) ;
        /// .. and erase them!
        tmp.erase ( remove , tmp.end() ) ;
        /// sort input data 
        std::sort ( tmp.begin () , tmp.end () ) ;
        /// add sorted input 
        return this -> add_sorted ( tmp.begin() , tmp.end () ) ;
      }
      // ======================================================================
      /// add container of values 
      template < class CONTAINER ,
                 std::enable_if_t < Ostap::is_container_of_v < CONTAINER , double > , bool > = true >
      ECDF& add
      ( const CONTAINER& container )
      { return this -> add ( container.begin () , container.end () ) ; }                      
      // ======================================================================
    public:
      // ======================================================================
      /// Ostap::Math::Statistic::update
      void update ( const double x ) override { this -> add  ( x ) ; }
      /// Reset
      void reset  () override { m_data.clear() ; m_counter.reset() ; }
      // ======================================================================
    protected :
      // ======================================================================
      /// add a bunch of sorted values 
      template <class ITERATOR,
                typename value_type = typename std::iterator_traits<ITERATOR>::value_type,
                typename std::enable_if<std::is_convertible<value_type,double>::value,bool>::type = true >
      ECDF& add_sorted 
      ( ITERATOR begin ,
        ITERATOR end   )
      {
        const std::size_t d = std::distance ( begin , end ) ;
        /// nothing to add ?
        if ( !d  ) { return  *this  ; } // nothing to add 
        /// prepare the output 
        Data tmp  ( d + m_data.size () )  ;
        /// merge two sorted containers 
        std::merge ( begin           ,                     
                     end             ,
                     m_data.begin () ,
                     m_data.end   () ,                     
                     tmp.begin    () ) ;
        /// swap the merged result  with own data 
        std::swap ( m_data , tmp ) ;
        /// (1) remove bad entries (if needed) 
        this -> cleanup () ;
        /// (2) update counter
        for ( ITERATOR v = begin ; end != v ; ++v) { m_counter.add ( *v ) ; }
        return *this ; 
      }
      // ======================================================================
    public :
      // ======================================================================
      inline ECDF& __iadd__ ( const double      x ) { return add ( x ) ; }
      inline ECDF& __iadd__ ( const ECDF&       x ) { return add ( x ) ; }
      inline ECDF& __iadd__ ( const ECDF::Data& x ) { return add ( x ) ; }
      ECDF         __add__  ( const double      x ) const ;      
      ECDF         __add__  ( const ECDF&       x ) const ;      
      ECDF         __add__  ( const ECDF::Data& x ) const ;      
      // ======================================================================
    public :
      // ======================================================================
      inline ECDF& operator+= ( const double      x ) { return add ( x ) ; }
      inline ECDF& operator+= ( const ECDF&       x ) { return add ( x ) ; }      
      inline ECDF& operator+= ( const ECDF::Data& x ) { return add ( x ) ; }
      // ======================================================================
    public:
      // ======================================================================
      /// ok ?
      inline bool            ok            () const
      { return !m_data.empty() && m_data.size() == m_counter.nEntries () ; }
      /// empty?
      inline bool            empty         () const { return m_data.empty () ; } 
      /// data size 
      inline Data::size_type N             () const { return m_data.size  () ; } 
      /// data size 
      inline Data::size_type size          () const { return m_data.size  () ; }
      /// number of effective entries
      inline Data::size_type nEff          () const { return m_data.size  () ; }      
      // ======================================================================
      /// access to data
      inline const Data&     data          () const { return m_data         ; }
      // access to data 
      inline double          data   ( const unsigned int index ) const
      { return index < m_data.size() ?  m_data [ index ] : xmax () ; }
      // ======================================================================
      /// complementary?
      inline bool            complementary () const { return m_complementary ; }
      /// minimal x-value
      inline double          xmin          () const { return m_counter.min  () ; } 
      /// maximal x-value
      inline double          xmax          () const { return m_counter.max  () ; } 
      // ======================================================================
      /// get the abscissa value with the given index 
      inline double operator[] ( const unsigned int index ) const
      { return index < m_data.size() ? m_data[index] : xmax ()  ; }
      // ======================================================================
      // get the value of F_k
      inline double Fk ( const unsigned int k ) const
      {
        const Data::size_type n = m_data.size() ;
        return 0 == k ? 0.0 : n <= k ? 1.0 : k * 1.0 / n  ;
      }
      // ======================================================================
      /// expose the data: begin iterator 
      inline iterator begin () const { return m_data.begin () ; }
      /// expose the data: end-iterator 
      inline iterator end   () const { return m_data.end   () ; }      
      // ======================================================================
    public:
      // ======================================================================
      /// low_edge <= xmin 
      double low_edge       () const ; 
      ///  xmax < high_edge 
      double high_edge      () const ; 
      // ======================================================================      
    public:
      // ======================================================================
      /** assuming that x comes from the same distribution 
       *  return transformed value  \f$ g = f(x) \f$, such that 
       *  \f$ g \f$  has Gaussian distribution 
       */
      double gauss   ( const double x ) const ;
      // =======================================================================
      /** assuming that x comes from the same distribution 
       *  return transformed value  \f$ u = f(x) \f$, such that 
       *  \f$ u \f$  has uniform distribution for \f$ 0 \le  u \le 1 \f$ 
       */
      double uniform ( const double x ) const ;
      // ======================================================================
    public: // Quantiles 
      // ======================================================================
      /** get p-quantile of distribution: \f$ 1 \le p \le1  \f$
       *  @see scipy.stats.mstats
       *
       *  Typical values for alphap, betap are:
       * 
       * - (0,1) : p(k) = k/n : linear interpolation of cdf (R type 4)
       * - (.5,.5) : p(k) = (k - 1/2.)/n : piecewise linear function (R type 5)
       * - (0,0) : p(k) = k/(n+1) : (R type 6)
       * - (1,1) : p(k) = (k-1)/(n-1): p(k) = mode[F(x[k])]. (R type 7, R default)
       * - (1/3,1/3): p(k) = (k-1/3)/(n+1/3): Then p(k) ~ median[F(x[k])].
       *   The resulting quantile estimates are approximately median-unbiased 
       *   regardless of the distribution of x. (R type 8)
       * - (3/8,3/8): p(k) = (k-3/8)/(n+1/4): Blom.
       *   The resulting quantile estimates are approximately 
       *   unbiased if x is normally distributed (R type 9)
       * - 0(.4,.4) : approximately quantile unbiased (Cunnane)
       * - (.35,.35): APL, used with PWM
       *
       *  @param p      (INPUT) quantile
       *  @param alphap (INPUT) parameter alphap \f$ 0 \le\alpha_p \le 1 \f$ 
       *  @param abetap (INPUT) parameter betap \f$ 0 \le\beta_p \le 1 \f$ 
       */    
      double quantile
      ( const double                                p  ,
        const Ostap::QuantileTypes::ABQuantileType& ab ) const ;
      // ======================================================================
      /** Get Harrel-Davis estimator for quantile function
       *  @param p  (INPUT) quantile 
       *  @return Harrel-Davis quantile estimator
       *  @see https://doi.org/10.1093/biomet/69.3.635
       *  @see F.E. Harrel and C.E.Davis,  "A new distribution-free quantile estimator",
       *       Biometrika 63.9 (Dec 1982), pp. 635-640
       *  @attention It could be rather CPU expensive 
       */
      double quantile
      ( const double                                     p    , 
        const Ostap::QuantileTypes::HarrellDavisType& /* t */ ) const ;
      // ======================================================================
      /** get p-quantile using Hyndman-Fan estimator 
       *  @see https://arxiv.org/abs/2304.07265
       *  @see Andrey Akinshin, "Weighted quantile estimators", arXiv:2304.07265     
       */
      double quantile
      ( const double                               p      ,
        const Ostap::QuantileTypes::HyndmanFanType t =
        Ostap::QuantileTypes::HyndmanFanType::Eight ) const ;
      // ======================================================================
    public : // Quantiles 
      // ======================================================================
      /** get quantiles of distribution: \f$ 1 \le p \le1  \f$
       *  @see scipy.stats.mstats
       *
       *  Typical values for alphap, betap are:
       * 
       * - (0,1) : p(k) = k/n : linear interpolation of cdf (R type 4)
       * - (.5,.5) : p(k) = (k - 1/2.)/n : piecewise linear function (R type 5)
       * - (0,0) : p(k) = k/(n+1) : (R type 6)
       * - (1,1) : p(k) = (k-1)/(n-1): p(k) = mode[F(x[k])]. (R type 7, R default)
       * - (1/3,1/3): p(k) = (k-1/3)/(n+1/3): Then p(k) ~ median[F(x[k])].
       *   The resulting quantile estimates are approximately median-unbiased 
       *   regardless of the distribution of x. (R type 8)
       * - (3/8,3/8): p(k) = (k-3/8)/(n+1/4): Blom.
       *   The resulting quantile estimates are approximately 
       *   unbiased if x is normally distributed (R type 9)
       * - 0(.4,.4) : approximately quantile unbiased (Cunnane)
       * - (.35,.35): APL, used with PWM
       *
       *  @param p      (INPUT) vectro of input quantile
       *  @param alphap (INPUT) parameter alphap \f$ 0 \le\alpha_p \le 1 \f$ 
       *  @param abetap (INPUT) parameter betap \f$ 0 \le\beta_p \le 1 \f$ 
       */    
      std::vector<double>
      quantiles 
      ( const std::vector<double>&                  p  ,
        const Ostap::QuantileTypes::ABQuantileType& ab ) const ;
      // ======================================================================
      /** Use Harrel-Davis estimator for quantile function
       *  @param p  (INPUT) vector of input probabilities quantile 
       *  @return Harrel-Davis quantile estimator
       *  @see https://doi.org/10.1093/biomet/69.3.635
       *  @see F.E. Harrel and C.E.Davis,  "A new distribution-free quantile estimator",
       *       Biometrika 63.9 (Dec 1982), pp. 635-640
       *  @attention It could be rather CPU expensive 
       */
      std::vector<double>
      quantiles
      ( const std::vector<double>&                  p  ,
        const Ostap::QuantileTypes::HarrellDavisType& /* t */ ) const ;
      // ======================================================================
      /** get p-quantile using Hyndman-Fan estimator 
       *  @see https://arxiv.org/abs/2304.07265
       *  @see Andrey Akinshin, "Weighted quantile estimators", arXiv:2304.07265     
       */
      std::vector<double>
      quantiles
      ( const std::vector<double>&                 p  ,
        const Ostap::QuantileTypes::HyndmanFanType t =
        Ostap::QuantileTypes::HyndmanFanType::Eight ) const ;
      // ======================================================================
    public: // Equidistant quantile grid             
      // =====================================================================
      /** get the equidistant quantiles     
       *  @see Ostap::ECDF::quantile 
       *  @see scipy.stats.mstats
       *
       *  Typical values for alphap, betap are:
       * 
       * - (0,1) : p(k) = k/n : linear interpolation of cdf (R type 4)
       * - (.5,.5) : p(k) = (k - 1/2.)/n : piecewise linear function (R type 5)
       * - (0,0) : p(k) = k/(n+1) : (R type 6)
       * - (1,1) : p(k) = (k-1)/(n-1): p(k) = mode[F(x[k])]. (R type 7, R default)
       * - (1/3,1/3): p(k) = (k-1/3)/(n+1/3): Then p(k) ~ median[F(x[k])].
       *   The resulting quantile estimates are approximately median-unbiased 
       *   regardless of the distribution of x. (R type 8)
       * - (3/8,3/8): p(k) = (k-3/8)/(n+1/4): Blom.
       *   The resulting quantile estimates are approximately 
       *   unbiased if x is normally distributed (R type 9)
       * - 0(.4,.4) : approximately quantile unbiased (Cunnane)
       * - (.35,.35): APL, used with PWM
       *
       */
      template <unsigned short N>
      inline std::array<double,N+2>
      quantiles_
      ( const Ostap::QuantileTypes::ABQuantileType& ab ) const 
      {
        std::array<double,N+2> result {} ;
        result.front() = this -> low_edge  () ;
        result.back () = this -> high_edge () ; 
        //
        for ( std::size_t i = 1 ; i <= N ; ++ i )
        { result [ i ] = this->quantile ( i * 1.0 / ( N + 1 ) , ab ) ; }
        //
        return result ;        
      }        
      // ======================================================================
      /** get the equidistant quantiles       
       *  @see Ostap::ECDF::quantile 
       *  @see https://doi.org/10.1093/biomet/69.3.635
       *  @see F.E. Harrel and C.E.Davis,  "A new distribution-free quantile estimator",
       *       Biometrika 63.9 (Dec 1982), pp. 635-640
       *  @attention It could be rather CPU expensive 
       */
      template <unsigned short N>
      inline std::array<double,N+2>
      quantiles_
      ( const Ostap::QuantileTypes::HarrellDavisType&  t ) const 
      {
        std::array<double,N+2> result {} ;
        result.front() = this -> low_edge  () ;
        result.back () = this -> high_edge () ; 
        //
        for ( std::size_t i = 1 ; i <= N ; ++ i )
        { result [ i ] = this->quantile ( i * 1.0 / ( N + 1 ) , t ) ; }
        //
        return result ;        
      }        
      // ======================================================================
      /** get the equidistant quantiles       
       *  @see Ostap::ECDF::quantile 
       *  @see https://arxiv.org/abs/2304.07265
       *  @see Andrey Akinshin, "Weighted quantile estimators", arXiv:2304.07265     
       */
      template <unsigned short N>
      inline std::array<double,N+2>
      quantiles_
      ( const Ostap::QuantileTypes::HyndmanFanType t =
        Ostap::QuantileTypes::HyndmanFanType::Eight ) const 
      {
        std::array<double,N+2> result {} ;
        result.front() = this -> low_edge  () ;
        result.back () = this -> high_edge () ; 
        //
        for ( std::size_t i = 1 ; i <= N ; ++ i )
        { result [ i ] = this->quantile ( i * 1.0 / ( N + 1 ) , t ) ; }
        //
        return result ;        
      }        
      // ======================================================================      
    public:
      //=======================================================================
      /// get simple statistics 
      const Ostap::StatEntity& counter   () const { return m_counter             ; }
      /// mean x 
      inline double            mean      () const { return m_counter.mean     () ; }
      /// rms  x 
      inline double            rms       () const { return m_counter.rms      () ; }
      /// variance  x 
      inline double            variance  () const { return m_counter.variance () ; }
      // ======================================================================
      /** statistics (as statistics)
       * @param stat (UPDATE) input statistic object
       * @return updated statistics object
       */
      Ostap::Math::Statistic& 
      statistics
      ( Ostap::Math::Statistic& stat ) ;
      // ======================================================================
      /// get the moments 
      template <unsigned short K>
      Ostap::Math::Moment_<K> moment_ () const
      {
        Ostap::Math::Moment_<K> m{} ;
        for ( auto value : m_data ) { m.add ( value ) ; }
        return m ;
      } 
      // ======================================================================
    public:
      //=======================================================================
      /// project data content into 1D histogram
      void project ( TH1& histo ) const ;
      // ======================================================================
    public:
      //=======================================================================
      /** number of elements that are less or equal to x
       *  "rank of x" in the ordered sample
       */
      inline Data::size_type rank ( const double x ) const
      { return std::upper_bound ( m_data.begin () , m_data.end () , x ) - m_data.begin() ; }
      // ======================================================================
      /// get ranks for all elements from another sample 
      Ranks ranks ( const ECDF& sample ) const ;
      // ======================================================================
    public:
      // ======================================================================
      /// merge two ECDF into single one
      ECDF merge ( const ECDF& right ) const ;
      // ======================================================================
      /// swap two objects 
      void swap  ( ECDF& right ) ;
      // ======================================================================
    public:  // evaluate empitical characteristic function
      // ======================================================================
      /// evaluate empirical characteristic function
      std::complex<double> ecf  ( const double t ) const ;  
      // ======================================================================
    private :
      // ======================================================================
      /// "remove" (in STL sense) non-finite elements from the sequence
      inline Data::iterator remove_bad
      ( Data::iterator begin ,
        Data::iterator end   )
      { return std::remove_if ( begin ,
                                end   ,
                                [] ( const double x ) -> bool
                                { return !std::isfinite ( x ) ; } ) ; } 
      // ======================================================================            
      /// Remove elements <code>!std::isfinite</code>
      ECDF& cleanup () ; // Remove elements <code>!std::isfinite</code>
      // ======================================================================
    private:
      // ======================================================================
      /// container of sorted data 
      Data              m_data          {       } ; // container of sorted data
      /// complementary CDF?
      bool              m_complementary { false } ; // complementary CDF ?
      /// counter to keep some statistics 
      Ostap::StatEntity m_counter       {} ;
      // ======================================================================
    }; //                                The end of the class Ostap::Math::ECDF
    // ========================================================================
    /// swap two objects 
    inline void swap
    ( ECDF& left ,
      ECDF& right )
    { left.swap ( right ) ; }
    /// add two ECDFs
    inline ECDF
    operator+
    ( const ECDF& a ,
      const ECDF& b ) { return a.merge ( b ) ; }
    // ========================================================================
    /** @class WECDF Ostap/ECDF.h
     *  Empirical cumulative distribution function for weighted data 
     *  @author Vanya Belyaev
     *  @date   2024-11-28
     */
    class WECDF : public WStatistic
    {
    public: 
      // ======================================================================
      /// The actual type of entry: (y,w)
      typedef WeightedEntry               Entry    ;
      /// the actual type of data
      typedef std::vector<Entry>          Data     ;
      /// iterator type
      typedef Data::const_iterator        iterator ;
      /// The actual type of rank
      typedef double                      Rank     ;
      /// the actual type of ranks 
      typedef std::vector<Rank>           Ranks    ; 
      // ========================================================================
      /** @enum RankMode
       *  Weighted rank definition for ties (duplicate abscissa values).
       *
       *  For a sorted weighted sample \f$\{(y_k, w_k)\}_{k=1}^{n}\f$ with weights
       *  \f$w_k > 0\f$ and total weight \f$W = \sum_{k=1}^{n} w_k\f$, define for any
       *  query point \f$x\f$:
       *  - \f$W_{<}(x)  = \sum_{y_k <  x} w_k\f$ (strictly less than \f$x\f$),
       *  - \f$W_{=}(x)  = \sum_{y_k == x} w_k\f$ (tied block at \f$x\f$),
       *  - \f$W_{\le}(x) = W_{<}(x) + W_{=}(x)\f$.
       *
       *    Modes:
       *  - @c Upper (default): \f$R_{\le}(x) = W_{<}(x) + W_{=}(x)\f$.
       *    Matches weighted @c std::upper_bound semantics (same convention as
       *    @c WECDF::evaluate). When all weights are equal (e.g. \f$w_k = 1\f$),
       *    matches unweighted @c ECDF::rank(x) identically.
       *  - @c Lower: \f$R_{<}(x) = W_{<}(x)\f$.
       *    Matches weighted @c std::lower_bound semantics (cumulative weight
       *    strictly before the tied block). Together with @c Upper, the tie-block
       *    weight is \f$R_{\le}(x) - R_{<}(x) = W_{=}(x)\f$.
       *  - @c Mid: \f$R_{\mathrm{mid}}(x) = W_{<}(x) + \tfrac{1}{2} W_{=}(x)\f$.
       *    Symmetric midrank across ties; scales linearly under \f$w_k \mapsto c w_k\f$
       *    (\f$c > 0\f$), so \f$R_{\mathrm{mid}}(x) / W\f$ is scale-invariant.
       *    @note Boundary behavior for @c ranks(sample, mode): points strictly below
       *    @c xmin() yield @c 0.0 in all modes; points above @c xmax() yield
       *    @c sumw() (total weight of the reference sample).
       */
      enum class RankMode { Upper , Lower , Mid } ;
      // ======================================================================
      /// ordering criteria - order by the first component/abscissas *ONLY*
      struct COMPARE
      {
        /// comparison criteria: compare abscissas *ONLY*  
        inline bool operator () ( const Entry& a , const Entry& b ) const
        { return a.data () < b.data () ; }
        /// comparison criteria: compare abscissas *ONLY*
        inline bool operator () ( const Entry& a , const double b ) const
        { return a.data () < b ; }
        /// comparison criteria: compare abscissas *ONLY 
        inline bool operator () ( const double a , const Entry& b ) const
        { return a < b.data () ; }
      } ;
      // ======================================================================
    public: 
      // ======================================================================
      /** Constructor from  data
       *  @param data          (INPUT) input data-array
       *  @param complementary (INPUT) compelementary WECDF ?
       */
      WECDF
      ( const Data&         data                  ,
        const bool          complementary = false ) ;
      // ======================================================================
      /** Constructor from  data
       *  @param data          (INPUT) input array of values 
       *  @param weights       (INPUT) input array of weight 
       *  @param weight        (INPUT) additional multiplicative weight 
       *  @param complementary (INPUT) compelementary WECDF ?
       */
      WECDF
      ( const ECDF::Data&   data                  ,
        const ECDF::Data&   weights               ,
        const double        weight        = 1     ,
        const bool          complementary = false ) ;
      // =======================================================================
      /** Constructor from  data
       *  @param data          (INPUT) input array of values 
       *  @param weight        (INPUT) common weight for all values 
       *  @param complementary (INPUT) compelementary WECDF ?
       */
      WECDF
      ( const ECDF::Data&   data                  ,
        const double        weight        = 1     ,
        const bool          complementary = false ) ;
      // =======================================================================
      /** Constructor from input ECDF of values
       *  @param data          (INPUT) input ECDF of values  
       *  @param weight        (INPUT) common weight for all values 
       *  @param complementary (INPUT) compelementary WECDF ?
       */      
      explicit WECDF
      ( const ECDF&         right                 ,
        const double        weight        = 1     ,
        const bool          complementary = false ) ;
      // ======================================================================
      /** Constructor from input WECDF
       *  @param data          (INPUT) input WECDF 
       *  @param weight        (INPUT) additional multiplicative weight 
       *  @param complementary (INPUT) compelementary WECDF ?
       */            
      WECDF
      ( const WECDF&        right                 ,
        const double        weight                ,
        const bool          complementary = false ) ;
      // ======================================================================
      /// create empty WECDF 
      WECDF ( const bool complementary = false ) ;
      // ======================================================================
      template <typename U>
      static constexpr bool is_valid_data_v = 
        std::is_same_v<std::decay_t<U>, ECDF>        ||
        std::is_same_v<std::decay_t<U>, WECDF>       ||
        std::is_same_v<std::decay_t<U>, ECDF::Data>  ||
        std::is_same_v<std::decay_t<U>, WECDF::Data>  ;      
      /// Variadic constructor with strict type constraints on T
      template <typename T,
                typename... Args,
                typename = std::enable_if_t<is_valid_data_v<T> >>
      explicit WECDF ( const T& data, const double weight, Args&&... args) 
        : WECDF ( std::forward<Args> ( args )... ) 
      {
        this -> add ( data , weight ) ;
      } ;
      // =======================================================================      
    public :
      // ======================================================================
      /// copy constructor
      WECDF ( const WECDF&  right ) = default ;
      /// move constructor 
      WECDF (       WECDF&& right ) = default ;
      // ======================================================================
    public:
      // ======================================================================
      /// copy assignement 
      WECDF& operator=( const WECDF&  right ) = default ;
      /// move assignement 
      WECDF& operator=(       WECDF&& right ) = default ;
      // ======================================================================
    public: // the main method 
      // ======================================================================
      /// the main method 
      double        evaluate   ( const double x ) const ;
      /// the main method 
      inline double operator() ( const double x ) const
      { return evaluate ( x ) ; }
      // ======================================================================
      /** get the value with estimate for uncertainty
       *  @see Ostap::Math::binomEff 
       */ 
      Ostap::Math::ValueWithError estimate ( const double x ) const ; 
      // ======================================================================
    public:
      // ======================================================================
      /// add a value to data container  
      inline WECDF&
      add
      ( const double value        ,
        const double weight = 1.0 )
      { return add ( Entry ( value , weight ) ) ; }
      /// add a value to data container  
      WECDF& add
      ( const Entry&       entry   ) ;
      /// add more values to data container
      WECDF& add
      ( const WECDF&       values  , 
        const double       weight  = 1.0 ) ;      
      /// add more values to data container       
      WECDF& add
      ( const ECDF&        values  , 
        const double       weight  = 1.0 ) ;
      /// add more values to data container       
      WECDF& add
      ( const ECDF::Data&  values  ,
        const double       weight  = 1.0 ) ;
      /// add more values to data container       
      WECDF& add
      ( const WECDF::Data& values  , 
        const double       weight  = 1.0 ) ;      
      /// add more values to data container 
      WECDF& add
      ( const ECDF::Data&  values  ,
        const ECDF::Data&  weights , 
        const double       weight  = 1.0 ) ;      
      // ======================================================================
    public:
      // ======================================================================
      /// Ostap::Math::WStatistic::update
      void update
      ( const double x     , 
        const double w = 1 ) override { this->add  ( x , w ) ; }
      /// Reset
      void reset  () override { m_data.clear() ; m_counter.reset () ; }
      // ======================================================================
    public:
      // ======================================================================
      inline WECDF& operator+= ( const double       x ) { return add ( x ) ; }
      inline WECDF& operator+= ( const Entry&       x ) { return add ( x ) ; }
      inline WECDF& operator+= ( const WECDF&       x ) { return add ( x ) ; }      
      inline WECDF& operator+= ( const WECDF::Data& x ) { return add ( x ) ; }      
      inline WECDF& operator+= ( const ECDF&        x ) { return add ( x ) ; }
      inline WECDF& operator+= ( const ECDF::Data&  x ) { return add ( x ) ; }
      // ======================================================================
    public: 
      // ======================================================================
      inline WECDF& __iadd__ ( const double       x ) { return add ( x ) ; }
      inline WECDF& __iadd__ ( const Entry&       x ) { return add ( x ) ; }
      inline WECDF& __iadd__ ( const WECDF&       x ) { return add ( x ) ; }
      inline WECDF& __iadd__ ( const WECDF::Data& x ) { return add ( x ) ; }
      inline WECDF& __iadd__ ( const ECDF&        x ) { return add ( x ) ; }
      inline WECDF& __iadd__ ( const ECDF::Data&  x ) { return add ( x ) ; }
      // ======================================================================      
      WECDF  __add__  ( const WECDF&  x ) const ;      
      WECDF  __add__  ( const  ECDF&  x ) const ;      
      // ======================================================================
    public:
      // ======================================================================
      /// ok ?
      inline bool            ok            () const
      { return !m_data.empty()
          && m_data.size () == m_counter.nEntries ()
          && 0 < m_counter.sumw () ; }      
      /// empty?
      inline bool            empty         () const { return m_data.empty    () ; } 
      /// data size 
      inline Data::size_type N             () const { return m_data.size     () ; } 
      /// data size 
      inline Data::size_type size          () const { return m_data.size     () ; }
      /// number of effective entries
      inline double          nEff          () const { return m_counter.nEff  () ;  }
      /// sum of all weights
      inline double          sumw          () const { return m_counter.sumw  () ; }      
      /// sum of all squared weights
      inline double          sumw2         () const { return m_counter.sumw2 () ; }      
      // ======================================================================      
      /// access to data
      inline const Data&     data          () const { return m_data         ; }
      // access to data 
      inline double data   ( const unsigned int index ) const
      { return index < m_data.size() ?  m_data [ index ].data   () : xmax ()   ; }
      // access to weight 
      inline double weight ( const unsigned int index ) const
      { return index < m_data.size() ?  m_data [ index ].weight () : 0.0       ; }      
      // ======================================================================
      /// complementary?
      inline bool            complementary () const { return m_complementary  ; }
      /// minimal x-value
      inline double          xmin          () const { return m_counter.min () ; } 
      /// maximal x-value
      inline double          xmax          () const { return m_counter.max () ; } 
      // ======================================================================
      /// get the entry with the given index 
      inline const Entry& operator[] ( const unsigned int index ) const
      {
        static const Entry s_empty { std::numeric_limits<double>::infinity()  , 0 } ;
        return
          m_data.empty()        ? s_empty :
          index < m_data.size() ? m_data [ index ] : m_data.back () ;
      }
      // ======================================================================      
      /// expose the data: begin iterator 
      inline iterator begin () const { return m_data.begin () ; }
      /// expose the data: end-iterator 
      inline iterator end   () const { return m_data.end   () ; }      
      // ======================================================================
    public:
      // ======================================================================
      /// low_edge <= xmin 
      double low_edge       () const ; 
      ///  xmax < high_edge 
      double high_edge      () const ; 
      // ======================================================================      
   public:
      //=======================================================================
      /// statistics (as Counter)
      const Ostap::WStatEntity& counter  () const { return m_counter ; } 
      /// mean x 
      inline double             mean     () const { return m_counter.mean     () ; }
      /// rms  x 
      inline double             rms      () const { return m_counter.rms      () ; }
      /// variance  x 
      inline double             variance () const { return m_counter.variance () ; }
      /** statistics (as statistics)
       * @param stat (UPDATE) input statistic object
       * @return updated statistics object
       */
      Ostap::Math::WStatistic& 
      statistics
      ( Ostap::Math::WStatistic& stat ) ;
      /// get the moments 
      template <unsigned short K>
      Ostap::Math::WMoment_<K> moment_ () const
      {
        Ostap::Math::WMoment_<K> m{} ;
        for ( const auto& value : m_data ) { m.add ( value.data() , value.weight () ) ; }
        return m ;
      } 
      // =======================================================================
    public: 
      // =======================================================================
      /** Get (weighted) Harrel-Davis estimator for quantiles 
       *  @param p  (INPUT) quantile 
       *  @retiurn Harrel-Davis quantile estimator
       *  @see https://doi.org/10.1093/biomet/69.3.635
       *  @see F.E. Harrel and C.E.Davis,  "A new distribution-free quantile estimator",
       *       Biometrika 63.9 (Dec 1982), pp. 635-640
       *  @attention It could be rather CPU expensive 
       */
      double quantile
      ( const double                                     p    , 
        const Ostap::QuantileTypes::HarrellDavisType& /* t */ ) const ;
      // ======================================================================
      /** Get (weighted) Harrel-Davis estimator for quantiles 
       *  @param p  (INPUT) quantile 
       *  @retiurn Harrel-Davis quantile estimator
       *  @see https://doi.org/10.1093/biomet/69.3.635
       *  @see F.E. Harrel and C.E.Davis,  "A new distribution-free quantile estimator",
       *       Biometrika 63.9 (Dec 1982), pp. 635-640
       *  @attention It could be rather CPU expensive 
       */
      double quantile
      ( const double                                     p    ) const ; 
      // ======================================================================
      /** Get (weighted) Harrel-Davis estimator for quantiles 
       *  @param ps  (INPUT) input vector of quantiles
       *  @retiurn Harrel-Davis quantile estimator
       *  @see https://doi.org/10.1093/biomet/69.3.635
       *  @see F.E. Harrel and C.E.Davis,  "A new distribution-free quantile estimator",
       *       Biometrika 63.9 (Dec 1982), pp. 635-640
       *  @attention It could be rather CPU expensive 
       */
      std::vector<double> quantiles
      ( const std::vector<double>&                      p    ) const ; 
      // ======================================================================
    public:
      // ======================================================================
      /** get the equidistant (Harrel-Davis) quantiles     
       *  @see Ostap::WECDF::quantile 
       *  @attention It could be rather CPU expensive 
       */
      template <unsigned short N>
      inline std::array<double,N+2>
      quantiles_
      ( const Ostap::QuantileTypes::HarrellDavisType&  t ) const 
      {
        std::array<double,N+2> result {} ;
        result.front() = this -> low_edge  () ;
        result.back () = this -> high_edge () ; 
        //
        for ( std::size_t i = 1 ; i <= N ; ++ i )
        { result [ i ] = this->quantile ( i * 1.0 / ( N + 1 ) , t ) ; }
        //
        return result ;        
      }
      // =====================================================================
      /** get the equidistant (Harrel-Davis) quantiles     
       *  @see Ostap::WECDF::quantile 
       *  @attention It could be rather CPU expensive 
       */
      template <unsigned short N>
      inline std::array<double,N+2>
      quantiles_ () const 
      {
        const Ostap::QuantileTypes::HarrellDavisType t {} ;
        return this->template quantiles_<N>  ( t ) ;
      }
      // ======================================================================
    public:
      //=======================================================================
      /// project data content into 1D histogram
      void project ( TH1& histo ) const ;
      // ======================================================================
    public: 
      // ======================================================================
      /// merge two ECDF into single one 
      WECDF merge ( const WECDF& right ) const ;
      WECDF merge ( const  ECDF& right ) const ;
      // ======================================================================
      /// swap two objects 
      void swap   ( WECDF& right ) ;
      // ======================================================================
     public:  // evaluate empitical characteristic function
      // ======================================================================
      /// evaluate empirical characteristic function
      std::complex<double> ecf  ( const double t ) const ;  
      // ======================================================================
    public:
      //=======================================================================
      /** scale all weights by a factor s
       *  - no action if s if not finie
       *  - no action if s is one 
       *  - reset if s is zero
       */
      WECDF& scale ( const double s ) ;
      /** scale all weights by a factor s
       *  - no action if s if not finie
       *  - no action if s is one 
       *  - reset if s is zero
       */
      WECDF& operator*= ( const double s ) { return scale ( s ) ; } 
      // ======================================================================      
    public: 
      // ======================================================================
      /// calculate \f$ \sum_i^{n} w_i \f$
      inline double sumw  ( const unsigned long n ) const
      { return std::accumulate ( m_data.begin () ,
                                 m_data.begin () + std::min ( n , m_data.size() ) , 
                                 0.0             ,
                                 [] ( const double s , const Entry& entry ) -> double
                                 { return s + entry.weight  () ; } ) ;      }
      /// calculate \f$ \sum_i^{n} w_i \f$
      inline double sumw2 ( const unsigned long n ) const
      { return std::accumulate ( m_data.begin () ,
                                 m_data.begin () + std::min ( n , m_data.size() ) , 
                                 0.0             ,
                                 [] ( const double s , const Entry& entry ) -> double
                                 { return s + entry.weight2 () ; } ) ; }
      // ======================================================================
    public: 
      // ======================================================================
      /** Compute weighted rank of @p x in this @c WECDF according to @p mode.
       *  @param x    (INPUT) query abscissa
       *  @param mode (INPUT) tie-handling convention (default: @c RankMode::Upper)
       *  @return cumulative weight rank in @f$[0, \mathrm{sumw}()]@f$
       */
      Rank  rank  
      ( const double   x      , 
        const RankMode mode   = RankMode::Upper ) const ;
      /// Compute weighted ranks for all elements of @p sample in this @c WECDF
      Ranks  ranks 
      ( const  ECDF&   sample , 
        const RankMode mode   = RankMode::Upper ) const ;
      /// Compute weighted ranks for all elements of @p sample in this @c WECDF
      Ranks  ranks 
      ( const WECDF&   sample , 
        const RankMode mode   = RankMode::Upper ) const ;
      // ======================================================================
    private:
      // ======================================================================
      /// "remove" (in STL sense) non-finite elements from the sequence
      inline Data::iterator remove_bad
      ( Data::iterator begin ,
        Data::iterator end   )
      { return std::remove_if ( begin ,
                                end   ,
                                [] ( const Entry& entry  ) -> bool
                                { return !entry.valid () ; } ) ; } 
      // ======================================================================            
      /// remove elements <code>!std::isfinite</code>
      WECDF& cleanup () ; // check that ECDF is OK: there are some entries 
      // ======================================================================
    private: 
      // ======================================================================
      /// container of sorted data 
      Data               m_data    {} ; // container of sorted data
      /// complementary CDF?
      bool               m_complementary { false } ; // complementary CDF ? 
      /// Basic Statistics
      Ostap::WStatEntity m_counter {} ;        // Basic statistics
      // ======================================================================
    } ; //                              The end of the class Ostap::Math::WECDF 
    // ========================================================================
    /// swap two objects 
    inline void swap ( WECDF& left , WECDF& right ) { left.swap ( right ) ; }
    // ========================================================================
    /// explicit merge functions
    inline  ECDF merge ( const  ECDF& a , const  ECDF& b ) { return a.merge ( b ) ; } 
    /// explicit merge functions
    inline WECDF merge ( const WECDF& a , const WECDF& b ) { return a.merge ( b ) ; } 
    /// explicit merge functions
    inline WECDF merge ( const WECDF& a , const  ECDF& b ) { return a.merge ( b ) ; } 
    /// explicit merge functions
    inline WECDF merge ( const  ECDF& a , const WECDF& b ) { return b.merge ( a ) ; } 
    // =========================================================================
    /// add two WECDFs
    inline WECDF
    operator+
    ( const WECDF& a ,
      const WECDF& b ) { return a.merge ( b ) ; } 
    /// add WECDF and ECDF 
    inline WECDF
    operator+
    ( const WECDF& a ,
      const  ECDF& b ) { return a.merge ( b ) ; }
    /// add WECDF and ECDF 
    inline WECDF
    operator+
    ( const  ECDF& a ,
      const WECDF& b ) { return b.merge ( a ) ; } 
    // ========================================================================
  } //                                         The end of namespace Ostap::Math
  // ==========================================================================
} //                                                 The end of namespace Ostap 
// ============================================================================
//                                                                      The END
// ============================================================================
#endif // OSTAP_ECDF_H
// ============================================================================
