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
#include <array>
#include <cmath>
#include <limits>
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
#include "Ostap/ValueRange.h"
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
      /** @enum RankMode
       *  Tie-handling convention for cumulative ranks in @c ECDF and @c WECDF.
       *
       *  For a sorted sample \f$\{y_k\}_{k=1}^{n}\f$ (with positive weights
       *  \f$w_k\f$ in @c WECDF, or unit weights \f$w_k = 1\f$ in @c ECDF) and any
       *  query abscissa \f$x\f$:
       *  - @c Left:  strictly less than @p x (\f$y_k < x\f$), matching
       *    @c std::lower_bound semantics.
       *  - @c Right (default): less than or equal to @p x (\f$y_k \le x\f$),
       *    matching @c std::upper_bound semantics and the standard CDF convention.
       *
       *  For any query @p x:
       *  - The tie-block multiplicity / weight at @p x is
       *    \f$r_{\mathrm{Right}}(x) - r_{\mathrm{Left}}(x)\f$.
       *  - The symmetric mid-rank is
       *    \f$r_{\mathrm{mid}}(x) = \tfrac{1}{2}\left(r_{\mathrm{Left}}(x) + r_{\mathrm{Right}}(x)\right)\f$,
       *    exposed via @c mid_rank() and @c mid_ranks().
       */
      enum class RankMode { Left , Right } ;
      // ======================================================================
      /// the actual type of data 
      typedef std::vector<double>           Data     ;
      /// iterator type
      typedef Data::const_iterator          iterator ;
      /// actual type of integer rank (Left / Right)  
      typedef Data::size_type               Rank     ;
      /// container of integer ranks 
      typedef std::vector<Rank>             Ranks    ;
      /// actual type of mid-rank (fractional rank across ties)
      typedef double                        MidRank  ;
      /// container of mid-ranks
      typedef std::vector<MidRank>          MidRanks ;
      // ======================================================================
    public: 
      // ======================================================================
      /** Constructor from data
       *  @param data          (INPUT) sorted/unsorted input sample (non-finite values are filtered)
       *  @param complementary (INPUT) construct complementary ECDF (\f$1 - F(x)\f$) if true
       */ 
      ECDF
      ( const Data&  data                  ,
        const bool   complementary = false ) ;
      // =======================================================================
      /** Constructor from iterator range
       *  @param begin         (INPUT) begin iterator of input values
       *  @param end           (INPUT) end iterator of input values
       *  @param complementary (INPUT) construct complementary ECDF (\f$1 - F(x)\f$) if true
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
        /// (1) remove non-finite elements 
        this -> cleanup () ;
        /// (2) sort data in ascending order 
        std::sort ( m_data.begin () , m_data.end () ) ;
        /// (3) update running statistics counters 
        for ( auto v : m_data ) { m_counter.add ( v ) ; }
      }
      /// constructor to create complementary/ordinary ECDF from an existing one
      ECDF
      ( const ECDF&  right         ,
        const bool   complementary ) ;
      /// copy constructor
      ECDF ( const ECDF&  right ) = default ;
      /// move constructor 
      ECDF (       ECDF&& right ) = default ;
      /// create empty ECDF 
      ECDF ( const bool complementary = false ) ;
      // ======================================================================
    public: 
      // ======================================================================
      /// copy assignment 
      ECDF& operator=( const ECDF&  right ) = default ;
      /// move assignment 
      ECDF& operator=(       ECDF&& right ) = default ;
      // ======================================================================
    public: // the main method 
      // ======================================================================
      /// evaluate empirical CDF (or CCDF if @c complementary() is true) at @p x
      double        evaluate   ( const double x ) const ;
      /// functor shorthand for @c evaluate(x)
      inline double operator() ( const double x ) const
      { return evaluate ( x ) ; }
      // ======================================================================
      /** get the value with binomial estimate for uncertainty
       *  @param x (INPUT) query abscissa
       *  @return empirical CDF/CCDF value with binomial uncertainty
       *  @see Ostap::Math::binomEff 
       */ 
      Ostap::Math::ValueWithError estimate ( const double x ) const ; 
      // ======================================================================
    public:
      // ======================================================================
      /// add a single value to the sorted data container  
      ECDF& add ( const double value  ) ;
      /// add values from a vector to the data container 
      ECDF& add ( const Data&  values ) ; 
      /// merge values from another @c ECDF into this instance 
      ECDF& add ( const ECDF&  values ) ;
      /// add values from an iterator range (filters non-finite values and sorts) 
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
        /// erase non-finite elements 
        tmp.erase ( remove , tmp.end() ) ;
        /// sort temporary input 
        std::sort ( tmp.begin () , tmp.end () ) ;
        /// merge sorted input into internal data 
        return this -> add_sorted ( tmp.begin() , tmp.end () ) ;
      }
      // ======================================================================
      /// add values from any container convertible to @c double 
      template < class CONTAINER ,
                 std::enable_if_t < Ostap::is_container_of_v < CONTAINER , double > , bool > = true >
      ECDF& add
      ( const CONTAINER& container )
      { return this -> add ( container.begin () , container.end () ) ; }                      
      // ======================================================================
    public:
      // ======================================================================
      /// Ostap::Math::Statistic::update (delegates to @c add)
      void update ( const double x ) override { this -> add  ( x ) ; }
      /// reset data and statistics counter
      void reset  () override { m_data.clear() ; m_counter.reset() ; }
      // ======================================================================
    protected :
      // ======================================================================
      /// merge a pre-sorted, finite iterator range into @c m_data
      template <class ITERATOR,
                typename value_type = typename std::iterator_traits<ITERATOR>::value_type,
                typename std::enable_if<std::is_convertible<value_type,double>::value,bool>::type = true >
      ECDF& add_sorted 
      ( ITERATOR begin ,
        ITERATOR end   )
      {
        const std::size_t d = std::distance ( begin , end ) ;
        /// nothing to add 
        if ( !d  ) { return  *this  ; }
        /// allocate merged buffer 
        Data tmp  ( d + m_data.size () )  ;
        /// merge two sorted containers 
        std::merge ( begin           ,                     
                     end             ,
                     m_data.begin () ,
                     m_data.end   () ,                     
                     tmp.begin    () ) ;
        /// swap merged result into own data 
        std::swap ( m_data , tmp ) ;
        /// (1) remove bad entries (defensive guard) 
        this -> cleanup () ;
        /// (2) update running statistics counter
        for ( ITERATOR v = begin ; end != v ; ++v) { m_counter.add ( *v ) ; }
        return *this ; 
      }
      // ======================================================================
    public :
      // ======================================================================
      /// Python/ROOT-friendly in-place addition helpers
      inline ECDF& __iadd__ ( const double      x ) { return add ( x ) ; }
      inline ECDF& __iadd__ ( const ECDF&       x ) { return add ( x ) ; }
      inline ECDF& __iadd__ ( const ECDF::Data& x ) { return add ( x ) ; }
      ECDF         __add__  ( const double      x ) const ;      
      ECDF         __add__  ( const ECDF&       x ) const ;      
      ECDF         __add__  ( const ECDF::Data& x ) const ;      
      // ======================================================================
    public :
      // ======================================================================
      /// in-place addition operators
      inline ECDF& operator+= ( const double      x ) { return add ( x ) ; }
      inline ECDF& operator+= ( const ECDF&       x ) { return add ( x ) ; }      
      inline ECDF& operator+= ( const ECDF::Data& x ) { return add ( x ) ; }
      // ======================================================================
    public:
      // ======================================================================
      /// check that container is non-empty and synchronized with counter
      inline bool            ok            () const
      { return !m_data.empty() && m_data.size() == m_counter.nEntries () ; }
      /// true if no data entries are stored
      inline bool            empty         () const { return m_data.empty () ; } 
      /// sample size \f$N\f$
      inline Data::size_type N             () const { return m_data.size  () ; } 
      /// sample size \f$N\f$
      inline Data::size_type size          () const { return m_data.size  () ; }
      /// number of effective entries (equals @c size() for unweighted ECDF)
      inline Data::size_type nEff          () const { return m_data.size  () ; }      
      // ======================================================================
      /// direct read-only access to sorted sample vector
      inline const Data&     data          () const { return m_data         ; }
      /// bounds-checked element access (returns @c xmax() if out of range)
      inline double          data   ( const unsigned int index ) const
      { return index < m_data.size() ?  m_data [ index ] : xmax () ; }
      // ======================================================================
      /// true if complementary CDF (survival function) is enabled
      inline bool            complementary () const { return m_complementary ; }
      /// minimum sample value
      inline double          xmin          () const { return m_counter.min  () ; } 
      /// maximum sample value
      inline double          xmax          () const { return m_counter.max  () ; } 
      // ======================================================================
      /// get the abscissa value with the given index (clamped to @c xmax())
      inline double operator[] ( const Data::size_type index ) const
      { return index < m_data.size () ? m_data [ index ] : xmax ()  ; }
      // ======================================================================
      /// get the step value \f$F_k = k / N\f$ clamped to \f$[0, 1]\f$
      inline double Fk ( const unsigned int k ) const
      {
        const Data::size_type n = m_data.size() ;
        return 0 == k ? 0.0 : n <= k ? 1.0 : k * 1.0 / n  ;
      }
      // ======================================================================
      /// begin iterator over sorted data
      inline iterator begin () const { return m_data.begin () ; }
      /// end iterator over sorted data
      inline iterator end   () const { return m_data.end   () ; }      
      // ======================================================================
    public:
      // ======================================================================
      /// safe lower bound strictly below @c xmin() (or @c -max() if empty)
      double low_edge       () const ; 
      /// safe upper bound strictly above @c xmax() (or @c +max() if empty)
      double high_edge      () const ; 
      // ======================================================================      
    public:
      // ======================================================================
      /** Number of occurrences of the element:
       *  - 0 if the element is not in the ECDF
       *  - number of occurrences if the element is in the ECDF
       */
      inline Data::size_type count ( const double x ) const 
      {
        if ( empty () || !std::isfinite ( x ) ) { return 0 ; }
        if ( x < xmin () || x > xmax ()       ) { return 0 ; }
        const auto it_low  = std::lower_bound ( m_data.begin() , m_data.end() , x ) ;
        const auto it_high = std::upper_bound ( it_low         , m_data.end() , x ) ;
        return static_cast<Data::size_type> ( it_high - it_low ) ; 
      } 
      // ======================================================================      
    public:
      // ======================================================================
      /** assuming that x comes from the same distribution 
       *  return transformed value \f$ g = f(x) \f$, such that 
       *  \f$ g \f$ has Gaussian distribution 
       */
      double gauss   ( const double x ) const ;
      // =======================================================================
      /** assuming that x comes from the same distribution 
       *  return transformed value \f$ u = f(x) \f$, such that 
       *  \f$ u \f$ has uniform distribution for \f$ 0 \le u \le 1 \f$ 
       */
      double uniform ( const double x ) const ;
      // ======================================================================
    public: // Quantiles 
      // ======================================================================
      /** get p-quantile of distribution using Alpha-Beta estimator
       *  @see scipy.stats.mstats
       *
       *  Typical values for (alphap, betap) are:
       *  - (0, 1)     : p(k) = k/n (R type 4)
       *  - (0.5, 0.5) : p(k) = (k - 0.5)/n (R type 5)
       *  - (0, 0)     : p(k) = k/(n+1) (R type 6)
       *  - (1, 1)     : p(k) = (k-1)/(n-1) (R type 7, R default)
       *  - (1/3, 1/3) : p(k) = (k-1/3)/(n+1/3) (R type 8)
       *  - (3/8, 3/8) : p(k) = (k-3/8)/(n+1/4) (Blom, R type 9)
       *
       *  @param p  (INPUT) quantile probability in \f$[0, 1]\f$
       *  @param ab (INPUT) Alpha-Beta quantile estimator parameters
       *  @return estimated quantile
       */    
      double quantile
      ( const double                                p  ,
        const Ostap::QuantileTypes::ABQuantileType& ab ) const ;
      // ======================================================================
      /** Get Harrell-Davis estimator for quantile function
       *  @param p (INPUT) quantile probability in \f$[0, 1]\f$
       *  @return Harrell-Davis quantile estimator
       *  @see https://doi.org/10.1093/biomet/69.3.635
       *  @see F.E. Harrel and C.E.Davis, "A new distribution-free quantile estimator",
       *       Biometrika 63.9 (Dec 1982), pp. 635-640
       */
      double quantile
      ( const double                                     p    , 
        const Ostap::QuantileTypes::HarrellDavisType& /* t */ ) const ;
      // ======================================================================
      /** get p-quantile using Hyndman-Fan estimator 
       *  @param p (INPUT) quantile probability in \f$[0, 1]\f$
       *  @param t (INPUT) Hyndman-Fan estimator type (default: @c Eight)
       *  @return Hyndman-Fan quantile estimator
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
      /** get quantiles of distribution using Alpha-Beta estimator
       *  @param p  (INPUT) vector of quantile probabilities in \f$[0, 1]\f$
       *  @param ab (INPUT) Alpha-Beta quantile estimator parameters
       *  @return vector of estimated quantiles
       */    
      std::vector<double>
      quantiles 
      ( const std::vector<double>&                  p  ,
        const Ostap::QuantileTypes::ABQuantileType& ab ) const ;
      // ======================================================================
      /** Use Harrell-Davis estimator for quantile function over a vector
       *  @param p (INPUT) vector of quantile probabilities in \f$[0, 1]\f$
       *  @return vector of Harrell-Davis quantile estimates
       *  @attention It could be rather CPU expensive 
       */
      std::vector<double>
      quantiles
      ( const std::vector<double>&                  p  ,
        const Ostap::QuantileTypes::HarrellDavisType& /* t */ ) const ;
      // ======================================================================
      /** get quantiles using Hyndman-Fan estimator
       *  @param p (INPUT) vector of quantile probabilities in \f$[0, 1]\f$
       *  @param t (INPUT) Hyndman-Fan estimator type (default: @c Eight)
       *  @return vector of Hyndman-Fan quantile estimates
       */
      std::vector<double>
      quantiles
      ( const std::vector<double>&                 p  ,
        const Ostap::QuantileTypes::HyndmanFanType t =
        Ostap::QuantileTypes::HyndmanFanType::Eight ) const ;
      // ======================================================================
    public: // Equidistant quantile grid             
      // =====================================================================
      /** get equidistant quantiles \f$p_i = i/(N+1)\f$ bounded by edges
       *  @tparam N number of interior grid points
       *  @param ab (INPUT) Alpha-Beta quantile estimator parameters
       *  @return array of size @c N+2 starting with @c low_edge() and ending with @c high_edge()
       */
      template <unsigned short N>
      inline std::array<double,N+2>
      quantiles_
      ( const Ostap::QuantileTypes::ABQuantileType& ab ) const 
      {
        std::array<double,N+2> result {} ;
        result.front() = this -> low_edge  () ;
        result.back () = this -> high_edge () ; 
        for ( std::size_t i = 1 ; i <= N ; ++ i )
        { result [ i ] = this->quantile ( i * 1.0 / ( N + 1 ) , ab ) ; }
        return result ;        
      }        
      // ======================================================================
      /** get equidistant quantiles using Harrell-Davis estimator
       *  @tparam N number of interior grid points
       *  @param t (INPUT) Harrell-Davis estimator tag
       *  @return array of size @c N+2 bounded by @c low_edge() and @c high_edge()
       */
      template <unsigned short N>
      inline std::array<double,N+2>
      quantiles_
      ( const Ostap::QuantileTypes::HarrellDavisType&  t ) const 
      {
        std::array<double,N+2> result {} ;
        result.front() = this -> low_edge  () ;
        result.back () = this -> high_edge () ; 
        for ( std::size_t i = 1 ; i <= N ; ++ i )
        { result [ i ] = this->quantile ( i * 1.0 / ( N + 1 ) , t ) ; }
        return result ;        
      }        
      // ======================================================================
      /** get equidistant quantiles using Hyndman-Fan estimator
       *  @tparam N number of interior grid points
       *  @param t (INPUT) Hyndman-Fan estimator type (default: @c Eight)
       *  @return array of size @c N+2 bounded by @c low_edge() and @c high_edge()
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
        for ( std::size_t i = 1 ; i <= N ; ++ i )
        { result [ i ] = this->quantile ( i * 1.0 / ( N + 1 ) , t ) ; }
        return result ;        
      }        
      // ======================================================================      
    public:
      //=======================================================================
      /** Estimates the uncertainty on the position of quantile @p p directly
       *        in units of coordinate @c x using order statistics.
       *
       * - Avoids both local density estimation and bootstrapping.
       * - Automatically accounts for asymmetry and heavy tails (
       *
       * @par Algorithm
       * 1. Sort the sample of @c N events (e.g., @c N = 1000 toys):
       *    @f$ x_{(0)} \le x_{(1)} \le \dots \le x_{(N-1)} @f$.
       * 2. Locate the nominal quantile near index @f$ k_0 = p(N - 1) @f$.
       * 3. Because the count below the threshold is binomial, the rank (index)
       *    standard deviation is:
       *    @f[
       *      \Delta k = \sqrt{N p (1 - p)}
       *    @f]
       *    For @c N = 1000 and @c p = 0.16 (or @c 0.84), @f$ \Delta k \approx 11.6 @f$
       *    (about 12 events).
       * 4. Read off the @f$\pm 1\sigma@f$ band directly in coordinate @c x:
       *    @f$ x_{\text{lo}} = x_{(k_0 - \Delta k)} @f$,
       *    @f$ x_{\text{hi}} = x_{(k_0 + \Delta k)} @f$.
       *    For @c N = 1000, @c p = 0.16 corresponds roughly to indices 148 and 172,
       *    and @c p = 0.84 to 828 and 852.
       */
      ValueRange quantile_estimate
      ( const double                                     p     , 
	const Ostap::QuantileTypes::ABQuantileType&      ab    ) const ;
      //=======================================================================
      /** Estimates the uncertainty on the position of quantile @p p directly
       *        in units of coordinate @c x using order statistics.
       *
       * - Avoids both local density estimation and bootstrapping.
       * - Automatically accounts for asymmetry and heavy tails (
       *
       * @par Algorithm
       * 1. Sort the sample of @c N events (e.g., @c N = 1000 toys):
       *    @f$ x_{(0)} \le x_{(1)} \le \dots \le x_{(N-1)} @f$.
       * 2. Locate the nominal quantile near index @f$ k_0 = p(N - 1) @f$.
       * 3. Because the count below the threshold is binomial, the rank (index)
       *    standard deviation is:
       *    @f[
       *      \Delta k = \sqrt{N p (1 - p)}
       *    @f]
       *    For @c N = 1000 and @c p = 0.16 (or @c 0.84), @f$ \Delta k \approx 11.6 @f$
       *    (about 12 events).
       * 4. Read off the @f$\pm 1\sigma@f$ band directly in coordinate @c x:
       *    @f$ x_{\text{lo}} = x_{(k_0 - \Delta k)} @f$,
       *    @f$ x_{\text{hi}} = x_{(k_0 + \Delta k)} @f$.
       *    For @c N = 1000, @c p = 0.16 corresponds roughly to indices 148 and 172,
       *    and @c p = 0.84 to 828 and 852.
       */
      ValueRange quantile_estimate
      ( const double                                     p    , 
        const Ostap::QuantileTypes::HarrellDavisType& /* t */ ) const ;
      //=======================================================================
      /** Estimates the uncertainty on the position of quantile @p p directly
       *        in units of coordinate @c x using order statistics.
       *
       * - Avoids both local density estimation and bootstrapping.
       * - Automatically accounts for asymmetry and heavy tails (
       *
       * @par Algorithm
       * 1. Sort the sample of @c N events (e.g., @c N = 1000 toys):
       *    @f$ x_{(0)} \le x_{(1)} \le \dots \le x_{(N-1)} @f$.
       * 2. Locate the nominal quantile near index @f$ k_0 = p(N - 1) @f$.
       * 3. Because the count below the threshold is binomial, the rank (index)
       *    standard deviation is:
       *    @f[
       *      \Delta k = \sqrt{N p (1 - p)}
       *    @f]
       *    For @c N = 1000 and @c p = 0.16 (or @c 0.84), @f$ \Delta k \approx 11.6 @f$
       *    (about 12 events).
       * 4. Read off the @f$\pm 1\sigma@f$ band directly in coordinate @c x:
       *    @f$ x_{\text{lo}} = x_{(k_0 - \Delta k)} @f$,
       *    @f$ x_{\text{hi}} = x_{(k_0 + \Delta k)} @f$.
       *    For @c N = 1000, @c p = 0.16 corresponds roughly to indices 148 and 172,
       *    and @c p = 0.84 to 828 and 852.
       */
      ValueRange quantile_estimate
      ( const double                                     p    ,
	const Ostap::QuantileTypes::HyndmanFanType       t =
        Ostap::QuantileTypes::HyndmanFanType::Eight           ) const ;
      // ======================================================================      
    public:
      //=======================================================================
      /// get underlying statistics counter
      const Ostap::StatEntity& counter   () const { return m_counter             ; }
      /// sample mean \f$\bar{x}\f$
      inline double            mean      () const { return m_counter.mean     () ; }
      /// root-mean-square of @c x
      inline double            rms       () const { return m_counter.rms      () ; }
      /// sample variance of @c x
      inline double            variance  () const { return m_counter.variance () ; }
      /// root-mean-square of @c x
      inline double            sigma     () const { return m_counter.rms      () ; }
      /// sample variance of @c x
      inline double            sigma2    () const { return m_counter.variance () ; }
      // ======================================================================
      /** accumulate sample entries into an external @c Statistic object
       *  @param stat (UPDATE) target statistics object
       *  @return updated statistics object
       */
      Ostap::Math::Statistic& 
      statistics
      ( Ostap::Math::Statistic& stat ) ;
      // ======================================================================
      /// compute central/raw moment object of order @c K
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
      /// project data content into a 1D ROOT histogram
      void project ( TH1& histo ) const ;
      // ======================================================================
    public:
      // ======================================================================
      /** Compute integer rank of @p x in this @c ECDF.
       *
       *  - @c RankMode::Left  : count strictly less than @p x (@c std::lower_bound).
       *  - @c RankMode::Right : count less than or equal to @p x (@c std::upper_bound).
       *
       *  @param x    (INPUT) query abscissa
       *  @param mode (INPUT) tie-handling mode (default: @c RankMode::Right)
       *  @return integer rank in \f$[0, N]\f$
       */
      Rank rank
      ( const double   x    ,
        const RankMode mode = RankMode::Right ) const ;
      // =====================================================================
      /** Compute fractional mid-rank of @p x in this @c ECDF:
       *  \f$\tfrac{1}{2}\left(\mathrm{rank}(x, \mathrm{Left}) + \mathrm{rank}(x, \mathrm{Right})\right)\f$.
       *
       *  @param x (INPUT) query abscissa
       *  @return mid-rank in \f$[0, N]\f$
       */
      MidRank mid_rank ( const double x ) const ;
      // =====================================================================
      /** Compute integer ranks for all elements of @p sample in this @c ECDF
       *  using a single-pass \f$O(N + M)\f$ two-pointer scan.
       *
       *  @param sample (INPUT) sorted query @c ECDF sample
       *  @param mode   (INPUT) tie-handling mode (default: @c RankMode::Right)
       *  @return vector of integer ranks aligned with @p sample
       */
      Ranks ranks
      ( const ECDF&    sample ,
        const RankMode mode   = RankMode::Right ) const ;
      // =====================================================================
      /** Compute integer ranks for all entries of @p sample in this @c ECDF
       *  using a single-pass \f$O(N + M)\f$ two-pointer scan (abscissas only).
       *
       *  @param sample (INPUT) sorted query @c WECDF sample
       *  @param mode   (INPUT) tie-handling mode (default: @c RankMode::Right)
       *  @return vector of integer ranks aligned with @p sample
       */
      Ranks ranks
      ( const WECDF&   sample ,
        const RankMode mode   = RankMode::Right ) const ;
      // =====================================================================
      /** Compute mid-ranks for all elements of @p sample in this @c ECDF
       *  using a single-pass \f$O(N + M)\f$ two-pointer scan.
       *
       *  @param sample (INPUT) sorted query @c ECDF sample
       *  @return vector of mid-ranks aligned with @p sample
       */
      MidRanks mid_ranks ( const ECDF&  sample ) const ;
      // =====================================================================
      /** Compute mid-ranks for all entries of @p sample in this @c ECDF
       *  using a single-pass \f$O(N + M)\f$ two-pointer scan (abscissas only).
       *
       *  @param sample (INPUT) sorted query @c WECDF sample
       *  @return vector of mid-ranks aligned with @p sample
       */
      MidRanks mid_ranks ( const WECDF& sample ) const ;
      // ======================================================================
    public:
      // ======================================================================
      /// merge two ECDFs into a new combined ECDF
      ECDF merge ( const ECDF& right ) const ;
      // ======================================================================
      /// swap contents with another ECDF
      void swap  ( ECDF& right ) ;
      // ======================================================================
    public:  // evaluate empirical characteristic function
      // ======================================================================
      /// evaluate empirical characteristic function \f$\hat{\varphi}(t)\f$
      std::complex<double> ecf ( const double t ) const ;  
      // ======================================================================
    private :
      // ======================================================================
      /// partition non-finite elements to the end of @c [begin, end)
      inline Data::iterator remove_bad
      ( Data::iterator begin ,
        Data::iterator end   )
      { return std::remove_if ( begin ,
                                end   ,
                                [] ( const double x ) -> bool
                                { return !std::isfinite ( x ) ; } ) ; } 
      // ======================================================================            
      /// erase non-finite elements from @c m_data
      ECDF& cleanup () ;
      // ======================================================================
    private:
      // ======================================================================
      /// container of sorted finite data 
      Data              m_data          {       } ;
      /// true for complementary CDF (survival function)
      bool              m_complementary { false } ;
      /// running statistics counter
      Ostap::StatEntity m_counter       {} ;
      // ======================================================================
    }; //                                The end of the class Ostap::Math::ECDF
    // ========================================================================
    /// swap two ECDF instances
    inline void swap
    ( ECDF& left ,
      ECDF& right )
    { left.swap ( right ) ; }
    /// merge two ECDFs via addition
    inline ECDF
    operator+
    ( const ECDF& a ,
      const ECDF& b ) { return a.merge ( b ) ; }
    // =======================================================================
    /** @class WECDF Ostap/ECDF.h
     *  Empirical cumulative distribution function for weighted data 
     *  @author Vanya Belyaev
     *  @date   2024-11-28
     */
    class WECDF : public WStatistic
    {
    public: 
      // =====================================================================
      /// tie-handling convention alias (shared with @c ECDF)
      using RankMode = ECDF::RankMode ;
      /// The actual type of entry: (y, w)
      typedef WeightedEntry               Entry    ;
      /// the actual type of data
      typedef std::vector<Entry>          Data     ;
      /// iterator type
      typedef Data::const_iterator        iterator ;
      /// actual type of weighted rank (Left / Right)
      typedef double                      Rank     ;
      /// container of weighted ranks
      typedef std::vector<Rank>           Ranks    ; 
      /// actual type of weighted mid-rank
      typedef double                      MidRank  ;
      /// container of weighted mid-ranks
      typedef std::vector<MidRank>        MidRanks ;
      // ======================================================================
      /// ordering criteria - order by abscissa only
      struct COMPARE
      {
        /// compare two entries by abscissa
        inline bool operator () ( const Entry& a , const Entry& b ) const
        { return a.data () < b.data () ; }
        /// compare entry abscissa with scalar
        inline bool operator () ( const Entry& a , const double b ) const
        { return a.data () < b ; }
        /// compare scalar with entry abscissa
        inline bool operator () ( const double a , const Entry& b ) const
        { return a < b.data () ; }
      } ;
      // =====================================================================
    public: 
      // =====================================================================
      /** Constructor from weighted entries
       *  @param data          (INPUT) input entries (filtered for validity and sorted)
       *  @param complementary (INPUT) construct complementary WECDF if true
       */
      WECDF
      ( const Data&         data                  ,
        const bool          complementary = false ) ;
      // =====================================================================
      /** Constructor from parallel values and weights arrays
       *  @param data          (INPUT) input abscissas
       *  @param weights       (INPUT) input weights
       *  @param weight        (INPUT) additional multiplicative weight factor
       *  @param complementary (INPUT) construct complementary WECDF if true
       */
      WECDF
      ( const ECDF::Data&   data                  ,
        const ECDF::Data&   weights               ,
        const double        weight        = 1     ,
        const bool          complementary = false ) ;
      // =====================================================================
      /** Constructor from values with a uniform weight
       *  @param data          (INPUT) input abscissas
       *  @param weight        (INPUT) common weight applied to all values
       *  @param complementary (INPUT) construct complementary WECDF if true
       */
      WECDF
      ( const ECDF::Data&   data                  ,
        const double        weight        = 1     ,
        const bool          complementary = false ) ;
      // =====================================================================
      /** Constructor from an unweighted @c ECDF with uniform weight
       *  @param right         (INPUT) source unweighted ECDF
       *  @param weight        (INPUT) common weight applied to all values
       *  @param complementary (INPUT) construct complementary WECDF if true
       */      
      explicit WECDF
      ( const ECDF&         right                 ,
        const double        weight        = 1     ,
        const bool          complementary = false ) ;
      // =====================================================================
      /** Constructor from an existing @c WECDF scaled by @p weight
       *  @param right         (INPUT) source WECDF
       *  @param weight        (INPUT) multiplicative weight factor
       *  @param complementary (INPUT) construct complementary WECDF if true
       */            
      WECDF
      ( const WECDF&        right                 ,
        const double        weight                ,
        const bool          complementary = false ) ;
      /// create empty WECDF
      WECDF ( const bool complementary = false ) ;
      // ======================================================================
      /// type trait checking whether @p U is a supported source for variadic construction
      template <typename U>
      static constexpr bool is_valid_data_v = 
        std::is_same_v<std::decay_t<U>, ECDF>        ||
        std::is_same_v<std::decay_t<U>, WECDF>       ||
        std::is_same_v<std::decay_t<U>, ECDF::Data>  ||
        std::is_same_v<std::decay_t<U>, WECDF::Data>  ;      
      /// variadic constructor adding weighted data blocks with a common scale factor
      template <typename T,
                typename... Args,
                typename = std::enable_if_t<is_valid_data_v<T> >>
      explicit WECDF ( const T& data, const double weight, Args&&... args) 
        : WECDF ( std::forward<Args> ( args )... ) 
      {
        this -> add ( data , weight ) ;
      } ;
      // =====================================================================      
    public :
      // =====================================================================
      /// copy constructor
      WECDF ( const WECDF&  right ) = default ;
      /// move constructor 
      WECDF (       WECDF&& right ) = default ;
      /// copy assignment
      WECDF& operator=( const WECDF&  right ) = default ;
      /// move assignment
      WECDF& operator=(       WECDF&& right ) = default ;
      // =====================================================================
    public: // the main methods
      // =====================================================================
      /// evaluate weighted CDF (or CCDF if @c complementary() is true) at @p x
      double        evaluate   ( const double x ) const ;
      /// functor shorthand for @c evaluate(x)
      inline double operator() ( const double x ) const
      { return evaluate ( x ) ; }
      /// evaluate weighted CDF/CCDF with binomial-like uncertainty estimate
      Ostap::Math::ValueWithError estimate ( const double x ) const ; 
      // =====================================================================
    public:
      // =====================================================================
      /// add a single weighted value
      inline WECDF&
      add
      ( const double value        ,
        const double weight = 1.0 )
      { return add ( Entry ( value , weight ) ) ; }
      /// add a single weighted entry
      WECDF& add ( const Entry&       entry   ) ;
      /// merge another @c WECDF scaled by @p weight
      WECDF& add ( const WECDF&       values  , const double weight = 1.0 ) ;      
      /// merge an @c ECDF scaled by @p weight
      WECDF& add ( const ECDF&        values  , const double weight = 1.0 ) ;
      /// add unweighted values with a common @p weight
      WECDF& add ( const ECDF::Data&  values  , const double weight = 1.0 ) ;
      /// add weighted entries scaled by @p weight
      WECDF& add ( const WECDF::Data& values  , const double weight = 1.0 ) ;      
      /// add parallel values and weights scaled by @p weight
      WECDF& add ( const ECDF::Data&  values  ,
                   const ECDF::Data&  weights , 
                   const double       weight  = 1.0 ) ;      
      // =====================================================================
    public:
      // =====================================================================
      /// Ostap::Math::WStatistic::update (delegates to @c add)
      void update ( const double x , const double w = 1 ) override { this->add ( x , w ) ; }
      /// reset entries and statistics counter
      void reset  () override { m_data.clear() ; m_counter.reset () ; }
      // =====================================================================
    public:
      // =====================================================================
      /// in-place addition operators
      inline WECDF& operator+= ( const double       x ) { return add ( x ) ; }
      inline WECDF& operator+= ( const Entry&       x ) { return add ( x ) ; }
      inline WECDF& operator+= ( const WECDF&       x ) { return add ( x ) ; }      
      inline WECDF& operator+= ( const WECDF::Data& x ) { return add ( x ) ; }      
      inline WECDF& operator+= ( const ECDF&        x ) { return add ( x ) ; }
      inline WECDF& operator+= ( const ECDF::Data&  x ) { return add ( x ) ; }
      // =====================================================================
    public: 
      // =====================================================================
      /// Python/ROOT-friendly addition helpers
      inline WECDF& __iadd__ ( const double       x ) { return add ( x ) ; }
      inline WECDF& __iadd__ ( const Entry&       x ) { return add ( x ) ; }
      inline WECDF& __iadd__ ( const WECDF&       x ) { return add ( x ) ; }
      inline WECDF& __iadd__ ( const WECDF::Data& x ) { return add ( x ) ; }
      inline WECDF& __iadd__ ( const ECDF&        x ) { return add ( x ) ; }
      inline WECDF& __iadd__ ( const ECDF::Data&  x ) { return add ( x ) ; }
      WECDF  __add__  ( const WECDF&  x ) const ;      
      WECDF  __add__  ( const  ECDF&  x ) const ;      
      // =====================================================================
    public:
      // =====================================================================
      /// check validity and positive total weight
      inline bool            ok            () const
      { return !m_data.empty()
          && m_data.size () == m_counter.nEntries ()
          && 0 < m_counter.sumw () ; }      
      /// true if no entries are stored
      inline bool            empty         () const { return m_data.empty    () ; } 
      /// number of stored entries
      inline Data::size_type N             () const { return m_data.size     () ; } 
      /// number of stored entries
      inline Data::size_type size          () const { return m_data.size     () ; }
      /// effective sample size \f$n_{\mathrm{eff}}\f$
      inline double          nEff          () const { return m_counter.nEff  () ; }
      /// sum of weights \f$\sum w_i\f$
      inline double          sumw          () const { return m_counter.sumw  () ; }      
      /// sum of squared weights \f$\sum w_i^2\f$
      inline double          sumw2         () const { return m_counter.sumw2 () ; }      
      /// direct read-only access to sorted entries
      inline const Data&     data          () const { return m_data         ; }
      /// bounds-checked abscissa access
      inline double data   ( const unsigned int index ) const
      { return index < m_data.size() ?  m_data [ index ].data   () : xmax ()   ; }
      /// bounds-checked weight access
      inline double weight ( const unsigned int index ) const
      { return index < m_data.size() ?  m_data [ index ].weight () : 0.0       ; }      
      /// true if complementary CDF is enabled
      inline bool            complementary () const { return m_complementary  ; }
      /// minimum sample abscissa
      inline double          xmin          () const { return m_counter.min () ; } 
      /// maximum sample abscissa
      inline double          xmax          () const { return m_counter.max () ; } 
      /// bounds-checked entry access
      inline const Entry& operator[] ( const unsigned int index ) const
      {
        static const Entry s_empty { std::numeric_limits<double>::infinity()  , 0 } ;
        return
          m_data.empty()        ? s_empty :
          index < m_data.size() ? m_data [ index ] : m_data.back () ;
      }
      /// begin iterator over sorted entries
      inline iterator begin () const { return m_data.begin () ; }
      /// end iterator over sorted entries
      inline iterator end   () const { return m_data.end   () ; }      
      // ======================================================================
      /// minimum value of weight 
      inline double   wmin  () const { return m_counter.wmin () ; }
      /// maximum value of weight
      inline double   wmax  () const { return m_counter.wmax () ; }
      // ======================================================================
    public:
      // ======================================================================
      /// safe lower bound strictly below or at @c xmin()
      double low_edge       () const ; 
      /// safe upper bound strictly above @c xmax()
      double high_edge      () const ; 
      // ======================================================================     
    public:
      // ======================================================================
      /** Number of occurrences of the element:
       *  - 0 if the element is not in the ECDF
       *  - number of occurrences if the element is in the ECDF
       */
      inline Data::size_type count ( const double x ) const 
      {
        if ( empty () || !std::isfinite ( x ) ) { return 0 ; }
        if ( x < xmin () || x > xmax ()       ) { return 0 ; }
        //
        const Entry entry { x , 1.0 } ;
        const auto it_low  = std::lower_bound ( m_data.begin() , m_data.end() , entry , COMPARE () ) ;
        const auto it_high = std::upper_bound ( it_low         , m_data.end() , entry , COMPARE () ) ;
        //
        return static_cast<Data::size_type> ( it_high - it_low ) ; 
      } 
      // ======================================================================    
      /// total/sum-weight associated with given element:
      inline double sum_weight ( const double x ) const 
      {
        if ( empty () || !std::isfinite ( x ) ) { return 0.0 ; }
        if ( x < xmin () || x > xmax ()       ) { return 0.0 ; }
        //
        const Entry entry { x , 1.0 } ;
        const auto it_low  = std::lower_bound ( m_data.begin() , m_data.end() , entry , COMPARE () ) ;
        const auto it_high = std::upper_bound ( it_low         , m_data.end() , entry , COMPARE () ) ;
        //
        if ( it_low == it_high ) { return 0.0 ; }
        //
        const long double result = std::accumulate ( it_low  , 
                                                     it_high , 
                                                     0.0L    ,
                                                     [] ( const long double acc, const Entry& e) -> long double 
                                                        { return acc + e.weight() ; } ) ; 
                              
        return static_cast<double> ( result ) ; 
      }
      // =====================================================================
    public:
      // ======================================================================
      /// get underlying weighted statistics counter
      const Ostap::WStatEntity& counter  () const { return m_counter ; } 
      /// weighted mean \f$\bar{x}_w\f$
      inline double             mean     () const { return m_counter.mean     () ; }
      /// weighted RMS
      inline double             rms      () const { return m_counter.rms      () ; }
      /// weighted variance
      inline double             variance () const { return m_counter.variance () ; }
      /** "sigma" 
       *  - rms if weighted variance positive  
       *  - esle half length between 16% an 84% quantiles
       */ 
      double                    sigma    () const ; 
      /** "sigma2" 
       * - variance if weighted variance positive
       * - else 1/4 of squared length between 16% and 84% quantiles
       */  
      double                    sigma2   () const ;
      // =====================================================================
    public : 
      // =====================================================================
      /// accumulate weighted entries into an external @c WStatistic
      Ostap::Math::WStatistic& 
      statistics
      ( Ostap::Math::WStatistic& stat ) ;
      /// compute weighted moment object of order @c K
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
      /** Get weighted Harrell-Davis estimator for quantile function
       *  @param p (INPUT) quantile probability in \f$[0, 1]\f$
       *  @return weighted Harrell-Davis quantile estimate
       *  @see https://arxiv.org/abs/2304.07265
       */
      double quantile
      ( const double                                     p    , 
        const Ostap::QuantileTypes::HarrellDavisType& /* t */ ) const ;
      // =====================================================================
      /** Get weighted Harrell-Davis estimator for quantile function (default)
       *  @param p (INPUT) quantile probability in \f$[0, 1]\f$
       *  @return weighted Harrell-Davis quantile estimate
       */
      double quantile ( const double p ) const ; 
      // =====================================================================
      /** Get weighted Harrell-Davis quantile estimates for a vector of probabilities
       *  @param p (INPUT) vector of quantile probabilities in \f$[0, 1]\f$
       *  @return vector of weighted Harrell-Davis quantile estimates
       */
      std::vector<double> quantiles ( const std::vector<double>& p ) const ; 
      // =====================================================================
    public:
      // =====================================================================
      /** get equidistant weighted quantiles bounded by @c low_edge() and @c high_edge()
       *  @tparam N number of interior grid points
       *  @param t (INPUT) Harrell-Davis estimator tag
       *  @return array of size @c N+2
       */
      template <unsigned short N>
      inline std::array<double,N+2>
      quantiles_
      ( const Ostap::QuantileTypes::HarrellDavisType&  t ) const 
      {
        std::array<double,N+2> result {} ;
        result.front() = this -> low_edge  () ;
        result.back () = this -> high_edge () ; 
        for ( std::size_t i = 1 ; i <= N ; ++ i )
        { result [ i ] = this->quantile ( i * 1.0 / ( N + 1 ) , t ) ; }
        return result ;        
      }
      // =====================================================================
      /** get equidistant weighted quantiles using default Harrell-Davis estimator
       *  @tparam N number of interior grid points
       *  @return array of size @c N+2
       */
      template <unsigned short N>
      inline std::array<double,N+2>
      quantiles_ () const 
      {
        const Ostap::QuantileTypes::HarrellDavisType t {} ;
        return this->template quantiles_<N> ( t ) ;
      }
      // =====================================================================
    public:
      // =====================================================================
      /** Estimates the weighted quantile @p p and its approximate
       *  @f$\pm 1\sigma@f$ range in data units using the effective sample
       * size @c nEff() and cumulative-weight rank shift.
       *
       * Weighted counterpart of @c ECDF::quantile_estimate(): instead of shifting
       * a raw index by @f$\pm\Delta k@f$, shifts the probability by
       * @f$\Delta p = \sqrt{p(1 - p) / N_{\text{eff}}}@f$ and evaluates
       * @c quantile() at the clamped boundaries.
       *
       * @param p  Quantile probability in @f$[0, 1]@f$.
       * @return @c ValueRange containing the nominal quantile and lower/upper bounds.
       */
      // ============================================================================
      ValueRange
      quantile_estimate
      ( const double                                     p     ,
        const Ostap::QuantileTypes::HarrellDavisType& /* t */ ) const ;
      // =====================================================================
      /** Estimates the weighted quantile @p p and its approximate
       *  @f$\pm 1\sigma@f$ range in data units using the effective sample
       * size @c nEff() and cumulative-weight rank shift.
       *
       * Weighted counterpart of @c ECDF::quantile_estimate(): instead of shifting
       * a raw index by @f$\pm\Delta k@f$, shifts the probability by
       * @f$\Delta p = \sqrt{p(1 - p) / N_{\text{eff}}}@f$ and evaluates
       * @c quantile() at the clamped boundaries.
       *
       * @param p  Quantile probability in @f$[0, 1]@f$.
       * @return @c ValueRange containing the nominal quantile and lower/upper bounds.
       */
      // ============================================================================
      ValueRange
      quantile_estimate
      ( const double p  ) const ;                  
      // =====================================================================      
    public:
      // =====================================================================
      /// project weighted data into a 1D ROOT histogram
      void project ( TH1& histo ) const ;
      // =====================================================================
    public: 
      // =====================================================================
      /// merge two WECDFs
      WECDF merge ( const WECDF& right ) const ;
      /// merge an ECDF into this WECDF
      WECDF merge ( const  ECDF& right ) const ;
      /// swap contents with another WECDF
      void  swap  ( WECDF& right ) ;
      // =====================================================================
    public:  // evaluate empirical characteristic function
      // =====================================================================
      /// evaluate weighted empirical characteristic function \f$\hat{\varphi}_w(t)\f$
      std::complex<double> ecf ( const double t ) const ;  
      // =====================================================================
    public:
      // =====================================================================
      /// scale all weights by factor @p s
      WECDF& scale ( const double s ) ;
      /// in-place weight scaling operator
      WECDF& operator*= ( const double s ) { return scale ( s ) ; } 
      // =====================================================================      
    public: 
      // =====================================================================
      /// cumulative sum of first @p n weights
      inline double sumw  ( const std::size_t n ) const
      { return size() <= n ? sumw () : std::accumulate ( m_data.begin () ,
                                       m_data.begin () + n  , 
                                       0.0             ,
                                      [] ( const double s , const Entry& entry ) -> double
                                      { return s + entry.weight  () ; } ) ; }
      // ======================================================================
      /// cumulative sum of first @p n squared weights
      inline double sumw2 ( const std::size_t n ) const
      { return size() <= n ? sumw2 () : std::accumulate ( m_data.begin () ,
                                        m_data.begin () + n  , 
                                        0.0             ,
                                        [] ( const double s , const Entry& entry ) -> double
                                        { return s + entry.weight2 () ; } ) ; }
      // ======================================================================
    public: 
      // ======================================================================
      /** Compute weighted rank of @p x in this @c WECDF.
       *
       *  For weights \f$w_k > 0\f$:
       *  - @c RankMode::Left  : \f$W_{<}(x) = \sum_{y_k < x} w_k\f$.
       *  - @c RankMode::Right : \f$W_{\le}(x) = \sum_{y_k \le x} w_k\f$.
       *
       *  When all weights are equal to 1, matches @c ECDF::rank(x, mode).
       *
       *  @param x    (INPUT) query abscissa
       *  @param mode (INPUT) tie-handling convention (default: @c RankMode::Right)
       *  @return cumulative weight rank in \f$[0, \mathrm{sumw}()]\f$
       */
      Rank rank
      ( const double   x    , 
        const RankMode mode = RankMode::Right ) const ;
      // =====================================================================
      /** Compute weighted mid-rank of @p x in this @c WECDF:
       *  \f$W_{<}(x) + \tfrac{1}{2} W_{=}(x)\f$.
       *
       *  Scales linearly under \f$w_k \mapsto c w_k\f$ (\f$c > 0\f$), so
       *  @c mid_rank(x)/sumw() equals Parzen's mid-distribution function
       *  \f$\tfrac{1}{2}(F(x^-) + F(x^+))\f$.
       *
       *  @param x (INPUT) query abscissa
       *  @return weighted mid-rank in \f$[0, \mathrm{sumw}()]\f$
       */
      MidRank mid_rank ( const double x ) const ;
      // =====================================================================
      /** Compute weighted ranks for all elements of @p sample in this @c WECDF
       *  using a single-pass \f$O(N + M)\f$ two-pointer scan.
       *
       *  @param sample (INPUT) sorted query @c ECDF sample
       *  @param mode   (INPUT) tie-handling convention (default: @c RankMode::Right)
       *  @return vector of weighted ranks aligned with @p sample
       */
      Ranks ranks
      ( const  ECDF&   sample , 
        const RankMode mode   = RankMode::Right ) const ;
      // =====================================================================
      /** Compute weighted ranks for all entries of @p sample in this @c WECDF
       *  using a single-pass \f$O(N + M)\f$ two-pointer scan.
       *
       *  @param sample (INPUT) sorted query @c WECDF sample
       *  @param mode   (INPUT) tie-handling convention (default: @c RankMode::Right)
       *  @return vector of weighted ranks aligned with @p sample
       */
      Ranks ranks
      ( const WECDF&   sample , 
        const RankMode mode   = RankMode::Right ) const ;
      // =====================================================================
      /** Compute weighted mid-ranks for all elements of @p sample in this @c WECDF
       *  using a single-pass \f$O(N + M)\f$ two-pointer scan.
       *
       *  @param sample (INPUT) sorted query @c ECDF sample
       *  @return vector of weighted mid-ranks aligned with @p sample
       */
      MidRanks mid_ranks ( const  ECDF& sample ) const ;
      // =====================================================================
      /** Compute weighted mid-ranks for all entries of @p sample in this @c WECDF
       *  using a single-pass \f$O(N + M)\f$ two-pointer scan.
       *
       *  @param sample (INPUT) sorted query @c WECDF sample
       *  @return vector of weighted mid-ranks aligned with @p sample
       */
      MidRanks mid_ranks ( const WECDF& sample ) const ;
      // =====================================================================
    public:
      // =====================================================================
      /** Compute integer rank of @p x in this @c ECDF.
       *
       *  - @c RankMode::Left  : count strictly less than @p x (@c std::lower_bound).
       *  - @c RankMode::Right : count less than or equal to @p x (@c std::upper_bound).
       *
       *  @param x    (INPUT) query abscissa
       *  @param mode (INPUT) tie-handling mode (default: @c RankMode::Right)
       *  @return integer rank in \f$[0, N]\f$
       */
      Ostap::Math::ECDF::Rank irank
      ( const double   x    ,
        const RankMode mode = RankMode::Right ) const ;
      // =====================================================================
    private:
      // =====================================================================
      /// partition invalid/non-finite entries to the end of @c [begin, end)
      inline Data::iterator remove_bad
      ( Data::iterator begin ,
        Data::iterator end   )
      { return std::remove_if ( begin ,
                                end   ,
                                [] ( const Entry& entry  ) -> bool
                                { return !entry.valid () ; } ) ; } 
      /// erase invalid/non-finite entries from @c m_data
      WECDF& cleanup () ;
      // =====================================================================
    private: 
      // =====================================================================
      /// container of sorted valid entries
      Data               m_data          {} ;
      /// true for complementary CDF
      bool               m_complementary { false } ; 
      /// running weighted statistics counter
      Ostap::WStatEntity m_counter       {} ;
      // ======================================================================
    } ; //                              The end of the class Ostap::Math::WECDF 
    // ========================================================================
    /// swap two WECDF instances
    inline void  swap      ( WECDF& left , WECDF& right ) { left.swap ( right ) ; }
    /// explicit merge helpers
    inline  ECDF merge     ( const  ECDF& a , const  ECDF& b ) { return a.merge ( b ) ; } 
    inline WECDF merge     ( const WECDF& a , const WECDF& b ) { return a.merge ( b ) ; } 
    inline WECDF merge     ( const WECDF& a , const  ECDF& b ) { return a.merge ( b ) ; } 
    inline WECDF merge     ( const  ECDF& a , const WECDF& b ) { return b.merge ( a ) ; } 
    /// addition operators for merging ECDF/WECDF
    inline WECDF operator+ ( const WECDF& a , const WECDF& b ) { return a.merge ( b ) ; } 
    inline WECDF operator+ ( const WECDF& a , const  ECDF& b ) { return a.merge ( b ) ; }
    inline WECDF operator+ ( const  ECDF& a , const WECDF& b ) { return b.merge ( a ) ; } 
    // ========================================================================
  } //                                         The end of namespace Ostap::Math
  // ==========================================================================
} //                                                 The end of namespace Ostap 
// ============================================================================
#endif // OSTAP_ECDF_H
// ============================================================================
