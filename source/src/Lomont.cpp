// ============================================================================
// Include files
// ============================================================================
// STD & STL
// ============================================================================
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <type_traits>
// ============================================================================
#if __cplusplus >= 202002L
#include <bit>
#endif
// ============================================================================
// Ostap
// ============================================================================
#include "Ostap/Lomont.h"

// ============================================================================
namespace
{
  // ==========================================================================
  // Compile-time checks for float/int32 and IEEE 754 compliance
  // ==========================================================================
  static_assert( std::numeric_limits<float>::is_specialized &&
                 std::numeric_limits<std::int32_t>::is_specialized &&
                 std::numeric_limits<std::uint32_t>::is_specialized &&
                 sizeof( float ) == sizeof( std::int32_t ) &&
                 sizeof( float ) == sizeof( std::uint32_t ) &&
                 31 == std::numeric_limits<std::int32_t>::digits &&
                 32 == std::numeric_limits<std::uint32_t>::digits &&
                 std::numeric_limits<float>::is_iec559,
                 "FAILED FLOAT/INT32 OR IEEE 754 ASSUMPTIONS" );

  // ==========================================================================
  // Compile-time checks for double/int64 and IEEE 754 compliance
  // ==========================================================================
  static_assert( std::numeric_limits<double>::is_specialized &&
                 std::numeric_limits<std::int64_t>::is_specialized &&
                 std::numeric_limits<std::uint64_t>::is_specialized &&
                 sizeof( double ) == sizeof( std::int64_t ) &&
                 sizeof( double ) == sizeof( std::uint64_t ) &&
                 63 == std::numeric_limits<std::int64_t>::digits &&
                 64 == std::numeric_limits<std::uint64_t>::digits &&
                 std::numeric_limits<double>::is_iec559,
                 "FAILED DOUBLE/INT64 OR IEEE 754 ASSUMPTIONS" );

  // ==========================================================================
  // Safe bit_cast: uses std::bit_cast on C++20+, memcpy fallback on C++17
  // ==========================================================================
  template <typename To, typename From>
#if __cplusplus >= 202002L
  constexpr To bit_cast( const From& src ) noexcept
#else
  inline To bit_cast( const From& src ) noexcept
#endif
  {
    static_assert( sizeof( To ) == sizeof( From ), "Sizes must match" );
    static_assert( std::is_trivially_copyable_v<To> && std::is_trivially_copyable_v<From>,
                   "Types must be trivially copyable" );
#if __cplusplus >= 202002L
    return std::bit_cast<To>( src );
#else
    To dst;
    std::memcpy( &dst, &src, sizeof( To ) );
    return dst;
#endif
  }

  // Metafunction mapping IEEE 754 float/double to matching signed integer types.
  template <typename T>
  using int_type_t = std::conditional_t<sizeof( T ) == 4, std::int32_t, std::int64_t>;

  // Metafunction mapping IEEE 754 float/double to matching unsigned integer types.
  template <typename T>
  using uint_type_t = std::conditional_t<sizeof( T ) == 4, std::uint32_t, std::uint64_t>;

  // ==========================================================================
  // Unified non-recursive template for ULP distance calculation (C++17/C++20+)
  // ==========================================================================
  template <typename T>
  inline std::intmax_t _distance_impl_( const T a, const T b ) noexcept
  {
    static_assert( std::numeric_limits<T>::is_iec559, "Type must conform to IEEE 754 (IEC 559)" );

    using UIntT = uint_type_t<T>;
    constexpr UIntT sign_bit  = UIntT{ 1 } << ( sizeof( UIntT ) * 8 - 1 );
    constexpr UIntT mag_mask  = ~sign_bit;
    constexpr int   mant_bits = std::numeric_limits<T>::digits - 1;
    constexpr int   exp_bits  = static_cast<int>( sizeof( UIntT ) * 8 ) - mant_bits - 1;
    constexpr UIntT inf_mag   = ( ( UIntT{ 1 } << exp_bits ) - 1 ) << mant_bits;

    constexpr std::intmax_t kMax  = std::numeric_limits<std::intmax_t>::max();
    constexpr std::intmax_t kMin  = std::numeric_limits<std::intmax_t>::min();
    constexpr UIntT         max_u = static_cast<UIntT>( kMax );

    const UIntT ua = bit_cast<UIntT>( a );
    const UIntT ub = bit_cast<UIntT>( b );
    const UIntT ma = ua & mag_mask;
    const UIntT mb = ub & mag_mask;

    // NaN or Inf: saturate to INTMAX_MAX (same-sign infinities have distance 0).
    if ( ma > inf_mag || mb > inf_mag ) { return kMax; }
    if ( ma == inf_mag || mb == inf_mag )
    {
      if ( ma == inf_mag && mb == inf_mag && ( ( ua & sign_bit ) == ( ub & sign_bit ) ) )
      {
        return 0;
      }
      return kMax;
    }

    // Map IEEE 754 finite values (including +/-0.0 and FTZ zeros) to one
    // monotonic ordinal space centered at sign_bit.
    const UIntT ord_a = ( ma == 0 ) ? sign_bit
                                   : ( ( ( ua & sign_bit ) != 0 ) ? ( sign_bit - ma )
                                                                   : ( sign_bit + ma ) );
    const UIntT ord_b = ( mb == 0 ) ? sign_bit
                                   : ( ( ( ub & sign_bit ) != 0 ) ? ( sign_bit - mb )
                                                                   : ( sign_bit + mb ) );

    if ( ord_b >= ord_a )
    {
      const UIntT diff = ord_b - ord_a;
      return ( diff > max_u ) ? kMax : static_cast<std::intmax_t>( diff );
    }

    const UIntT diff = ord_a - ord_b;
    if ( diff > max_u ) { return kMin; }
    return -static_cast<std::intmax_t>( diff );
  }

  inline std::intmax_t _distance_float_( const float a, const float b ) noexcept
  {
    return _distance_impl_( a, b );
  }

  inline std::intmax_t _distance_double_( const double a, const double b ) noexcept
  {
    return _distance_impl_( a, b );
  }

  // ==========================================================================
  // Unified template for ULP stepping (C++17 / C++20+)
  // ==========================================================================
  template <typename T>
  inline T _next_impl_( const T a, const int_type_t<T> ulps ) noexcept
  {
    static_assert( std::numeric_limits<T>::is_iec559, "Type must conform to IEEE 754 (IEC 559)" );
    using UIntT = uint_type_t<T>;

    if ( 0 == ulps || !std::isfinite( a ) ) { return a; }

    constexpr UIntT sign_bit  = UIntT{ 1 } << ( sizeof( UIntT ) * 8 - 1 );
    constexpr int   mant_bits = std::numeric_limits<T>::digits - 1;
    constexpr int   exp_bits  = static_cast<int>( sizeof( UIntT ) * 8 ) - mant_bits - 1;
    constexpr UIntT inf_mag   = ( ( UIntT{ 1 } << exp_bits ) - 1 ) << mant_bits;

    constexpr UIntT min_ord = sign_bit - inf_mag;
    constexpr UIntT max_ord = sign_bit + inf_mag;

    const T     clean_a = ( a == T{ 0 } ) ? T{ 0 } : a;
    const UIntT bits    = bit_cast<UIntT>( clean_a );
    const UIntT mag     = bits & ~sign_bit;
    const UIntT ord     = ( ( bits & sign_bit ) != 0 ) ? ( sign_bit - mag ) : ( sign_bit + mag );

    const bool  neg_step = ulps < 0;
    const UIntT steps    = neg_step ? ( UIntT{ 0 } - static_cast<UIntT>( ulps ) )
                                    : static_cast<UIntT>( ulps );

    UIntT res_ord = ord;
    if ( neg_step )
    {
      res_ord = ( steps > ord - min_ord ) ? min_ord : ( ord - steps );
    }
    else
    {
      res_ord = ( steps > max_ord - ord ) ? max_ord : ( ord + steps );
    }

    if ( res_ord >= sign_bit )
    {
      return bit_cast<T>( res_ord - sign_bit );
    }
    return bit_cast<T>( sign_bit | ( sign_bit - res_ord ) );
  }

  inline float _next_float_( const float a, const std::int32_t ulps ) noexcept
  {
    return _next_impl_( a, ulps );
  }

  inline double _next_double_( const double a, const std::int64_t ulps ) noexcept
  {
    return _next_impl_( a, ulps );
  }

  // ==========================================================================
  inline bool _compare_float_( const float a,
                               const float b,
                               const unsigned short maxULPs ) noexcept
  {
    const std::intmax_t diff = _distance_float_( a, b );
    const std::intmax_t abs_diff =
      ( diff == std::numeric_limits<std::intmax_t>::min() )
        ? std::numeric_limits<std::intmax_t>::max()
        : std::abs( diff );
    return abs_diff <= static_cast<std::intmax_t>( maxULPs );
  }

  // ==========================================================================
  inline bool _compare_double_( const double a,
                                const double b,
                                const unsigned int maxULPs ) noexcept
  {
    const std::intmax_t diff = _distance_double_( a, b );
    const std::intmax_t abs_diff =
      ( diff == std::numeric_limits<std::intmax_t>::min() )
        ? std::numeric_limits<std::intmax_t>::max()
        : std::abs( diff );
    return abs_diff <= static_cast<std::intmax_t>( maxULPs );
  }

} // namespace

// ============================================================================
// Implementation of public functions declared in Ostap/Lomont.h
// ============================================================================

bool Ostap::Math::Lomont::compare_float( const float a,
                                         const float b,
                                         const unsigned short maxULPs )
{
  return a == b || _compare_float_( a, b, maxULPs );
}

float Ostap::Math::Lomont::next_float( const float a,
                                       const unsigned short ulps )
{
  return _next_float_( a, static_cast<std::int32_t>( ulps ) );
}

float Ostap::Math::Lomont::prev_float( const float a,
                                       const unsigned short ulps )
{
  return _next_float_( a, -static_cast<std::int32_t>( ulps ) );
}

bool Ostap::Math::Lomont::compare_double( const double a,
                                          const double b,
                                          const unsigned int maxULPs )
{
  return a == b || _compare_double_( a, b, maxULPs );
}

double Ostap::Math::Lomont::next_double( const double a,
                                         const unsigned int ulps )
{
  return _next_double_( a, static_cast<std::int64_t>( ulps ) );
}

double Ostap::Math::Lomont::prev_double( const double a,
                                         const unsigned int ulps )
{
  return _next_double_( a, -static_cast<std::int64_t>( ulps ) );
}

std::intmax_t Ostap::Math::Lomont::ulps_distance_float( const float a,
                                                        const float b )
{
  return _distance_float_( a, b );
}

std::intmax_t Ostap::Math::Lomont::ulps_distance_double( const double a,
                                                         const double b )
{
  return _distance_double_( a, b );
}

std::int32_t Ostap::Math::Lomont::float2int( const float v )
{
  return bit_cast<std::int32_t>( v );
}

float Ostap::Math::Lomont::int2float( const std::int32_t i )
{
  return bit_cast<float>( i );
}

std::int64_t Ostap::Math::Lomont::double2int( const double v )
{
  return bit_cast<std::int64_t>( v );
}

double Ostap::Math::Lomont::int2double( const std::int64_t i )
{
  return bit_cast<double>( i );
}

// ============================================================================
//  Low & High edges
// ============================================================================

double Ostap::Math::low_edge( const double x,
                              const unsigned int ulps )
{
  constexpr double min_limit = -std::numeric_limits<double>::max();
  constexpr double max_limit =  std::numeric_limits<double>::max();

  if ( !std::isfinite( x ) ) { return min_limit; }
  if ( x <= min_limit )      { return min_limit; }
  if ( 0 == ulps )           { return std::min( x, max_limit ); }

  const double res = Ostap::Math::Lomont::prev_double( x, ulps );
  if ( !std::isfinite( res ) || res < min_limit ) { return min_limit; }
  if ( res > max_limit )                          { return max_limit; }
  return res;
}

double Ostap::Math::high_edge( const double x,
                               const unsigned int ulps )
{
  constexpr double min_limit = -std::numeric_limits<double>::max();
  constexpr double max_limit =  std::numeric_limits<double>::max();

  if ( !std::isfinite( x ) ) { return max_limit; }
  if ( x >= max_limit )      { return max_limit; }
  if ( 0 == ulps )           { return std::max( x, min_limit ); }

  const double res = Ostap::Math::Lomont::next_double( x, ulps );
  if ( !std::isfinite( res ) || res > max_limit ) { return max_limit; }
  if ( res < min_limit )                          { return min_limit; }
  return res;
}

// ============================================================================
//                                                                      The END
// ============================================================================