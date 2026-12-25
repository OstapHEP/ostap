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
  // Unified template for ULP distance calculation (C++17 / C++20+)
  // ==========================================================================
  // Computes the signed ULP distance from `a` to `b` while guarding against
  // signed overflow and preserving antisymmetry: dist(a, b) == -dist(b, a).
  template <typename T>
  inline std::intmax_t _distance_impl_( const T a, const T b ) noexcept
  {
    static_assert( std::numeric_limits<T>::is_iec559, "Type must conform to IEEE 754 (IEC 559)" );

    using UIntT = uint_type_t<T>;
    constexpr UIntT mag_mask = ~UIntT{ 0 } >> 1;

    const UIntT ua = bit_cast<UIntT>( a );
    const UIntT ub = bit_cast<UIntT>( b );

    // +0.0 / -0.0 (and identical bit patterns for finite numbers)
    if ( ( ( ua & mag_mask ) == 0 && ( ub & mag_mask ) == 0 ) ||
         ( ua == ub && std::isfinite( a ) ) )
    {
      return 0;
    }

    // Non-finite inputs (NaN or infinities) saturate at INTMAX_MAX.
    if ( !std::isfinite( a ) || !std::isfinite( b ) )
    {
      return std::numeric_limits<std::intmax_t>::max();
    }

    // Preserve antisymmetry by delegating the reversed pair and negating.
    if ( a > b )
    {
      const std::intmax_t rev = _distance_impl_( b, a );
      if ( rev == std::numeric_limits<std::intmax_t>::min() )
      {
        return std::numeric_limits<std::intmax_t>::max();
      }
      return -rev;
    }

    // For opposite signs (a < 0 < b), sum the non-negative ULP distances from
    // 0 to |a| and from 0 to b. Note: passing (0, -a) rather than (-a, 0) is
    // critical so dist_neg is positive and does not cancel out dist_pos
    // (which previously caused ulps_distance_double(-1.0, 1.0) == 0).
    if ( a < static_cast<T>( 0 ) && b > static_cast<T>( 0 ) )
    {
      const std::intmax_t dist_neg = _distance_impl_( static_cast<T>( 0 ), -a );
      const std::intmax_t dist_pos = _distance_impl_( static_cast<T>( 0 ), b );
      constexpr std::intmax_t kMax = std::numeric_limits<std::intmax_t>::max();
      if ( dist_neg == kMax || dist_pos == kMax || dist_neg > kMax - dist_pos )
      {
        return kMax;
      }
      return dist_neg + dist_pos;
    }

    // Canonicalize negative pairs to positive ordering so bit representations
    // are monotonically ordered.
    if ( b < static_cast<T>( 0 ) )
    {
      return _distance_impl_( -b, -a );
    }

    using IntT = int_type_t<T>;
    const auto ai = static_cast<std::intmax_t>( bit_cast<IntT>( a ) );
    const auto bi = static_cast<std::intmax_t>( bit_cast<IntT>( b ) );

    // Clamp subtraction to [INTMAX_MIN, INTMAX_MAX] to avoid signed overflow UB.
    constexpr std::intmax_t kMax = std::numeric_limits<std::intmax_t>::max();
    constexpr std::intmax_t kMin = std::numeric_limits<std::intmax_t>::min();
    if ( bi > 0 && ai < kMin + bi ) { return kMin; }
    if ( bi < 0 && ai > kMax + bi ) { return kMax; }
    return bi - ai;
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

    // Zero step or non-finite inputs (NaN, +/-inf) are returned unchanged.
    if ( 0 == ulps || !std::isfinite( a ) ) { return a; }

    // IEEE 754 sign-bit mask (MSB) and infinity magnitude representation.
    // Computed from bit widths so it stays constexpr in both C++17 and C++20+.
    constexpr UIntT sign_bit  = UIntT{ 1 } << ( sizeof( UIntT ) * 8 - 1 );
    constexpr int   mant_bits = std::numeric_limits<T>::digits - 1;
    constexpr int   exp_bits  = static_cast<int>( sizeof( UIntT ) * 8 ) - mant_bits - 1;
    constexpr UIntT inf_mag   = ( ( UIntT{ 1 } << exp_bits ) - 1 ) << mant_bits;

    // Map IEEE 754 values into a monotonic signed-ordinal space:
    //   min_ord (-inf) < ... < sign_bit - mag (-denorm_min) < sign_bit (+0.0)
    //     < sign_bit + mag (+denorm_min) < ... < max_ord (+inf).
    // This makes ULP stepping and saturation uniform across zero and both signs.
    constexpr UIntT min_ord = sign_bit - inf_mag;
    constexpr UIntT max_ord = sign_bit + inf_mag;

    // Canonicalize -0.0 to +0.0 before extracting bits so signed-zero edge cases
    // do not introduce a spurious sign-bit offset.
    const T     clean_a = ( a == T{ 0 } ) ? T{ 0 } : a;
    const UIntT bits    = bit_cast<UIntT>( clean_a );
    const UIntT mag     = bits & ~sign_bit;
    const UIntT ord     = ( ( bits & sign_bit ) != 0 ) ? ( sign_bit - mag ) : ( sign_bit + mag );

    // Decode `ulps` direction and magnitude in unsigned arithmetic to avoid UB
    // when negating the minimum signed value (INT32_MIN / INT64_MIN).
    const bool  neg_step = ulps < 0;
    const UIntT steps    = neg_step ? ( UIntT{ 0 } - static_cast<UIntT>( ulps ) )
                                    : static_cast<UIntT>( ulps );

    // Advance in ordinal space with saturation at [-inf, +inf] instead of
    // wrapping across signed/unsigned boundaries into NaN.
    UIntT res_ord = ord;
    if ( neg_step )
    {
      res_ord = ( steps > ord - min_ord ) ? min_ord : ( ord - steps );
    }
    else
    {
      res_ord = ( steps > max_ord - ord ) ? max_ord : ( ord + steps );
    }

    // Convert back from ordinal space to IEEE 754 sign-magnitude representation.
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

// ============================================================================
/* Compute the lower edge value by shifting down by a given number of ULPs.
 *
 * Previously, this function computed `ulps_distance_double(-DBL_MAX, x)` to
 * clamp `ulps`. For values like `x = 0.1`, the distance across zero to
 * `-DBL_MAX` exceeded `INT64_MAX`, causing signed overflow (UB) and a bogus
 * `dist <= 0` early return of `-DBL_MAX`.
 *
 * Now we validate finiteness, handle `ulps == 0` and boundary saturation
 * directly, step downward via `prev_double`, and clamp the result to
 * `[-DBL_MAX, +DBL_MAX]` (also guarding against non-finite outputs).
 *
 * @param x      The input reference value (e.g., xmin)
 * @param ulps   The number of Units in the Last Place to shift down
 * @return       The computed lower edge value clamped to [-DBL_MAX, DBL_MAX]
 * @see          Ostap::Math::Lomont::prev_double
 */
// ============================================================================
double Ostap::Math::low_edge( const double x,
                              const unsigned int ulps )
{
  constexpr double min_limit = -std::numeric_limits<double>::max();
  constexpr double max_limit =  std::numeric_limits<double>::max();

  // Propagate NaN/Inf safely as min_limit (matching prior boundary behavior).
  if ( !std::isfinite( x ) ) { return min_limit; }
  if ( x <= min_limit )      { return min_limit; }
  if ( 0 == ulps )           { return std::min( x, max_limit ); }

  const double res = Ostap::Math::Lomont::prev_double( x, ulps );
  if ( !std::isfinite( res ) || res < min_limit ) { return min_limit; }
  if ( res > max_limit )                          { return max_limit; }
  return res;
}

// ============================================================================
/* Compute the upper edge value by shifting up by a given number of ULPs.
 *
 * Previously, this function computed `ulps_distance_double(x, +DBL_MAX)` to
 * clamp `ulps`. For values like `x = -0.1`, the distance across zero to
 * `+DBL_MAX` exceeded `INT64_MAX`, causing signed overflow (UB) and a bogus
 * `dist <= 0` early return of `+DBL_MAX`.
 *
 * Now we validate finiteness, handle `ulps == 0` and boundary saturation
 * directly, step upward via `next_double`, and clamp the result to
 * `[-DBL_MAX, +DBL_MAX]` (also guarding against non-finite outputs).
 *
 * @param x      The input reference value (e.g., xmax)
 * @param ulps   The number of Units in the Last Place to shift up
 * @return       The computed upper edge value clamped to [-DBL_MAX, DBL_MAX]
 * @see          Ostap::Math::Lomont::next_double
 */
// ============================================================================
double Ostap::Math::high_edge( const double x,
                               const unsigned int ulps )
{
  constexpr double min_limit = -std::numeric_limits<double>::max();
  constexpr double max_limit =  std::numeric_limits<double>::max();

  // Propagate NaN/Inf safely as max_limit (matching prior boundary behavior).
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