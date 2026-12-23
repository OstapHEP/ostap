// ============================================================================
// Include files
// ============================================================================
// STD & STL
// ============================================================================
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <type_traits>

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
  // Safe C++17 bit_cast replacement (avoids undefined behavior from unions)
  // ==========================================================================
  template <typename To, typename From>
  inline To bit_cast( const From& src ) noexcept
  {
    static_assert( sizeof( To ) == sizeof( From ), "Sizes must match" );
    static_assert( std::is_trivially_copyable_v<To> && std::is_trivially_copyable_v<From>,
                   "Types must be trivially copyable" );
    To dst;
    std::memcpy( &dst, &src, sizeof( To ) );
    return dst;
  }

  // Metafunction to map float/double to their corresponding signed integer types
  template <typename T>
  using int_type_t = std::conditional_t<sizeof( T ) == 4, std::int32_t, std::int64_t>;

  // Metafunction to map float/double to their corresponding unsigned integer types
  template <typename T>
  using uint_type_t = std::conditional_t<sizeof( T ) == 4, std::uint32_t, std::uint64_t>;

  // ==========================================================================
  // Unified template for ULP distance calculation (C++17)
  // ==========================================================================
  // Note: For IEEE 754 values of opposite signs with large magnitudes (such as
  // -DBL_MAX and +0.1), the signed ULP distance can exceed INT64_MAX. We
  // explicitly guard against signed overflow in intmax_t arithmetic so that
  // callers never trigger undefined behavior.
  template <typename T>
  inline std::intmax_t _distance_impl_( const T a, const T b ) noexcept
  {
    static_assert( std::numeric_limits<T>::is_iec559, "Type must conform to IEEE 754 (IEC 559)" );

    if ( a == b ) { return 0; }
    if ( !std::isfinite( a ) || !std::isfinite( b ) )
    {
      return std::numeric_limits<std::intmax_t>::max();
    }

    // Preserve antisymmetry: dist(a, b) == -dist(b, a).
    if ( a > b )
    {
      const std::intmax_t rev = _distance_impl_( b, a );
      if ( rev == std::numeric_limits<std::intmax_t>::min() )
      {
        return std::numeric_limits<std::intmax_t>::max();
      }
      return -rev;
    }

    // Handle opposite signs via magnitudes relative to 0 with overflow clamping.
    if ( a < static_cast<T>( 0 ) && b > static_cast<T>( 0 ) )
    {
      const std::intmax_t dist_neg = _distance_impl_( -a, static_cast<T>( 0 ) );
      const std::intmax_t dist_pos = _distance_impl_( static_cast<T>( 0 ), b );
      constexpr std::intmax_t kMax = std::numeric_limits<std::intmax_t>::max();
      if ( dist_neg > kMax - dist_pos ) { return kMax; }
      return dist_neg + dist_pos;
    }

    // Canonicalize negative pairs to positive ordering so bit representations are monotonic.
    if ( b < static_cast<T>( 0 ) )
    {
      return _distance_impl_( -b, -a );
    }

    using IntT = int_type_t<T>;
    const auto ai = static_cast<std::intmax_t>( bit_cast<IntT>( a ) );
    const auto bi = static_cast<std::intmax_t>( bit_cast<IntT>( b ) );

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
  // Unified template for ULP stepping (C++17)
  // ==========================================================================
  // Steps `a` by `ulps` in IEEE 754 representation space without signed-integer
  // overflow UB. Note: when stepping across zero or past finite limits, the
  // result may become signed zero or +/-infinity; callers that require finite
  // clamping (such as low_edge/high_edge) check the output explicitly.
  template <typename T>
  inline T _next_impl_( const T a, const int_type_t<T> ulps ) noexcept
  {
    static_assert( std::numeric_limits<T>::is_iec559, "Type must conform to IEEE 754 (IEC 559)" );

    if ( 0 == ulps || !std::isfinite( a ) ) { return a; }

    // Mirror negative inputs to avoid sign-bit ordering issues in integer space.
    if ( a < static_cast<T>( 0 ) )
    {
      using IntT  = int_type_t<T>;
      using UIntT = uint_type_t<T>;
      // Compute -ulps in unsigned arithmetic to avoid UB when ulps == INT_MIN.
      const UIntT neg_ulps_u = static_cast<UIntT>( 0 ) - static_cast<UIntT>( ulps );
      const T stepped = _next_impl_( -a, static_cast<IntT>( neg_ulps_u ) );
      return -stepped;
    }

    using IntT  = int_type_t<T>;
    using UIntT = uint_type_t<T>;

    const UIntT ai_u = bit_cast<UIntT>( a );

    if ( ulps > 0 )
    {
      const UIntT step_u = static_cast<UIntT>( ulps );
      // Saturate at infinity representation if adding step_u would overflow UIntT.
      const UIntT max_u = std::numeric_limits<UIntT>::max();
      if ( step_u > max_u - ai_u )
      {
        return std::numeric_limits<T>::infinity();
      }
      const UIntT res_u = ai_u + step_u;
      return bit_cast<T>( res_u );
    }
    else
    {
      // Stepping downward from a >= 0: if magnitude is smaller than |ulps|,
      // cross through 0.0 into the negative domain.
      const UIntT step_u = static_cast<UIntT>( 0 ) - static_cast<UIntT>( ulps );
      if ( ai_u >= step_u )
      {
        const UIntT res_u = ai_u - step_u;
        return bit_cast<T>( res_u );
      }
      const UIntT rem_u = step_u - ai_u;
      // Start from +0.0 (bits == 0) and step `rem_u` in the negative direction.
      const T neg_mag = _next_impl_( static_cast<T>( 0 ), static_cast<IntT>( rem_u ) );
      return -neg_mag;
    }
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