#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
# Copyright (c) Ostap developpers.
# =============================================================================
## @file ostap/math/tests/test_math_lomont.py
# =============================================================================
""" Test script for Lomont-machinery
"""
# =============================================================================
from   ostap.core.core          import Ostap
from   ostap.utils.root_utils   import batch_env
import math
# =============================================================================
# logging
# =============================================================================
from ostap.logger.logger import getLogger
logger = getLogger ( 'ostap.test_math_lomont' )
# =============================================================================
## set batch from environment
batch_env ( logger )
# =============================================================================
Lomont    = Ostap.Math.Lomont
high_edge = Ostap.Math.high_edge
low_edge  = Ostap.Math.low_edge
dbl_max   = math.nextafter( math.inf, 0.0 )
intmax    = ( 1 << 63 ) - 1

def test_lomont () :

    # Opposite-sign distance, antisymmetry, and ULP comparison checks
    d_opp = Lomont.ulps_distance_double( -1.0, 1.0 )
    assert d_opp == 9214364837600034816, f"unexpected dist(-1, 1): {d_opp}"
    assert Lomont.ulps_distance_double( 1.0, -1.0 ) == -d_opp
    assert not Lomont.compare_double( -1.0, 1.0 )
    assert not Lomont.compare_double( -1.0, 1.0, 10 )
    assert not Lomont.compare_double( -1.0, 1.0, 0xFFFFFFFF )

    # Signed-zero equivalence and stepping across zero
    assert Lomont.ulps_distance_double( -0.0, 0.0 ) == 0
    assert Lomont.compare_double( -0.0, 0.0, 0 )

    n_pos = Lomont.next_double( -0.0, 1 )
    p_pos = Lomont.prev_double( -0.0, 1 )
    if not ( n_pos > 0.0 and p_pos < 0.0 ) :
        for label, val in ( ( "-0.0", -0.0 ), ( "n_pos", n_pos ), ( "p_pos", p_pos ) ) :
            bits = Lomont.double2int( val )
            logger.error(
                f"{label}: val={val!r} bits={bits} (0x{bits & 0xFFFFFFFFFFFFFFFF:016x}) "
                f"sign={math.copysign( 1.0, val )} isfinite={math.isfinite( val )}"
            )
        logger.error(
            f"ulps_distance_double(p_pos, n_pos)={Lomont.ulps_distance_double( p_pos, n_pos )}"
        )
        logger.error(
            f"next_double(0.0, 1)={Lomont.next_double( 0.0, 1 )!r}, "
            f"prev_double(0.0, 1)={Lomont.prev_double( 0.0, 1 )!r}"
        )
    assert n_pos > 0.0 and p_pos < 0.0
    assert Lomont.ulps_distance_double( p_pos, n_pos ) == 2

    # Step roundtrip, zero step, and non-finite propagation
    shifted = Lomont.next_double( 1.5, 100 )
    assert Lomont.ulps_distance_double( 1.5, shifted ) == 100
    assert Lomont.prev_double( shifted, 100 ) == 1.5
    assert Lomont.next_double( 1.5, 0 ) == 1.5
    assert Lomont.prev_double( 1.5, 0 ) == 1.5
    assert math.isinf( Lomont.next_double( math.inf, 10 ) )
    assert math.isinf( Lomont.prev_double( -math.inf, 10 ) )
    assert math.isnan( Lomont.next_double( math.nan, 10 ) )
    assert math.isnan( Lomont.prev_double( math.nan, 10 ) )

    # Overflow saturation across zero and negative-pair canonicalization
    assert Lomont.ulps_distance_double( -dbl_max, 0.1 ) == intmax
    assert Lomont.ulps_distance_double( -0.1, dbl_max ) == intmax
    assert Lomont.ulps_distance_double( -2.0, -1.0 ) == -Lomont.ulps_distance_double( -1.0, -2.0 )

    # Subnormals and float-path sanity checks
    tiny = math.nextafter( 0.0, 1.0 )
    assert Lomont.ulps_distance_double( -tiny, tiny ) == 2
    assert Lomont.ulps_distance_float( -1.0, 1.0 ) > 0
    assert not Lomont.compare_float( -1.0, 1.0, 10 )
    assert Lomont.ulps_distance_float( -0.0, 0.0 ) == 0

    # Bit-cast roundtrip checks for double
    for v in ( -0.0, 0.0, -1.0, 1.0, math.pi ) :
        bits = Lomont.double2int( v )
        back = Lomont.int2double( bits )
        assert math.copysign( 1.0, back ) == math.copysign( 1.0, v )
        if v != 0.0 :
            assert back == v

    # Edge clamping across zero and on non-finite inputs
    assert math.isfinite( low_edge( 0.1, 100 ) )
    assert math.isfinite( high_edge( -0.1, 100 ) )
    assert low_edge( -dbl_max, 100 ) == -dbl_max
    assert high_edge( dbl_max, 100 ) == dbl_max
    assert low_edge( math.nan, 10 ) == -dbl_max
    assert high_edge( math.nan, 10 ) == dbl_max

    checks = [
        ( "dist(-1, 1)",     d_opp ),
        ( "cmp(-1, 1)",      Lomont.compare_double( -1.0, 1.0 ) ),
        ( "cmp(-1, 1, 10)",  Lomont.compare_double( -1.0, 1.0, 10 ) ),
        ( "dist(-0, 0)",     Lomont.ulps_distance_double( -0.0, 0.0 ) ),
        ( "next(-0, 1)",     n_pos ),
        ( "prev(-0, 1)",     p_pos ),
        ( "dist(-tiny, t)",  Lomont.ulps_distance_double( -tiny, tiny ) ),
        ( "dist(-max, 0.1)", Lomont.ulps_distance_double( -dbl_max, 0.1 ) ),
        ( "low(0.1)",        low_edge( 0.1, 100 ) ),
        ( "high(-0.1)",      high_edge( -0.1, 100 ) ),
        ( "low(nan)",        low_edge( math.nan, 10 ) ),
        ( "high(nan)",       high_edge( math.nan, 10 ) ),
    ]

    for name, val in checks :
        logger.info ( f"{name:16s} -> {val!r}" )

# =============================================================================
if '__main__' == __name__ :

    test_lomont ()

# =============================================================================
##                                                                      The END
# =============================================================================
