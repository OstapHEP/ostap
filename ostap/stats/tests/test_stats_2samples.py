#!/usr/bin/env python
# -*- coding: utf-8 -*-
# ==============================================================================
# @file ostap/stats/tests/test_stats_2samples.py 
# 2-samples test  
# Copyright (c) Ostap developpers.
# ==============================================================================
""" 2-samples test
"""
# ==============================================================================
from   ostap.stats.twosamples  import TwoSamples1DTest, TwoSamples1DToys 
from   ostap.plotting.canvas   import use_canvas
from   ostap.utils.root_utils  import batch_env
from   ostap.utils.utils4tests import light_tests
import ostap.logger.table      as     T
import random, array    
# ==============================================================================
from   ostap.logger.logger import getLogger 
logger = getLogger ( 'ostap.stats.tests_stats_2samples' )
# ==============================================================================
batch_env ( logger ) 
# =============================================================================
light , weak = light_tests ()

N1    =   500 if ( light or weak ) else  1000
N2    =  2000 if ( light or weak ) else 10000
NTOYS =   100 if ( light or weak ) else  1000 

seed  = 300 
logger.info ( 'Random seed %s' % seed )
random.seed ( 100 )
ds1 = array.array ( 'd' , ( random.gauss   (  0   , 1   ) for i in range ( N1 ) ) ) ## Gaussian 
ds2 = array.array ( 'd' , ( random.gauss   (  0   , 1   ) for i in range ( N2 ) ) ) ## the same  Gaussian 
ds3 = array.array ( 'd' , ( random.gauss   (  1.0 , 2.0 ) for i in range ( N2 ) ) ) ## shifted and scaled Gaussian 
ds4 = array.array ( 'd' , ( random.uniform ( -2.0 , 3.0 ) for i in range ( N2 ) ) ) ## shifted and scaled Uniform  
ds5 = array.array ( 'd' , ( random.gauss   (  0.5 , 5.0 if random.random () < 0.10 else 1.0 ) for i in range ( N2 ) ) ) ##
## "good"  test: ds1 vs ds2 
## "same"  test: ds1 vs ds1 
## "bad1"  test: ds1 vs ds3
## "bad2"  test: ds1 vs ds4  
## "bad3"  test: ds1 vs ds5  


# =============================================================================
def test_2samples_good () :
    
    logger = getLogger ( 'test_2samples_good' ) 
    
    test   = TwoSamples1DTest ( ds1 , ds2 )
    title  = 'Test good samples'
    logger.info ( '%s:\n%s' % ( title , test.table ( title = title , prefix = '# ' ) ) )

    toys   = TwoSamples1DToys ( ds1 , ds2 , nToys = NTOYS ) 
    title  = 'Toys good samples: %d toys' % NTOYS 
    logger.info ( '%s:\n%s' % ( title , toys.table ( title = title , prefix = '# ' ) ) )

    with use_canvas ( 'test_2samples_good/test'                    , wait = 1 ) : test.draw()    
    with use_canvas ( 'test_2samples_good/toys Kolmogorov-Smirnov' , wait = 1 ) : toys.draw ( 'KS' ) 
    with use_canvas ( 'test_2samples_good/toys Kuiper'             , wait = 1 ) : toys.draw ( 'K'  ) 
    with use_canvas ( 'test_2samples_good/toys Anderson-Darling'   , wait = 1 ) : toys.draw ( 'AD' ) 
    with use_canvas ( 'test_2samples_good/toys Cramers-von Mises'  , wait = 1 ) : toys.draw ( 'CM' )
    with use_canvas ( 'test_2samples_good/toys Zhang ZK'           , wait = 1 ) : toys.draw ( 'ZK' ) 
    with use_canvas ( 'test_2samples_good/toys Zhang ZA'           , wait = 1 ) : toys.draw ( 'ZA' ) 
    with use_canvas ( 'test_2samples_good/toys Zhang ZC'           , wait = 1 ) : toys.draw ( 'ZC' )
    with use_canvas ( 'test_2samples_good/toys Berk-Jones'         , wait = 1 ) : toys.draw ( 'BJ' )    
    with use_canvas ( 'test_2samples_good/toys Wasserstein/1'      , wait = 1 ) : toys.draw ( 'W1' )    
    with use_canvas ( 'test_2samples_good/toys Wasserstein/2'      , wait = 1 ) : toys.draw ( 'W2' )    
    with use_canvas ( 'test_2samples_good/toys Rosenblatt'         , wait = 1 ) : toys.draw ( 'R'  )    
    with use_canvas ( 'test_2samples_good/toys Watson U2'          , wait = 1 ) : toys.draw ( 'U2' )    
    with use_canvas ( 'test_2samples_good/toys Mann-Whitney'       , wait = 1 ) : toys.draw ( 'MW' )    
    with use_canvas ( 'test_2samples_good/toys symmetric Savage'   , wait = 1 ) : toys.draw ( 'S'  )    
    
# =============================================================================
def test_2samples_same () :
    
    logger = getLogger ( 'test_2samples_same' ) 
        
    test   = TwoSamples1DTest ( ds1 , ds1 )
    title  = 'Test same samples'
    logger.info ( '%s:\n%s' % ( title , test.table ( title = title , prefix = '# ' ) ) )

    toys   = TwoSamples1DToys ( ds1 , ds1 , nToys = NTOYS )
    title  = 'Toys same samples: %d toys' % NTOYS 
    logger.info ( '%s:\n%s' % ( title , toys.table ( title = title , prefix = '# ' ) ) )

    with use_canvas ( 'test_2samples_same/test'                    , wait = 1 ) : test.draw()    
    with use_canvas ( 'test_2samples_same/toys Kolmogorov-Smirnov' , wait = 1 ) : toys.draw ( 'KS' ) 
    with use_canvas ( 'test_2samples_same/toys Kuiper'             , wait = 1 ) : toys.draw ( 'K'  ) 
    with use_canvas ( 'test_2samples_same/toys Anderson-Darling'   , wait = 1 ) : toys.draw ( 'AD' ) 
    with use_canvas ( 'test_2samples_same/toys Cramers-von Mises'  , wait = 1 ) : toys.draw ( 'CM' ) 
    with use_canvas ( 'test_2samples_same/toys Zhang ZK'           , wait = 1 ) : toys.draw ( 'ZK' ) 
    with use_canvas ( 'test_2samples_same/toys Zhang ZA'           , wait = 1 ) : toys.draw ( 'ZA' ) 
    with use_canvas ( 'test_2samples_same/toys Zhang ZC'           , wait = 1 ) : toys.draw ( 'ZC' ) 

    with use_canvas ( 'test_2samples_same/toys Berk-Jones'         , wait = 1 ) : toys.draw ( 'BJ' )    
    with use_canvas ( 'test_2samples_same/toys Wasserstein/1'      , wait = 1 ) : toys.draw ( 'W1' )    
    with use_canvas ( 'test_2samples_same/toys Wasserstein/2'      , wait = 1 ) : toys.draw ( 'W2' )    
    with use_canvas ( 'test_2samples_same/toys Rosenblatt'         , wait = 1 ) : toys.draw ( 'R'  )    
    with use_canvas ( 'test_2samples_same/toys Watson U2'          , wait = 1 ) : toys.draw ( 'U2' )    
    with use_canvas ( 'test_2samples_same/toys Mann-Whitney'       , wait = 1 ) : toys.draw ( 'MW' )    
    with use_canvas ( 'test_2samples_same/toys symmetric Savage'   , wait = 1 ) : toys.draw ( 'S'  )    
    
# =============================================================================
def test_2samples_bad1 () :
    
    logger = getLogger ( 'test_2samples_bad1'  ) 
    
    test   = TwoSamples1DTest ( ds1 , ds3 )
    title  = 'Test bad/1 samples'
    logger.info ( '%s:\n%s' % ( title , test.table ( title = title , prefix = '# ' ) ) )

    toys   = TwoSamples1DToys ( ds1 , ds3 , nToys = NTOYS )
    title  = 'Toys bad/1 samples: %d toys ' % NTOYS 
    logger.info ( '%s:\n%s' % ( title , toys.table ( title = title , prefix = '# ' ) ) )
    
    with use_canvas ( 'test_2samples_bad1/test'                    , wait = 1 ) : test.draw()    
    with use_canvas ( 'test_2samples_bad1/toys Kolmogorov-Smirnov' , wait = 1 ) : toys.draw ( 'KS' ) 
    with use_canvas ( 'test_2samples_bad1/toys Kuiper'             , wait = 1 ) : toys.draw ( 'K'  ) 
    with use_canvas ( 'test_2samples_bad1/toys Anderson-Darling'   , wait = 1 ) : toys.draw ( 'AD' ) 
    with use_canvas ( 'test_2samples_bad1/toys Cramers-von Mises'  , wait = 1 ) : toys.draw ( 'CM' ) 
    with use_canvas ( 'test_2samples_bad1/toys Zhang ZK'           , wait = 1 ) : toys.draw ( 'ZK' ) 
    with use_canvas ( 'test_2samples_bad1/toys Zhang ZA'           , wait = 1 ) : toys.draw ( 'ZA' ) 
    with use_canvas ( 'test_2samples_bad1/toys Zhang ZC'           , wait = 1 ) : toys.draw ( 'ZC' ) 

    with use_canvas ( 'test_2samples_bad1/toys Berk-Jones'         , wait = 1 ) : toys.draw ( 'BJ' )    
    with use_canvas ( 'test_2samples_bad1/toys Wasserstein/1'      , wait = 1 ) : toys.draw ( 'W1' )    
    with use_canvas ( 'test_2samples_bad1/toys Wasserstein/2'      , wait = 1 ) : toys.draw ( 'W2' )    
    with use_canvas ( 'test_2samples_bad1/toys Rosenblatt'         , wait = 1 ) : toys.draw ( 'R'  )    
    with use_canvas ( 'test_2samples_bad1/toys Watson U2'          , wait = 1 ) : toys.draw ( 'U2' )    
    with use_canvas ( 'test_2samples_bad1/toys Mann-Whitney'       , wait = 1 ) : toys.draw ( 'MW' )    
    with use_canvas ( 'test_2samples_bad1/toys symmetric Savage'   , wait = 1 ) : toys.draw ( 'S'  )    
    
# =============================================================================
def test_2samples_bad2 () :
    
    logger = getLogger ( 'test_2samples_bad2'  ) 
    
    test   = TwoSamples1DTest ( ds1 , ds4 )
    title  = 'Test bad/2 samples'
    logger.info ( '%s:\n%s' % ( title , test.table ( title = title , prefix = '# ' ) ) )

    toys   = TwoSamples1DToys ( ds1 , ds4 , nToys = NTOYS )
    title  = 'Toys bad/2 samples: %d toys' % NTOYS 
    logger.info ( '%s:\n%s' % ( title , toys.table ( title = title , prefix = '# ' ) ) )
    
    with use_canvas ( 'test_2samples_bad2/test'                    , wait = 1 ) : test.draw()    
    with use_canvas ( 'test_2samples_bad2/toys Kolmogorov-Smirnov' , wait = 1 ) : toys.draw ( 'KS' ) 
    with use_canvas ( 'test_2samples_bad2/toys Kuiper'             , wait = 1 ) : toys.draw ( 'K'  ) 
    with use_canvas ( 'test_2samples_bad2/toys Anderson-Darling'   , wait = 1 ) : toys.draw ( 'AD' ) 
    with use_canvas ( 'test_2samples_bad2/toys Cramers-von Mises'  , wait = 1 ) : toys.draw ( 'CM' ) 
    with use_canvas ( 'test_2samples_bad2/toys Zhang ZK'           , wait = 1 ) : toys.draw ( 'ZK' ) 
    with use_canvas ( 'test_2samples_bad2/toys Zhang ZA'           , wait = 1 ) : toys.draw ( 'ZA' ) 
    with use_canvas ( 'test_2samples_bad2/toys Zhang ZC'           , wait = 1 ) : toys.draw ( 'ZC' )
    
    with use_canvas ( 'test_2samples_bad2/toys Berk-Jones'         , wait = 1 ) : toys.draw ( 'BJ' )    
    with use_canvas ( 'test_2samples_bad2/toys Wasserstein/1'      , wait = 1 ) : toys.draw ( 'W1' )    
    with use_canvas ( 'test_2samples_bad2/toys Wasserstein/2'      , wait = 1 ) : toys.draw ( 'W2' )    
    with use_canvas ( 'test_2samples_bad2/toys Rosenblatt'         , wait = 1 ) : toys.draw ( 'R'  )    
    with use_canvas ( 'test_2samples_bad2/toys Watson U2'          , wait = 1 ) : toys.draw ( 'U2' )    
    with use_canvas ( 'test_2samples_bad2/toys Mann-Whitney'       , wait = 1 ) : toys.draw ( 'MW' )    
    with use_canvas ( 'test_2samples_bad2/toys symmetric Savage'   , wait = 1 ) : toys.draw ( 'S'  )    



# =============================================================================
def test_2samples_bad3 () :
    
    logger = getLogger ( 'test_2samples_bad3'  ) 
    
    test   = TwoSamples1DTest ( ds1 , ds5 )
    title  = 'Test bad/3 samples'
    logger.info ( '%s:\n%s' % ( title , test.table ( title = title , prefix = '# ' ) ) )

    toys   = TwoSamples1DToys ( ds1 , ds5 , nToys = NTOYS )
    title  = 'Toys bad/3 samples: %d toys' % NTOYS 
    logger.info ( '%s:\n%s' % ( title , toys.table ( title = title , prefix = '# ' ) ) )
    
    with use_canvas ( 'test_2samples_bad3/test'                    , wait = 1 ) : test.draw()    
    with use_canvas ( 'test_2samples_bad3/toys Kolmogorov-Smirnov' , wait = 1 ) : toys.draw ( 'KS' ) 
    with use_canvas ( 'test_2samples_bad3/toys Kuiper'             , wait = 1 ) : toys.draw ( 'K'  ) 
    with use_canvas ( 'test_2samples_bad3/toys Anderson-Darling'   , wait = 1 ) : toys.draw ( 'AD' ) 
    with use_canvas ( 'test_2samples_bad3/toys Cramers-von Mises'  , wait = 1 ) : toys.draw ( 'CM' ) 
    with use_canvas ( 'test_2samples_bad3/toys Zhang ZK'           , wait = 1 ) : toys.draw ( 'ZK' ) 
    with use_canvas ( 'test_2samples_bad3/toys Zhang ZA'           , wait = 1 ) : toys.draw ( 'ZA' ) 
    with use_canvas ( 'test_2samples_bad3/toys Zhang ZC'           , wait = 1 ) : toys.draw ( 'ZC' )
    
    with use_canvas ( 'test_2samples_bad3/toys Berk-Jones'         , wait = 1 ) : toys.draw ( 'BJ' )    
    with use_canvas ( 'test_2samples_bad3/toys Wasserstein/1'      , wait = 1 ) : toys.draw ( 'W1' )    
    with use_canvas ( 'test_2samples_bad3/toys Wasserstein/2'      , wait = 1 ) : toys.draw ( 'W2' )    
    with use_canvas ( 'test_2samples_bad3/toys Rosenblatt'         , wait = 1 ) : toys.draw ( 'R'  )    
    with use_canvas ( 'test_2samples_bad3/toys Watson U2'          , wait = 1 ) : toys.draw ( 'U2' )    
    with use_canvas ( 'test_2samples_bad3/toys Mann-Whitney'       , wait = 1 ) : toys.draw ( 'MW' )    
    with use_canvas ( 'test_2samples_bad3/toys symmetric Savage'   , wait = 1 ) : toys.draw ( 'S'  )    


import math 
def zw_zc(x, y):
    n1, n2 = len(x), len(y)
    N = n1 + n2
    pooled = sorted([(v, 0) for v in x] + [(v, 1) for v in y], key=lambda t: t[0])
    r = [[], []]
    for m, (_, grp) in enumerate(pooled, start=1):
        r[grp].append(m)
    u = 0.0
    for ni, ri in ((n1, r[0]), (n2, r[1])):
        for j, Rij in enumerate(ri, start=1):
            a = ni / (j - 0.5) - 1.0
            b = N / (Rij - 0.5) - 1.0
            u += math.log(a) * math.log(b)
    return u / N  # исходная левосторонняя Z_C; с минусом для smaller = closer



# ===============================================================================
if '__main__' == __name__ :

    test_2samples_good ()
    test_2samples_same ()
    test_2samples_bad1 ()
    test_2samples_bad2 ()
    test_2samples_bad3 ()
    
    logger.info ( "same: %s " % -zw_zc ( ds1 , ds1 ) ) 
    logger.info ( "good: %s " % -zw_zc ( ds1 , ds2 ) ) 
    logger.info ( "bad1: %s " % -zw_zc ( ds1 , ds3 ) )
    logger.info ( "bad2: %s " % -zw_zc ( ds1 , ds4 ) )
    

    
# ===============================================================================
##                                                                        The END 
# ===============================================================================
                   
