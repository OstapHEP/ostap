#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
## @file ostap/tools/tests/test_tools_reweight2.py
#  Test for 2D-reweighting machinery
#  @author Vanya BELYAEV Ivan.Belyaev@itep.ru
#  @date 2014-05-11
# =============================================================================
"""Test for 2D-reweighting machinery
"""
# =============================================================================
__version__ = "$Revision:"
__author__  = "Vanya BELYAEV Ivan.Belyaev@itep.ru"
__date__    = "2014-05-10"
__all__     = ()  ## nothing to be imported 
# =============================================================================
## ATTENTION! 
import os 
os.environ [ "OMP_NUM_THREADS"      ]  = "1"
os.environ [ "MKL_NUM_THREADS"      ]  = "1"
os.environ [ "OPENBLAS_NUM_THREADS" ]  = "1"
# =============================================================================
from   ostap.core.core          import VE  
from   ostap.utils.timing       import timing
from   ostap.utils.basic        import numcpu, is_ci  
from   ostap.logger.colorized   import allright  
from   ostap.plotting.canvas    import use_canvas
from   ostap.utils.cleanup      import CleanUp
from   ostap.utils.root_utils   import batch_env
from   ostap.histos.histos      import h1_axis, h2_axes
from   ostap.logger.symbols     import iteration, plus_minus, p_value_percent_expr , trophy 
from   ostap.logger.pretty      import pretty_float 
from   ostap.utils.memory       import memory_usage, delta_ram
from   ostap.utils.progress_bar import progress_bar
from   ostap.stats.tools        import hasLightGBM, hasXGBoost, hasCatBoost
from   ostap.utils.utils4tests  import light_tests, active_test 
import ostap.stats.gof_np       as     GnP 
import ostap.io.zipshelve       as     DBASE
import ostap.logger.table       as     T
import ostap.core.pyrouts    
import ROOT, random, math, os, time 
# =============================================================================
# logging 
# =============================================================================
from ostap.logger.logger import getLogger
logger = getLogger ( 'ostap.test_tools_reweight2' )
# =============================================================================    
logger.info ( 'Test for 2D-Reweighting machinery')
# ============================================================================
## set batch from environment 
batch_env ( logger )
# =============================================================================
light , weak = light_tests ( 8 )
random_freq  = 0.10

if   light : logger.warning ( "CONTINUOUS_INTEGRATION: run *LIGHT* version of tests" ) 
elif weak  : logger.warning ( "Machine is not powerful enough: reduce some tests"    )
# =============================================================================

testdata      = CleanUp.tempfile ( suffix = '.root' , prefix ='ostap-test-tools-reweight2-' )
tag_data      = 'DATA2_histogram'
tag_datax     = 'DATAX_histogram'
tag_datay     = 'DATAY_histogram'
tag_mc        = 'MC2_tree'
tag_data_tree = 'DATA_tree'

dbname        = CleanUp.tempfile ( suffix = '.db' , prefix ='ostap-test-tools-reweight2-'   )

if os.path.exists ( testdata ) : os.remove ( testdata ) 
if os.path.exists ( dbname   ) : os.remove ( dbname   )

import ostap.parallel.kisa


N1 = 10000
N2 =  5000

if light or weak : 
    
    N1 = 2000 
    N2 = 2000 

xmax     = 20.0
ymax     = 15.0 

def prepare_data ( ) : 
    #
        
    seed =  1234567890 
    random.seed ( seed ) 
    logger.info ( 'Test *RANDOM* data will be generated/seed=%s' % seed  )   
    ## prepare "data" histograms:
    # 1) 2D histograms
    ix , iy  = 30 , 30
    hdata    = h2_axes ( [ xmax/ix*i for i in range ( ix + 1 ) ] ,
                         [ ymax/iy*i for i in range ( iy + 1 ) ] )
    # 2) non-equal binning 1D histograms for x-component    
    hxdata   = h1_axis ( [    i      for i in range ( 5  ) ] +
                         [  5+i*0.2  for i in range ( 50 ) ] +
                         [ 15+i      for i in range ( 6  ) ] )
    # 2) equal binning 1D histograms for y-component    
    hydata   = h1_axis ( [ i*0.5     for i in range ( 31 ) ] )

    assert hdata .xmax() == xmax , 'XMAX is invalid!'
    assert hdata .ymax() == ymax , 'YMAX is invalid!'
    assert hxdata.xmax() == xmax , 'XMAX is invalid!'
    assert hydata.xmax() == ymax , 'XMAX is invalid!'

    with ROOT.TFile.Open ( testdata ,'recreate') as mc_file:
        
        mc_file.cd() 
        
        datatree  = ROOT.TTree ( tag_data_tree , 'data-tree' )
        datatree .SetDirectory ( mc_file ) 
        
        from array import array 
        xvar = array  ( 'f', [0])
        yvar = array  ( 'f', [0])
        datatree.Branch ( 'x' , xvar , 'x/F' )
        datatree.Branch ( 'y' , yvar , 'y/F' )
    
        for i in  progress_bar ( range ( N1 ) ) :

            x , y = -1, -1

            while not 0 <= x < xmax or not 0 <= y < ymax :
                
                v1 = random.gauss ( 0 , 3 )
                v2 = random.gauss ( 0 , 2 )
                
                x  =  5 + v1 + v2   
                y  = 12 + v1 - v2
                
            hdata .Fill ( x , y )
            hxdata.Fill ( x )
            hydata.Fill ( y )
 
            xvar [ 0 ] = x 
            yvar [ 0 ] = y
            
            datatree.Fill()

            
        for i in  progress_bar ( range ( N1 ) ) :

            x , y = -1 , -1

            while not 0 <= x < xmax or not 0 <= y < ymax :
                
                v1 = random.gauss ( 0 , 3 )
                v2 = random.gauss ( 0 , 2 )

                x  = 15 + v1 
                y  =  4 + v2    
                
            hdata .Fill ( x , y )
            hxdata.Fill ( x )
            hydata.Fill ( y )
 
            xvar [ 0 ] = x 
            yvar [ 0 ] = y
            
            datatree.Fill()
            
        for i in progress_bar (  range ( N1 ) ) :

            x , y = -1 , -1

            while not 0 <= x < xmax or not 0 <= y < ymax :
                
                v1 = random.gauss ( 0 , 3 )
                v2 = random.gauss ( 0 , 2 )

                x  = 15 + v1 - v2  
                y  = 12 + v1 + v2     
                
            hdata .Fill ( x , y )
            hxdata.Fill ( x )
            hydata.Fill ( y )
 
            xvar [ 0 ] = x 
            yvar [ 0 ] = y
            
            datatree.Fill()


        for i in progress_bar ( range ( 0 ,  4 * N1 ) ) :
            
            x = random.uniform ( 0 , xmax ) 
            y = random.uniform ( 0 , ymax )
            
            hdata .Fill ( x , y )
            hxdata.Fill ( x )
            hydata.Fill ( y )
            
            xvar [ 0 ] = x 
            yvar [ 0 ] = y
            
            datatree.Fill()
            
        datatree.Write()
        
        ## write the histogram 
        mc_file [ tag_data  ] = hdata
        mc_file [ tag_datax ] = hxdata
        mc_file [ tag_datay ] = hydata
        
        mctree  = ROOT.TTree ( tag_mc , 'mc-tree' )
        mctree .SetDirectory ( mc_file ) 
        
        from array import array 
        xvar = array  ( 'f', [ 0.0 ] )
        yvar = array  ( 'f', [ 0.0 ] )
        mctree.Branch ( 'x' , xvar , 'x/F' )
        mctree.Branch ( 'y' , yvar , 'y/F' )

        for i in  progress_bar ( range ( 2 * N2 ) ) :

            xv = random.uniform ( 0 , xmax ) 
            yv = random.uniform ( 0 , ymax ) 

            xvar [ 0 ] = xv 
            yvar [ 0 ] = yv
            
            mctree.Fill()
            
        fx = lambda x : ( x/10.0-1 ) ** 2
        fy = lambda y : ( y/ 7.5-1 ) ** 2
        

        for i in  progress_bar ( range ( N2 ) ) :
            
            while True : 
                xv = random.uniform ( 0 , xmax )
                if random.uniform   ( 0 ,  1 ) < fx ( xv ) : break
                
            while True : 
                yv = random.uniform ( 0 , ymax )
                if random.uniform   ( 0 ,  1 ) < fy ( yv ) : break 
                
            xvar [ 0 ] = xv 
            yvar [ 0 ] = yv
            
            mctree.Fill()

            
        mctree.Write()
        mc_file.ls()


if not os.path.exists( testdata ) :
    with timing ( "Prepare input data" , logger = logger ) :
        prepare_data ()


# =============================================================================
## Read data from DB
# =============================================================================
with ROOT.TFile.open ( testdata , 'r' ) as dbroot : 
    logger.info ( 'Test data is fetched from DBASE "%s"' % testdata )   
    dbroot.ls()
    hdata    = dbroot [ tag_data  ].clone() 
    hxdata   = dbroot [ tag_datax ].clone()
    hydata   = dbroot [ tag_datay ].clone()
    
datatree = ROOT.TChain ( tag_data_tree , files = testdata ) 
mctree   = ROOT.TChain ( tag_mc        , files = testdata ) 
datastat = datatree.statCov ( [ 'x' , 'y' ] )        
# =============================================================================
## prebook MC histograms
# =============================================================================
ix , iy  = 45 , 25  # #DATA
ix , iy  = 25 , 25 
## ix , iy  = 35 , 22
## ix , iy  = 60 , 40
hmc  = h2_axes ( [ 20.0/ix*i for i in range ( ix + 1 ) ] ,
                 [ 15.0/iy*i for i in range ( iy + 1 ) ] )
## hmc = hdata.clone()

ix , iy  = 65 , 60
ix , iy  = 50 , 50
hmcx = h1_axis ( [ 20.0/ix*i for i in range ( ix + 1 ) ] )
hmcy = h1_axis ( [ 15.0/iy*i for i in range ( iy + 1 ) ] )

assert hmc .xmax() == xmax , 'XMAX is invalid!'
assert hmc .ymax() == ymax , 'YMAX is invalid!'
assert hmcx.xmax() == xmax , 'XMAX is invalid!'
assert hmcy.xmax() == ymax , 'XMAX is invalid!'


## check database 
if not os.path.exists( dbname ) :
    with DBASE.open ( dbname , 'c' ) : ##  create new empty db 
        logger.info("Create new weights DBASE '%s'" % dbname ) 
else :
    logger.info("Existing weights DBASE '%s' will be used" % dbname ) 

# =============================================================================
## the name of the weight-variable
weight_name = 'weight'

# =============================================================================
## make reweighting iterations

from   ostap.tools.reweight           import Weight, makeWeights,  WeightingPlot, W2Data  
from   ostap.fitting.pyselectors      import Variable 
import ostap.parallel.parallel_fill

# =============================================================================
## configuration of reweighting 
weightings = (
    ## variable          address in DB    
    Weight.Var (  'x'      , 'x-reweight'  ) , 
    Weight.Var (  'y'      , 'y-reweight'  ) , 
    Weight.Var ( ('x','y') , '2D-reweight' ) , 
    )

# =============================================================================
## variables to be used in MC-dataset 
variables  = [
    Variable ( 'x' , 'x-var'  , 0  , 20 ) , 
    Variable ( 'y' , 'y-var'  , 0  , 15 ) ,
    ]

with timing ( 'Prepare initial MC-dataset:' , logger = logger ) :
    
    mctree       = ROOT.TChain ( tag_mc  , files = testdata ) 
    mcds_ini , _ = mctree.make_dataset ( variables = variables      ,
                                         selection = '0<x && x<20 && 0<y && y<20' ,
                                         silent    = True           ) 

# ===============================================================================
cconf = { 'parallel' : True , 'nToys' : 64 , 'silent' : True , 'progress' : True } 
## comparators
comparators = []
if active_test ( random_freq ) : comparators.append ( GnP.Chi2            ( **cconf ) ) 
if active_test ( random_freq ) : comparators.append ( GnP.KullbackLeibler ( **cconf ) ) 
if active_test ( random_freq ) : comparators.append ( GnP.Jeffrey         ( **cconf ) ) 
if active_test ( random_freq ) : comparators.append ( GnP.JensenShannon   ( **cconf ) ) 
if active_test ( random_freq ) : comparators.append ( GnP.Mahalanobis     ( **cconf ) ) 
if active_test ( random_freq ) : comparators.append ( GnP.Hotelling       ( **cconf ) ) 
if active_test ( random_freq ) : comparators.append ( GnP.Bhattacharyya   ( **cconf ) ) 
if active_test ( random_freq ) : comparators.append ( GnP.Wasserstein     ( **cconf ) ) 
if active_test ( random_freq ) : comparators.append ( GnP.Hellinger       ( **cconf ) )
if not comparators : comparators.append ( GnP.Chi2 ( **cconf )  ) ## at least one comparator is needed

# ===============================================================================
if active_test ( random_freq ) and hasLightGBM ()  : 
    # ===========================================================================
    from ostap.stats.adval        import ADVAL_LGBM as COMPARATOR
    comparators.append ( COMPARATOR ( **cconf ) ) 

# ===============================================================================
if active_test ( random_freq ) and hasXGBoost  ()  : 
    # ===========================================================================
    from ostap.stats.adval        import ADVAL_XGB as COMPARATOR
    comparators.append ( COMPARATOR ( **cconf ) ) 
# ===============================================================================
if active_test ( random_freq ) and hasCatBoost  ()  : 
    # ===========================================================================
    from ostap.stats.adval        import ADVAL_CATB as COMPARATOR
    comparators.append ( COMPARATOR ( **cconf ) ) 
    # ==========================================================================

comparators = tuple ( comparators ) 
    
# ==============================================================================
from ostap.stats.data_compare import data_compare 
        
# =============================================================================
## Configuration of reweighting plots 
# =
plots  = [
    WeightingPlot ( 'x'     , address = 'x-reweight'  , data = hxdata , mc = hmcx ) ,  
    WeightingPlot ( 'y'     , address = 'y-reweight'  , data = hydata , mc = hmcy ) , 
    WeightingPlot ( 'x:y'   , address = '2D-reweight' , data = hdata  , mc = hmc  ) , 
    ]

# ============================================================================
datatree = ROOT.TChain ( tag_data_tree , files = testdata ) 
mctree   = ROOT.TChain ( tag_mc        , files = testdata ) 

vct_data = datatree .statVct ( 'x,y' )
n_data   = len ( datatree )

# ============================================================================
## table of global statistics 
# ============================================================================
glob_stat = [ ( '#%s' % iteration , '#eff' ) + tuple ( c.method for c in comparators ) ]

## compare control and signal samples
results  = data_compare ( comparators ,
                          datatree    ,
                          mctree      ,
                          expressions =  ( 'x' , 'y' ) ,
                          importance  = True , 
                          silent      = True )

n_eff = mctree.nEff ()
trow  = [ '' , '%.1f' % n_eff ] 
for r in results :
    pv100 = VE ( r.p_value ) * 100            
    trow .append ( '%6.2f%s%.2f' % ( pv100.value () , plus_minus , pv100.error () ) )
glob_stat.append ( tuple ( trow ) )
    
title = 'Global DATA/MC similarity: %s' % p_value_percent_expr  
table = T.table ( glob_stat , title = title , prefix = '# ' , alignment = 'll'+(20*'c')) 
logger.info ( '%s\n%s' % ( title , table ) )

maxIter   = 4 if ( light or weak ) else 8
verbose   = False 

memory_init = memory_usage() 
# =============================================================================
## start reweighting iterations:
for iter in range ( 1 , maxIter + 1 ) :

    tag = 'Reweighting iteration #%d%s' %  ( iter , iteration )
    mem = ''
    if 1 < iter : mem = ' Memory:%s=%+.2f[MB]' % ( delta_ram , memory_usage () - memory_init )
    logger.info ( allright ( tag + mem ) )

    # =============================================================================
    ## initialize MC-dataset 
    with timing ( tag + ': prepare MC-dataset:' , logger = logger ) : 
        # =========================================================================
        ## 0) The weighter object
        weighter = Weight ( dbname , weightings )
        
        # =========================================================================
        ## 1a) create new "weighted" mcdataset
        mcds = mcds_ini.copy() 

    with timing ( tag + ': add weight-variable  to MC-dataset' , logger = logger ) :
        ## 1b) add  "weight" variable to dataset 
        mcds  = mcds.add_reweighting ( weighter ,  name = weight_name , parallel = True )
        ## 1c) make MC dataset "weighted" 
        wmcds = mcds.makeWeighted ( weight_name )
        mcds.clear () ; del mcds
        mcds  = wmcds 
        if 1 == iter % 10  :
            title = '%s MC dataset' % tag 
            logger.info ( '%s:\n%s' % ( title , mcds.table ( title = title , prefix = '# ' ) ) ) 
        
    # =========================================================================
    ## 2) update weights
    
    if    iter <=  1 : power = 0.75
    elif  iter <=  2 : power = lambda nactive : 1.5 / nactive if 1 < nactive else 1.05
    elif  iter <=  3 : power = lambda nactive : 1.3 / nactive if 1 < nactive else 1.05 
    else             : power = lambda nactive : 1.1 / nactive if 1 < nactive else 1.05 
    
    # =============================================================================
    ## make actual reweighting 
    with timing ( tag + ': make actual reweighting:' , logger = logger ) :
        
        # =========================================================================
        ## 2a) the most important line: perform single iteration step  
        active , cmp_plots  = makeWeights (
            mcds               , ## what to be reweighted
            plots              , ## reweighting plots/setup
            dbname             , ## DBASE with reweighting constant 
            delta      = 0.10  , ## stopping criteria
            minmax     = 0.20  , ## stopping criteria
            maxchi2    = 0.50  , ## stopping criteria             
            power      = power , ## tune: effective power
            make_plots = True  , 
            tag        = tag   ) ## tag for printout

    # =============================================================================
    with timing ( tag + ': compare DATA & weighted MC-dataset:' , logger = logger ) :
        
        ## 3) compare control and signal samples
        datatree = ROOT.TChain  ( tag_data_tree , files = testdata ) 
        results  = data_compare ( comparators ,
                                  datatree    ,
                                  mcds        ,
                                  expressions =  ( 'x' , 'y' ) ,
                                  importance  = True , 
                                  silent      = True )

        n_eff = mcds.nEff () 
        trow  = [ '%d' % iter , '%.1f' % n_eff ] 
        for r in results :
            pv100 = VE ( r.p_value ) * 100            
            trow .append ( '%6.2f%s%.2f' % ( pv100.value () , plus_minus , pv100.error () ) )
        glob_stat.append ( tuple ( trow ) )
        
        title = 'Global DATA/MC similarity: %s' % p_value_percent_expr 
        table = T.table ( glob_stat , title = title , prefix = '# ' , alignment = 'll'+(20*'c')) 
        logger.info ( '%s\n%s' % ( title , table ) )
        
    if verbose :
        
        with timing ( tag + ': compare DATA and MC distributions:' , logger = logger ) :
            
            # =========================================================================
            ## 4a) make MC-histograms  
            mcds .project  ( hmcx , 'x'   )
            mcds .project  ( hmcy , 'y'   )
            mcds .project  ( hmc  , 'x:y' )
                        
            # ==============================================================================
            ## 4b) compare "Data" and "MC"  after the reweighting on the given iteration    
            logger.info    ( tag + ': compare DATA and MC for iteration #%d' % iter )
            
            ## 4c) compare the basic properties: mean, rms, skewness and kurtosis&moments            
            logger.info ( tag + ': DATA(x)   vs MC(x)  comparison:\n%s'  % hxdata.cmp_prnt ( hmcx , 'DATA' , 'MC' , 'DATA(x)  vs MC(x)'  , prefix = '# ' , density = True ) )
            logger.info ( tag + ': DATA(y)   vs MC(y)  comparison:\n%s'  % hydata.cmp_prnt ( hmcy , 'DATA' , 'MC' , 'DATA(y)  vs MC(y)'  , prefix = '# ' , density = True ) )
            logger.info ( tag + ': DATA(x,y) vs MC(x,y) comparison:\n%s' % hdata .cmp_prnt ( hmc  , 'DATA' , 'MC' , 'DATA(xy) vs MC(xy)' , prefix = '# ' , density = True ) )
                        
            title = tag + ': DATA(x)   vs MC(x) difference'
            logger.info ( '%s:\n%s' % ( title , hxdata.cmp_diff_prnt ( hmcx , density = True , title = title , prefix = '# ' ) ) )
            
            title = tag + ': DATA(y)   vs MC(y) difference'
            logger.info ( '%s:\n%s' % ( title , hydata.cmp_diff_prnt ( hmcy , density = True , title = title , prefix = '# ' ) ) )
            
            title = tag + ': DATA(x,y) vs MC(x,y) difference'
            logger.info ( '%s:\n%s' % ( title , hdata .cmp_diff_prnt ( hmc  , density = True , title = title , prefix = '# ' ) ) )
                        
            ## 4d) 2D-statistics
            mcstat = mcds    .statCov ( [ 'x' , 'y'] ) ## , cuts = 'weight' )
            logger.info  ( tag + ': x/y correlation DATA (unbinned): %+.2f' % datastat.correlation () ) 
            logger.info  ( tag + ': x/y correlation MC   (unbinned): %+.2f' %   mcstat.correlation () )
            
    if not active and 3 < iter :
        logger.info ( allright ( 'No more iterations, converged after #%d%s' % ( iter , iteration ) ) ) 
        title = 'Reweighted dataset after #%d iterations' % iter 
        logger.info ( '%s:\n%s' % ( title , mcds.table  ( variables = [ 'x' , 'y' ] ,
                                                          title     = title    ,
                                                        prefix    = '# '     ) ) )
        converged = True 
        break

    ## explicitely clear and delete dataset
    ## mcds.clear()
    del mcds

else :

    converged = False 
    logger.error ( "No convergency!" )

# ===========================================================================
logger.attention ( 'Memory:%+.2f[MB]' % ( memory_usage () - memory_init ) )                    
# ===========================================================================
title = 'Weighter object'
logger.info ( '%s:\n%s' % ( title , weighter.table ( prefix = '# ' ) ) )
# ============================================================================
## draw the convergency graphs 
graphs = weighter.graphs ()
for key in graphs : 
    with use_canvas ( "Convergency graph for '%s'" % key ) :
        graph = graphs [ key ]
        graph.draw ( 'a' )
# =============================================================================
    
## 0) The weighter object
with timing ( "Add weight column to MC-tree" , logger = logger ) : 
    weighter = Weight ( dbname , weightings )
    mctree   = ROOT.TChain ( tag_mc , files = testdata )
    mctree.add_reweighting ( weighter ,  name = 'weight' )
    
# =============================================================================
datatree = ROOT.TChain  ( tag_data_tree , files = testdata ) 
mctree   = ROOT.TChain  ( tag_mc        , files = testdata ) 

# =============================================================================
results  = data_compare ( comparators ,
                          datatree    ,
                          mctree      ,
                          expressions =  ( 'x' , 'y' ) ,
                          cuts2       = weight_name    , 
                          importance  = True )

trow  = [ trophy , '%.1f' % n_eff ] 
for r in results :
    pv100 = VE ( r.p_value ) * 100            
    trow .append ( '%6.2f%s%.2f' % ( pv100.value () , plus_minus , pv100.error () ) )
glob_stat.append ( tuple ( trow ) )

title = 'Global DATA/MC similarity: %s' % p_value_percent_expr
table = T.table ( glob_stat , title = title , prefix = '# ' , alignment = 'll'+(10*'c')) 
logger.info ( '%s\n%s' % ( title , table ) )

# =============================================================================
title = 'Data/target dataset'
logger.info ( '%s:\n%s' % ( title , datatree.table  ( variables = [ 'x' , 'y' ] ,
                                                      title     = title    ,
                                                      prefix    = '# '     ) ) )
# =============================================================================
title = 'MC dataset before reweighting' 
logger.info ( '%s:\n%s' % ( title , mctree.table    ( variables = [ 'x' , 'y' , weight_name ] ,
                                                      title     = title    ,
                                                      prefix    = '# '     ) ) )
# =============================================================================
title = 'MC dataset after reweighting' 
logger.info ( '%s:\n%s' % ( title , mctree.table    ( variables = [ 'x' , 'y' ] ,
                                                      title     = title         ,
                                                      cuts      = weight_name   , 
                                                      prefix    = '# '     ) ) )

# =============================================================================
## from   ostap.tools.reweight import backup_to_ROOT, restore_from_ROOT
## sroot_file = backup_to_ROOT    ( dbname     )
## new_db    = restore_from_ROOT ( root_file  )

# =============================================================================
##                                                                      The END 
# =============================================================================
