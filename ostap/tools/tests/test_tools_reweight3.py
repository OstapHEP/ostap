#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
## @file ostap/tools/tests/test_tools_reweight3.py
#  Test for 3D-reweighting machinery
#  @author Vanya BELYAEV Ivan.Belyaev@itep.ru
#  @date 2023-01-20
# =============================================================================
"""Test for 3D-reweighting machinery
"""
# =============================================================================
__version__ = "$Revision:"
__author__  = "Vanya BELYAEV Ivan.Belyaev@itep.ru"
__date__    = "2023-01-20"
__all__     = ()  ## nothing to be imported 
# =============================================================================
## ATTENTION! 
import os 
os.environ [ "OMP_NUM_THREADS"      ]  = "1"
os.environ [ "MKL_NUM_THREADS"      ]  = "1"
os.environ [ "OPENBLAS_NUM_THREADS" ]  = "1"
# =============================================================================
from   ostap.core.pyrouts       import Ostap  
from   ostap.histos.histos      import h1_axis, h2_axes, h3_axes 
from   ostap.utils.timing       import timing
from   ostap.logger.colorized   import allright
from   ostap.plotting.canvas    import use_canvas
from   ostap.utils.root_utils   import batch_env 
from   ostap.utils.cleanup      import CleanUp
from   ostap.utils.env          import get_env
from   ostap.logger.symbols     import iteration, p_value_percent_expr 
from   ostap.utils.memory       import memory_usage, delta_ram
from   ostap.logger.pretty      import nice_print 
from   ostap.utils.progress_bar import progress_bar 
from   ostap.stats.utils        import full_header 
from   ostap.stats.tools        import ( hasLightGBM , hasXGBoost ,
                                         hasCatBoost , hasSkLearn ,
                                         hasPyTorch  , hasHepML   )
from   ostap.stats.gof_utils    import format_result 
from   ostap.utils.utils4tests  import light_tests, active_test 
import ostap.io.zipshelve       as     DBASE
import ostap.logger.table       as     T 
import ostap.io.root_file 
import ostap.parallel.kisa
import ROOT, random, math, os, numpy 
# =============================================================================
# logging 
# =============================================================================
from ostap.logger.logger import getLogger
logger = getLogger ( 'ostap.test_tools_reweight3' )
# =============================================================================    
logger.info ( 'Test for 3D-Reweighting machinery')
# ============================================================================
## set batch from environment 
batch_env ( logger )
# =============================================================================
light , weak = light_tests ()
random_freq  = 0.15

# =============================================================================
if   light : logger.warning ( "CONTINUOUS_INTEGRATION: run *LIGHT* version of tests" ) 
elif weak  : logger.warning ( "Machine is not powerful enough: reduce some tests" )

# =============================================================================

testdata     = CleanUp.tempfile ( suffix = '.root' , prefix ='ostap-test-tools-reweight3-' )

tag_data_3d  = 'DATA_3D_histogram'

tag_data_xy  = 'DATA_XY_histogram'
tag_data_yz  = 'DATA_YZ_histogram'
tag_data_xz  = 'DATA_XZ_histogram'

tag_data_x   = 'DATA_X_histogram'
tag_data_y   = 'DATA_Y_histogram'
tag_data_z   = 'DATA_Z_histogram'

tag_data     = 'DATA_tree'
tag_mc       = 'MC_tree'

dbname       = CleanUp.tempfile ( suffix = '.db' , prefix ='ostap-test-tools-reweight3-'   )

NDATA1       =  1000 if ( light or weak ) else  5000 
NDATA2       =  1000 if ( light or weak ) else  5000 
NDATA3       =  1000 if ( light or weak ) else  5000 
NMC          =  5000 if ( light or weak ) else 25000 
    
xmax         = 15.0
ymax         = 12.0 
zmax         = 10.0 

## prepare data for test 
def prepare_data ( ) : 
    """ Prepare data for test
    """
        
    seed =  None  ## 1234567890 
    random.seed ( seed ) 
    logger.info ( 'Test *RANDOM* data will be generated/seed=%s' % seed  )   
    ## prepare "data" histograms:

    # 1) 3D histogram
    ix , iy , iz  = 5 , 5 , 5 
    h3_histo  = h3_axes ( [ xmax/ix*i for i in range ( ix + 1 ) ] ,
                          [ ymax/iy*i for i in range ( iy + 1 ) ] ,
                          [ zmax/iz*i for i in range ( iz + 1 ) ] )
    
    # 2) XY,YX &XZ histograms

    ix , iy , iz  =  7 ,  7 ,  7
    hxy_histo = h2_axes ( [ xmax/ix*i for i in range ( ix + 1 ) ] ,
                          [ ymax/iy*i for i in range ( iy + 1 ) ] )

    ix , iy , iz  =  8 ,  8 ,  8 
    hyz_histo = h2_axes ( [ ymax/iy*i for i in range ( iy + 1 ) ] ,
                          [ zmax/iz*i for i in range ( iz + 1 ) ] )

    ix , iy , iz  =  9 ,  9 ,  9 
    hxz_histo = h2_axes ( [ xmax/ix*i for i in range ( ix + 1 ) ] ,
                          [ zmax/iz*i for i in range ( iz + 1 ) ] )
    
    ## 3) X,Y,Z histogramss
    
    ix , iy , iz  = 100 , 100 , 100 
    hx_histo  = h1_axis ( [ xmax/ix*i for i in range ( ix + 1 ) ] )
    hy_histo  = h1_axis ( [ ymax/iy*i for i in range ( iy + 1 ) ] )
    hz_histo  = h1_axis ( [ zmax/iz*i for i in range ( iz + 1 ) ] )

    with ROOT.TFile.Open ( testdata ,'recreate') as mc_file:
        
        mc_file.cd() 
        
        datatree  = ROOT.TTree ( tag_data , 'data-tree' )
        datatree .SetDirectory ( mc_file ) 
        
        from array import array 
        xvar = array    ( 'f',  [ 0 ] )
        yvar = array    ( 'f',  [ 0 ] )
        zvar = array    ( 'f',  [ 0 ] )
        
        datatree.Branch ( 'x' , xvar , 'x/F' )
        datatree.Branch ( 'y' , yvar , 'y/F' )
        datatree.Branch ( 'z' , zvar , 'z/F' )

        ## Gaussian 3D-component with correlations 
        
        g3d = Ostap.Math.Gauss3D ( 0.1 * xmax  , 0.5 * ymax  , 0.8 * zmax  ,
                                   8           , 6           , 4           ,
                                   math.pi / 5 , math.pi / 5 , math.pi / 5 )
        
        for x, y , z in g3d.random ( NDATA1 , 0 , xmax , 0 , ymax , 0 , zmax ) : 

            h3_histo .Fill ( x , y , z )
            
            hxy_histo.Fill ( x , y )
            hyz_histo.Fill ( y , z )
            hxz_histo.Fill ( x , z )

            hx_histo .Fill ( x )
            hy_histo .Fill ( y )
            hz_histo .Fill ( z )
            
            xvar [ 0 ] = x 
            yvar [ 0 ] = y
            zvar [ 0 ] = z 
            
            datatree.Fill()

        for i in progress_bar ( range ( NDATA2 ) ) :
            
            x , y, z  = -1 , -1 , -1  

            while not 0 <= x < xmax : x = xmax - random.expovariate ( 1.0 / xmax ) 
            while not 0 <= y < ymax : y =        random.expovariate ( 1.0 / ymax ) 
            while not 0 <= z < zmax : z =        random.expovariate ( 1.0 / zmax ) 
                
            h3_histo .Fill ( x , y , z )
            
            hxy_histo.Fill ( x , y )
            hyz_histo.Fill ( y , z )
            hxz_histo.Fill ( x , z )

            hx_histo .Fill ( x )
            hy_histo .Fill ( y )
            hz_histo .Fill ( z )
            
            xvar [ 0 ] = x 
            yvar [ 0 ] = y
            zvar [ 0 ] = z 
            
            datatree.Fill()

        for i in progress_bar ( range ( NDATA3 ) ) :
            
            x , y, z  = -1, -1, -1 

            x = random.uniform ( 0 , xmax ) 
            y = random.uniform ( 0 , ymax ) 
            z = random.uniform ( 0 , zmax ) 
                
            h3_histo .Fill ( x , y , z )
            
            hxy_histo.Fill ( x , y )
            hyz_histo.Fill ( y , z )
            hxz_histo.Fill ( x , z )

            hx_histo .Fill ( x )
            hy_histo .Fill ( y )
            hz_histo .Fill ( z )
            
            xvar [ 0 ] = x 
            yvar [ 0 ] = y
            zvar [ 0 ] = z 
            
            datatree.Fill()
            

        datatree.Write()
        
        ## write the histogram 
        mc_file [ tag_data_3d  ] = h3_histo
        
        mc_file [ tag_data_xy  ] = hxy_histo
        mc_file [ tag_data_yz  ] = hyz_histo
        mc_file [ tag_data_xz  ] = hxz_histo

        mc_file [ tag_data_x   ] = hx_histo
        mc_file [ tag_data_y   ] = hy_histo
        mc_file [ tag_data_z   ] = hz_histo

        ## 
        mctree  = ROOT.TTree ( tag_mc , 'mc-tree' )
        mctree .SetDirectory ( mc_file ) 
        
        from array import array 
        xvar = array  ( 'f', [ 0.0 ] )
        yvar = array  ( 'f', [ 0.0 ] )
        zvar = array  ( 'f', [ 0.0 ] )

        mctree.Branch ( 'x' , xvar , 'x/F' )
        mctree.Branch ( 'y' , yvar , 'y/F' )
        mctree.Branch ( 'z' , zvar , 'z/F' )
        
        for i in progress_bar (  range ( NMC ) ) :

            xv = random.uniform  ( 0 , xmax )
            yv = random.uniform  ( 0 , ymax )
            zv = random.uniform  ( 0 , zmax )
            
            xvar [ 0 ] = xv 
            yvar [ 0 ] = yv
            zvar [ 0 ] = zv
            
            mctree.Fill()
            
        mctree.Write()

if not os.path.exists ( testdata ) :
    with timing ( "Prepare input data" , logger = logger ) :
        prepare_data ()


# ==============================================================================
## Compare datasets using several methods 
# ==============================================================================
import ostap.stats.gof_np as GnP
cconf       = { 'parallel' : False , 'nToys' : 25 , 'silent' : True , 'progress' : True }
comparators = [] 
if active_test ( random_freq ) :  comparators .append ( GnP.Chi2            ( **cconf ) )
if active_test ( random_freq ) :  comparators .append ( GnP.KullbackLeibler ( **cconf ) ) 
if active_test ( random_freq ) :  comparators .append ( GnP.Jeffrey         ( **cconf ) ) 
if active_test ( random_freq ) :  comparators .append ( GnP.JensenShannon   ( **cconf ) ) 
if active_test ( random_freq ) :  comparators .append ( GnP.Mahalanobis     ( **cconf ) ) 
if active_test ( random_freq ) :  comparators .append ( GnP.Hotelling       ( **cconf ) )
if active_test ( random_freq ) :  comparators .append ( GnP.Bhattacharyya   ( **cconf ) ) 
if active_test ( random_freq ) :  comparators .append ( GnP.Wasserstein     ( **cconf ) )
if active_test ( random_freq ) :  comparators .append ( GnP.Hellinger       ( **cconf ) )

if not comparators :
    comparators.append ( GnP.Chi2 ( **cconf ) ) ## at least one comparator is needed

# =========================================================================
if active_test ( random_freq ) and hasLightGBM () :
    
    logger.info ( 'Use LightGBM      for dataset comparison' ) 
    from ostap.stats.adval        import ADVAL_LGBM  as CMP 
    comparators .append ( CMP ( **cconf ) )
    
if active_test ( random_freq ) and hasXGBoost () :
    
    logger.info ( 'Use XGBoost       for dataset comparison' ) 
    from ostap.stats.adval        import ADVAL_XGB  as CMP
    comparators .append ( CMP ( **cconf ) ) 

if active_test ( random_freq ) and hasCatBoost () :
    
    logger.info ( 'Use CatBoost      for dataset comparison' ) 
    from ostap.stats.adval        import ADVAL_CATB  as CMP 
    comparators .append  ( CMP ( **cconf ) )

if active_test ( random_freq ) and hasSkLearn () and not ( light or weak ) :

    cconf ['nToys'] = 20 

    logger.info ( 'Use SkLearn/HGBC  for dataset comparison' ) 
    from ostap.stats.adval        import ADVAL_HGBC  as CMP
    comparators .append ( CMP ( **cconf ) )

if False and active_test ( random_freq ) and hasSkLearn () and not ( light or weak ) :

    cconf ['nToys'] = 20 
    
    logger.info ( 'Use SkLearn/GBC   for dataset comparison' ) 
    from ostap.stats.adval        import ADVAL_GBC   as CMP
    comparators .append ( CMP ( **cconf ) ) 

if False and active_test ( random_freq ) and hasSkLearn () :

    cconf ['nToys'] = 20 
    
    logger.info ( 'Use SkLearn/RF    for dataset comparison' ) 
    from ostap.stats.adval        import ADVAL_RF    as CMP    
    comparators .append  ( CMP ( **cconf ) )

if False and active_test ( random_freq ) and hasPyTorch () :
    
    cconf ['nToys'] = 10 

    logger.info ( 'Use PyTorch       for dataset comparison' ) 
    from ostap.stats.adval        import ADVAL_TORCH_ADAM  as CMP
    comparators .append ( CMP ( **cconf ) )

if False and active_test ( random_freq ) and hasPyTorch () :
    
    cconf ['nToys'] = 10 

    logger.info ( 'Use PyTorch       for dataset comparison' ) 
    from ostap.stats.adval        import ADVAL_TORCH_LBFGS  as CMP
    comparators .append ( CMP ( **cconf ) )
    
comparators = tuple ( comparators )

# ============================================================================
## The table of global comparison statistics 
header    = ( '#%s' % iteration , '#eff' , 'Comparator' ) + full_header 
glob_stat = [ header ]
alignment = 'lcccccccccccccccccccccccccccccccc'

# =============================================================================
## Read data from DB
# =============================================================================
with ROOT.TFile.open ( testdata , 'r' ) as dbroot :
    
    logger.info ( 'Test data is fetched from DBASE "%s"' % testdata )   
    dbroot.ls_table ()
    
    h3d_data = dbroot [ tag_data_3d ] . clone()
    hxy_data = dbroot [ tag_data_xy ] . clone()
    hyz_data = dbroot [ tag_data_yz ] . clone() 
    hxz_data = dbroot [ tag_data_xz ] . clone() 
    hx_data  = dbroot [ tag_data_x  ] . clone()
    hy_data  = dbroot [ tag_data_y  ] . clone()
    hz_data  = dbroot [ tag_data_z  ] . clone()

# =============================================================================
## prebook MC histograms
# =============================================================================
ix , iy , iz  = 5 , 5 , 5 
mc_3d = h3_axes ( [ xmax/ix*i for i in range ( ix + 1 ) ] ,
                  [ ymax/iy*i for i in range ( iy + 1 ) ] ,
                  [ zmax/iz*i for i in range ( iz + 1 ) ] )
ix , iy , iz  =  8 ,  8 ,  8 
mc_xy = h2_axes ( [ xmax/ix*i for i in range ( ix + 1 ) ] ,
                  [ ymax/iy*i for i in range ( iy + 1 ) ] )
ix , iy , iz  =  9 ,  9 ,  9 
mc_yz = h2_axes ( [ ymax/iy*i for i in range ( iy + 1 ) ] ,
                  [ zmax/iz*i for i in range ( iz + 1 ) ] )
ix , iy , iz  =  7 ,  7 ,  7 
mc_xz = h2_axes ( [ xmax/ix*i for i in range ( ix + 1 ) ] ,
                  [ zmax/iz*i for i in range ( iz + 1 ) ] )
ix , iy , iz  = 95 , 95 , 95 
mc_x  = h1_axis ( [ xmax/ix*i for i in range ( ix + 1 ) ] )
mc_y  = h1_axis ( [ ymax/iy*i for i in range ( iy + 1 ) ] )
mc_z  = h1_axis ( [ zmax/iz*i for i in range ( iz + 1 ) ] )

## prepare re-weighting machinery 

## check database 
if not os.path.exists( dbname ) :
    logger.attention ( "Create new weights DBASE `%s'" % dbname ) 
    with DBASE.open ( dbname , 'c' ) : pass ##  create new empty db 
else :
    logger.attention ( "Existing weights DBASE `%s' will be (re)used" % dbname ) 
    with DBASE.open ( dbname , 'r' ) as db :  db.ls() 

# =============================================================================
## name of weight variable 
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
    Weight.Var (  'x'          , 'x-reweight'  ) , 
    Weight.Var (  'y'          , 'y-reweight'  ) , 
    Weight.Var (  'z'          , 'z-reweight'  ) , 
    Weight.Var ( ('x','y')     , 'XY-reweight' ) , 
    Weight.Var ( ('y','z')     , 'YZ-reweight' ) , 
    Weight.Var ( ('x','z')     , 'XZ-reweight' ) , 
    Weight.Var ( ('x','y','z') , '3D-reweight' ) , 
    )

# =============================================================================
## variables to be used in MC-dataset 
variables  = [
    Variable ( 'x' , 'x-var'  , 0  , xmax ) , 
    Variable ( 'y' , 'y-var'  , 0  , ymax ) ,
    Variable ( 'z' , 'z-var'  , 0  , zmax ) ,
    ]

# =============================================================================
datatree   = ROOT.TChain ( tag_data ) ; datatree.Add ( testdata )  
title      = 'Data/target dataset'
logger.info ( '%s:\n%s' % ( title , datatree.table ( variables = [ 'x' , 'y' , 'z' ] ,
                                                     title     = title    ,
                                                     prefix    = '# '     ) ) )

# =============================================================================
with timing ( 'Prepare initial MC-dataset:' , logger = logger ) :
    mctree   = ROOT.TChain ( tag_mc   ) ; mctree   .Add ( testdata )
    ## fill dataset from input MC tree
    mcds_init , _ = mctree.make_dataset ( variables = variables ,
                                          selection = '0<=x && x<%s && 0<=y && y<%s && 0<=z && z<%s' % ( xmax , ymax, zmax ) )

# =============================================================================
## Configuration of reweighting plots 
# =============================================================================
plots  = [
    WeightingPlot ( 'x:y:z' , address = '3D-reweight' , data = h3d_data , mc = mc_3d ) , 
    WeightingPlot ( 'x:z'   , address = 'XZ-reweight' , data = hxz_data , mc = mc_xz ) , 
    WeightingPlot ( 'y:z'   , address = 'YZ-reweight' , data = hyz_data , mc = mc_yz ) , 
    WeightingPlot ( 'x:y'   , address = 'XY-reweight' , data = hxy_data , mc = mc_xy ) , 
    WeightingPlot ( 'x'     , address = 'x-reweight'  , data = hx_data  , mc = mc_x  ) ,  
    WeightingPlot ( 'z'     , address = 'z-reweight'  , data = hz_data  , mc = mc_z  ) ,  
    WeightingPlot ( 'y'     , address = 'y-reweight'  , data = hy_data  , mc = mc_y  ) ,  
    ]

memory_init = memory_usage() 
converged   = False

maxIter     = 4 if ( light or weak ) else 8

weighter    = None

from ostap.stats.data_compare import data_compare     
# =============================================================================
## start reweighting iterations:
for iter in range ( 1 , maxIter + 1 ) :
    
    tag = 'Reweighting iteration #%d%s' %  ( iter , iteration )
    mem = ''
    if 1 < iter : mem = ' Memory:%s=%+.2f[MB]' % ( delta_ram , memory_usage () - memory_init )
    logger.info ( allright ( tag + mem ) )
    
    # =========================================================================
    ## 0) The weighter object
    weighter = Weight ( dbname , weightings )
    ## 1a) create new "weighted" mcdataset
    mcds = mcds_init.copy()
    
    with timing ( tag + ': add weight to MC-dataset' , logger = logger ) :
        # =========================================================================
        ## 1b) add  "weight" variable to dataset 
        mcds  = mcds.add_reweighting ( weighter ,  name = 'weight' , progress = True )
        ## 1c) make MC dataset "weighted" 
        wmcds = mcds.makeWeighted ( weight_name )
        mcds.clear () ; del mcds
        mcds  = wmcds 
        ##
        if 1 == iter % 10  :
            title = '%s MC dataset' % tag 
            logger.info ( '%s:\n%s' % ( title , mcds.table ( title = title , prefix = '# ' ) ) ) 

    # =========================================================================
    ## 2) update weights

    pmax  = 1.0 if iter <= 4 else 0.66 + 0.34 * math.exp ( - ( iter - 4.0 ) / 4.0 )
    power = lambda n : pmax if n <= 1 else pmax * ( 0.66666 / n + 0.33333 )

    if   iter < 2 : the_plots = plots [   : 1 ]
    elif iter < 3 : the_plots = plots [ 1 : 4 ]
    elif iter < 4 : the_plots = plots [   : 4 ]
    else          : the_plots = plots [ 1 :   ] 

    ## the_plots = plots
    
    with timing ( tag + ': make actual reweighting:' , logger = logger ) :
        
        # =========================================================================
        ## 2a) the most important line: perform single iteration step  
        active , _ = makeWeights (
            mcds               , ## what to be reweighted
            the_plots          , ## reweighting plots/setup
            dbname             , ## DBASE with reweighting constant 
            delta      = 0.10  , ## stopping criteria
            minmax     = 0.20  , ## stopping criteria
            maxchi2    = 0.50  , ## stopping criteria             
            power      = power , ## tune: effective power
            make_plots = True  , ## make control plots 
            tag        = tag   ) ## tag for printout

    # =============================================================================
    if 1 == iter % 3  or True : 
        
        with timing ( tag + ': compare DATA & weighted MC-dataset:' , logger = logger ) :

            ## 3) compare control and signal samples        
            datatree = ROOT.TChain  ( tag_data , files = testdata )            
            results  = data_compare ( comparators ,
                                      datatree    ,
                                      mcds        ,
                                      expressions =  ( 'x' , 'y' , 'z' ) ,
                                      importance  = True , 
                                      silent      = True )
            
            n_eff  = mcds.nEff () 
            neff   = nice_print ( n_eff , precision = 2 , with_sign = False , strip = True )  
            for r in results :
                _ , row = format_result ( r ) 
                row = ( '%d' % iter , neff , r.method ) + row 
                glob_stat.append  ( row ) 

            title = 'Global DATA/MC similarity %s' % p_value_percent_expr
            rows  = T.remove_empty_columns ( glob_stat )
            table = T.table ( rows , title = title , prefix = '# ' , alignment = alignment )
            logger.info ( '%s\n%s' % ( title , table ) )
                   
    ## explicitely clear and delete dataset
    mcds.clear()
    del mcds
    
    if not active and 5 <= iter : 
        logger.info    ( allright ( 'No more iterations, converged after #%d' % iter ) )
        converged = True 
        break
    
else :
    
    del mcds_init 
    converged = False 
    logger.error ( "No convergency!" )

# =============================================================================
logger.attention ( 'Memory:%+.2f[MB]' % ( memory_usage () - memory_init ) )                            
# =============================================================================
if weighter : # ===============================================================
    # =========================================================================
    title = 'Weighter object'
    logger.info ( '%s:\n%s' % ( title , weighter.table ( prefix = '# ' ) ) )
    # =========================================================================
    ## draw the convergency graphs 
    graphs = weighter.graphs ()
    for key in graphs : 
        with use_canvas ( "Convergency graph for '%s'" % key ) :
            graph = graphs [ key ]
            graph.draw ( 'a' )
# =============================================================================

# =============================================================================
## Add obtained weights into MC-tree
# =============================================================================
if weighter : # ===============================================================
    # =========================================================================
    with timing ( "Add `%s' column to initial MC-tree" % weight_name , logger = logger ) : 
        mctree   = ROOT.TChain ( tag_mc  , files = testdata )  
        weighter = Weight ( dbname , weightings )
        mctree   = mctree.add_reweighting ( weighter ,  name = weight_name )
        mctree   = ROOT.TChain ( tag_mc  , files = testdata )  
        
# =============================================================================
## For comparison try to use "other" reweighters 
# =============================================================================

datatree   = ROOT.TChain ( tag_data , files = testdata )  
mctree     = ROOT.TChain ( tag_mc   , files = testdata )

from ostap.tools.data_reweighter import DataReweighter

weights = [ '' ]

if weighter : weights.append ( weight_name ) 

# =============================================================================
## (1) GBReweighter by Alex Rogozhnikov from hep_ml 
# =============================================================================
if active_test ( random_freq ) and hasHepML () :
    # ========================================================================
    logger.info ( 'Use HepML    for control reweighting' ) 
    from ostap.tools.reweighters     import GBReweighter   as GBRW 
    rw = DataReweighter ( GBRW                        , ## reweighter type 
                          original         = mctree   ,
                          target           = datatree ,
                          target_variables = 'x,y,z'  ) 
    
    weight_GBRW = 'weight_GBRW'
    with timing ( "%s reweight" % rw.method , logger = logger ) :    
        rw.reweight ( mctree , name = weight_GBRW ) 
        weights.append ( weight_GBRW )

# =============================================================================
## (2) home-made reweighter based on LightGBM
# =============================================================================
if active_test ( random_freq ) and hasLightGBM()  : 
    # =========================================================================
    logger.info ( 'Use LightBGM for control reweighting' ) 
    from ostap.tools.reweighters     import LightGBMDensityReweighter as  LGBM
    rw = DataReweighter ( LGBM                        , ## reweighter type 
                          original         = mctree   ,
                          target           = datatree ,
                          target_variables = 'x,y,z'  ) 
    
    weight_LGBM = 'weight_LGBMd'
    with timing ( "%s reweight" % rw.method , logger = logger ) :    
        rw.reweight ( mctree , name = weight_LGBM ) 
        weights.append ( weight_LGBM )
    
# =============================================================================
## (3) home-made reweighter based on LightGBM
# =============================================================================
if active_test ( random_freq ) and hasLightGBM()  : 
    # =========================================================================
    logger.info ( 'Use LightBGM for control reweighting' ) 
    from ostap.tools.reweighters     import LightGBMIterativeReweighter as  LGBM
    rw = DataReweighter ( LGBM                        , ## reweighter type 
                           original         = mctree   ,
                          target           = datatree ,
                          target_variables = 'x,y,z'  ) 
    
    weight_LGBM = 'weight_LGBMi'
    with timing ( "%s reweight" % rw.method , logger = logger ) :    
        rw.reweight ( mctree , name = weight_LGBM ) 
        weights.append ( weight_LGBM )
        
# =============================================================================
## (4) home-made reweighter based on XGBoost  
# =============================================================================
if active_test ( random_freq ) and hasXGBoost () :
    # =========================================================================
    logger.info ( 'Use XGBoost  for control reweighting' ) 
    from ostap.tools.reweighters     import XGBoostDensityReweighter     as XGB
    rw  = DataReweighter ( XGB                         , ## reweighter type 
                           original         = mctree   ,
                           target           = datatree ,
                           target_variables = 'x,y,z'  ) 
    weight_XGB = 'weight_XGBd'
    with timing ( "%s reweight" % rw.method , logger = logger ) :    
        rw.reweight ( mctree , name = weight_XGB  ) 
        weights.append ( weight_XGB )

        
# =============================================================================
## (5) home-made reweighter based on XGBoost  
# =============================================================================
if active_test ( random_freq ) and hasXGBoost () :
    # =========================================================================
    logger.info ( 'Use XGBoost  for control reweighting' ) 
    from ostap.tools.reweighters     import XGBoostIterativeReweighter     as XGB
    rw  = DataReweighter ( XGB                         , ## reweighter type 
                           original         = mctree   ,
                           target           = datatree ,
                           target_variables = 'x,y,z'  ) 
    weight_XGB = 'weight_XGBi'
    with timing ( "%s reweight" % rw.method , logger = logger ) :    
        rw.reweight ( mctree , name = weight_XGB  ) 
        weights.append ( weight_XGB )

# =============================================================================
## (6) home-made reweighter based on CatBoost  
# =============================================================================
if active_test ( random_freq ) and hasCatBoost () : 
    # =========================================================================
    logger.info ( 'Use CatBoost for control reweighting' ) 
    from ostap.tools.reweighters     import CatBoostDensityReweighter   as CATB
    rw = DataReweighter ( CATB                        , ## reweighter type 
                          original         = mctree   ,
                          target           = datatree ,
                          target_variables = 'x,y,z'  ) 
    
    weight_CATB = 'weight_CATBd'
    with timing ( "%s reweight" % rw.method , logger = logger ) :    
        rw.reweight ( mctree , name = weight_CATB ) 
        weights.append ( weight_CATB )

# =============================================================================
## (7) home-made reweighter based on CatBoost  
# =============================================================================
if active_test ( random_freq ) and hasCatBoost () : 
    # =========================================================================
    logger.info ( 'Use CatBoost for control reweighting' ) 
    from ostap.tools.reweighters     import CatBoostIterativeReweighter   as CATB
    rw = DataReweighter ( CATB                        , ## reweighter type 
                          original         = mctree   ,
                          target           = datatree ,
                          target_variables = 'x,y,z'  ) 
    
    weight_CATB = 'weight_CATBi'
    with timing ( "%s reweight" % rw.method , logger = logger ) :    
        rw.reweight ( mctree , name = weight_CATB ) 
        weights.append ( weight_CATB )
        
# =============================================================================
## (8) home-made reweighter based on PyTorch
# =============================================================================
if active_test ( random_freq ) and hasPyTorch () :
    # =========================================================================
    logger.info ( 'Use PyTorch  for control reweighting' ) 
    from ostap.tools.reweighters     import PyTorchAdamDensityReweighter   as TORCH
    rw = DataReweighter ( TORCH                       , ## reweighter type 
                          original         = mctree   ,
                          target           = datatree ,
                          target_variables = 'x,y,z'  ) 
    
    weight_TORCH = 'weight_ADAMd'
    with timing ( "%s reweight" % rw.method , logger = logger ) :    
        rw.reweight ( mctree , name = weight_TORCH ) 
        weights.append ( weight_TORCH )
        
# =============================================================================
## (9) home-made reweighter based on PyTorch
# =============================================================================
if active_test ( random_freq ) and hasPyTorch () :
    # =========================================================================
    logger.info ( 'Use PyTorch  for control reweighting' ) 
    from ostap.tools.reweighters     import PyTorchAdamIterativeReweighter   as TORCH
    rw = DataReweighter ( TORCH                       , ## reweighter type 
                          original         = mctree   ,
                          target           = datatree ,
                          target_variables = 'x,y,z'  ) 
    
    weight_TORCH = 'weight_ADAMi'
    with timing ( "%s reweight" % rw.method , logger = logger ) :    
        rw.reweight ( mctree , name = weight_TORCH ) 
        weights.append ( weight_TORCH )

# =============================================================================
## (10) home-made reweighter based on PyTorch
# =============================================================================
if active_test ( random_freq ) and hasPyTorch () :
    # =========================================================================
    logger.info ( 'Use PyTorch  for control reweighting' ) 
    from ostap.tools.reweighters     import PyTorchLBFGSDensityReweighter   as TORCH
    rw = DataReweighter ( TORCH                       , ## reweighter type 
                          original         = mctree   ,
                          target           = datatree ,
                          target_variables = 'x,y,z'  ) 
    
    weight_TORCH = 'weight_LBFGSd'
    with timing ( "%s reweight" % rw.method , logger = logger ) :    
        rw.reweight ( mctree , name = weight_TORCH ) 
        weights.append ( weight_TORCH )
        
# =============================================================================
## (11) home-made reweighter based on PyTorch
# =============================================================================
if active_test ( random_freq ) and hasPyTorch () :
    # =========================================================================
    logger.info ( 'Use PyTorch  for control reweighting' ) 
    from ostap.tools.reweighters     import PyTorchLBFGSIterativeReweighter   as TORCH
    rw = DataReweighter ( TORCH                       , ## reweighter type 
                          original         = mctree   ,
                          target           = datatree ,
                          target_variables = 'x,y,z'  ) 
    
    weight_TORCH = 'weight_LBFGSi'
    with timing ( "%s reweight" % rw.method , logger = logger ) :    
        rw.reweight ( mctree , name = weight_TORCH ) 
        weights.append ( weight_TORCH )

# =============================================================================
## (12) home-made reweighter based on Logistic Regression 
# =============================================================================
if active_test ( random_freq ) and hasSkLearn () : 
    # =========================================================================
    logger.info ( 'Use LogRegression for control reweighting' ) 
    from ostap.tools.reweighters     import LogRegressionDensityReweighter   as LOGREG
    
    rw = DataReweighter ( LOGREG                      , ## reweighter type 
                          original         = mctree   ,
                          target           = datatree ,
                          polynomials      = 4        , 
                          target_variables = 'x,y,z'  ) 
    
    weight_LOGREG = 'weight_LOGREG'
    with timing ( "%s reweight" % rw.method , logger = logger ) :    
        rw.reweight ( mctree , name = weight_LOGREG) 
        weights.append ( weight_LOGREG )

# ============================================================================
## Compare the quality of all reweighters 
# ============================================================================
header    = ( 'Weight' , '#eff' , '' , 'comparator' ) + full_header 
glob_stat = [ header ]
for weight in weights :
    
    mctree      = ROOT.TChain ( tag_mc   , files = testdata )

    if weight and not weight in mctree :
        logger.info ( 'Weight `%s` is not in MC-tree!' % weight )
        continue 

    title       = "MC-tree after %s reweighting" %  ( weight if weight else "NO" ) 
    logger.info ( '%s:\n%s' % ( title , mctree.table   ( variables = [ 'x' , 'y' , 'z' ] ,
                                                         title     = title    ,
                                                         cuts      = weight   , 
                                                         prefix    = '# '     ) ) )

    datatree = ROOT.TChain  ( tag_data    , files = testdata ) 
    mctree   = ROOT.TChain  ( tag_mc      , files = testdata )
    results  = data_compare ( comparators ,
                              datatree    ,
                              mctree      ,
                              expressions = ( 'x' , 'y' , 'z' ) ,
                              cuts2       = weight ,
                              silent      = True   )
    
    n_eff  = mctree.nEff ( weight ) 
    neff   = nice_print ( n_eff , precision = 2 , with_sign = False , strip = True  ) 
    for r in results :
        _ , row = format_result ( r ) 
        row = ( weight , neff , r.symbol , r.method ) + row 
        glob_stat.append ( row  )
    
    title = 'Global DATA/MC similarity: %s' % p_value_percent_expr
    rows  = T.remove_empty_columns ( glob_stat )
    table = T.table ( rows , title = title , prefix = '# ' , alignment = alignment )
    logger.info ( '%s\n%s' % ( title , table ) )
    
# =============================================================================
##                                                                      The END 
# =============================================================================
