#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
## @file ostap/core/config.py
#  The basic configuration of ostap.
#
#  Ostap defines four levels of configuration.
#  For each step the configuration can be redefines/modified and updated.
#
# -  The default values of the most basic parameters are defined in
#    the `ostap.core.default_config` module 
# -  Parameters can be redefined/modified/updated via the set of configuration files.
#    The configuraiton files iles parsed using `configparser` module. 
#    The default set of configuration files is also defined in `ostap.core.default_config` module
#    and it can be redefined using the `OSTAP_CONFIG` environment variable
# -  The parameters can be further redefined via the set of environment variables
# -  Finally, the configuration can be adjusted/modified using the command line
#    arguments, parsed by `argparse`, unless `OSTAP_ARPARSE` variable explicitely 
#    switches off the parsing of command iilne arguments 
# 
#  @author Vanya BELYAEV Ivan.Belyaev@itep.ru
#  @date   2019-05-19
# =============================================================================
""" The basic configuration of ostap.

   Ostap defines four levels of configuration.
   For each step the configuration can be redefines/modified and updated.

-  The default of the most basic parameters are defined in 
   the `ostap.core.default_config` module 
-  Parameters can be redefined/modified/updated via the set of configuration files.
   The configuration files iles parsed using `configparser` module. 
   The default set of configuration files is also defined in
   the `ostap.core.default_config` module
   and it can be redefined using the `OSTAP_CONFIG` environment variable
-  The parameters can be further redefined via the set of environment variables
-  Finally, the configuration can be adjusted/modified using the command line
   arguments, parsed by `argparse`, unless `OSTAP_ARPARSE` variable explicitely 
   switches off the parsing of command ilne arguments 

"""
# =============================================================================
__version__ = "$Revision$"
__author__  = "Vanya BELYAEV Ivan.Belyaev@itep.ru"
__date__    = "2019-05-19"
__all__     = (
    'config'    , ## the parsed configuration 
    )
# =============================================================================
from   ostap                     import __version__  as ostap_version 
from   ostap.utils.env           import ( get_env              ,
                                          has_env              ,
                                          ##
                                          boolean_true         , 
                                          boolean_false        , 
                                          boolean_true_values  , 
                                          boolean_false_values , 
                                          ##
                                          OSTAP_CONFIG         , ## very special 
                                          OSTAP_ARGPARSE       , ## very special
                                          ## 
                                          OSTAP_BATCH          ,
                                          ## 
                                          OSTAP_SILENT         ,
                                          OSTAP_QUIET          ,
                                          OSTAP_DEBUG          ,
                                          OSTAP_VERBOSE        ,
                                          OSTAP_LEVEL          ,
                                          OSTAP_LOG2STDOUT     , 
                                          OSTAP_COLOR          ,
                                          OSTAP_UNICODE        ,
                                          ## 
                                          OSTAP_DUMP_CONFIG    ,
                                          ##
                                          OSTAP_BUILD_DIR      ,
                                          OSTAP_CACHE_DIR      ,                                          
                                          OSTAP_TMP_DIR        ,
                                          ## 
                                          OSTAP_WEB_DISPLAY    ,
                                          ##
                                          OSTAP_PARALLEL       ,                                          
                                          OSTAP_SEQUENTIAL     ,                                          
                                          OSTAP_NCPUS          ,
                                          OSTAP_IMPLICITMT     ,                                          
                                          OSTAP_PROFILE        ,                                          
                                          ##
                                          OSTAP_TABLE          ,
                                          OSTAP_PROTOCOL       ,
                                          OSTAP_RANDOM_SEED    , 
                                          ## 
                                          OSTAP_STARTUP        , 
                                          OSTAP_LOG_FILE       )

# =============================================================================
from   pathvalidate import is_valid_filename
import ostap.core.default_config      as     default_config 
import configparser, os, sys, logging, argparse, ast, copy      
# =============================================================================
## converter for lists 
# ==============================================================================
## converter for lists: 
def get_list ( expression ) :
    """ (configparser) coverter for lists
    """
    if not expression or not expression.strip() : return []
    ## 
    ## for "Commands": 
    if   ';\n' in expression : return [ item.strip() for item in expression.split ( ';\n' ) ]
    elif '\n'  in expression : return [ item.strip() for item in expression.split ( '\n'  ) ]
    elif ','   in expression : return [ item.strip() for item in expression.split ( ','   ) ]
    ## 
    ## other lists 
    return [ item.strip() for item in expression.split () ]

# ============================================================================
## config-parser itself
config = configparser.ConfigParser (
    converters = { 'list' : get_list } , 
    strict     = True    )

# =============================================================================

## define the major section:
config [ 'General' ] = {
    ##
    'ArgParse'    : str ( default_config.arg_parse    ) ,
    'Batch'       : str ( default_config.batch        ) ,
    ##
    'Silent'      : str ( default_config.silent        ) ,
    'Quiet'       : str ( default_config.quiet         ) ,
    'Debug'       : str ( default_config.debug         ) ,
    'Verbose'     : str ( default_config.verbose       ) ,
    'Level'       : str ( default_config.level         ) ,
    'Log2stdout'  : str ( default_config.log2stdout    ) , 
    ##
    'Color'       : str ( default_config.color         ) , 
    'Unicode'     : str ( default_config.show_unicode  ) , 
    ##
    'DumpConfig'  : str ( default_config.dump_config   ) ,
    ##
    'BuildDir'    : str ( default_config.build_dir     ) ,
    'CacheDir'    : str ( default_config.cache_dir     ) ,
    'TmpDir'      : str ( default_config.tmp_dir       ) ,
    ##
    'WebDisplay'  : str ( default_config.webdisplay    ) , 
    ## 
    'Parallel'    : str ( default_config.parallel      ) ,
    'Sequential'  : str ( default_config.sequential    ) ,
    'NCPus'       : str ( default_config.ncpus         ) ,
    'ImplicitMT'  : str ( default_config.implicitMT    ) ,
    'Profile'     : str ( default_config.profile       ) ,
    'Protocol'    : str ( default_config.protocol      ) ,
    ## 
    'RandomSeed'  : str ( default_config.randomseed    ) ,    
    'LogFile'     : str ( default_config.log_file      ) ,    
    ##
    'Startup'     : ', ' .join ( v for v in default_config.startup_files ) ,
    'LoadMacros'  : ', ' .join ( v for v in default_config.load_macros   ) ,
    'ExecMacros'  : ', ' .join ( v for v in default_config.exec_macros   ) ,
    'Commands'    : ';\n'.join ( v for v in default_config.commands      ) ,
    ## 
}
# ===========================================================================
## generic TCanvas configuration
config [ 'Canvas'      ] = { 'Width'       :  '1000' , 'Height'       :  '800' , 
                             'MarginTop'   : '0.05'  , 'MarginBottom' : '0.12' ,
                             'MarginRight' : '0.07'  , 'MarginLeft'   : '0.12' }

config [ 'Fit Draw'    ] = {} ## RooFit plotting configuration
config [ 'Tables'      ] = { 'Style' : default_config.table_style } ## configuration for Tables 
config [ 'RooFit'      ] = {} ## RooFit configuration

config [ 'Pathos'      ] = {} ## PATHOS configuration  
config [ 'IPyParallel' ] = {} ## ipyparallel configuration 
config [ 'JobLib'      ] = {} ## joblib configuration 
config [ 'Futures'     ] = {} ## concurrent.futures configuration 

# ============================================================================
## the list of config files to be processed
config_files = default_config.config_files

if has_env ( OSTAP_CONFIG ) : 
    value = get_env ( OSTAP_CONFIG , '' , silent = True )
    if ',' in value : config_files = tuple ( i.strip() for i in value.split ( ','        ) ) 
    else            : config_files = tuple ( i.strip() for i in value.split ( os.pathsep ) ) 

the_files    = [] 
for f in config_files :

    ff = f

    for i in range ( 5 ) :
        ff = os.path.expandvars ( ff )
        ff = os.path.expanduser ( ff )

    if not os.path.exists ( ff )                 : continue
    if not os.path.isfile ( ff )                 : continue
    if [ fn for fn in the_files if fn[0] == ff ] : continue
    
    the_files.append ( ( ff , f ) )
    
the_files    = tuple ( the_files ) 
config_files = tuple ( f [ 1 ] for f in the_files ) 

# =============================================================================
## read the files 
files_read = tuple ( config.read ( [ f[0] for f in the_files ] ) )

_files_read = []
for f in files_read :
    for ff in the_files :
        if ff[0] == f : _files_read.append ( ff [1] )
_filed_read = tuple ( _files_read ) 

# =============================================================================
## General section:
general      = config [ 'General' ]

# ==============================================================================
## ATTENTION: Redefine configuration using the environment variables 
# ==============================================================================

if has_env ( OSTAP_ARGPARSE ) :
    
    value = get_env ( OSTAP_ARGPARSE , 'True' , silent = True  )
    if   boolean_false ( value ) :  general [ 'ArgParse' ] = 'False'
    elif boolean_true  ( value ) :  general [ 'ArgParse' ] = 'True'

elif general.getboolean ( 'ArgParse' , fallback = default_config.arg_parse ) :
    
    if   '--no-parse'     in sys.argv : general [ 'ArgParse' ] = 'False'
    elif '--no-argparse'  in sys.argv : general [ 'ArgParse' ] = 'False'
    elif '--no-arg-parse' in sys.argv : general [ 'ArgParse' ] = 'False'

if has_env ( OSTAP_BATCH ) :
    
    value = get_env ( OSTAP_BATCH , '' , silent = True  )        
    if   boolean_false ( value ) :  general [ 'Batch' ] = 'False'
    elif boolean_true  ( value ) :  general [ 'Batch' ] = 'True'
    
elif not general.getboolean ( 'Batch' , fallback = default_config.batch ) :
    value = any ( a.lower() in ( '-b' , '--batch' , '--no-gui' ) for a in sys.argv )
    if value : general [ 'Batch' ] = 'True'

# ============================================================================

if get_env ( OSTAP_SILENT , '' , silent = True ) : 

    general [ 'Silent'  ] = 'True'
    general [ 'Quiet'   ] = 'False'
    general [ 'Debug'   ] = 'False'
    general [ 'Verbose' ] = 'False'
    general [ 'Level'   ] = '%d'    % 4    

elif get_env ( OSTAP_QUIET , '' , silent = True ) :

    general [ 'Silent'  ] = 'False'
    general [ 'Quiet'   ] = 'True'
    general [ 'Debug'   ] = 'False'
    general [ 'Verbose' ] = 'False'
    general [ 'Level'   ] = '%d'    % 4    

elif get_env ( OSTAP_DEBUG , '' , silent = True ) :

    general [ 'Silent'  ] = 'False'
    general [ 'Quiet'   ] = 'False'
    general [ 'Debug'   ] = 'True'
    general [ 'Verbose' ] = 'False'
    general [ 'Level'   ] = '%d'    % 2 
    
elif get_env ( OSTAP_VERBOSE , '' , silent = True ) :

    general [ 'Silent'  ] = 'False'
    general [ 'Quiet'   ] = 'False'
    general [ 'Debug'   ] = 'False'
    general [ 'Verbose' ] = 'True'
    general [ 'Level'   ] = '%d'    % 1 

elif has_env ( OSTAP_LEVEL ) :
    
    value_ = get_env ( OSTAP_LEVEL ,  '' , silent = True )
    if value_ : general [ 'Level'   ] = value_

if has_env ( OSTAP_COLOR ) :
    
    value = get_env ( OSTAP_COLOR , '' , silent = True  )
    if    boolean_false ( value ) :  general [ 'Color' ] = 'False'
    elif  boolean_true  ( value ) :  general [ 'Color' ] = 'True'

if has_env ( OSTAP_UNICODE ) :
    
    value = get_env ( OSTAP_UNICODE , '' , silent = True  )
    if    boolean_false ( value ) :  general [ 'Unicode' ] = 'False'
    elif  boolean_true  ( value ) :  general [ 'Unicode' ] = 'True'

if has_env ( OSTAP_LOG2STDOUT ) :
    
    value = get_env ( OSTAP_LOG2STDOUT , '' , silent = True )
    if   boolean_false ( value ) : general [ 'Log2stdout' ] = 'False'
    elif boolean_true  ( value ) : general [ 'Log2stdout' ] = 'True' 
    
# ============================================================================
## redefine ncpus from the environment variable 
if has_env ( OSTAP_NCPUS ) : # ===============================================
    # ========================================================================
    value_ = get_env ( OSTAP_NCPUS , '' , silent = True  )        
    # ========================================================================
    try : # ==================================================================
        # ====================================================================
        value_ = int ( value_ )
        if 1 <= value_ : general [ 'NCPUs' ] = str ( value_ ) 
        # ====================================================================
    except: # ================================================================
        # ====================================================================
        pass
    
# ============================================================================
## redefine parallel from the environment variable
if has_env ( OSTAP_PARALLEL ) :
    value = get_env ( OSTAP_PARALLEL , '' , silent = True  )        
    if value : general [ 'Parallel' ] = value

if has_env ( OSTAP_PROFILE ) :
    
    value = get_env ( OSTAP_PROFILE , '' , silent = True  )
    if    boolean_false ( value ) :  general [ 'Profile' ] = 'False'
    elif  boolean_true  ( value ) :  general [ 'Profile' ] = 'True'
    
# ============================================================================
## redefine web display from the environment variable
if has_env ( OSTAP_WEB_DISPLAY ) :
    value = get_env ( OSTAP_WEB_DISPLAY , '' , silent = True  )        
    if value : general [ 'WebDisplay' ] = value
    
if has_env ( OSTAP_BUILD_DIR ) :

    value = get_env ( OSTAP_BUILD_DIR , '' , silent = True  )        
    if value: general [ 'BuildDir' ] = value 
    
if has_env ( OSTAP_CACHE_DIR ) :
    
    value = get_env ( OSTAP_CACHE_DIR , '' , silent = True  )        
    if value : general [ 'CacheDir' ] = value 
    
if  has_env ( OSTAP_TMP_DIR ) :
    
    value = get_env ( OSTAP_TMP_DIR , '' , silent = True  )        
    if value : general [ 'TmpDir' ] = value   

if  has_env ( OSTAP_DUMP_CONFIG ) :
    
    value = get_env ( OSTAP_DUMP_CONFIG , '' , silent = True  )        
    if value : general [ 'DumpConfig' ] = value 

if has_env ( OSTAP_STARTUP ) :

    value = get_env ( OSTAP_CONFIG , '' , silent = True )
    if value  :
        ## comma-separated list 
        if ',' in value : general [ 'StartUp' ] = ', '.join ( i.strip() for i in value.split ( ','        ) )
        ## os.pathsep-separated list 
        else            : general [ 'StartUp' ] = ', '.join ( i.strip() for i in value.split ( os.pathsep ) )

# ==============================================================================
if has_env ( OSTAP_LOG_FILE ) :    
    value = get_env ( OSTAP_LOG_FILE , '' , silent = True  )
    if value : value = value.strip()
    if value and is_valid_filename ( value ) :
        general [ 'LogFile' ] = value 
    
# ==============================================================================
if has_env ( OSTAP_PROTOCOL ) :
    
    value    = get_env ( OSTAP_PROTOCOL , '5' , silent = True )
    # ========================================================================== 
    if value : # ===============================================================
        # ======================================================================
        try : # ================================================================
            # ==================================================================
            value = int ( value )
            if 0 <= value : general ['Protocol'] = str ( value )
            # ==================================================================
        except : # =============================================================
            # ==================================================================
            pass

# ==============================================================================
if has_env ( OSTAP_RANDOM_SEED ) :
    
    value    = get_env ( OSTAP_RANDOM_SEED , None , silent = True )
    if       value is None          : general [ 'RandomSeed' ]  = None
    elif not value                  : general [ 'RandomSeed' ]  = None    
    elif isinstance ( value , int ) : general [ 'RandomSeed' ]  = value 
    else                            : general [ 'RandomSeed' ]  = hash ( value )  
    
# =============================================================================
## Some explicit & important elements from the `General` section:
arg_parse     = general.getboolean ( 'ArgParse'    , fallback = default_config.arg_parse    )
batch         = general.getboolean ( 'Batch'       , fallback = default_config.batch        )
##
silent        = general.getboolean ( 'Silent'      , fallback = default_config.silent       )
quiet         = general.getboolean ( 'Quiet'       , fallback = default_config.quiet        )
debug         = general.getboolean ( 'Debug'       , fallback = default_config.debug        )
verbose       = general.getboolean ( 'Verbose'     , fallback = default_config.verbose      )
log2stdout    = general.getboolean ( 'Log2stdout'  , fallback = default_config.log2stdout   )
level         = general.getint     ( 'Level'       , fallback = default_config.level        )
color         = general.getboolean ( 'Color'       , fallback = default_config.color        )
show_unicode  = general.getboolean ( 'Unicode'     , fallback = default_config.show_unicode )
##
dump_config   = general.get        ( 'DumpConfig'  , fallback = default_config.dump_config  )
log_file      = general.get        ( 'LogFile'     , fallback = default_config.log_file     )
##
build_dir     = general.get        ( 'BuildDir'    , fallback = default_config.build_dir    )
cache_dir     = general.get        ( 'CacheDir'    , fallback = default_config.cache_dir    )
tmp_dir       = general.get        ( 'TmpDir'      , fallback = default_config.tmp_dir      )
##
webdisplay    = general.get        ( 'WebDisplay'  , fallback = default_config.webdisplay   )
##
ncpus         = general.getint     ( 'NCPUs'       , fallback = default_config.ncpus        )
parallel      = general.get        ( 'Parallel'    , fallback = default_config.parallel     )
sequential    = general.getboolean ( 'Sequential'  , fallback = default_config.sequential   )
implicitMT    = general.getboolean ( 'ImplicitMT'  , fallback = default_config.implicitMT   )
profile       = general.getboolean ( 'Profile'     , fallback = default_config.profile      )

protocol      = general.getint     ( 'Protocol'    , fallback = default_config.protocol     )
randomseed    = general.get        ( 'RandomSeed'  , fallback = default_config.randomseed   )

startup_files = general.getlist    ( 'StartUp'    , fallback = [ v for v in default_config.startup_files ] ) 
load_macros   = general.getlist    ( 'LoadMacros' , fallback = [ v for v in default_config.load_macros   ] ) 
exec_macros   = general.getlist    ( 'LoadMacros' , fallback = [ v for v in default_config.exec_macros   ] ) 
commands      = general.getlist    ( 'Commands'   , fallback = [ v for v in default_config.commands      ] ) 

# =============================================================================
## Section with canvas configuration
canvas  = config [ 'Canvas'    ]

# =============================================================================
## Section for RooFit 
roofit   = config [ 'RooFit'   ]

# =============================================================================
## section for fit drawing options 
fit_draw = config [ 'Fit Draw' ]

# =============================================================================
## Section for tables  
tables   = config [ 'Tables'   ]
# =============================================================================

if has_env ( OSTAP_TABLE ) :
    value_ = get_env ( OSTAP_TABLE , '' , silent = True  )        
    if value_ : tables [ 'Style' ] = value_

if has_env ( OSTAP_SEQUENTIAL ) :
    value_ = get_env ( OSTAP_SEQUENTIAL , '' , silent = True  )        
    if value_ and boolean_true ( value_ ) : sequential = True
        
# ================================================================================
## Print config parser as table
def _cp_table_ ( parser , files = files_read , title = '' , prefix = '' ) :
    """ Print config parser as table
    """
    if not files and files_read : files = files_read 

    rows = [ ( 'Section' , 'Option' , 'Value' ) ]
    if files : 
        row  = 'Config files' , '' , '\n'.join ( f for f in files )
        rows.append ( row ) 
    for section in parser :
        row = '[%s]' % section , '' , '' 
        rows.append ( row )
        the_section = config [ section ] 
        options = sorted ( the_section ) 
        for option in options : 
            row = '' , option , the_section [ option ] 
            rows.append ( row )
            
    title = title if title else 'Ostap configuration'
    import ostap.logger.table as T
    return T.table ( rows , title = title , prefix = prefix , alignment = 'llw' )

# ==============================================================================
## Print config section as table 
def _sc_table_ ( section , title = '' , prefix = '' ) :
    """ Print config section as table
    """
    title  = title if title else 'Ostap "%s" section config' % section.name 
    from ostap.logger.utils import map2table
    return map2table (  section            ,
                        title     = title  ,
                        alignment = 'rw'   ,
                        prefix    = prefix ) 
    
# ==============================================================================
type ( config  ).table    = _cp_table_
type ( config  ).__str__  = _cp_table_
type ( config  ).__repr__ = _cp_table_
# ==============================================================================
type ( general ).table    = _sc_table_
type ( general ).__str__  = _sc_table_
type ( general ).__repr__ = _sc_table_
# ==============================================================================

# ==============================================================================
## Parse comand line arguments
def __parse_args ( args  = [] ) :
    """ Parse command line arguments
    """

    # =========================================================================
    ## @class Collect
    #  simple parsing action to collect multiple arguments
    #  @code
    #  parser =...
    #  parser.add_argument('--foo',
    #  ... action  = Collect ,
    #  ... nargs   = '*'     ,
    #  ... default = []      ,
    #  ...)
    #  print(parser.parse_args('a.txt b.txt --foo 1 2 3 --foo 4 -foo 5 '.split()))
    #  @endcode
    class Collect(argparse.Action):
        """ Simple parsing action to collect multiple arguments
        >>> parser =...
        >>> parser.add_argument('--foo',
        ... action  = Collect ,
        ... nargs   = '*'     ,
        ... default = []      ,
        ...)
        >>> print(parser.parse_args('a.txt b.txt --foo 1 2 3 --foo 4 -foo 5 '.split()))
        """
        def __init__(self             ,
                     option_strings   ,
                     dest             ,
                     nargs    = None  ,
                     const    = None  ,
                     default  = None  , 
                     type     = None  ,
                     choices  = None  ,
                     required = False ,
                     help     = None  ,
                     metavar  = None  ) :
            if nargs == 0:
                raise ValueError('nargs for Collect actions must be > 0; if arg '
                                 'strings are not supplying the value to append, '
                                 'the append const action may be more appropriate')
            if const is not None and nargs != argparse.OPTIONAL:
                raise ValueError('nargs must be %r to supply const' % argparse.OPTIONAL)
            super(Collect, self).__init__(
                option_strings = option_strings ,
                dest           = dest           ,
                nargs          = nargs          ,
                const          = const          ,
                default        = default        ,
                type           = type           ,
                choices        = choices        ,
                required       = required       ,
                help           = help           ,
                metavar        = metavar        )
            
        def __call__(self, parser, namespace, values, option_string=None):
            if None == getattr   ( namespace  , self.dest , None ) : setattr ( namespace , self.dest , []  )
            items   =  getattr   ( namespace , self.dest ) 
            items   =  copy.copy ( items ) 
                
            ## items = argparse._copy.copy(argparse._ensure_value(namespace, self.dest, []))
            
            ## the only one important line: 
            for v in values : items.append ( v )
            setattr( namespace, self.dest, items )

    from argparse import ArgumentParser 
    parser = ArgumentParser  (
        prog       = 'ostap' ,
    )     
    ## expand the list of vaild booleans 
    bool_states      = {   v : True  for v in boolean_true_values  if v }
    bool_states.update ( { v : False for v in boolean_false_values if v } ) 
    parser.BOOLEAN_STATES = bool_states 
    
    parser.add_argument ( 
        '-v'    , '--version' ,
        action  = 'version'   , 
        version = 'Ostap %s' % ostap_version )  

    ## 1st exclusive group
    group1  = parser.add_argument_group ( 'Control verbosity' , 'Control the general level of verbosity') 
    egroup1 = group1.add_mutually_exclusive_group()    
    egroup1.add_argument ( 
        "-q"    , "--quiet"    ,
        dest    = 'Quiet'      , 
        action  = 'store_true' ,
        help    = "Quite processing, same as --print-level=4 [default: %(default)s]" ,
        default = quiet        )
    
    egroup1.add_argument ( 
        "-s"    , "--silent"             ,
        dest    = 'Silent'     , 
        action  = 'store_true' ,
        help    = "Verbose processing, same as --print-level=5 [default: %(default)s]" ,
        default = silent       )
    
    egroup1.add_argument ( 
        "--verbose"            ,
        dest    = 'Verbose'    , 
        action  = 'store_true' ,
        help    = "Verbose processing, same as --print-level=1 [default: %(default)s]" ,
        default = verbose      )
    
    egroup1.add_argument ( 
        "-d"    , "--debug"    ,
        dest    = 'Debug'      , 
        action  = 'store_true' ,
        help    = "Debug processing, same as --print-level=2 [default: %(default)s]" ,
        default = debug        )
    
    egroup1.add_argument ( 
        "-p" , "--print-level"     ,
        metavar = "LEVEL"          ,
        dest    = 'Level'          ,
        choices = range ( -1 , 9 ) , 
        type    = int              , 
        help    =  "Printout level [default: %(default)s]" ,
        default = level if 0 <= level <= 8 else -1 ) 
    
    group1.add_argument(
        "--no-log2stdout"       , 
        dest    = "Log2stdout"  , 
        action  = "store_false" ,
        help    = "Redirect logging to `sys.stdout`? [default: $(default)s]", 
        default = log2stdout    )   
    
    group1.add_argument(
        "--log-file"            , 
        metavar = "LOG_FILE"    ,
        dest    = "log_file"    , 
        help    = "Log-file to use [default: $(default)s", 
        default = log_file      )   
    
    ##
    group2  = parser.add_argument_group ( 'Files' , '(ROOT) files, ROOT/C++ macros, (Python) scripts and commands for processing') 
    ###
    group2.add_argument ( 
        '--startup'     ,
        metavar = "STARTUPS"      ,
        dest    = 'StartUp'       ,
        nargs   = '*'             ,
        action  = Collect         , 
        help    = "List of startup files to be (pre)executed [default: %(default)s]" , 
        default = startup_files   )
    ##
    group2.add_argument ( 
        "-l"    , "--load-macros" ,
        metavar = "LOAD-MACROS"   ,
        dest    = 'LoadMacros'    ,
        nargs   = '*'             ,
        action  = Collect         , 
        help    = "ROOT/C++ macros to be loaded using `ROOT.TROOT.LoadMacro` [default: %(default)s]" ,
        default = load_macros     )
    ###
    group2.add_argument ( 
        "-x"    , "--exec-macros" ,
        metavar = "EXEC-MACROS"   ,
        dest    = 'ExecMacros'    ,
        nargs   = '*'             ,
        action  = Collect         , 
        help    = "ROOT/C++ macros to be executed  using  `ROOT.TROOT.Macro` [default: %(default)s]" ,
        default = exec_macros     )
    ###
    group2.add_argument ( 
        '-c'    , '--command'     ,
        metavar = "COMMANDS"      ,
        dest    = 'Commands'      ,
        nargs   = '*'             ,
        action  = Collect         , 
        help    = "The commands to be executed [default: %(default)s]" , 
        default = commands         )
    ## 
    group2.add_argument (
        "files"           ,
        metavar = "FILES" ,
        nargs   = '*'     , 
        help    = "ROOT & python files to be processed one by one [default: %(default)s]" ,
        default = []      )
    ##
    group3  = parser.add_argument_group ( 'CPU/processes/parallelism' , 'Options for parallel processing')    
    egroup3 = group3.add_mutually_exclusive_group()
    group3.add_argument (
        '-n' , '--ncpus'          , 
        metavar = "NCPUS"         ,
        dest    = 'NCPUs'         ,
        type    = int             ,
        help    = 'Maximal number of CPUs [default: %(default)s]' , 
        default = ncpus           )
    ##
    group3.add_argument ( 
        '--no-mt'                ,        
        dest    = 'ImplicitMT'   , 
        action  = 'store_false'  , 
        help    = "EnableImplicitMT? [default: %(default)s" , 
        default = implicitMT     )
    
    egroup3.add_argument (
        '--parallel'              , 
        metavar = "PARALLEL"      ,
        dest    = 'Parallel'      ,
        help    = 'Machinery for parallel processing [default: %(default)s]' , 
        default = parallel        )    
    egroup3.add_argument (
        '--sequential'           , 
        dest    = 'Sequential'   ,
        action  = 'store_true'   ,
        help    = 'Force sequential processing? [default: %(default)s]' , 
        default = sequential     )
    
    ## 
    ## 4nd exclusive group
    group4  = parser.add_argument_group ( 'Web Display' , 'Use Web/ROOT display, see ROOT.TROOT.(Set/Get)WebDisplay') 
    egroup4 = group4.add_mutually_exclusive_group()
    egroup4.add_argument ( 
        '-w' , '--web'         ,
        metavar = "WEBDISPLAY" ,        
        dest    = 'WebDisplay' , 
        help    = "Use WebDisplay, see ROOT.TROOT.(Get/Set)WebDisplay ", 
        default = webdisplay   )   
    #
    egroup4.add_argument ( 
        '--no-canvas'           ,
        dest    = 'Canvas'      , 
        action  = 'store_false' , 
        help    = "Create global canvas [default: %(default)s", 
        default = True          )

    ## 5rd exclusive group
    group5  = parser.add_argument_group ( 'Session type' , 'General session type: interactive/embed/plain/batch...') 
    egroup5 = group5.add_mutually_exclusive_group()
    
    egroup5.add_argument (
        '-i' ,  '--interactive' ,
        dest    = 'batch'       , 
        action  = 'store_false' ,
        help    = "Interactive shell/start_ipython" ,        
        default =  batch        )
    
    egroup5.add_argument (
        '-e'    , '--embed'     , 
        action  = 'store_true'  ,
        help    = "Interactive embedded shell [default: %(default)s]"  , 
        default = False         )
        
    egroup5.add_argument  (
        '--simple'      ,
        action  = 'store_true'  ,
        help    = "Simple/trivial python shell [default: %(default)s] " , 
        default = False        )
        
    egroup5.add_argument (
        '-b' , '--batch'       ,
        action  = 'store_true' ,
        help    = "Batch processing: execute files and exit [default: %(default)s]" , 
        default = batch       ) 
    ## 
    group6 = parser.add_argument_group ( 'Directories' ,
                                         'Various directories for ROOT&Ostap') 
    group6.add_argument ( 
        '--build-dir'         ,
        metavar = "BUILD_DIR" ,        
        dest    = 'BuildDir'  , 
        help    = "Build directory for ROOT&Ostap [default: %(default)s]"     , 
        default = build_dir   )
    ##
    group6.add_argument ( 
        '--cache-dir'         ,         
        metavar = "CACHE_DIR" ,        
        dest    = 'CacheDir'  , 
        help    = "Cache directory for Ostap [default: %(default)s]"     , 
        default = cache_dir   )
    ##
    group6.add_argument ( 
        '--tmp-dir'           ,       
        metavar = "TMP_DIR"   ,        
        dest    = 'TmpDir'    ,
        help    = "Top-level temporary directory for Ostap [default: %(default)s]" ,
        default = tmp_dir     )

    ## 
    group7 = parser.add_argument_group ( 'Miscellaneous' ,
                                         'Various miscellaneous options ROOT&Ostap') 
    ## 
    group7.add_argument ( 
        '--no-color'              ,
        dest    = 'Color'         , 
        action  = 'store_false'   , 
        help    = 'Use colorization? [default: %(default)s]', 
        default = color           )    
    #
    group7.add_argument (
        '--no-unicode'            ,
        action  = "store_false"   ,
        dest    = 'Unicode'       ,
        help    = 'Use unicode ? [default: %(default)s]',
        default = show_unicode    )
    #
    group7.add_argument ( 
        '--profile'               ,
        dest    = 'Profile'       , 
        action  = 'store_true'    , 
        help    = "Invoke profiler? [default: %(default)s]" , 
        default = profile         )
    #
    group7.add_argument ( 
        '--dump'                   ,
        metavar = "DUMP_FILE"      ,        
        dest    = 'DumpConfig'     , 
        help    = "Dump-file for configuration [default: %(default)s]" , 
        default = dump_config      )
    #
    group7.add_argument ( 
        '--random-seed'            ,
        metavar = "RANDOM_SEED"    ,        
        dest    = 'RandomSeed'     , 
        help    = "Random seed used for random number generators [default: %(default)s]" , 
        default = randomseed       )
    #
    
    # ===============================================================================
    ## use the parser!!
    # ===============================================================================
    if not args :
        import sys 
        args = sys.argv[1:]

    v = [ a for a in args ]
    if '--' in v : v.remove('--')

    ## ATTENTION !! 
    if not arg_parse : v = []  ## ATENTION! 

    return parser , parser.parse_args( v )

# ================================================================================
## command-line arguments
parser, arguments = __parse_args ()

# ================================================================================
## update the global configuration
general [ 'Batch'       ] = str ( arguments.batch )
## 
general [ 'Silent'      ] = str ( arguments.Silent     ) 
general [ 'Quiet'       ] = str ( arguments.Quiet      ) 
general [ 'Verbose'     ] = str ( arguments.Verbose    )
general [ 'Debug'       ] = str ( arguments.Debug      )
general [ 'Level'       ] = str ( arguments.Level      )
general [ 'Color'       ] = str ( arguments.Color      )
general [ 'Unicode'     ] = str ( arguments.Unicode    )
##
general [ 'DumpConfig'  ] = str ( arguments.DumpConfig )
##
general [ 'BuildDir'    ] = arguments.BuildDir
general [ 'CacheDir'    ] = arguments.CacheDir
general [ 'TmpDir'      ] = arguments.TmpDir 
## 
general [ 'WebDisplay'  ] = str ( arguments.WebDisplay )
##
general [ 'NCPUs'       ] = str ( arguments.NCPUs      )
general [ 'Parallel'    ] = str ( arguments.Parallel   )
general [ 'Sequential'  ] = str ( arguments.Sequential )
general [ 'ImplicitMT'  ] = str ( arguments.ImplicitMT )
general [ 'Profile'     ] = str ( arguments.Profile    )
general [ 'RandomSeed'  ] = str ( arguments.RandomSeed )

general [ 'StartUp'     ] = ', ' .join ( arguments.StartUp    )
general [ 'LoadMacros'  ] = ', ' .join ( arguments.LoadMacros )
general [ 'ExecMacros'  ] = ', ' .join ( arguments.ExecMacros )
general [ 'Commands'    ] = ';\n'.join ( arguments.Commands   )


if not arguments.log_file or not is_valid_filename ( arguments.log_file ) : arguments.log_file = ''


general [ 'LogFile' ] = log_file
    
general [ 'StartUp'     ] = ', ' .join ( arguments.StartUp    )

## 
batch         = arguments.batch
##
silent        = arguments.Silent 
quiet         = arguments.Quiet
debug         = arguments.Debug
verbose       = arguments.Verbose
level         = arguments.Level
log2stdout    = arguments.Log2stdout
color         = arguments.Color
show_unicode  = arguments.Unicode
##
dump_config   = arguments.DumpConfig 
##     
build_dir     = arguments.BuildDir
cache_dir     = arguments.CacheDir
tmp_dir       = arguments.TmpDir
##
webdisplay    = arguments.WebDisplay
## 
parallel      = arguments.Parallel
sequential    = arguments.Sequential
ncpus         = arguments.NCPUs
implicitMT    = arguments.ImplicitMT
profile       = arguments.Profile
randomseed    = arguments.RandomSeed

log_file      = arguments.log_file

startup_files = tuple ( arguments.StartUp     ) 
load_macros   = tuple ( arguments.LoadMacros  ) 
exec_macros   = tuple ( arguments.ExecMacros  ) 
commands      = tuple ( arguments.Commands    ) 
input_files   = tuple ( arguments.files       ) 

# =============================================================================
## The final action "at-exit"
#  - print the list/table of read files  
#  - dump configuration into the output file 
def config_atexit ( config , files , dump ) :
    """ The final `at-exit' action:
    - print the list/table of read files  
    - dump configuration into the output file 
    """    
    import sys
    if not hasattr ( sys , 'ps1' ) : return
    ##
    from ostap.logger.logger import getLogger
    logger = getLogger ( 'ostap.core.config' )
    ## 
    # ===========================================================================
    ## (1) print list/table of read input config files 
    # ===========================================================================
    if   1 == len ( files ) :  logger.info ( 'Ostap configuration is read from %s' % files [ 0 ]  ) 
    elif 1 <  len ( files ) :
        rows = [ ( '', 'file' ) ]
        for i, f in enumerate ( files , start = 1 ) :
            row = '%2d' % i , f 
            rows.append ( row )            
        title = 'Ostap configuration files'
        import ostap.logger.table as T
        table = T.table ( rows , title = title , prefix = '# ' , alignment = 'rl' )
        logger.info ( 'Ostap configuration is read from\n%s' % table ) 
        
    # ===========================================================================
    try : # =====================================================================
        # =======================================================================
        if os.path.exists ( dump ) : os.remove ( dump ) # =======================
        the_line = '# ' + 78 * '*' + '\n'
        # =======================================================================
        with open ( dump , 'wt' ) as fdump : # ==================================
            # ===================================================================
            fdump.write( the_line )
            if files : 
                fdump.write('# Ostap configuration read from:\n' )
                for i,f in enumerate ( files , start = 1 ) : fdump.write( '# %-3d %s\n' % ( i , f ) )
            fdump .write ( the_line )    
            fdump .write ('# Ostap configuration:\n' )                
            fdump .write ( the_line )    
            config.write ( fdump    )            
            fdump .write ( the_line )
            fdump .write ( '# Configuration saved at %s\n' % now.strftime ( '%c' ) )
            fdump .write ( the_line )
        # ========================================================================
        if os.path.exists ( dump ) and os.path.isfile ( dump ) :
            logger.info ( 'Ostap  configuration saved to %s' %  dump )
        # ========================================================================
    except : # ===================================================================
        # ========================================================================
        pass

# ================================================================================
## register the final action
if not '__main__' == __name__ :
    import atexit 
    atexit.register ( config_atexit        ,
                      config = config      ,
                      files  = files_read  , 
                      dump   = dump_config )

# ==============================================================================
if '__main__' == __name__ :

    # ==========================================================================
    # logging 
    # ==========================================================================
    from ostap.logger.logger import getLogger 
    logger = getLogger ( 'ostap.core.config' )

    ## needed for docme
    def _cp_hash_ ( cp ) : return hash ( str ( cp ) )
    type ( config ) .__hash__ = _cp_hash_

    from ostap.utils.docme import docme
    docme ( __name__ , logger = logger )

    table = config.table ( files_read , prefix = '# ') 
    logger.info ( 'Ostap configuration is:\n%s' % table ) 
    
    # ========================================================================
    rows  = [ ( 'Argument' , 'Value' ) ]
    vars_ = vars ( arguments )
    for key in sorted (vars_.keys ()  ) :
        row = key , str ( vars_ [ key ] ) 
        rows.append ( row )
        
    title = 'Ostap command line arguments'
    import ostap.logger.table as T
    rows  = T.table ( rows , title = title , prefix = '# ' , alignment = 'rw' )
    logger.info ( '%s:\n%s' % ( title , rows ) ) 

# =============================================================================
##                                                                      The END 
# =============================================================================
