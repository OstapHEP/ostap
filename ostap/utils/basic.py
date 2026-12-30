#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
## @file
#  Module with some simple but useful utilities for 
#   - timing
#   - memory
#   - profiling
#   - ... 
#
#  @author Vanya BELYAEV Ivan.Belyaev@itep.ru
#  @date   2013-02-10
#  
# =============================================================================
""" Module with some simple but useful utilities for Ostap
"""
# =============================================================================
__version__ = "$Revision$"
__author__  = "Vanya BELYAEV Ivan.Belyaev@itep.ru"
__date__    = "2013-02-10"
# =============================================================================
__all__     = (
    ## 
    'with_ipython'         , ## do we run IPython ?
    'interactive'          , ## interactive processing?
    'isatty'               , ## is the stream ``isatty'' ?
    'is_ci'                , ## continuous integration? GitHub actions? Azurre? 
    'main_process'         , ## is the current process main?
    ##
    'terminal_size'        , ## get the size of terminal cosole
    'whoami'               , ## who am I?
    ##
    'NoContext'            , ## empty context manager
    ##
    'numcpu'               , ## number of cores/CPUs
    'run_parallel'         , ## allow parallel run?  
    ##
    'prntrf'               , ## very specific printer of functions 
    ##
    'zip_longest'          , ## itertools.(i)zip.longest
    ##
    'counted'              , ## helper to count function calls 
    'memoize'              , ## lightweight cache
    'classprop'            , ## class property decorator
    ##
    'SafeLoop'             , ## A safe loop wrapper that catches `KeyboardInterrupt` 
    'safe_loop'            , ## A safe loop wrapper that catches `KeyboardInterrupt` 
    ##
    'GC'                   , ## Call gc as context manager 
    'LoopGC'               , ## Loop wrapper that calls `gc.collect`
    'loop_GC'              , ## Loop wrapper that calls `gc.collect`
    'gc_loop'              , ## Loop wrapper that calls `gc.collect`    
    # =========================================================================
) # ===========================================================================
# =============================================================================
from   ostap.core.meta_info import python_info, whoami
from   ostap.utils.core     import isfunction, classprop
from   ostap.utils.env      import boolean_false_values 
from   itertools            import zip_longest
import multiprocessing      as     mp_
import sys, os, shutil, psutil, functools, gc 
# =============================================================================
## Interactive processing ?
#  @see https://stackoverflow.com/questions/2356399/tell-if-python-is-in-interactive-mode
def interactive () :
    """ Interactive processing ?
    - see https://stackoverflow.com/questions/2356399/tell-if-python-is-in-interactive-mode
    """
    return hasattr ( sys , 'ps1' )

# =============================================================================
## is sys.stdout attached to terminal or not  ?
#  @code
#  stream = ...
#  if isatty( stream ) : print('Teminal!')
#  @endcode 
def isatty ( stream = None ) :
    """ Is the stream is attached to terminal?
    >>> stream = ...
    >>> if isatty( stream ) : print('Terminal!')
    >>> if isatty() : print('stdout is terminal!')
    """
    if not stream : stream = sys.stdout
    # ==========================================================================
    if hasattr ( stream , 'isatty' ) : 
        try    : return stream.isatty()
        except : pass
    # ==========================================================================     
    if hasattr ( stream , 'fileno' ) :
        # ======================================================================
        try    : return os.isatty ( stream.fileno () ) 
        except : pass
    ## 
    return False

# ===============================================================================
def _make_main_checker ( main_pid = os.getpid () ):
    def is_main (): return os.getpid() == main_pid
    return is_main

# ===============================================================================
## is the current process main ? 
main_process = _make_main_checker()

# =============================================================================
## get the parent process (or None) 
def parent_process ( ) :
    """ Get the parent process (or None)
    """
    return mp_.parent_process()

# =============================================================================
## Check if the execution context is inside a CI/CD pipeline
#  @code
#  if is_ci() : print('Running in CI/CD environment')
#  @endcode
def is_ci () :
    """ Is the script running inside a CI/CD environment?
    (Azure Pipelines, GitHub Actions, GitLab CI, etc.)
    >>> if is_ci() : print('CI environment!')
    """
    ci_vars = (
        'TF_BUILD'               , ## Azure Pipelines
        'GITHUB_ACTIONS'         , ## GitHub Actions
        'GITLAB_CI'              , ## GitLab CI
        'CI'                     , ## Generic CI (Travis, CircleCI, etc.)
        'CONTINUOUS_INTEGRATION'   ## Generic CI flag
    )
    return any ( ( val := os.environ.get ( var , '' ) ) and val.lower() not in boolean_false_values for var in ci_vars )

# ==============================================================================
## does the atream support unicode? 
def has_unicode ( stream = None ) :
    """ Does the stream support unicode?
    """
    if stream is None : stream = sys.stdout
    encoding  = getattr ( stream , 'encoding' , '' )
    if not encoding : return False 
    return encoding.lower().startswith ( 'utf' )
    
# =============================================================================
## helper function that allows to detect running ipython
def with_ipython()  :
    """ Helper function that allows to detect running ipython"""
    # =========================================================================
    try : # ===================================================================
        # =====================================================================
        return __IPYTHON__
        # =====================================================================
    except NameError : # ======================================================
        # =====================================================================
        return False

# ============================================================================
fallback      = 100 , 50
# ============================================================================
def terminal_size ( fallback = fallback ) :
    """ Get the terminal console size (use shutil.get_terminal_size)
    >>> width, height = terminal_size () 
    """
    width , height = shutil.get_terminal_size ( fallback )
    if not width  or width  <= 0 : width  = fallback [ 0 ]
    if not height or height <= 0 : height = fallback [ 1 ]
    return width , height 

# =============================================================================
## is this directory writeable?
#  @code
#  my_dir = ...
#  if wrietable ( my_dir ) : ...
#  @endcode
def writeable ( adir ) :
    """ Is this directory is writeable?
    >>> my_dir = ...
    >>> if writeable ( my_dir ) : ...
    """
    if adir and os.path.exists ( adir ) and os.path.isdir ( adir ) :
        # =====================================================================
        import tempfile
        # =====================================================================
        try : # ===============================================================
            # =================================================================
            with tempfile.TemporaryFile ( dir = adir ) : pass
            return True
        except : # ============================================================
            # =================================================================
            return False

    return False    

# =============================================================================
## get a common path(prefix) for list of paths 
commonpath = os.path.commonpath

# =============================================================================
## make directories
make_dirs = os.makedirs

# =============================================================================
## @class NoContext
#  Fake empty context manager to be used as empty placeholder
#  @code
#  with NoContext() :
#  ...  do_something() 
#  @endcode 
#  @author Vanya BELYAEV Ivan.Belyaev@itep.ru
#  date 2013-01-12
class NoContext(object) :
    """ Fake (empty) context manager to be used as empty placeholder
    >>> with NoContext() :
    ...         do_something() 
    """
    def __init__  ( self , *args , **kwargs ) : pass
    ## context manager
    def __enter__ ( self         ) : return self 
    ## context manager 
    def __exit__  ( self , *args ) : pass
    ## 
    def __bool__  ( self         ) : return False 
# ============================================================================
## very specific printer of object
#  - o defined special print for functinos   
def prntrf ( o ) :
    """ very specific printer of object
      - o defined special print for functions  
    """
    if callable ( o ) :
        func_doc = getattr ( o , '__doc__' , '' )
        if func_doc : return func_doc
        if isfunction ( o ) :            
            return getattr ( o , '__qualname__' , '' ) or getattr ( o  , '__name__' , 'FUNCTION' ) 
    return str ( o )
     
# =============================================================================
## Get number of cores/CPUs
if ( 3 , 13 ) <= python_info : from os import process_cpu_count as cpu_count 
else                         : from os import         cpu_count 
# =============================================================================
## Get number of CPUs     
#  - it uses the function `cpu_count` from `os` module  
#  - it reads   OSTAP_NCPUS environment variable 
#  - it checks `General.NCPUS` setting for global config
#  - it reads `-n/--ncpus` command-line argument 
def numcpu ( logical = True ) :
    """ Get number of CPUs (non-negative integer number)
    - it uses the function `cpu_count` from `%s` module  
    - it reads OSTAP_NCPUS envrironment variable 
    - it checks `General.NCPUS` section of global config
    - it reads `-n/--ncpus` command line argument 
    """
    # ========================================================================
    ## (1) check the system
    nn =        cpu_count ()
    if not logical :
        n = psutil.cpu_count ( logical = logical )
        if nn is None or nn <= 0 : pass
        else                     : nn = min ( n , nn )
        
    # ========================================================================
    ## (2) Check the global Ostap configuration: 
    import ostap.core.config as config 
    nc = config.ncpus
    if 1 <= nc : nn = min ( nn , nc )
    ## 
    return max ( 1 , nn  ) 

# =============================================================================
## number of cores/threads to be used for parallel processing
#  @code
#  n_jobs = numjobs ( -1 ) 
#  @endcode 
def numjobs ( njobs = -1 ) :
    """ Number of cores/threads to be used for parallel processing
    >>> n_jobs = numjobs ( -1 )
    """
    if not njobs : return  1 
    ncpus   = max ( 1 , numcpu () - 1 )
    return ncpus if njobs <= 0 else min ( njobs , ncpus ) 

# =============================================================================
## create 'counted' function to know number of function calls
#  @code
#  fun = ...
#  func = counted ( fun ) ## use as function
#
#  # alternatively use it as decorator:
#  @counted
#  def fun2 ( ...  ) : return ...
#  @endcode
def counted ( fun ):
    """ Create 'counted' function to know number of function calls

    Example
    -------

    >>> fun = ...
    >>> func = counted ( fun ) ## use as function

    >>> @counted
    >>> def fun2 ( ...  ) : return ...
    """
    def wrapped ( *fargs, **kwargs ):
        wrapped.calls += 1
        return fun ( *fargs , **kwargs )
    wrapped.calls = 0
    return wrapped

# =============================================================================
if   ( 3 , 9 ) <= python_info : # =============================================
    # =========================================================================
    memoize = functools.cache
    # =========================================================================
else : # ======================================================================
    # =========================================================================
    ## Simple lightweight unbounded cache
    def memoize ( user_function ):
        """ Simple lightweight unbounded cache
        - see `functools.lru_cache`
        """
        return functools.lru_cache(maxsize=None)(user_function)

# =============================================================================
## Print/format warning message in one line
#  @see warnings.WarnigMessage 
def wm_print ( wm , with_category = True ) : 
    """ Print/format warning message in one line
    - see warnings.WarningMessage 
    """
    if with_category:
        msg = "%%s,category=%s,file=%%s,line#=%%d"
        msg = msg % wm._categrory_name
    else : msg = "%s,file=%s,line#=%d"
    ## 
    fname = wm.filename 
    if 60 < len ( fname ) : fname = os.path.basename ( fname ) 
    msg = msg % ( wm.message , fname , wm.lineno )
    msg = msg.replace ( '.,' , ',' )
    msg = msg.replace ( '\n' , ' ' )
    while '  ' in msg : msg = msg.replace ( '  ' , ' ' )    
    if wm.line : msg += '%s' % wm.line    
    return msg

# ==============================================================================
## key-word arguments related to number of cores/threads to be used 
njobs_kwords = frozenset( [ 'numthreads'   , 'numthread'   , 
                            'nthreads'     , 'nthread'     ,
                            'numjobs'      , 'numjob'      ,
                            'njobs'        , 'njob'        ,
                            'threadcounts' , 'threadcount' ] )
# ==============================================================================
## get the value of "n_jobs/num_threads/thread_count" parameter 
def num_jobs ( params = {} , defval = -1 , **kwargs ) :
    """ Get the value of "n_jobs/num_threads/thread_count" parameter
    """
    nj    = defval
    found = set()  
    for k, v in params.items () : 
        kw  = k.lower().strip().replace('_','').replace(' ','').replace('-','' )
        if kw in njobs_kwords :
            found.add ( k )
            if  isinstance ( v , int ) :  nj = v 
    
    ##  remove the keys 
    for k in found : params.pop ( k , None )
    
    ## loop over keyword arguments 
    for k , v in kwargs :
        kw = k.lower().strip().replace('_','').replace(' ','').replace('-','' )
        if kw in njobs_kwords :
            if isinstance ( v , int ) : nj = v
            
    ## 
    if not nj : return 1
    ## 
    ncpus = max ( 1 , numcpu () - 1 )
    return ncpus if nj < 0 else min ( nj , ncpus ) 

# ==============================================================================
## allow parallel run ? 
#  - check "OMP_NUM_THREADS"
#  - check "MKL_NUM_THREADS"
#  - check "OPENBLAS_NUM_THREADS"
def run_parallel ( parallel ) : 
    """ Allow parallel run
    - check "OMP_NUM_THREADS"
    - check "MKL_NUM_THREADS"
    - check "OPENBLAS_NUM_THREADS"
    """
    ##
    if not parallel : return False
    ## 
    if   '1' != os.environ.get ( "OMP_NUM_THREADS"      , "" ).strip () : return False 
    elif '1' != os.environ.get ( "MKL_NUM_THREADS"      , "" ).strip () : return False 
    elif '1' != os.environ.get ( "OPENBLAS_NUM_THREADS" , "" ).strip () : return False
    ## 
    return True 

# =============================================================================
## @class SafeLoop
#  A safe loop wrapper that catches KeyboardInterrupt 
#  @code
#  for a in SafeLoop ( iterable ,  interrupt_message = 'Interrupted at step %d\n' ) :
#      ...
#  @endcode
class SafeLoop ( object ) :
    """ A safe loop wrapper that catches KeyboardInterrupt
    >>> for a in SafeLoop ( iterable ,  interrupt_message = 'Interrupted at step %d\n' ) :
    ...
    """
    # =========================================================================
    def __init__ ( self     ,
                   iterable ,
                   message  = 'Interrupted at step #%d\n' ,
                   output   = sys.stdout                  ) :

        ## allow non-negative integer to be a shortcut for range 
        if isinstance ( iterable , int ) and 0 <= iterable : iterable = range ( iterable )
        ##         
        self.iterable = iterable
        self.message  = message
        self.output   = output
        
    # =========================================================================
    ## standard iterator 
    def __iter__ ( self ) :
        """ Standard iterator
        """
        count = 0        
        # =====================================================================
        try : # ===============================================================
            # =================================================================
            for item in self.iterable :
                count += 1
                yield item
            # =================================================================
        except KeyboardInterrupt : # ==========================================
            # =================================================================
            if self.message : # ===============================================
                # =============================================================
                msg = self.message
                # =============================================================
                try : # =======================================================
                    # =========================================================
                    msg = msg % count
                    # =========================================================
                except : # ====================================================
                    # =========================================================
                    pass
                # =============================================================
                self.output.write ( msg )
                if not msg.endswith ( '\n' ) : self.output.write ( '\n' )
                self.output.flush ()
            # =================================================================
        finally : # ===========================================================
            # =================================================================
            self.iterable = None
            self.output   = None

# =============================================================================
## A safe loop wrapper that catches KeyboardInterrupt
#  @code
#  for a in safe_loop ( iterable ,  interrupt_message = 'Interrupted at step %d\n' ) :
#      ...
#  @endcode
def safe_loop ( iterable ,
                message  = 'Interrupted at step #%d\n' ,
                output   = sys.stdout                  ) :
    """ A safe loop wrapper that catches KeyboardInterrupt
    >>> for a in safe_loop ( iterable ,  interrupt_message = 'Interrupted at step %d\n' ) :
    ...
    """
    return SafeLoop ( iterable , message = message , output = output )

# =============================================================================
## @class LoopGC 
#  A loop wrapper that calls <code>gc.collect</code>
#  @code
#  for a in LoopGC ( iterable , frequency = 1 ) :
#      ...
#  @endcode
class LoopGC ( object ) :
    """ A loop wrapper that calls `gc.collect()`
    >>> for a in LoopGC ( iterable , frequency = 5 ) :
    ...
    """
    # =========================================================================
    def __init__ ( self          ,
                   iterable      ,
                   frequency = 1 ) :

        if not isinstance ( frequency , int ) or frequency < 0  :
            raise ValueError ( "Invalid `frequency` %s " % frequency )
        ##         
        self.iterable  = iterable
        self.frequency = frequency 
        
    # =========================================================================
    ## standard iterator 
    def __iter__ ( self ) :
        """ Standard iterator
        """
        # =====================================================================
        freq = self.frequency # ===============================================
        # =====================================================================
        try : # ===============================================================
            # =================================================================
            for index, item in enumerate ( self.iterable , start = 1 ) : 
                yield item
                if freq and not index % freq : gc.collect()  
            # =================================================================
        finally : # ===========================================================
            # =================================================================
            self.iterable = None
            gc.collect()  


# =============================================================================
## A loop wrapper that calls <code>gc.collect</code>
#  @code
#  for a in loop_GC ( iterable , frequency = 1 ) :
#  ..
#  for a in gc_loop ( iterable , frequency = 1 ) : ## ditto 
#  ..
#  @endcode
def loop_GC ( iterable   ,
              frequency  = 1 ) : 
    """ A loop wrapper that calls `gc.collect()`
    >>> for a in loop_GC ( iterable , frequency = 5 ) :
    ...
    >>> for a in gc_loop ( iterable , frequency = 5 ) : ## ditto 
    ...
    """
    return LoopGC ( frequency = frequency )

gc_loop  = loop_GC


# =============================================================================
## Trivial contetx manager that calls gc at the exit
class GC(object) :
    """ Trivial contetx manager that calls gc at the exit
    """
    ## context manager: ENTER 
    def __enter__ ( self ) :
        """ Context manager: ENTER
        """
        return self
    ## context manager: EXIT 
    def __exit__ ( self , *_ ) :
        """ Context manager: EXIT 
        """
        gc.collect ()

        
# =============================================================================
if __name__ == '__main__' :

    from ostap.logger.logger import getLogger
    logger = getLogger ( 'ostap.utils.basic' )
    
    from ostap.utils.docme import docme
    docme ( __name__ , logger = logger )
    
# =============================================================================
##                                                                      The END 
# =============================================================================
