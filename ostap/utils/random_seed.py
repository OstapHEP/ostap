#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
## @file
# Utilies  to play woth random seeds 
#  @author Vanya BELYAEV Ivan.Belyaev@itep.ru
#  @date   2013-02-10
# =============================================================================
""" Utilies  to play woth random seeds 
"""
# =============================================================================
__version__ = "$Revision$"
__author__  = "Vanya BELYAEV Ivan.Belyaev@itep.ru"
__date__    = "2013-02-10"
# =============================================================================
__all__     = (
    ##
    'RandomSeed'         , ## context manager to set/keep seed for the PYTOHN random generator
    'randomSeed'         , ## context manager to set/keep seed for the PYTHON random generator
    'random_seed'        , ## context manager to set/keep seed for the PYTHON random generator
    ## 
    'RootRandomSeed'     , ## context manager to set/keep seed for the ROOT random generator
    'rootRandomSeed'     , ## context manager to set/keep seed for the ROOT random generator
    'root_random_seed'   , ## context manager to set/keep seed for the ROOT random
    ## 
    'RooRandomSeed'      , ## context manager to set/keep seed for the RooFit random generator
    'rooRandomSeed'      , ## context manager to set/keep seed for the RooFit random generator
    'roo_random_seed'    , ## context manager to set/keep seed for the RooFit random generator
    ##
    'random_python'      , ## Re-initialize random number generation for pytohon&numpy
    'random_root'        , ## Re-initialize random number generation for ROOT&RooFit     
    )
# =============================================================================
import os, random, hashlib  
# =============================================================================
from ostap.logger.logger import getLogger 
logger = getLogger ( 'ostap.core.random_seed' )
# =============================================================================
## @class RandomSeed 
#  Context manager to set/keep seed/state of PYTHON random generator
#  @code
#  import random 
#  with RandomSeed ( 'this is seed' ) :
#  ... for i in range ( 10 ) : print ( i, random.uniform (0,1) )
#  @endcode
#  Seed can be None, int,float,string, bytes, .
class RandomSeed(object) :
    """ Context manager to set/keep seed/state of PYTHON random generator
    >>> import random 
    >>> with RandomSeed ( 'this is seed' ) :
    >>> ... for i in range ( 10 ) : print ( i, random.uniform (0,1) )
    - Seed can be None, int,float,string, bytes, .
    """
    def __init__ ( self , seed = None )  :
        
        self.__seed  = seed
        self.__state = None  

    def __enter__  ( self ) :
        
        self.__state = random.getstate ()
        random.seed ( self.__seed )
        return self
    
    def __exit__   ( self , *_ ) :
        random.setstate ( self.__state )
        
    @property
    def seed ( self ) :
        """'seed' : the seed for random
        """
        return self.__seed 
    
# ==============================================================================
## Context manager to set/keep seed/state of random generator
#  @code
#  import random 
#  with randomSeed ( 'this is seed' ) :
#  ... for i in range ( 10 ) : print ( i, random.uniform (0,1) )
#  @endcode
#  Seed can be None, int,float,string, bytes, ... 
def randomSeed ( seed = None ) :
    """Context manager to set/keep seed/state of random generator
    >>> import random 
    >>> with randomSeed ( 'this is seed' ) :
    >>> ... for i in rnage ( 10 ) : print ( i, random.uniform (0,1) )
    - Seed can be None, int,float,string, bytes, ...
    """
    return RandomSeed ( seed )

# ==============================================================================
## Context manager to set/keep seed/state of random generator
#  @code
#  import random 
#  with random_seed ( 'this is seed' ) :
#  ... for i in range ( 10 ) : print ( i, random.uniform (0,1) )
#  @endcode
#  Seed can be None, int,float,string, bytes, ...
random_seed = randomSeed     

# ==============================================================================
## @class RootRandomSeed 
#  Context manager to set/keep seed/state of ROOT random generator
#  @code
#  import random 
#  with RootRandomSeed ( 'this is seed' ) :
#  ... for i in range ( 10 ) : print ( i, ROOT.gRandom.Rndm () )
#  @endcode
#  Seed can be None, int,float,string, bytes, .
class RootRandomSeed(object) :
    """ Context manager to set/keep seed/state of ROOT random generator
    >>> import random 
    >>> with RootRandomSeed ( 'this is seed' ) :
    >>> ... for i in range ( 10 ) : print ( i, ROOT.gRandom.Rndm() )
    - Seed can be None, int,float,string, bytes or any hashable object 
    """
    def __init__ ( self , seed = None )  :
        
        if   seed is None              : self.__seed = 0
        elif isinstance ( seed , int ) : self.__seed = seed
        else                           : self.__seed = hash ( seed ) 
        
        self.__old  = 0   
        
    def __enter__  ( self ) :

        if ROOT.gRandom :
            self.__old = ROOT.gRandom.GetSeed()
            ROOT.gRandom.SetSeed ( self.__seed ) 
            
        return self
    
    def __exit__   ( self , *_ ) :
        if ROOT.gRandom :
            ROOT.gRandom.SetSeed ( self.__old ) 
        
    @property
    def seed ( self ) :
        """'seed' : the actual seed for random
        """
        return self.__seed 

# ==============================================================================
## Context manager to set/keep seed/state of ROOT random generator
#  @code
#  import random 
#  with rootRandomSeed ( 'this is seed' ) :
#  ... for i in range ( 10 ) : print ( i, ROOT.gRandom.Rndm () )
#  @endcode
#  Seed can be None, int,float,string, bytes, .
def rootRandomSeed ( seed = None ) :
    """Context manager to set/keep seed/state of ROOT random generator
    >>> import random 
    >>> with rootRandomSeed ( 'this is seed' ) :
    >>> ... for i in range ( 10 ) : print ( i, ROOT.gRandom.Rndm() )
    - Seed can be None, int,float,string, bytes or any hashable object 
    """
    return RootRandomSeed ( seed ) 

# ==============================================================================
## Context manager to set/keep seed/state of ROOT random generator
#  @code
#  import random 
#  with rootRandomSeed ( 'this is seed' ) :
#  ... for i in range ( 10 ) : print ( i, ROOT.gRandom.Rndm () )
#  @endcode
#  Seed can be None, int,float,string, bytes or any hashable object 
root_random_seed = rootRandomSeed



# ==============================================================================
## @class RooRandomSeed 
#  Context manager to set/keep seed/state of RooFit random generator
#  @code
#  import random 
#  with RooRandomSeed ( 'this is seed' ) :
#  ... for i in range ( 10 ) : print ( i, ROOT.RooRandom.uniform () )
#  @endcode
#  Seed can be None, int,float,string, bytes, .
class RooRandomSeed(object) :
    """ Context manager to set/keep seed/state of ROOT random generator
    >>> import random 
    >>> with RooRandomSeed ( 'this is seed' ) :
    >>> ... for i in range ( 10 ) : print ( i, ROOT.RooRandom.uniform() )
    - Seed can be None, int,float,string, bytes or any hashable object
    """

    def __init__ ( self , seed = None )  :
        
        if   seed is None              : self.__seed = 0
        elif isinstance ( seed , int ) : self.__seed = seed
        else                           : self.__seed = hash ( seed ) 
        
        self.__old  = 0   
        

    def __enter__  ( self ) :
        
        rg = ROOT.RooRandom.randomGenerator() 
        if rg :
            self.__old = rg.GetSeed()
            rg.SetSeed ( self.__seed ) 
            
        return self
    
    def __exit__   ( self , *_ ) :
        
        rg = ROOT.RooRandom.randomGenerator() 
        if rg : rg.SetSeed ( self.__old ) 
        
    @property
    def seed ( self ) :
        """'seed' : the actual seed for random
        """
        return self.__seed 

# ==============================================================================
## Context manager to set/keep seed/state of RooFit random generator
#  @code
#  import random 
#  with rooRandomSeed ( 'this is seed' ) :
#  ... for i in range ( 10 ) : print ( i, ROOT.RooRandom.uniform () )
#  @endcode
#  Seed can be None, int,float,string, bytes, .
def rooRandomSeed ( seed = None ) :
    """ Context manager to set/keep seed/state of RooFit random generator
    >>> import random 
    >>> with rooRandomSeed ( 'this is seed' ) :
    >>> ... for i in range ( 10 ) : print ( i, ROOT.RooRandom.uniform() )
    - Seed can be None, int,float,string, bytes or any hashable object 
    """
    return RooRandomSeed ( seed ) 

# ==============================================================================
## Context manager to set/keep seed/state of RooFit random generator
#  @code
#  import random 
#  with roo_random_seed ( 'this is seed' ) :
#  ... for i in range ( 10 ) : print ( i, ROOT.RooRandom.uniform () )
#  @endcode
#  Seed can be None, int,float,string, bytes or any hashable object 
roo_random_seed = rooRandomSeed

# =============================================================================
SEED_MAX       = 2**63
SEED_MAX_NUMPY = 2**32 
SEED_MAX_ROOT  = 2**32 - 1 
# =============================================================================
## Setup random numbers for python&numpy
#  - if seed is a positive integer in [1, SEED_MAX], it is used for python and numpy;
#    if a single integer jobid in [0, SEED_MAX] is passed as salt without pepper,
#    seed and jobid are deterministically combined into a seed in [1, SEED_MAX]
#  - otherwise seed is generated via `hash` from os.urandom, salt, pepper, and os.environ
#
#  @see random.seed
#  @see numpy.random.set_seed
#
#  @param seed   (INPUT) input seed
#  @param salt   (INPUT) `salt`   for generation of proper seed
#  @param pepper (INPUT) `pepper` for generation of proper seed
#  @return the actual seed used to initialize python&numpy
def random_python(seed=None, *salt, **pepper):
    """Setup random numbers for python&numpy.

    - If `seed` is an integer in `[1, SEED_MAX]` and a single integer `jobid`
      in `[0, SEED_MAX]` is passed in `salt` without `pepper`, `seed` and
      `jobid` are deterministically combined via `hashlib.blake2b` into a new
      seed in `[1, SEED_MAX]`.
    - Otherwise, if `seed` is an integer in `[1, SEED_MAX]`, that `seed` is
      used directly.
    - Otherwise, `seed` is generated via `hash` from:
      - `os.urandom`
      - `salt`
      - `pepper`
      - `os.environ`

    Parameters
    ----------
    seed : int or None, optional
        Input seed.
    *salt : object
        Positional salt values; a single integer in `[0, SEED_MAX]` with a
        valid `seed` and no `pepper` triggers deterministic `(seed, jobid)`
        combination.
    **pepper : object
        Keyword salt values used when generating a seed via `hash`.

    See Also
    --------
    random.seed
    numpy.random.seed

    Returns
    -------
    int
        The actual seed used to initialize `random` and `numpy.random`.
    """
    
    use_seed = isinstance ( seed , int ) and 1 <= seed <= SEED_MAX 
    
    ## specified as random_python ( seed , jobid ) : 
    if  use_seed and 1 == len ( salt ) and not pepper and isinstance ( salt [ 0 ]  , int ) and 0 <= salt [ 0 ] <= SEED_MAX :
        
        ## deterministic combine seed and salt[0]
        jobid  = salt [ 0 ] 
        digest = hashlib.blake2b(f"{seed}:{jobid}".encode(), digest_size=8).digest()
        n      = int.from_bytes(digest, "big")
        seed   = 1 + ( n % SEED_MAX )
        
    elif use_seed   : pass 
    else            :

        ## use system random 
        seed = seed , os.urandom ( 16 )
        seed = hash ( seed ) 

        from   ostap.utils.basic          import main_process 
        
        ## some os-information *AND* salt 
        seed = ( seed , os.getpid () , os.getppid () , main_process() ) + salt
        seed = hash ( seed )
        
        for k , v in pepper.items () :
            seed = seed , k , v
            seed = hash ( seed )
            
        for k , v in os.environ.items () :
            seed = seed , k , v
            seed = hash ( seed )

        seed = seed % SEED_MAX + 1
    
    import random     
    random.seed ( seed )
    
    import numpy 
    numpy.random.seed ( seed % SEED_MAX_NUMPY )

    return seed 

# =============================================================================
## Setup random numbers for ROOT&RooFit 
#  - if seed is positive integer number it is used, otherwise seed is generated 
#  
#  @see random.set_seed
#  @see numpy.random.set_seed
#
#  @param seed   (INPUT) input seed
#  @param salt   (INPUT) `salt`   for generation of proper seed
#  @param pepper (INPUT) `pepper` for generation of proper seed
#  @return the actual seed used to initializer python&numpy
def random_root ( seed = None , *salt , **pepper ) :
    """" Setup random numbers for ROOT&RooFit 
     - if seed is positive integer number it is used, otherwise seed is  generated 
    
    param `seed`   (INPUT) input seed
    param `salt`   (INPUT) `salt`   for generation of proper seed
    param `pepper` (INPUT) `pepper` for generation of proper seed
    
    return the (long) seed used to initialize ROOT & RooFit 
    """

    long_seed = random_python ( seed , *salt , **pepper )

    ## clip it 
    short_seed = long_seed % SEED_MAX_ROOT + 1 

    import ROOT 
    ROOT.gRandom                     .SetSeed ( short_seed ) 
    ROOT.RooRandom.randomGenerator() .SetSeed ( short_seed )
    
    return long_seed 

# =============================================================================
if '__main__' == __name__ :

    # logging 
    from ostap.logger.logger import getLogger 
    logger = getLogger( 'ostap.fitting.random_seed' )
    
    from ostap.utils.docme import docme
    docme ( __name__ , logger = logger )
    
    logger.info ( 80*'*' ) 
            
# =============================================================================
##                                                                      The END 
# =============================================================================
