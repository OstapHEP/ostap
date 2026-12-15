#!/usr/bin/env python
# -*- coding: utf-8 -*-
# =============================================================================
## @file
# Utilies  to play with random seeds 
#  @author Vanya BELYAEV Ivan.Belyaev@itep.ru
#  @date   2013-02-10
# =============================================================================
""" Utilies  to play with random seeds 
"""
# =============================================================================
__version__ = "$Revision$"
__author__  = "Vanya BELYAEV Ivan.Belyaev@itep.ru"
__date__    = "2013-02-10"
# =============================================================================
__all__     = (
    ##
    'seed_for_PYTHON'    , ## Generate proper seed for PYTHON
    'seed_for_NUMPY'     , ## Generate proper seed for NUMPY 
    'seed_for_ROOT'      , ## Generate proper seed for ROOT&RooFit 
    #
    'random_PYTHON'      , ## Generate & set proper seed for PYTHON&NUMPY 
    'random_ROOT'        , ## Generate & set proper seed for ROOT&RooFit 
    'random_RANDOM'      , ## Generate & set proper seed for PYTHON,NUMPY,ROOT&RooFit 
    #
    'RandomSeed'         , ## context manager to set/keep seed for the PYTHON random generator
    'NumpyRandomSeed'    , ## context manager to set/keep seed for the NUMPY random generator
    'NumpyRngRandomSeed' , ## context manager to set/keep seed for the NUMPY random generator instance 
    'ROOTRandomSeed'     , ## context manager to set/keep seed for the ROOT&PYTHON random generator
    'RooRandomSeed'      , ## context manager to set/keep seed for the RooFit&ROOT&PYTHON random generator
    # =========================================================================
) # ===========================================================================
# =============================================================================
from   ostap.core.core import typename 
import ROOT, numpy, os, random, hashlib  
# =============================================================================
from ostap.logger.logger import getLogger 
logger = getLogger ( 'ostap.core.random_seed' )
# =============================================================================
SEED_MAX       = 2**63
SEED_MAX_NUMPY = 2**32 
SEED_MAX_ROOT  = 2**32 - 1 
# =============================================================================
## Generate proper random seed for python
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
#  @return the actual seed for `random` 
def seed_for_PYTHON ( seed = None , *salt , **pepper ):
    """ Generate proper random seed for python.
    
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
    seed  : int or None, optional : Input seed.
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
        The actual seed for `random`
    """
    
    use_seed = isinstance ( seed , int ) and 1 <= seed <= SEED_MAX 
    jobid    = salt [ 0 ] if salt and 1 == len ( salt )                            else None
    jobid    = jobid      if isinstance ( jobid , int ) and 0 <= jobid <= SEED_MAX else None 
    
    ## specified as random_python_seed ( seed , jobid ) : 
    if  use_seed and not jobid is None : 
        
        ## deterministic combine seed and salt[0]
        digest = hashlib.blake2b ( f"{seed}:{jobid}".encode(), digest_size = 8 ).digest()
        n      = int.from_bytes ( digest , "big" )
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

    return seed

# =============================================================================
## Generate proper random seed for numpy 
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
#  @return the actual seed for `numpy.random`
def seed_for_NUMPY ( seed = None , *salt , **pepper ):
    """ Generate proper random seed for numpy
    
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
    seed  : int or None, optional : Input seed.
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
        The actual seed for `numpy.random`.
    """    
    seed = seed_for_PYTHON ( seed , *salt , **pepper )
    return seed % SEED_MAX_NUMPY 

# =============================================================================
## Generate proper random seed for ROOT&RooFit 
#  - if seed is positive integer number it is used, otherwise seed is generated 
#  
#  @see random.set_seed
#  @see numpy.random.set_seed
#
#  @param seed   (INPUT) input seed
#  @param salt   (INPUT) `salt`   for generation of proper seed
#  @param pepper (INPUT) `pepper` for generation of proper seed
#  @return the actual seed used to initialize ROOT&RooFit 
def seed_for_ROOT ( seed = None , *salt , **pepper ) :
    """ Generate proper random seed for ROOT&RooFit 
     - if seed is positive integer number it is used, otherwise seed is  generated 
    
    param `seed`   (INPUT) input seed
    param `salt`   (INPUT) `salt`   for generation of proper seed
    param `pepper` (INPUT) `pepper` for generation of proper seed
    
    return the (long) seed used to initialize ROOT & RooFit 
    """
    
    ## get the proper seed for python/numpy
    long_seed = seed_for_PYTHON ( seed , *salt , **pepper )
    
    ## clip it 
    short_seed = long_seed % SEED_MAX_ROOT + 1

    return short_seed

# =============================================================================
## Set proper random seed for python & numpy 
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
def random_PYTHON ( seed = None , *salt , **pepper ):
    """ Set proper random seed for python&numpy.
    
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
    seed  : int or None, optional : Input seed.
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
    ## get the proper SEED 
    seed      = seed_for_PYTHON ( seed , *salt , **pepper )

    random.seed        ( seed )
    numpy .random.seed ( seed % SEED_MAX_NUMPY )

    return seed 

# =============================================================================
## Set proper random seed for ROOT&RooFit 
#  - if seed is positive integer number it is used, otherwise seed is generated 
#  
#  @see random.set_seed
#  @see numpy.random.set_seed
#
#  @param seed   (INPUT) input seed
#  @param salt   (INPUT) `salt`   for generation of proper seed
#  @param pepper (INPUT) `pepper` for generation of proper seed
#  @return the actual seed used to initialize ROOT&RooFit 
def random_ROOT ( seed = None , *salt , **pepper ) :
    """ Generate proper random seed for ROOT&RooFit 
     - if seed is positive integer number it is used, otherwise seed is  generated 
    
    param `seed`   (INPUT) input seed
    param `salt`   (INPUT) `salt`   for generation of proper seed
    param `pepper` (INPUT) `pepper` for generation of proper seed
    
    return the seed used to initialize ROOT & RooFit 
    """
    
    ## get the seed 
    seed = seed_for_ROOT ( seed , *salt , **pepper )
    
    ROOT.gRandom                     .SetSeed ( seed ) 
    ROOT.RooRandom.randomGenerator() .SetSeed ( seed )
    
    return seed 


# =============================================================================
## Set proper random seed for PYTHON,NUMPY,ROOT&RooFit 
#  - if seed is positive integer number it is used, otherwise seed is generated 
#  
#  @see random.set_seed
#  @see numpy.random.set_seed
#
#  @param seed   (INPUT) input seed
#  @param salt   (INPUT) `salt`   for generation of proper seed
#  @param pepper (INPUT) `pepper` for generation of proper seed
#  @return the actual seed used to initialize PYUTHON,NUMPY,ROOT&RooFit 
def random_RANDOM ( seed = None , *salt , **pepper ) :
    """ Set proper random seed for PYTHON,NUMPY,ROOT&RooFit 
    - if seed is positive integer number it is used, otherwise seed is generated 
    
    - see random.set_seed
    - see numpy.random.set_seed

    param seed   (INPUT) input seed
    param salt   (INPUT) `salt`   for generation of proper seed
    param pepper (INPUT) `pepper` for generation of proper seed
    return the actual seed used to initialize PYUTHON,NUMPY,ROOT&RooFit 
    """
    seed = random_PYTHON ( seed , *salt , *pepper )
    seed = random_ROOT   ( seed , *salt , *pepper )
    ## 
    return seed 

# =============================================================================
## @class RandomSeed 
#  Context manager to set/keep seed/state of PYTHON random generator
#  @code
#  import random 
#  with RandomSeed ( 'this is seed' ) :
#  ... for i in range ( 10 ) : print ( i, random.uniform (0,1) )
#  @endcode
class RandomSeed(object) :
    """ Context manager to set/keep seed/state of PYTHON random generator
    >>> import random 
    >>> with RandomSeed ( 'this is seed' ) :
    >>> ... for i in range ( 10 ) : print ( i, random.uniform (0,1) )
    """
    def __init__ ( self , seed = None , *salt , **pepper )  :
        
        ## get the seed 
        self.__seed         = seed_for_PYTHON ( seed , *salt , **pepper )
        self.__random_state = None
        
    # =========================================================================
    ## Context manager: ENTER 
    def __enter__  ( self ) :
        """ Context manager : ENTER """
        self.__random_state = random.getstate ()
        
        seed  = self.seed 
        random.seed ( seed )
        
        return self
    
    # =========================================================================
    ## Context manager: EXIT 
    def __exit__   ( self , *_ ) :
        """ Context manager : EXIT """
        random.setstate ( self.__random_state )
    
    # =========================================================================
    @property
    def seed ( self ) :
        """'seed' : the actual seed for random
        """
        return self.__seed 

    
# =============================================================================
## @class NumpySeed 
#  Context manager to set/keep seed/state of numpy random generator
#  @code
#  import random 
#  with RandomSeed ( 'this is seed' ) :
#  ... for i in range ( 10 ) : print ( i, random.uniform (0,1) )
#  @endcode
class NumpyRandomSeed(RandomSeed) :
    """ Context manager to set/keep seed/state of numpy random generator
    >>> import random, numpy  
    >>> with NumpySeed ( 'this is seed' ) :
    >>> ... for i in range ( 10 ) : print ( ... ) 
    """
    def __init__ ( self , seed = None , *salt , **pepper )  :

        super().__init__ ( seed , *salt , **pepper )
        self.__numpy_state = None
        
    # =========================================================================
    ## Context manager: ENTER 
    def __enter__  ( self ) :
        """ Context manager : ENTER """
        ## 
        self.__numpy_state = numpy.random.get_state ()
        super().__enter__ ()
        numpy.random.seed ( self.seed )        
        return self
    
    # =========================================================================
    ## Context manager: EXIT 
    def __exit__   ( self , *args ) :
        """ Context manager : EXIT """
        numpy.random.set_state ( self.__numpy_state ) 
        return super().__exit__ ( *args )

    # =========================================================================
    @property
    def seed ( self ) :
        """'seed' : the actual seed for numpy 
        """
        seed = super().seed 
        return seed % SEED_MAX_NUMPY 
    
# =============================================================================
## @class NumpyRngRandomSeed 
#  Context manager to set/keep seed/state of numpy random generator instance 
#  @code
#  import random 
#  with RandomSeed ( 'this is seed' ) :
#  ... for i in range ( 10 ) : print ( i, random.uniform (0,1) )
#  @endcode
class NumpyRngRandomSeed(NumpyRandomSeed) :
    """ Context manager to set/keep seed/state of numpy random generator
    >>> import random, numpy  
    >>> with NumpySeed ( 'this is seed' ) :
    >>> ... for i in range ( 10 ) : print ( ... ) 
    """
    def __init__ ( self , rng , seed = None , *salt , **pepper )  :
        
        if not isinstance ( rng , numpy.random.Generator ) :
            raise TypeError ( "Invalid type of `rng` : %s" % typename ( rng ) )
        
        super().__init__ ( seed , *salt , **pepper )
        self.__rng_state = None 
        self.__rng       = rng 
        
    # =========================================================================
    ## Context manager: ENTER 
    def __enter__  ( self ) :
        """ Context manager : ENTER """
        ## 
        super().__enter__ ()
        ## 
        rng  = self.__rng
        ## 
        self.__rng_state = rng.bit_generator.state
        ## 
        seed     = self.seed
        rng_type = type ( rng.bit_generator )
        ## 
        rng.bit_generator = rng_type ( seed ) 
        ## 
        return self
    
    # =========================================================================
    ## Context manager: EXIT 
    def __exit__   ( self , *args ) :
        """ Context manager : EXIT """
        ## restore bit generator state rng
        rng        = self.__rng 
        rng.bit_generator.state = self.__rng_state
        ## 
        return super().__exit__ ( *args )

# =============================================================================
## @class ROOTRandomSeed 
#  Context manager to set/keep seed/state of ROOT random generator
#  @code
#  import random 
#  with ROOTRandomSeed ( 'this is seed' ) :
#  ... for i in range ( 10 ) : print ( ... ) 
#  @endcode
class ROOTRandomSeed ( RandomSeed ) :
    """ Context manager to set/keep seed/state of numpy random generator
    >>> import random, numpy  
    >>> with NumpySeed ( 'this is seed' ) :
    >>> ... for i in range ( 10 ) : print ( ... ) 
    """
    def __init__ ( self , seed = None , *salt , **pepper )  :

        super().__init__ ( seed , *salt , **pepper )
        self.__ROOT_state = None
        
    # =========================================================================
    ## Context manager: ENTER 
    def __enter__  ( self ) :
        """ Context manager : ENTER """
        ##
        super().__enter__ ()        
        if ROOT.gRandom :
            self.__ROOT_state = ROOT.gRandom.GetSeed() 
            seed = 1 + self.seed % SEED_MAX_ROOT
            ROOT.gRandom.SetSeed ( seed ) 
            
        return self
    
    # =========================================================================
    ## Context manager: EXIT 
    def __exit__   ( self , *args ) :
        """ Context manager : EXIT """
        ## 
        if ROOT.gRandom :
            if not self.__ROOT_state is None :  
                ROOT.gRandom.SetSeed ( self.__ROOT_state  )
        return super().__exit__ ( *args )
        
    # =========================================================================
    @property
    def seed ( self ) :
        """'seed' : the actual seed for ROOT 
        """
        seed = super().seed 
        return 1 + seed % SEED_MAX_ROOT 
    
# =============================================================================
## @class RooRandomSeed 
#  Context manager to set/keep seed/state of RooFit&ROOT 
#  @code
#  import random 
#  with RooRandomSeed ( 'this is seed' ) :
#  ... for i in range ( 10 ) : print ( ... ) 
#  @endcode
class RooRandomSeed ( RandomSeed ) :
    """ Context manager to set/keep seed/state of rooFit&ROOTrandom generator
    >>> import random, numpy  
    >>> with RooRandomSeed ( 'this is seed' ) :
    >>> ... for i in range ( 10 ) : print ( ... ) 
    """
    def __init__ ( self , seed = None , *salt , **pepper )  :

        super().__init__ ( seed , *salt , **pepper )
        self.__roo_state = None
        
    # =========================================================================
    ## Context manager: ENTER 
    def __enter__  ( self ) :
        """ Context manager : ENTER """
        ##
        super().__enter__ ()
        ## 
        rng = ROOT.RooRandom.randomGenerator() 
        if rng :
            self.__roo_state = rng.GetSeed()
            rng.SetSeed ( self.seed ) 
            
        return self
    
    # =========================================================================
    ## Context manager: EXIT 
    def __exit__   ( self , *args ) :
        """ Context manager : EXIT """
        ##
        rng = ROOT.RooRandom.randomGenerator() 
        if rng and not self.__roo_state is None :  
            rng.SetSeed ( self.__roo_state  )
        return super().__exit__ ( *args )
        
# ==============================================================================
## Context manager to set/keep seed/state of random generator
#  @code
#  import random 
#  with randomSeed ( 'this is seed' ) :
#  ... for i in range ( 10 ) : print ( i, random.uniform (0,1) )
#  @endcode
#  Seed can be None, int,float,string, bytes, ... 
def randomSeed ( seed = None , *salt , **pepper ) :
    """Context manager to set/keep seed/state of random generator
    >>> import random 
    >>> with randomSeed ( 'this is seed' ) :
    >>> ... for i in range ( 10 ) : print ( i, random.uniform (0,1) )
    - Seed can be None, int,float,string, bytes, ...
    """
    return RandomSeed ( seed , *salt , **pepper )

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
## Context manager to set/keep seed/state of ROOT random generator
#  @code
#  import random 
#  with rootRandomSeed ( 'this is seed' ) :
#  ... for i in range ( 10 ) : print ( i, ROOT.gRandom.Rndm () )
#  @endcode
#  Seed can be None, int,float,string, bytes, .
def rootRandomSeed ( seed = None , *salt , **pepper ) :
    """Context manager to set/keep seed/state of ROOT random generator
    >>> import random 
    >>> with rootRandomSeed ( 'this is seed' ) :
    >>> ... for i in range ( 10 ) : print ( i, ROOT.gRandom.Rndm() )
    - Seed can be None, int,float,string, bytes or any hashable object 
    """
    return ROOTRandomSeed ( seed , * salt , **pepper ) 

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
## Context manager to set/keep seed/state of RooFit random generator
#  @code
#  import random 
#  with rooRandomSeed ( 'this is seed' ) :
#  ... for i in range ( 10 ) : print ( i, ROOT.RooRandom.uniform () )
#  @endcode
#  Seed can be None, int,float,string, bytes, .
def rooRandomSeed ( seed = None , *salt , **pepper ) :
    """ Context manager to set/keep seed/state of RooFit random generator
    >>> import random 
    >>> with rooRandomSeed ( 'this is seed' ) :
    >>> ... for i in range ( 10 ) : print ( i, ROOT.RooRandom.uniform() )
    - Seed can be None, int,float,string, bytes or any hashable object 
    """
    return RooRandomSeed ( seed , *salt , **pepper ) 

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
if '__main__' == __name__ :

    # logging 
    from ostap.logger.logger import getLogger 
    logger = getLogger ( 'ostap.fitting.random_seed' )
    
    from ostap.utils.docme import docme
    docme ( __name__ , logger = logger )
    
    logger.info ( 80*'*' ) 
            
# =============================================================================
##                                                                      The END 
# =============================================================================
