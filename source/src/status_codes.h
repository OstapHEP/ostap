// ============================================================================
#ifndef OSTAP_STATUS_CODES_H
#define OSTAP_STATUS_CODES_H
// ============================================================================
// Incldue files
// ============================================================================
// Ostap 
// ============================================================================
#include "Ostap/StatusCode.h"
// ============================================================================
namespace 
{
  // ==========================================================================
  enum { // =================================================================== 
    // ========================================================================
    INVALID_TREE                   = 710 ,
    INVALID_DATA                   = 711 ,
    INVALID_FORMULA                = 712 ,
    INVALID_FORMULAE               = 713 ,
    INVALID_BRANCH_NAME            = 714 , 
    INVALID_BRANCH                 = 715 , 
    CANNOT_CREATE_BRANCH           = 716 , 
    CANNOT_CREATE_FORMULA          = 717 , 
    INVALID_NAME                   = 718 , 
    INVALID_HISTO                  = 719 , 
    // ========================================================================
    INVALID_TREEFUNCTION           = 720 ,
    INVALID_TH3                    = 721 , 
    INVALID_TH2                    = 722 , 
    INVALID_TH1                    = 723 ,    
    INVALID_TAXIS                  = 724 ,
    INVALID_XAXIS                  = 725 ,
    INVALID_YAXIS                  = 726 ,
    INVALID_ZAXIS                  = 727 ,
    INVALID_BUFFER                 = 728 ,
    MISMATCH_TREE                  = 729  , 
    //
    INVALID_ABSDATA                = 730 ,
    INVALID_ARGSET                 = 731 ,
    INVALID_ARGLIST                = 732 ,
    INVALID_ABSARG                 = 733 ,   
    INVALID_ABSREAL                = 734 ,   
    INVALID_OBSERVABLE             = 735 , 
    INVALID_OBSERVABLES            = 736 ,
    INVALID_ABSPDF                 = 737 ,
    INVALID_ARGUMENT               = 738 ,
    //
    INVALID_PDF                    = 740 ,
    INVALID_FITRESULT              = 741 ,
    //
    INVALID_PYSELF                 = 750 ,
    //
    UNDEFINED_METHOD               = 760 ,
    INVALID_VARIABLE               = 761 ,
    INVALID_CALLABLE               = 762 ,
    INVALID_PYOBJECT               = 763 ,
    //
    ERROR_PYTHON                   = 770 ,
    //
    INVALID_KNOTS                  = 780 ,
    INVALID_PARS                   = 781 , 
    INVALID_RANGE                  = 782 , 
    INVALID_ORDER                  = 783 , 
    //
    INVALID_TMATRIX                = 790 ,
    INVALID_TVECTOR                = 791 ,
    INVALID_GMATRIX                = 792 ,
    INVALID_GVECTOR                = 793 ,
    INVALID_PERMUTATION            = 794 ,
    INVALID_ROWINDEX               = 795 ,
    INVALID_COLINDEX               = 796 ,
    INVALID_SCALE                  = 797 ,
    //
    INVALID_CACHE                  = 810 ,     
    INVALID_CHEBYSHEV              = 815 ,
    //
    INVALID_INTEGRATION_CODE       = 820 ,
    INVALID_MAXVAL_CODE            = 821 ,
    //
    INVALID_PARAMETER              = 825 , 
    INVALID_PARAMETERS             = 826 , 
    INVALID_MINMAX                 = 827 ,
    INVALID_LOGPARAMETER           = 828 , 
    INVALID_SCALEPARAMETER         = 829 , 
    //
    INVALID_ENTRY                  = 830 ,
    INVALID_EVENT                  = 831 ,    
    //
    INVALID_KERNEL                 = 835 , 
    INVALID_ECDF                   = 836 , 
    INVALID_WECDF                  = 837 , 
    INVALID_SMOOTH                 = 838 ,
    INVALID_VALUES_WEIGHTS_MATCH   = 839 ,    
    // 
    INVALID_QUANTILE               = 840 ,
    INVALID_QUANTILES              = 841 ,
    INVALID_QUANTILE_INDEX         = 842 ,
    INVALID_PROBABILITY            = 843 ,
    INVALID_PROBABILITIES          = 844 ,
    INVALID_SELECTION              = 845 ,
    INVALID_SELECTIONS             = 846 ,  
    INVALID_COUNTER                = 847 ,
    INVALID_COUNTERS               = 848 ,
    //
    INVALID_FORMULA_CALL           = 850 ,
    //
    INVALID_WEIGHT                 = 861 ,
    INVALID_SUMWEIGHT              = 862 ,
    //
    INVALID_SIZE                   = 870 ,    
    INVALID_SUMW                   = 871 ,    
    INVALID_SUMW2                  = 872 ,
    //
    INVALID_DATA_WEIGHT            = 873 ,    
    INVALID_PRESCALE               = 874 ,
    EMPTY_CONTAINER                = 875 ,    
    // =========================================================================
    ERROR_BOOK_MVA                 = 880 ,
    INVALID_CHOPPING_SIZE          = 881 ,
    INVALID_CHOPPING_CATEGORY      = 882 ,
    INVALID_CHOPPING_FILES         = 883 ,
    //
    INVALID_TPROFILE               = 885 , 
    INVALID_TPROFILE2D             = 886 ,     
    INVALID_TPROFILE3D             = 887 ,
    //
    INVALID_TAXISBINS              = 890 ,     
    // =========================================================================
    ZERO_DIVISION                  = 900 , 
    INCONSISTENT_RANGES            = 901 ,  
    // =========================================================================
    NUM_CALLS_LIMIT_REACHED        = 910 , 
    INVALID_BRACKET                = 911 ,  
    INVALID_FUNCTION               = 912 ,
    INVALID_MINIMIZER              = 913 ,
    // 
    INVALID_MASSES                 = 915 , 
    INVALID_INDEX                  = 916 , 
    INVALID_INDICES                = 917 , 
    INVALID_INTERVAL               = 918 , 
    INVALID_VALUE_RANGE            = 919 , 
    // =========================================================================
    MATRIX_ALLOCATION_FAILURE      = 920 ,
    VECTOR_ALLOCATION_FAILURE      = 921 ,    
    PERMUTATION_ALLOCATION_FAILURE = 922 ,
    WORKSPACE_ALLOCATION_FAILURE   = 923 ,
    MATRIX_IS_NOT_SQUARE           = 925 , 
    INVALID_MATRIX_SIZE            = 926 ,
    INVALID_VECTOR_SIZE            = 927 ,
    INVALID_PERMUTATION_SIZE       = 928 ,  
    INVALID_MATRIX_SLICE           = 929 , 
    INVALID_VECTOR_SLICE           = 930 ,
    INVALID_PERMUTATION_INDEX      = 931 ,  
    // =========================================================================    
    GSL_VERSION_IS_TOO_OLD         = 935 ,
    // =========================================================================    
    INVALID_SVD_DECOMPOSITION      = 940 ,
    INVALID_BK_DECOMPOSITION       = 941 ,
    INVALID_EIGEN_DECOMPOSITION    = 942 ,
    // =========================================================================
    NOT_IMPLEMENTED                = 995 ,
    NOT_IMPLEMENTED_YET            = 996 , 
    // =========================================================================        
    ERROR_ROOT                     = 1000000 ,
    ERROR_GSL                      = 2000000 ,    
    // =========================================================================
  }; // ========================================================================
  // ===========================================================================
} // the end of anonymous namespace 
// =============================================================================
#endif  // OSTAP_STATUS_CODES_H
// =============================================================================
//                                                                       The END 
// =============================================================================
