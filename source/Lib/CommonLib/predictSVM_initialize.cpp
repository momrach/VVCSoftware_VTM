//
// File: predictSVM_initialize.cpp
//
// MATLAB Coder version            : 5.0
// C/C++ source code generated on  : 16-Jun-2021 16:41:41
//

// Include Files
#include "predictSVM_initialize.h"
#include "predictSVM.h"
#include "predictSVM_data.h"
#include "rt_nonfinite.h"
#include <string.h>

// Function Definitions

//
// Arguments    : void
// Return Type  : void
//
void predictSVM_initialize()
{
  rt_InitInfAndNaN();
  isInitialized_predictSVM = true;
}

//
// File trailer for predictSVM_initialize.cpp
//
// [EOF]
//
