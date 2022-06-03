//
// File: predictSVM_types.h
//
// MATLAB Coder version            : 5.0
// C/C++ source code generated on  : 16-Jun-2021 16:41:41
//
#ifndef PREDICTSVM_TYPES_H
#define PREDICTSVM_TYPES_H

// Include Files
#include "rtwtypes.h"

// Type Definitions
enum c_classreg_learning_coderutils_
{
  Logit = 0,                           // Default value
  Doublelogit,
  Invlogit,
  Ismax,
  Sign,
  Symmetric,
  Symmetricismax,
  Symmetriclogit,
  Identity
};

class c_classreg_learning_coder_class
{
 public:
  void predict(const double Xin[3], double *labels, double scores[2]) const;
  double Beta[3];
  double Bias;
  double Scale;
  double Mu[3];
  double Sigma[3];
  double ClassNames[2];
  int ClassNamesLength[2];
  c_classreg_learning_coderutils_ ScoreTransform;
  double Prior[2];
  boolean_T ClassLogicalIndices[2];
  double Cost[4];
};

class d_classreg_learning_coder_class
{
 public:
  void init();
  void predict(const double Xin[3], char labels[7], double negloss[3]) const;
  char ClassNames[21];
  int ClassNamesLength[3];
  c_classreg_learning_coderutils_ ScoreTransform;
  double Prior[3];
  boolean_T ClassLogicalIndices[3];
  double Cost[9];
  c_classreg_learning_coder_class BinaryLearners[3];
  double CodingMatrix[9];
  char ScoreType[3];
};

#endif

//
// File trailer for predictSVM_types.h
//
// [EOF]
//
