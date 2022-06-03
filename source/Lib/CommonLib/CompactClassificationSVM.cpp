//
// File: CompactClassificationSVM.cpp
//
// MATLAB Coder version            : 5.0
// C/C++ source code generated on  : 16-Jun-2021 16:41:41
//

// Include Files
#include "CompactClassificationSVM.h"
#include "predictSVM.h"
#include "rt_nonfinite.h"
#include <string.h>

// Function Definitions

//
// Arguments    : const double Xin[3]
//                double *labels
//                double scores[2]
// Return Type  : void
//
void c_classreg_learning_coder_class::predict(const double Xin[3], double
  *labels, double scores[2]) const
{
  double Xnorm[3];
  boolean_T x[3];
  boolean_T notNaN;
  int k;
  boolean_T exitg1;
  double f;
  boolean_T b[2];
  boolean_T b_tmp;
  signed char tmp_data[3];
  int acoef;
  double classnum;
  int i;
  signed char b_tmp_data[3];
  double c_tmp_data[3];
  Xnorm[0] = Xin[0];
  x[0] = (this->Mu[0] == 0.0);
  Xnorm[1] = Xin[1];
  x[1] = (this->Mu[1] == 0.0);
  Xnorm[2] = Xin[2];
  x[2] = (this->Mu[2] == 0.0);
  notNaN = true;
  k = 0;
  exitg1 = false;
  while ((!exitg1) && (k <= 2)) {
    if (!x[k]) {
      notNaN = false;
      exitg1 = true;
    } else {
      k++;
    }
  }

  if (!notNaN) {
    Xnorm[0] = Xin[0] - this->Mu[0];
    Xnorm[1] = Xin[1] - this->Mu[1];
    Xnorm[2] = Xin[2] - this->Mu[2];
  }

  x[0] = (this->Sigma[0] == 1.0);
  x[1] = (this->Sigma[1] == 1.0);
  x[2] = (this->Sigma[2] == 1.0);
  notNaN = true;
  k = 0;
  exitg1 = false;
  while ((!exitg1) && (k <= 2)) {
    if (!x[k]) {
      notNaN = false;
      exitg1 = true;
    } else {
      k++;
    }
  }

  if (!notNaN) {
    int trueCount;
    trueCount = 0;
    if (this->Sigma[0] > 0.0) {
      trueCount = 1;
    }

    if (this->Sigma[1] > 0.0) {
      trueCount++;
    }

    if (this->Sigma[2] > 0.0) {
      trueCount++;
    }

    k = 0;
    if (this->Sigma[0] > 0.0) {
      tmp_data[0] = 1;
      k = 1;
    }

    if (this->Sigma[1] > 0.0) {
      tmp_data[k] = 2;
      k++;
    }

    if (this->Sigma[2] > 0.0) {
      tmp_data[k] = 3;
    }

    if (trueCount != 0) {
      int bcoef;
      acoef = (trueCount != 1);
      bcoef = (trueCount != 1);
      i = trueCount - 1;
      for (k = 0; k <= i; k++) {
        c_tmp_data[k] = Xnorm[tmp_data[acoef * k] - 1] / this->
          Sigma[tmp_data[bcoef * k] - 1];
      }
    }

    k = 0;
    if (this->Sigma[0] > 0.0) {
      b_tmp_data[0] = 1;
      k = 1;
    }

    if (this->Sigma[1] > 0.0) {
      b_tmp_data[k] = 2;
      k++;
    }

    if (this->Sigma[2] > 0.0) {
      b_tmp_data[k] = 3;
    }

    for (i = 0; i < trueCount; i++) {
      Xnorm[b_tmp_data[i] - 1] = c_tmp_data[i];
    }
  }

  f = ((Xnorm[0] / this->Scale * this->Beta[0] + Xnorm[1] / this->Scale *
        this->Beta[1]) + Xnorm[2] / this->Scale * this->Beta[2]) + this->Bias;
  scores[0] = -f;
  scores[1] = f;
  b[0] = rtIsNaN(-f);
  b_tmp = rtIsNaN(f);
  b[1] = b_tmp;
  notNaN = true;
  k = 0;
  exitg1 = false;
  while ((!exitg1) && (k <= 1)) {
    if (!b[k]) {
      notNaN = false;
      exitg1 = true;
    } else {
      k++;
    }
  }

  notNaN = !notNaN;
  if ((this->Prior[0] < this->Prior[1]) || (rtIsNaN(this->Prior[0]) && (!rtIsNaN
        (this->Prior[1])))) {
    k = 1;
  } else {
    k = 0;
  }

  classnum = rtNaN;
  if (notNaN) {
    if ((-f < f) || (rtIsNaN(-f) && (!b_tmp))) {
      acoef = 2;
    } else {
      acoef = 1;
    }

    classnum = acoef;
  }

  *labels = this->ClassNames[k];
  if (notNaN) {
    if (classnum < 4.294967296E+9) {
      i = static_cast<int>(classnum);
    } else {
      i = 0;
    }

    *labels = this->ClassNames[i - 1];
  }
}

//
// File trailer for CompactClassificationSVM.cpp
//
// [EOF]
//
