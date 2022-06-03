//
// File: CompactClassificationECOC.cpp
//
// MATLAB Coder version            : 5.0
// C/C++ source code generated on  : 16-Jun-2021 16:41:41
//

// Include Files
#include "CompactClassificationECOC.h"
#include "CompactClassificationSVM.h"
#include "predictSVM.h"
#include "predictSVM_data.h"
#include "rt_nonfinite.h"
#include <string.h>

// Function Definitions

//
// Arguments    : void
// Return Type  : void
//
void d_classreg_learning_coder_class::init()
{
  int i;
  signed char b_I[9];
  for (i = 0; i < 21; i++) {
    this->ClassNames[i] = cv[i];
  }

  this->ClassNamesLength[0] = 1;
  this->ClassLogicalIndices[0] = true;
  this->ClassNamesLength[1] = 1;
  this->ClassLogicalIndices[1] = true;
  this->ClassNamesLength[2] = 1;
  this->ClassLogicalIndices[2] = true;
  this->ScoreTransform = Identity;
  this->BinaryLearners[0].ClassNames[0] = -1.0;
  this->BinaryLearners[0].ClassNamesLength[0] = 1;
  this->BinaryLearners[0].ClassLogicalIndices[0] = true;
  this->BinaryLearners[0].ClassNames[1] = 1.0;
  this->BinaryLearners[0].ClassNamesLength[1] = 1;
  this->BinaryLearners[0].ClassLogicalIndices[1] = true;
  this->BinaryLearners[0].ScoreTransform = Identity;
  this->BinaryLearners[0].Bias = 0.60625264205047058;
  this->BinaryLearners[0].Beta[0] = -2.4505167350260368;
  this->BinaryLearners[0].Mu[0] = 245499.16093711651;
  this->BinaryLearners[0].Sigma[0] = 836409.45366921043;
  this->BinaryLearners[0].Beta[1] = 5.9742280020725991;
  this->BinaryLearners[0].Mu[1] = 453.65196844544664;
  this->BinaryLearners[0].Sigma[1] = 733.15020820221821;
  this->BinaryLearners[0].Beta[2] = -5.70640629558827;
  this->BinaryLearners[0].Mu[2] = 60.695170372656236;
  this->BinaryLearners[0].Sigma[2] = 156.43499375493641;
  this->BinaryLearners[0].Scale = 0.45836426260376567;
  this->BinaryLearners[0].Prior[0] = 0.64345403899721454;
  this->BinaryLearners[0].Prior[1] = 0.35654596100278552;
  this->BinaryLearners[0].Cost[0] = 0.0;
  this->BinaryLearners[0].Cost[1] = 1.0;
  this->BinaryLearners[0].Cost[2] = 1.0;
  this->BinaryLearners[0].Cost[3] = 0.0;
  this->BinaryLearners[1].ClassNames[0] = -1.0;
  this->BinaryLearners[1].ClassNamesLength[0] = 1;
  this->BinaryLearners[1].ClassLogicalIndices[0] = true;
  this->BinaryLearners[1].ClassNames[1] = 1.0;
  this->BinaryLearners[1].ClassNamesLength[1] = 1;
  this->BinaryLearners[1].ClassLogicalIndices[1] = true;
  this->BinaryLearners[1].ScoreTransform = Identity;
  this->BinaryLearners[1].Bias = -34.12188974389661;
  this->BinaryLearners[1].Beta[0] = -0.23577229910180719;
  this->BinaryLearners[1].Mu[0] = 245499.16093711727;
  this->BinaryLearners[1].Sigma[0] = 836409.45366921183;
  this->BinaryLearners[1].Beta[1] = -2.9876216928957997;
  this->BinaryLearners[1].Mu[1] = 453.65196844544818;
  this->BinaryLearners[1].Sigma[1] = 733.15020820221912;
  this->BinaryLearners[1].Beta[2] = 0.5535393090456866;
  this->BinaryLearners[1].Mu[2] = 60.695170372656314;
  this->BinaryLearners[1].Sigma[2] = 156.43499375493644;
  this->BinaryLearners[1].Scale = 0.046090121566235785;
  this->BinaryLearners[1].Prior[0] = 0.64345403899721454;
  this->BinaryLearners[1].Prior[1] = 0.35654596100278552;
  this->BinaryLearners[1].Cost[0] = 0.0;
  this->BinaryLearners[1].Cost[1] = 1.0;
  this->BinaryLearners[1].Cost[2] = 1.0;
  this->BinaryLearners[1].Cost[3] = 0.0;
  this->BinaryLearners[2].ClassNames[0] = -1.0;
  this->BinaryLearners[2].ClassNamesLength[0] = 1;
  this->BinaryLearners[2].ClassLogicalIndices[0] = true;
  this->BinaryLearners[2].ClassNames[1] = 1.0;
  this->BinaryLearners[2].ClassNamesLength[1] = 1;
  this->BinaryLearners[2].ClassLogicalIndices[1] = true;
  this->BinaryLearners[2].ScoreTransform = Identity;
  this->BinaryLearners[2].Bias = -6.2723868891843191;
  this->BinaryLearners[2].Beta[0] = -5.749846461556186;
  this->BinaryLearners[2].Mu[0] = 245499.16093711738;
  this->BinaryLearners[2].Sigma[0] = 836409.45366921206;
  this->BinaryLearners[2].Beta[1] = -0.3178684528413892;
  this->BinaryLearners[2].Mu[1] = 453.65196844544761;
  this->BinaryLearners[2].Sigma[1] = 733.15020820221935;
  this->BinaryLearners[2].Beta[2] = 2.0252888970274965;
  this->BinaryLearners[2].Mu[2] = 60.6951703726561;
  this->BinaryLearners[2].Sigma[2] = 156.43499375493613;
  this->BinaryLearners[2].Scale = 0.23007213742153973;
  this->BinaryLearners[2].Prior[0] = 0.713091922005571;
  this->BinaryLearners[2].Prior[1] = 0.28690807799442897;
  this->BinaryLearners[2].Cost[0] = 0.0;
  this->BinaryLearners[2].Cost[1] = 1.0;
  this->BinaryLearners[2].Cost[2] = 1.0;
  this->BinaryLearners[2].Cost[3] = 0.0;
  this->ScoreType[0] = 'i';
  this->Prior[0] = 0.35654596100278552;
  this->ScoreType[1] = 'n';
  this->Prior[1] = 0.35654596100278552;
  this->ScoreType[2] = 'f';
  this->Prior[2] = 0.28690807799442897;
  for (i = 0; i < 9; i++) {
    this->CodingMatrix[i] = iv[i];
    b_I[i] = 0;
  }

  b_I[0] = 1;
  b_I[4] = 1;
  b_I[8] = 1;
  for (i = 0; i < 9; i++) {
    this->Cost[i] = 1.0 - static_cast<double>(b_I[i]);
  }
}

//
// Arguments    : const double Xin[3]
//                char labels[7]
//                double negloss[3]
// Return Type  : void
//
void d_classreg_learning_coder_class::predict(const double Xin[3], char labels[7],
  double negloss[3]) const
{
  int idx;
  double classnum;
  double scores[2];
  double M[9];
  double pscore_idx_0;
  double pscore_idx_1;
  int k;
  boolean_T b_tmp;
  int c;
  boolean_T b[3];
  double d;
  boolean_T notNaN;
  boolean_T exitg1;
  int i;
  for (idx = 0; idx < 9; idx++) {
    M[idx] = this->CodingMatrix[idx];
    if (this->CodingMatrix[idx] == 0.0) {
      M[idx] = rtNaN;
    }
  }

  this->BinaryLearners[0].predict(Xin, (&classnum), scores);
  pscore_idx_0 = scores[1];
  this->BinaryLearners[1].predict(Xin, (&classnum), scores);
  pscore_idx_1 = scores[1];
  this->BinaryLearners[2].predict(Xin, (&classnum), scores);
  for (k = 0; k < 3; k++) {
    classnum = 0.0;
    c = 0;
    d = 1.0 - M[k] * pscore_idx_0;
    if ((0.0 > d) || rtIsNaN(d)) {
      d = 0.0;
    }

    if (!rtIsNaN(d)) {
      classnum = d;
      c = 1;
    }

    d = 1.0 - M[k + 3] * pscore_idx_1;
    if ((0.0 > d) || rtIsNaN(d)) {
      d = 0.0;
    }

    if (!rtIsNaN(d)) {
      classnum += d;
      c++;
    }

    d = 1.0 - M[k + 6] * scores[1];
    if ((0.0 > d) || rtIsNaN(d)) {
      d = 0.0;
    }

    if (!rtIsNaN(d)) {
      classnum += d;
      c++;
    }

    if (c == 0) {
      classnum = rtNaN;
    } else {
      classnum /= static_cast<double>(c);
    }

    negloss[k] = -(classnum / 2.0);
  }

  b_tmp = rtIsNaN(negloss[0]);
  b[0] = b_tmp;
  b[1] = rtIsNaN(negloss[1]);
  b[2] = rtIsNaN(negloss[2]);
  notNaN = true;
  k = 0;
  exitg1 = false;
  while ((!exitg1) && (k <= 2)) {
    if (!b[k]) {
      notNaN = false;
      exitg1 = true;
    } else {
      k++;
    }
  }

  notNaN = !notNaN;
  if (!rtIsNaN(this->Prior[0])) {
    idx = 1;
  } else {
    idx = 0;
    k = 2;
    exitg1 = false;
    while ((!exitg1) && (k < 4)) {
      if (!rtIsNaN(this->Prior[k - 1])) {
        idx = k;
        exitg1 = true;
      } else {
        k++;
      }
    }
  }

  if (idx == 0) {
    idx = 1;
  } else {
    classnum = this->Prior[idx - 1];
    i = idx + 1;
    for (k = i; k < 4; k++) {
      d = this->Prior[k - 1];
      if (classnum < d) {
        classnum = d;
        idx = k;
      }
    }
  }

  classnum = rtNaN;
  if (notNaN) {
    if (!b_tmp) {
      c = 1;
    } else {
      c = 0;
      k = 2;
      exitg1 = false;
      while ((!exitg1) && (k < 4)) {
        if (!rtIsNaN(negloss[k - 1])) {
          c = k;
          exitg1 = true;
        } else {
          k++;
        }
      }
    }

    if (c == 0) {
      c = 1;
    } else {
      classnum = negloss[c - 1];
      i = c + 1;
      for (k = i; k < 4; k++) {
        d = negloss[k - 1];
        if (classnum < d) {
          classnum = d;
          c = k;
        }
      }
    }

    classnum = c;
  }

  for (c = 0; c < 7; c++) {
    labels[c] = this->ClassNames[(idx + 3 * c) - 1];
  }

  if (notNaN) {
    if (classnum < 4.294967296E+9) {
      c = static_cast<int>(classnum);
    } else {
      c = 0;
    }

    for (i = 0; i < 7; i++) {
      labels[i] = this->ClassNames[(c + 3 * i) - 1];
    }
  }
}

//
// File trailer for CompactClassificationECOC.cpp
//
// [EOF]
//
