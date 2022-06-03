//
// File: predictSVM.cpp
//
// MATLAB Coder version            : 5.0
// C/C++ source code generated on  : 16-Jun-2021 16:41:41
//

// Include Files
#include "predictSVM.h"
#include "CompactClassificationECOC.h"
#include "predictSVM_data.h"
#include "predictSVM_initialize.h"
#include "rt_nonfinite.h"
#include <string.h>

// Function Definitions

//
// Load trained classification model and model parameters
// Arguments    : signed char PUSize
//                const double X[3]
//                signed char *labelID
//                double score[3]
// Return Type  : void
//
void predictSVM(signed char PUSize, const double X[3], signed char *labelID, double score[3])
{
  int ret;
  d_classreg_learning_coder_class SVM;
  char label[7];
  static const char b[7] = { 'P', 'l', 'a', 'i', 'n', ' ', ' ' };

  static const char b_b[7] = { 'T', 'e', 'x', 't', 'u', 'r', 'e' };

  signed char b_I[9];
  static const signed char b_iv[9] = { 1, -1, 0, 1, 0, -1, 0, 1, -1 };

  if (!isInitialized_predictSVM) {
    predictSVM_initialize();
  }

  switch (PUSize) {
   case 32:
    for (ret = 0; ret < 21; ret++) {
      SVM.ClassNames[ret] = cv[ret];
    }

    SVM.ClassNamesLength[0] = 1;
    SVM.ClassLogicalIndices[0] = true;
    SVM.ClassNamesLength[1] = 1;
    SVM.ClassLogicalIndices[1] = true;
    SVM.ClassNamesLength[2] = 1;
    SVM.ClassLogicalIndices[2] = true;
    SVM.ScoreTransform = Identity;
    SVM.BinaryLearners[0].ClassNames[0] = -1.0;
    SVM.BinaryLearners[0].ClassNamesLength[0] = 1;
    SVM.BinaryLearners[0].ClassLogicalIndices[0] = true;
    SVM.BinaryLearners[0].ClassNames[1] = 1.0;
    SVM.BinaryLearners[0].ClassNamesLength[1] = 1;
    SVM.BinaryLearners[0].ClassLogicalIndices[1] = true;
    SVM.BinaryLearners[0].ScoreTransform = Identity;
    SVM.BinaryLearners[0].Bias = -2.2468312450936816;
    SVM.BinaryLearners[0].Beta[0] = -1.2395348864971734;
    SVM.BinaryLearners[0].Mu[0] = 152420.87725122823;
    SVM.BinaryLearners[0].Sigma[0] = 469541.42569519964;
    SVM.BinaryLearners[0].Beta[1] = 4.13508221546207;
    SVM.BinaryLearners[0].Mu[1] = 520.16535610586584;
    SVM.BinaryLearners[0].Sigma[1] = 693.38172147169735;
    SVM.BinaryLearners[0].Beta[2] = -5.7126978069973973;
    SVM.BinaryLearners[0].Mu[2] = 190.20352315227996;
    SVM.BinaryLearners[0].Sigma[2] = 356.87150347185678;
    SVM.BinaryLearners[0].Scale = 0.283530299412173;
    SVM.BinaryLearners[0].Prior[0] = 0.69199178644763859;
    SVM.BinaryLearners[0].Prior[1] = 0.30800821355236141;
    SVM.BinaryLearners[0].Cost[0] = 0.0;
    SVM.BinaryLearners[0].Cost[1] = 1.0;
    SVM.BinaryLearners[0].Cost[2] = 1.0;
    SVM.BinaryLearners[0].Cost[3] = 0.0;
    SVM.BinaryLearners[1].ClassNames[0] = -1.0;
    SVM.BinaryLearners[1].ClassNamesLength[0] = 1;
    SVM.BinaryLearners[1].ClassLogicalIndices[0] = true;
    SVM.BinaryLearners[1].ClassNames[1] = 1.0;
    SVM.BinaryLearners[1].ClassNamesLength[1] = 1;
    SVM.BinaryLearners[1].ClassLogicalIndices[1] = true;
    SVM.BinaryLearners[1].ScoreTransform = Identity;
    SVM.BinaryLearners[1].Bias = -8.46376328043679;
    SVM.BinaryLearners[1].Beta[0] = 0.059066828487554179;
    SVM.BinaryLearners[1].Mu[0] = 152420.87725122884;
    SVM.BinaryLearners[1].Sigma[0] = 469541.42569520045;
    SVM.BinaryLearners[1].Beta[1] = -0.13833928833293363;
    SVM.BinaryLearners[1].Mu[1] = 520.16535610586652;
    SVM.BinaryLearners[1].Sigma[1] = 693.38172147169735;
    SVM.BinaryLearners[1].Beta[2] = 0.022535925498527773;
    SVM.BinaryLearners[1].Mu[2] = 190.20352315227967;
    SVM.BinaryLearners[1].Sigma[2] = 356.8715034718565;
    SVM.BinaryLearners[1].Scale = 0.0070468695863347107;
    SVM.BinaryLearners[1].Prior[0] = 0.63244353182751545;
    SVM.BinaryLearners[1].Prior[1] = 0.36755646817248461;
    SVM.BinaryLearners[1].Cost[0] = 0.0;
    SVM.BinaryLearners[1].Cost[1] = 1.0;
    SVM.BinaryLearners[1].Cost[2] = 1.0;
    SVM.BinaryLearners[1].Cost[3] = 0.0;
    SVM.BinaryLearners[2].ClassNames[0] = -1.0;
    SVM.BinaryLearners[2].ClassNamesLength[0] = 1;
    SVM.BinaryLearners[2].ClassLogicalIndices[0] = true;
    SVM.BinaryLearners[2].ClassNames[1] = 1.0;
    SVM.BinaryLearners[2].ClassNamesLength[1] = 1;
    SVM.BinaryLearners[2].ClassLogicalIndices[1] = true;
    SVM.BinaryLearners[2].ScoreTransform = Identity;
    SVM.BinaryLearners[2].Bias = 0.40194063982894557;
    SVM.BinaryLearners[2].Beta[0] = -2.5880755631535433;
    SVM.BinaryLearners[2].Mu[0] = 152420.87725122864;
    SVM.BinaryLearners[2].Sigma[0] = 469541.42569520045;
    SVM.BinaryLearners[2].Beta[1] = -1.7541968863444706;
    SVM.BinaryLearners[2].Mu[1] = 520.16535610586493;
    SVM.BinaryLearners[2].Sigma[1] = 693.381721471697;
    SVM.BinaryLearners[2].Beta[2] = 6.0260275218326154;
    SVM.BinaryLearners[2].Mu[2] = 190.20352315227879;
    SVM.BinaryLearners[2].Sigma[2] = 356.87150347185576;
    SVM.BinaryLearners[2].Scale = 0.42204205022268027;
    SVM.BinaryLearners[2].Prior[0] = 0.675564681724846;
    SVM.BinaryLearners[2].Prior[1] = 0.32443531827515404;
    SVM.BinaryLearners[2].Cost[0] = 0.0;
    SVM.BinaryLearners[2].Cost[1] = 1.0;
    SVM.BinaryLearners[2].Cost[2] = 1.0;
    SVM.BinaryLearners[2].Cost[3] = 0.0;
    SVM.ScoreType[0] = 'i';
    SVM.Prior[0] = 0.30800821355236141;
    SVM.ScoreType[1] = 'n';
    SVM.Prior[1] = 0.36755646817248461;
    SVM.ScoreType[2] = 'f';
    SVM.Prior[2] = 0.324435318275154;
    for (ret = 0; ret < 9; ret++) {
      SVM.CodingMatrix[ret] = iv[ret];
      b_I[ret] = 0;
    }

    b_I[0] = 1;
    b_I[4] = 1;
    b_I[8] = 1;
    for (ret = 0; ret < 9; ret++) {
      SVM.Cost[ret] = 1.0 - static_cast<double>(b_I[ret]);
    }
    break;

   case 16:
    for (ret = 0; ret < 21; ret++) {
      SVM.ClassNames[ret] = cv[ret];
    }

    SVM.ClassNamesLength[0] = 1;
    SVM.ClassLogicalIndices[0] = true;
    SVM.ClassNamesLength[1] = 1;
    SVM.ClassLogicalIndices[1] = true;
    SVM.ClassNamesLength[2] = 1;
    SVM.ClassLogicalIndices[2] = true;
    SVM.ScoreTransform = Identity;
    SVM.BinaryLearners[0].ClassNames[0] = -1.0;
    SVM.BinaryLearners[0].ClassNamesLength[0] = 1;
    SVM.BinaryLearners[0].ClassLogicalIndices[0] = true;
    SVM.BinaryLearners[0].ClassNames[1] = 1.0;
    SVM.BinaryLearners[0].ClassNamesLength[1] = 1;
    SVM.BinaryLearners[0].ClassLogicalIndices[1] = true;
    SVM.BinaryLearners[0].ScoreTransform = Identity;
    SVM.BinaryLearners[0].Bias = 6.4599327499883614;
    SVM.BinaryLearners[0].Beta[0] = -5.3347636208475038;
    SVM.BinaryLearners[0].Mu[0] = 121881.0090794006;
    SVM.BinaryLearners[0].Sigma[0] = 364398.16476230725;
    SVM.BinaryLearners[0].Beta[1] = 11.404905536344447;
    SVM.BinaryLearners[0].Mu[1] = 284.28888180357814;
    SVM.BinaryLearners[0].Sigma[1] = 476.83554255524336;
    SVM.BinaryLearners[0].Beta[2] = -1.3706514472588169;
    SVM.BinaryLearners[0].Mu[2] = 17.83271132400078;
    SVM.BinaryLearners[0].Sigma[2] = 30.235843488170492;
    SVM.BinaryLearners[0].Scale = 0.5487363917133361;
    SVM.BinaryLearners[0].Prior[0] = 0.57908163265306123;
    SVM.BinaryLearners[0].Prior[1] = 0.42091836734693883;
    SVM.BinaryLearners[0].Cost[0] = 0.0;
    SVM.BinaryLearners[0].Cost[1] = 1.0;
    SVM.BinaryLearners[0].Cost[2] = 1.0;
    SVM.BinaryLearners[0].Cost[3] = 0.0;
    SVM.BinaryLearners[1].ClassNames[0] = -1.0;
    SVM.BinaryLearners[1].ClassNamesLength[0] = 1;
    SVM.BinaryLearners[1].ClassLogicalIndices[0] = true;
    SVM.BinaryLearners[1].ClassNames[1] = 1.0;
    SVM.BinaryLearners[1].ClassNamesLength[1] = 1;
    SVM.BinaryLearners[1].ClassLogicalIndices[1] = true;
    SVM.BinaryLearners[1].ScoreTransform = Identity;
    SVM.BinaryLearners[1].Bias = -0.565757732897504;
    SVM.BinaryLearners[1].Beta[0] = -1.5646849157587726;
    SVM.BinaryLearners[1].Mu[0] = 192665.18782998357;
    SVM.BinaryLearners[1].Sigma[0] = 413223.68926023477;
    SVM.BinaryLearners[1].Beta[1] = 3.6170186644583695;
    SVM.BinaryLearners[1].Mu[1] = 595.91615473085676;
    SVM.BinaryLearners[1].Sigma[1] = 552.69909517935082;
    SVM.BinaryLearners[1].Beta[2] = -5.8742720129612351;
    SVM.BinaryLearners[1].Mu[2] = 133.85746102341088;
    SVM.BinaryLearners[1].Sigma[2] = 218.192871565074;
    SVM.BinaryLearners[1].Scale = 0.35845821063530747;
    SVM.BinaryLearners[1].Prior[0] = 0.45;
    SVM.BinaryLearners[1].Prior[1] = 0.55;
    SVM.BinaryLearners[1].Cost[0] = 0.0;
    SVM.BinaryLearners[1].Cost[1] = 1.0;
    SVM.BinaryLearners[1].Cost[2] = 1.0;
    SVM.BinaryLearners[1].Cost[3] = 0.0;
    SVM.BinaryLearners[2].ClassNames[0] = -1.0;
    SVM.BinaryLearners[2].ClassNamesLength[0] = 1;
    SVM.BinaryLearners[2].ClassLogicalIndices[0] = true;
    SVM.BinaryLearners[2].ClassNames[1] = 1.0;
    SVM.BinaryLearners[2].ClassNamesLength[1] = 1;
    SVM.BinaryLearners[2].ClassLogicalIndices[1] = true;
    SVM.BinaryLearners[2].ScoreTransform = Identity;
    SVM.BinaryLearners[2].Bias = -3.2849789922934933;
    SVM.BinaryLearners[2].Beta[0] = 0.83495603024721687;
    SVM.BinaryLearners[2].Mu[0] = 27970.197534646144;
    SVM.BinaryLearners[2].Sigma[0] = 107462.35168586706;
    SVM.BinaryLearners[2].Beta[1] = -1.5120650915778815;
    SVM.BinaryLearners[2].Mu[1] = 206.72053210839672;
    SVM.BinaryLearners[2].Sigma[1] = 415.683530814392;
    SVM.BinaryLearners[2].Beta[2] = -1.1557875897509593;
    SVM.BinaryLearners[2].Mu[2] = 103.8824693654843;
    SVM.BinaryLearners[2].Sigma[2] = 206.38131741875247;
    SVM.BinaryLearners[2].Scale = 0.18168231610028238;
    SVM.BinaryLearners[2].Prior[0] = 0.37292817679558005;
    SVM.BinaryLearners[2].Prior[1] = 0.6270718232044199;
    SVM.BinaryLearners[2].Cost[0] = 0.0;
    SVM.BinaryLearners[2].Cost[1] = 1.0;
    SVM.BinaryLearners[2].Cost[2] = 1.0;
    SVM.BinaryLearners[2].Cost[3] = 0.0;
    SVM.ScoreType[0] = 'i';
    SVM.Prior[0] = 0.31309297912713474;
    SVM.ScoreType[1] = 'n';
    SVM.Prior[1] = 0.43074003795066412;
    SVM.ScoreType[2] = 'f';
    SVM.Prior[2] = 0.25616698292220114;
    for (ret = 0; ret < 9; ret++) {
      SVM.CodingMatrix[ret] = b_iv[ret];
      b_I[ret] = 0;
    }

    b_I[0] = 1;
    b_I[4] = 1;
    b_I[8] = 1;
    for (ret = 0; ret < 9; ret++) {
      SVM.Cost[ret] = 1.0 - static_cast<double>(b_I[ret]);
    }
    break;

   case 8:
    SVM.init();
    break;
  }

  //  Generate label from SVM
  SVM.predict(X, label, score);

  // fprintf("PUSize: %d\tTipo: %s\n",PUSize,label{1});
  ret = memcmp(&label[0], &b[0], 7);
  if (ret == 0) {
    //  label es char(7), por lo que rellenamos con espacios en blanco
    *labelID = 0;
  } else {
    ret = memcmp(&label[0], &b_b[0], 7);
    if (ret == 0) {
      *labelID = 2;
    } else {
      *labelID = 1;
    }
  }
}

//
// File trailer for predictSVM.cpp
//
// [EOF]
//
