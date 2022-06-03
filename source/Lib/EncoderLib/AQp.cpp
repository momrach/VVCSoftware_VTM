/* The copyright in this software is being made available under the BSD
 * License, included below. This software may be subject to other third party
 * and contributor rights, including patent rights, and no such rights are
 * granted under this license.
 *
 * Copyright (c) 2010-2022, ITU/ISO/IEC
 * All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 *  * Redistributions of source code must retain the above copyright notice,
 *    this list of conditions and the following disclaimer.
 *  * Redistributions in binary form must reproduce the above copyright notice,
 *    this list of conditions and the following disclaimer in the documentation
 *    and/or other materials provided with the distribution.
 *  * Neither the name of the ITU/ISO/IEC nor the names of its contributors may
 *    be used to endorse or promote products derived from this software without
 *    specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS
 * BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
 * CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
 * SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
 * INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
 * CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
 * ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF
 * THE POSSIBILITY OF SUCH DAMAGE.
 */

/** \file     AQp.cpp
    \brief    class of picture which includes side information for encoder
*/

#include "AQp.h"
#include <float.h>

#include "CommonLib/predictSVM.h"
#include "CommonLib/predictSVM_terminate.h"
#include <numeric> // Javi -> Colineas (std::accumulate)
#include <cmath>

#ifndef M_PI
  #define M_PI 3.14159265358979323846
#endif

//! \ingroup EncoderLib
//! \{

/** Constructor
 */
AQpLayer::AQpLayer(int width, int height, uint32_t uiAQPartWidth, uint32_t uiAQPartHeight)
  : m_uiAQPartWidth(uiAQPartWidth)
  , m_uiAQPartHeight(uiAQPartHeight)
  , m_uiNumAQPartInWidth((width + uiAQPartWidth - 1) / uiAQPartWidth)
  , m_uiNumAQPartInHeight((height + uiAQPartHeight - 1) / uiAQPartHeight)
  , m_dAvgActivity(0.0)
  , m_acEncAQU(m_uiNumAQPartInWidth * m_uiNumAQPartInHeight, 0.0)
  , m_dQPoffset(m_uiNumAQPartInWidth * m_uiNumAQPartInHeight, 0)
  , m_dBlockClassification(m_uiNumAQPartInWidth * m_uiNumAQPartInHeight, 0)
{
}

/** Destructor
 */
AQpLayer::~AQpLayer()
{
}



/** Analyze source picture and compute local image characteristics used for QP adaptation
 * \param pcEPic Picture object to be analyzed
 * \return void
 */

void AQpPreanalyzer::preanalyze( Picture* pcEPic )
{
  const CPelBuf lumaPlane = pcEPic->getOrigBuf().Y();
  const int     width     = lumaPlane.width;
  const int     height    = lumaPlane.height;
  const int     stride    = lumaPlane.stride;

  for ( uint32_t d = 0; d < pcEPic->aqlayer.size(); d++ )
  {
    const Pel* pLineY = lumaPlane.bufAt( 0, 0);
    AQpLayer* pcAQLayer = pcEPic->aqlayer[d];
    const uint32_t uiAQPartWidth = pcAQLayer->getAQPartWidth();
    const uint32_t uiAQPartHeight = pcAQLayer->getAQPartHeight();
    double* pcAQU = &pcAQLayer->getQPAdaptationUnit()[0];

    double dSumAct = 0.0;
    for (uint32_t y = 0; y < height; y += uiAQPartHeight)
    {
      const uint32_t uiCurrAQPartHeight = std::min(uiAQPartHeight, height - y);
      for (uint32_t x = 0; x < width; x += uiAQPartWidth, pcAQU++)
      {
        const uint32_t uiCurrAQPartWidth = std::min(uiAQPartWidth, width - x);
        const Pel* pBlkY = &pLineY[x];
        uint64_t       sum[4]            = { 0, 0, 0, 0 };
        uint64_t       sumSq[4]          = { 0, 0, 0, 0 };
        uint32_t by = 0;
        for ( ; by < uiCurrAQPartHeight>>1; by++ )
        {
          uint32_t bx = 0;
          for ( ; bx < uiCurrAQPartWidth>>1; bx++ )
          {
            sum[0] += pBlkY[bx];
            sumSq[0] += pBlkY[bx] * pBlkY[bx];
          }
          for ( ; bx < uiCurrAQPartWidth; bx++ )
          {
            sum[1] += pBlkY[bx];
            sumSq[1] += pBlkY[bx] * pBlkY[bx];
          }
          pBlkY += stride;
        }
        for ( ; by < uiCurrAQPartHeight; by++ )
        {
          uint32_t bx = 0;
          for ( ; bx < uiCurrAQPartWidth>>1; bx++ )
          {
            sum[2] += pBlkY[bx];
            sumSq[2] += pBlkY[bx] * pBlkY[bx];
          }
          for ( ; bx < uiCurrAQPartWidth; bx++ )
          {
            sum[3] += pBlkY[bx];
            sumSq[3] += pBlkY[bx] * pBlkY[bx];
          }
          pBlkY += stride;
        }

        CHECK((uiCurrAQPartWidth&1)!=0,  "Odd part width unsupported");
        CHECK((uiCurrAQPartHeight&1)!=0, "Odd part height unsupported");
        const uint32_t pixelWidthOfQuadrants  = uiCurrAQPartWidth >>1;
        const uint32_t pixelHeightOfQuadrants = uiCurrAQPartHeight>>1;
        const uint32_t numPixInAQPart         = pixelWidthOfQuadrants * pixelHeightOfQuadrants;

        double dMinVar = DBL_MAX;
        if (numPixInAQPart!=0)
        {
          for ( int i=0; i<4; i++)
          {
            const double dAverage  = double(sum[i]) / numPixInAQPart;
            const double dVariance = double(sumSq[i]) / numPixInAQPart - dAverage * dAverage;
            dMinVar = std::min(dMinVar, dVariance);
          }
        }
        else
        {
          dMinVar = 0.0;
        }
        const double dActivity = 1.0 + dMinVar;
        *pcAQU = dActivity;
        dSumAct += dActivity;
      }
      pLineY += stride * uiCurrAQPartHeight;
    }

    const double dAvgAct = dSumAct / (pcAQLayer->getNumAQPartInWidth() * pcAQLayer->getNumAQPartInHeight());
    pcAQLayer->setAvgActivity( dAvgAct );
  }
}

/** Analyze source picture and compute local image characteristics used for QP adaptation
 * \param pcEPic Picture object to be analyzed
 * \return Void
 */
void AQpPreanalyzer::preanalyzeTextureMasking( Picture *pcEPic )
{
  const CPelBuf lumaPlane = pcEPic->getOrigBuf().Y();
  const int     width     = lumaPlane.width;
  const int     height    = lumaPlane.height;
  const int     stride    = lumaPlane.stride;

  for (uint32_t d = 0; d < pcEPic->aqlayer.size(); d++)
  {
    const Pel *    pLineY         = lumaPlane.bufAt(0, 0);
    AQpLayer *     pcAQLayer      = pcEPic->aqlayer[d];
    const uint32_t uiAQPartWidth  = pcAQLayer->getAQPartWidth();
    const uint32_t uiAQPartHeight = pcAQLayer->getAQPartHeight();
    double *       pcAQU          = &pcAQLayer->getQPAdaptationUnit()[0];
    int *          pcQPoffset     = &pcAQLayer->getQPOffsetUnit()[0];
    uint8_t *      pcBlockClassification = &pcAQLayer->getBlockClassificationUnit()[0];

    for (uint32_t y = 0; y < height; y += uiAQPartHeight)
    {
      const uint32_t uiCurrAQPartHeight = std::min(uiAQPartHeight, height - y);
      for (uint32_t x = 0; x < width; x += uiAQPartWidth, pcAQU++, pcQPoffset++)
      {
        const uint32_t uiCurrAQPartWidth = std::min(uiAQPartWidth, width - x);
        const Pel *    pBlkY             = &pLineY[x];
        
        if (uiAQPartWidth != uiAQPartHeight || uiAQPartWidth < 8 || uiAQPartWidth > 32)
        {
          *pcBlockClassification = 0u;
          *pcQPoffset = 0;
          continue;
        }

        enum eClass
        {
          PLAIN,
          EDGE,
          TEXTURE
        } Blk_Type = PLAIN;

        const int SlopeList[12][2] = { { -1, 1 }, { -1, 2 }, { -1, 4 }, { 0, 1 }, { 1, 4 },  { 2, 4 },
                                       { 1, 1 },  { 4, 2 },  { 4, 1 },  { 1, 0 }, { 4, -1 }, { 4, -2 } };
        // Int OriginalPU[32][32]{};
        std::vector<std::vector<int>> OriginalPU(uiAQPartWidth, std::vector<int>(uiAQPartHeight));
        double                   OriginalPU_2[MAX_CU_SIZE * MAX_CU_SIZE] = { 0 };
        // UInt OriginalPU_idx = (y * iStride) + x;
        uint32_t OriginalPU_idx = 0;
        for (uint32_t fila = 0; fila < uiAQPartWidth; fila++)
        {
          for (uint32_t col = 0; col < uiAQPartHeight; col++)
          {
            OriginalPU[fila][col] = pBlkY[OriginalPU_idx++];
          }
          OriginalPU_idx += stride - uiAQPartWidth;
        }

        for (int y2 = 0; y2 < uiAQPartHeight; y2++)
        {
          for (int x2 = 0; x2 < uiAQPartWidth; x2++)
          {
            OriginalPU_2[(y2 * uiAQPartWidth) + x2] = pBlkY[(y2 * stride) + x2];
          }
        }

        // Double PUMDVs[12]{};
        std::vector<double> PUMDVs(12);
        for (uint32_t r = 0; r < 12; r++)
        {
          int ry   = SlopeList[r][0];
          int rx   = SlopeList[r][1];
          int nVar = 0;
          // UInt ListDy[1024
          std::vector<int> ListDy(uiAQPartWidth * uiAQPartHeight);
          int              ListDy_idx = 0;

          for (int x3 = 1; x3 <= uiAQPartWidth; x3++)
          {
            for (int y3 = 1; y3 <= uiAQPartWidth; y3++)
            {
              int dy               = rx * y3 - ry * x3;
              ListDy[ListDy_idx++] = dy;
            }
          }
          // Sort + Unique
          std::sort(ListDy.begin(), ListDy.end());
          auto last = std::unique(ListDy.begin(), ListDy.end());
          ListDy.erase(last, ListDy.end());

          size_t nCoLines = ListDy.size();

          // Calculo los pixeles pertenecientes a cada colinea con slope r
          for (int cl = 1; cl <= nCoLines; cl++)
          {
            // std::vector<vector<Int>> Line(0, vector<Int>(3)); // row, col, Pixel
            std::vector<int> Line(0);   // Pixel

            if (rx != 0)
            {
              for (int x = 1; x <= uiAQPartWidth; x++)
              {
                int y = (ry * x + ListDy[cl - 1]) / rx;
                if (!((ry * x + ListDy[cl - 1]) % rx) && y > 0 && y <= uiAQPartWidth)
                {
                  // std::vector<Int> Line_tempo = { y, x, OriginalPU[y-1][x-1] };
                  // Line.push_back(Line_tempo);
                  Line.push_back(OriginalPU[y - 1][x - 1]);
                }
              }
            }
            else
            {
              for (int y = 1; y <= uiAQPartWidth; y++)
              {
                // std::vector<Int> Line_tempo = { y, cl, OriginalPU[y-1][cl-1] };
                // Line.push_back(Line_tempo);
                Line.push_back(OriginalPU[y - 1][cl - 1]);
              }
            }

            // solo computo la varianza de las lineas con L>=2
            if (Line.size() >= 2)
            {
              // Calculo la varianza de la colinea
              double MeanLine = std::accumulate(Line.begin(), Line.end(), 0.0) / Line.size();
              double VarLine  = 0;
              for (int i = 0; i < Line.size(); i++)
              {
                double rango = pow(Line[i] - MeanLine, 2);
                VarLine += rango;
              }
              VarLine =
                VarLine
                / Line.size();   // En MATLAB, Damian ha usado var(X, 1), donde se normaliza al numero de observaciones.

              PUMDVs[r] = PUMDVs[r] + VarLine;
              nVar++;
            }
          }   // End Colineas

          // Normalizo entre le numero de lineas procesadas
          if (nVar > 1)
          {
            PUMDVs[r] = PUMDVs[r] / nVar;
          }
        }

        // Si tamano 4x4, hay 8 orientaciones, no 12, eliminamos las no validas
        if (uiAQPartWidth == 4)
        {
          PUMDVs.erase(PUMDVs.begin() + 10);
          PUMDVs.erase(PUMDVs.begin() + 8);
          PUMDVs.erase(PUMDVs.begin() + 4);
          PUMDVs.erase(PUMDVs.begin() + 2);
        };

        double minCol    = *std::min_element(PUMDVs.begin(), PUMDVs.end());
        double promedCol = std::accumulate(PUMDVs.begin(), PUMDVs.end(), 0.0) / PUMDVs.size();
        double varCol    = 0;
        for (int i = 0; i < PUMDVs.size(); i++)
        {
          double rango = pow(PUMDVs[i] - promedCol, 2);
          varCol += rango;
        }
        varCol = varCol
                 / (PUMDVs.size()
                    - 1);   // En MATLAB hemos utilizado var(X,0), donde se normaliza al numero de observaciones -1.

        double      SVM_input[3] = { varCol, promedCol, minCol };
        double      SVM_score[3]{};
        signed char predClass;
        predictSVM(uiAQPartWidth, SVM_input, &predClass, SVM_score);
        predictSVM_terminate();

        const int resultado    = predClass;
        double    block_energy = 0.0;
        double    TexMask      = 1.0;
        int       iQpOffset    = 0;

        // DCT-II (MATLAB) using Fast 2D DCT-II Library ------------
        if (predClass > 0)
        {   // TEXTURE or EDGE

          double OriginalPU_DCT2[MAX_CU_SIZE * MAX_CU_SIZE] = { 0 };

          memcpy(OriginalPU_DCT2, OriginalPU_2, sizeof(OriginalPU_2));

          dct_2d(OriginalPU_DCT2, uiAQPartWidth);

          for (int dxy = 0; dxy < uiAQPartWidth * uiAQPartWidth; dxy++)
          {
            // MATLAB definition of DCT-II (https://stackoverflow.com/questions/37530613/using-fftw3-library-for-dct)
            OriginalPU_DCT2[dxy] /= uiAQPartWidth / 2.0;   // assert(N == M)
            if (dxy < uiAQPartWidth)
              OriginalPU_DCT2[dxy] /= sqrt(2);
            if (dxy % uiAQPartWidth == 0)
              OriginalPU_DCT2[dxy] /= sqrt(2);
          }

          for (int idx = 1; idx < uiAQPartWidth * uiAQPartWidth; idx++)
          {
            block_energy += abs(OriginalPU_DCT2[idx]);
          }

          // Adaptación para HEVC
          // block_energy *= 16.0;

          switch (uiAQPartWidth)
          {
          // case 8:
          //    block_energy /= 1.0;
          //    break;
          case 16: block_energy /= 2.0; break;
          case 32: block_energy /= 4.0; break;
          }

          // Texture masking value
          double MaxTexEnergy, MinTexEnergy, MaxEdgEnergy, MinEdgEnergy, Max_Tex_Elevation, Max_Edg_Elevation;
          double Max_Tex_Elevation_8 = 1.3, Max_Tex_Elevation_16 = 1.2, Max_Tex_Elevation_32 = 2.2;
          double Max_Edg_Elevation_8 = 1.2, Max_Edg_Elevation_16 = 1.3, Max_Edg_Elevation_32 = 1.2;

          switch (uiAQPartWidth)
          {
          case 8:
            MinTexEnergy = 179;    // P0
            MaxTexEnergy = 1641;   // P100

            MinEdgEnergy = 95;    // P0
            MaxEdgEnergy = 339;   // P25

            break;
          case 16:
            MinTexEnergy = 607;    // P0
            MaxTexEnergy = 1675;   // P25

            MinEdgEnergy = 270;    // P0
            MaxEdgEnergy = 3251;   // P100

            break;
          case 32:
            MinTexEnergy = 1872;    // P0
            MaxTexEnergy = 13555;   // P75

            MinEdgEnergy = 895;    // P0
            MaxEdgEnergy = 3969;   // P50

            break;
          }

          switch (uiAQPartWidth)
          {
          case 8:
            Max_Tex_Elevation = Max_Tex_Elevation_8;
            Max_Edg_Elevation = Max_Edg_Elevation_8;
            break;
          case 16:
            Max_Tex_Elevation = Max_Tex_Elevation_16;
            Max_Edg_Elevation = Max_Edg_Elevation_16;
            break;
          case 32:
            Max_Tex_Elevation = Max_Tex_Elevation_32;
            Max_Edg_Elevation = Max_Edg_Elevation_32;
            break;
          }

          switch (predClass)
          {
          case 2:   // TEXTURE
            TexMask = (Max_Tex_Elevation - 1) * ((block_energy - MinTexEnergy) / (MaxTexEnergy - MinTexEnergy)) + 1;
            // TexMask = ((Int)round(TexMask * 1000)) / 1000.0;
            TexMask = Clip3<double>(1.0, Max_Tex_Elevation, TexMask);
            break;
          case 1:   // EDGE
            TexMask = (Max_Edg_Elevation - 1) * ((block_energy - MinEdgEnergy) / (MaxEdgEnergy - MinEdgEnergy)) + 1;
            // TexMask = ((Int)round(TexMask * 1000)) / 1000.0;
            TexMask = Clip3<double>(1.0, Max_Edg_Elevation, TexMask);
            break;
          }

          if (TexMask > 1.0)
          {
            // Double dQpOffset = 8.6359 * log(TexMask) + 0.0233;
            // Double dQpOffset = 8.6506 * log(TexMask) - 0.0018;
            double dQpOffset = 6 * log(TexMask) / log(2);
            iQpOffset        = int(floor(dQpOffset + 0.49999));
          }
        }
        // -----------------------------------------------

        //pcAQLayer->setBlockClassification(resultado);
        *pcBlockClassification = resultado;
        *pcQPoffset            = iQpOffset;

        // std::cout << "xPreanalyzeTextureMasking - CUSize[" << uiAQPartWidth << "], Pos[" << d << "," << x << "," << y
        // << "], BlockClassification[" << resultado << "], score[" << SVM_score[0] << ", " << SVM_score[1] << ", " <<
        // SVM_score[2] << "], iQpOffset[" << iQpOffset << "]" << std::endl;


      }
      pLineY += stride * uiCurrAQPartHeight;
    }
  }
}

/** Analyze source picture and compute local image characteristics used for QP adaptation
 * \param pcEPic Picture object to be analyzed
 * \return Void
 */
void AQpPreanalyzer::dct_coef(int size, double **coef)
{
  double factor = M_PI / size;

  int i, j;
  for (i = 0; i < size; i++)
  {
    for (j = 0; j < size; j++)
    {
      coef[j][i] = cos((j + 0.5) * i * factor);
    }
  }
}

/** Analyze source picture and compute local image characteristics used for QP adaptation
 * \param pcEPic Picture object to be analyzed
 * \return Void
 */
void AQpPreanalyzer::dct_2d(double *inbuf, int size)
{
  double*  input = inbuf;
  double** coef;
  double   temp[4096];
  int      x, y, i, j;

  coef = (double**)malloc(size * sizeof(* coef));
  assert(coef != NULL);
  for (i = 0; i < size; i++)
  {
    coef[i] = (double*)malloc(size * sizeof(* coef[i]));
  }

  dct_coef(size, coef);

  for (x = 0; x < size; x++)
  {
    for (i = 0; i < size; i++)
    {
      double sum = 0;
      for (j = 0; j < size; j++)
      {
        sum += input[x * size + j] * coef[j][i];
      }
      temp[x * size + i] = sum;
    }
  }

  for (y = 0; y < size; y++)
  {
    for (i = 0; i < size; i++)
    {
      double sum = 0;
      for (j = 0; j < size; j++)
      {
        sum += temp[j * size + y] * coef[j][i];
      }
      input[i * size + y] = sum;
    }
  }

  for (i = 0; i < size; i++)
  {
    free(coef[i]);
  }
  free(coef);
}



//! \}

