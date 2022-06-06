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

//! \ingroup EncoderLib
//! \{

/** Constructor
 */
AQpLayer::AQpLayer(int width, int height, uint32_t uiAQPartWidth, uint32_t uiAQPartHeight)
  : m_uiAQPartWidth(uiAQPartWidth)
  , m_uiAQPartHeight(uiAQPartHeight)
  , m_uiNumAQPartInWidth((width + uiAQPartWidth - 1) / uiAQPartWidth)
  , m_uiNumAQPartInHeight((height + uiAQPartHeight - 1) / uiAQPartHeight)
  , m_acEncAQU(m_uiNumAQPartInWidth * m_uiNumAQPartInHeight, 0)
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

void AQpPreanalyzer::preanalyze( Picture* pcEPic, const int bitDepth )
{
  const CPelBuf lumaPlane = pcEPic->getOrigBuf().Y();
  const int     width     = lumaPlane.width;
  const int     height    = lumaPlane.height;
  const int     stride    = lumaPlane.stride;

  const double hpEnerPic = 1.0 / getAveragePictureEnergy(pcEPic->getOrigBuf().Y(), bitDepth);   // inverse, speed

  for ( uint32_t d = 0; d < pcEPic->aqlayer.size(); d++ )
  {
    const Pel* pLineY = lumaPlane.bufAt( 0, 0);
    AQpLayer* pcAQLayer = pcEPic->aqlayer[d];
    const uint32_t uiAQPartWidth = pcAQLayer->getAQPartWidth();
    const uint32_t uiAQPartHeight = pcAQLayer->getAQPartHeight();
    int* pcAQU = &pcAQLayer->getQPAdaptationUnit()[0];

    double dSumAct = 0.0;
    for (uint32_t y = 0; y < height; y += uiAQPartHeight)
    {
      const uint32_t uiCurrAQPartHeight = std::min(uiAQPartHeight, height - y);
      for (uint32_t x = 0; x < width; x += uiAQPartWidth, pcAQU++)
      {
        const uint32_t uiCurrAQPartWidth = std::min(uiAQPartWidth, width - x);

        const CompArea ctuArea = clipArea(CompArea(COMPONENT_Y, pcEPic->chromaFormat, Area(x, y, uiAQPartWidth, uiAQPartHeight)), pcEPic->Y());
        const CompArea fltArea = clipArea(CompArea(COMPONENT_Y, pcEPic->chromaFormat, Area(x > 0 ? x - 1 : 0, y > 0 ? y - 1 : 0, uiAQPartWidth + (x > 0 ? 2 : 1), uiAQPartHeight + (y > 0 ? 2 : 1))), pcEPic->Y());
        const CPelBuf  picOrig = pcEPic->getOrigBuf(fltArea);

        double hpEner = 0.0;

        filterAndCalculateAverageEnergies(picOrig.buf, picOrig.stride, hpEner, picOrig.height, picOrig.width, bitDepth);

        const int iQPAdapt = apprI3Log2(hpEner * hpEnerPic);

        *pcAQU = iQPAdapt;
      }
      pLineY += stride * uiCurrAQPartHeight;
    }
  }
}

double AQpPreanalyzer::getAveragePictureEnergy( const CPelBuf picOrig, const uint32_t uBitDepth )
{
  const double hpEnerPic = 16.0 * sqrt((3840.0 * 2160.0) / double(picOrig.width * picOrig.height)) * double(1 << (2 * uBitDepth - 10));
  return sqrt(hpEnerPic);   // square-root of a_pic value
}

void AQpPreanalyzer::filterAndCalculateAverageEnergies( const Pel *pSrc, const int iSrcStride, double &hpEner, const int height, const int width, const uint32_t uBitDepth /* luma bit-depth (4-16) */ )
{
  uint64_t saAct = 0;

  // skip first row as there may be a black border frame
  pSrc += iSrcStride;
  // center rows
  for (int y = 1; y < height - 1; y++)
  {
    // skip column as there may be a black border frame

    for (int x = 1; x < width - 1; x++)   // and columns
    {
      const int f = 12 * (int) pSrc[x] - 2 * ((int) pSrc[x - 1] + (int) pSrc[x + 1] + (int) pSrc[x - iSrcStride] + (int) pSrc[x + iSrcStride]) - (int) pSrc[x - 1 - iSrcStride] - (int) pSrc[x + 1 - iSrcStride] - (int) pSrc[x - 1 + iSrcStride] - (int) pSrc[x + 1 + iSrcStride];
      saAct += abs(f);
    }
    // skip column as there may be a black border frame
    pSrc += iSrcStride;
  }
  // skip last row as there may be a black border frame

  hpEner = double(saAct) / double((width - 2) * (height - 2));

  // lower limit, compensate for highpass amplification
  if (hpEner < double(1 << (uBitDepth - 4)))
  {
    hpEner = double(1 << (uBitDepth - 4));
  }
}

int AQpPreanalyzer::apprI3Log2( const double d )   // rounded 3*log2(d)
{
  return d < 1.5e-13 ? -128 : int(floor(3.0 * log(d) / log(2.0) + 0.5));
}

//! \}

