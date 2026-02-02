#ifndef __MCFITTING_H__
#define __MCFITTING_H__

#include <iostream>
#include <vector>

#include <TFile.h>
#include <TH1.h>
#include <TROOT.h>
#include <TCanvas.h>
#include <TObject.h>
#include <TPad.h>
#include <TPaveText.h>
#include <TLegend.h>

#include "RooAbsReal.h"
#include "RooAddPdf.h"
#include "RooCategory.h"
#include "RooConstVar.h"
#include "RooDataHist.h"
#include "RooDataSet.h"
#include "RooGaussian.h"
#include "RooHist.h"
#include "RooHistPdf.h"
#include "RooPlot.h"
#include "RooPolynomial.h"
#include "RooProduct.h"
#include "RooRealVar.h"
#include "RooSimultaneous.h"

using namespace std;
using namespace RooFit;

//std::vector<TH1*> histVector)

void mc_fitting(vector<TH1*> maxphoid_set, vector<TH1*> minphoid_set, vector<float> yield_set);



#endif // __MCFITTING_H__