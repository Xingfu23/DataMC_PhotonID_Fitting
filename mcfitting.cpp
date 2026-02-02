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

#include "interface/mcfitting.h"

using namespace std;
using namespace RooFit;

void mc_fitting(vector<TH1*> maxphoid_set, vector<TH1*> minphoid_set, vector<float> yield_set){
    if (maxphoid_set.size() != 4) {
        cout << "Please fill the vector with bakground histograms in following order: " << "\n";
        cout << "Data, Fixed Background, Diphoton and GJet." << "\n";
        return;
    }
    if (yield_set.size()!= 4) {
        cout << "Please fill the vector with bakground yield in following order: " << "\n";
        cout << "Data, Fixed Background, Diphoton and GJet." << "\n"; 
        return;
    }

    TH1F* maxphoid_data_histo     = (TH1F*) maxphoid_set[0]->Clone();
    TH1F* maxphoid_fixed_histo    = (TH1F*) maxphoid_set[1]->Clone();
    TH1F* maxphoid_diphoton_histo = (TH1F*) maxphoid_set[2]->Clone();
    TH1F* maxphoid_gjet_histo     = (TH1F*) maxphoid_set[3]->Clone();
    TH1F* minphoid_data_histo     = (TH1F*) minphoid_set[0]->Clone();
    TH1F* minphoid_fixed_histo    = (TH1F*) minphoid_set[1]->Clone();
    TH1F* minphoid_diphoton_histo = (TH1F*) minphoid_set[2]->Clone();
    TH1F* minphoid_gjet_histo     = (TH1F*) minphoid_set[3]->Clone();

    float yd_data     = yield_set[0];
    float yd_fixedbkg    = yield_set[1];
    float yd_diphoton = yield_set[2];
    float yd_gjet     = yield_set[3];
        
    RooRealVar idmva("idmva", "idmva", -0.7, 1.);
    RooCategory channel("channel", "channel");
    channel.defineType("maxid", 1);
    channel.defineType("minid", 2);

    // Build background models
    // Model for channel1
    RooDataHist dh_max_data("dh_max_data", "dh_max_data", idmva, Import(*maxphoid_data_histo));
    RooDataHist dh_max_fixedbkg("dh_max_fixedbkg", "dh_max_fixedbkg", idmva, Import(*maxphoid_fixed_histo));
    RooDataHist dh_max_diphoton("dh_max_diphoton", "dh_max_diphoton", idmva, Import(*maxphoid_diphoton_histo));
    RooDataHist dh_max_gjet("dh_max_gjet", "dh_max_gjet", idmva, Import(*maxphoid_gjet_histo));
    RooHistPdf  pdf_max_fixedbkg("pdf_max_fixedbkg", "pdf_max_fixedbkg", idmva, dh_max_fixedbkg, 0);
    RooHistPdf  pdf_max_diphoton("pdf_max_diphoton", "pdf_max_diphoton", idmva, dh_max_diphoton, 0);
    RooHistPdf  pdf_max_gjet("pdf_max_gjet", "pdf_max_gjet", idmva, dh_max_gjet, 0);
    // Model for channel2
    RooDataHist dh_min_data("dh_min_data", "dh_min_data", idmva, Import(*minphoid_data_histo));
    RooDataHist dh_min_fixedbkg("dh_min_fixedbkg", "dh_min_fixedbkg", idmva, Import(*minphoid_fixed_histo));
    RooDataHist dh_min_diphoton("dh_min_diphoton", "dh_min_diphoton", idmva, Import(*minphoid_diphoton_histo));
    RooDataHist dh_min_gjet("dh_min_gjet", "dh_min_gjet", idmva, Import(*minphoid_gjet_histo));
    RooHistPdf  pdf_min_fixedbkg("pdf_min_fixedbkg", "pdf_min_fixedbkg", idmva, dh_min_fixedbkg, 0);
    RooHistPdf  pdf_min_diphoton("pdf_min_diphoton", "pdf_min_diphoton", idmva, dh_min_diphoton, 0);
    RooHistPdf  pdf_min_gjet("pdf_min_gjet", "pdf_min_gjet", idmva, dh_min_gjet, 0);

    // Scale factor to extract
    RooRealVar sf_fixedbkg("sf_fixedbkg", "sf_fixedbkg", 1., 0., 10.);
    RooRealVar sf_diphoton("sf_diphoton", "sf_diphoton", 1., 0., 10.);
    RooRealVar sf_gjet("sf_gjet", "sf_gjet", 1., 0., 10.);
    sf_fixedbkg.setConstant(true); // Expect for gamma plus jet and diphoton background, the other ones should be fixed.

    // Normalisation = luminosity * acceptance * efficiency
    RooRealVar data_norm("data_norm", "data_norm", yd_data);
    RooRealVar fixedbkg_norm("fixedbkg_norm", "fixedbkg_norm", yd_fixedbkg);
    RooRealVar diphoton_norm("diphoton_norm", "diphoton_norm", yd_diphoton);
    RooRealVar gjet_norm("gjet_norm", "gjet_norm", yd_gjet);

    RooProduct yield_fixed("yield_fixed", "yield_fixed", RooArgList(sf_fixedbkg, fixedbkg_norm));
    RooProduct yield_diphoton("yield_diphoton", "yield_diphoton", RooArgList(sf_diphoton, diphoton_norm));
    RooProduct yield_gjet("yield_gjet", "yield_gjet", RooArgList(sf_gjet, gjet_norm));

    RooAddPdf ch1_model("ch1_model", "ch1_model",
                         RooArgList(pdf_max_gjet, pdf_max_diphoton, pdf_max_fixedbkg),
                         RooArgList(yield_gjet, yield_diphoton, yield_fixed));
    RooAddPdf ch2_model("ch2_model", "ch2_model",
                         RooArgList(pdf_min_gjet, pdf_min_diphoton, pdf_min_fixedbkg),
                         RooArgList(yield_gjet, yield_diphoton, yield_fixed));

    // Now build the simultaneous model by adding two channels
    RooSimultaneous model("model", "model", channel);
    model.addPdf(ch1_model, "maxid");
    model.addPdf(ch2_model, "minid");

    // Joint two data sets, fit together
    RooDataHist data("data", "data", idmva, Index(channel), Import("maxid", dh_max_data), Import("minid", dh_min_data));

    model.fitTo(data, Minos(true));

    // Check fitting result
    // Print result
    cout << "Initial: " << endl;
    printf("Data Yield: %.2f, Bkg_MC: %.2f\n", yd_data, yd_gjet + yd_diphoton + yd_fixedbkg);
    printf("Gjets: %.2f, Diphoton: %.2f, FixedBkg: %.2f\n", yd_gjet, yd_diphoton, yd_fixedbkg);
    cout << "Result: " << endl;
    printf("GJets Scale Factor: %.2f\n", sf_gjet.getVal());
    printf("DiPhoton Scale Factor: %.2f\n", sf_diphoton.getVal());
    yd_gjet *= sf_gjet.getVal();
    yd_diphoton *= sf_diphoton.getVal();
    printf("Data Yield: %.2f, Bkg_MC: %.2f\n", yd_data, yd_gjet + yd_diphoton + yd_fixedbkg);
    printf("Gjets: %.2f, Diphoton: %.2f, FixedBkg: %.2f\n", yd_gjet, yd_diphoton, yd_fixedbkg);

    // Cheack PDF on Plots
    auto c_check = new TCanvas("c_check", " ", 1200, 600);
    c_check->Divide(2);

    c_check->cd(1); // channel 1
    gPad->SetGrid();
    gPad->SetTicks();
    RooPlot *frame2 = idmva.frame();
    data.plotOn(frame2, Binning(30), Cut("channel==1"));
    model.plotOn(frame2, Slice(channel, "maxid"), ProjWData(channel, data));
    frame2->Draw();

    c_check->cd(2); // channel 2
    gPad->SetGrid();
    gPad->SetTicks();
    RooPlot *frame3 = idmva.frame();
    data.plotOn(frame3, Binning(30), Cut("channel==2"));
    model.plotOn(frame3, Slice(channel, "minid"), ProjWData(channel, data));
    frame3->Draw();

    c_check->SaveAs("drawing_plot/fittingresult.pdf");
    c_check->SaveAs("drawing_plot/fittingresult.png");
}