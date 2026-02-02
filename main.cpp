#include <TAxis.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <THStack.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TObject.h>
#include <TPad.h>
#include <TPaveText.h>
#include <TROOT.h>
#include <TRatioPlot.h>
#include <TString.h>
#include <TTree.h>

#include <math.h>
#include <algorithm>
#include <iostream>
#include <string>
#include <vector>

#include "Math/GenVector/LorentzVector.h"
#include "Math/GenVector/PtEtaPhiE4D.h"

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

#include "interface/eventselection.h"
#include "interface/mcfitting.h"

using namespace std;
using namespace RooFit;
using Position4_t = ROOT::Math::LorentzVector<ROOT::Math::PtEtaPhiE4D<float>>;

// common varibales
float UL16_Lumi = 35.93;
float UL17_Lumi = 41.48;
float UL18_Lumi = 59.83;
vector<float> UL_Lumi = {UL17_Lumi, UL18_Lumi, UL16_Lumi, UL16_Lumi};

string common_path       = "/eos/user/x/xisu/WorkSpace/VH_AC_Analysis/Data_MC_comparision/CMSSW_12_4_3/src/Makeplot/UL_dataset/combinedfile/";
string filepath17        = "/eos/user/x/xisu/WorkSpace/VH_AC_Analysis/Data_MC_comparision/CMSSW_12_4_3/src/Makeplot/UL_dataset/combinedfile/UL_2017"; 
string filepath18        = "/eos/user/x/xisu/WorkSpace/VH_AC_Analysis/Data_MC_comparision/CMSSW_12_4_3/src/Makeplot/UL_dataset/combinedfile/UL_2018";
string filepath16preVFP  = "/eos/user/x/xisu/WorkSpace/VH_AC_Analysis/Data_MC_comparision/CMSSW_12_4_3/src/Makeplot/UL_dataset/combinedfile/UL_2016preVFP";
string filepath16postVFP = "/eos/user/x/xisu/WorkSpace/VH_AC_Analysis/Data_MC_comparision/CMSSW_12_4_3/src/Makeplot/UL_dataset/combinedfile/UL_2016postVFP";

// Reading Tree variables
float weight;
float dipho_leadPt, dipho_leadEta, dipho_leadPhi, dipho_leadE, dipho_leadIDMVA;
float dipho_leadR9, dipho_lead_sieie, dipho_lead_hoe, dipho_lead_sigmaEoE, leadSCeta;
float dipho_subleadPt, dipho_subleadEta, dipho_subleadPhi, dipho_subleadE, dipho_subleadIDMVA; 
float dipho_subleadR9, dipho_sublead_sieie, dipho_sublead_hoe, dipho_sublead_sigmaEoE, subleadSCeta;
float met_Pt, met_Phi, met_sumEt, met_Sig, met_RealSig;
float n_jets, jet_Pt[15], jet_Eta[15], jet_Phi[15], jet_E[15], jet_deepbtag[15];

//Reading Tree functions
void SettingBranch_Photon(TTree *tree);
void SettingBranch_MET(TTree *tree);
void SettingBranch_Jet(TTree *tree);


int main() {
    /* 
        * For this part, here we only output histogram after doning event selection, data-driven and applying scale factor. 
    */


    // Booking histograms
    // Data
    TH1F *maxphoid_data_histo     = new TH1F("maxphoid_data_histo"," ", 30, -0.7, 1.);
    TH1F *minphoid_data_histo     = new TH1F("minphoid_data_histo"," ", 30, -0.7, 1.);
    
    // SM Background
    TH1F *maxphoid_diphoton_histo = new TH1F("maxphoid_diphoton_histo"," ", 30, -0.7, 1.);
    TH1F *maxphoid_ggh_histo      = new TH1F("maxphoid_ggh_histo"," ", 30, -0.7, 1.);
    TH1F *maxphoid_tth_histo      = new TH1F("maxphoid_tth_histo", " ", 30, -0.7, 1.);
    TH1F *maxphoid_vbf_histo      = new TH1F("maxphoid_vbf_histo", " ", 30, -0.7, 1.);
    TH1F *maxphoid_DY_histo       = new TH1F("maxphoid_DY_histo", " ", 30, -0.7, 1.);
    TH1F *maxphoid_diboson_histo  = new TH1F("maxphoid_diboson_histo", " ", 30, -0.7, 1.);
    TH1F *maxphoid_top_histo      = new TH1F("maxphoid_top_histo", " ", 30, -0.7, 1.);
    TH1F *maxphoid_gjet_histo     = new TH1F("maxphoid_gjet_histo", " ", 30, -0.7, 1.);
    TH1F *maxphoid_origgjet_histo = new TH1F("maxphoid_origgjet_histo", " ", 30, -0.7, 1.);

    TH1F *minphoid_diphoton_histo = new TH1F("minphoid_diphoton_histo"," ", 30, -0.7, 1.);
    TH1F *minphoid_ggh_histo      = new TH1F("minphoid_ggh_histo"," ", 30, -0.7, 1.);
    TH1F *minphoid_tth_histo      = new TH1F("minphoid_tth_histo", " ", 30, -0.7, 1.);
    TH1F *minphoid_vbf_histo      = new TH1F("minphoid_vbf_histo", " ", 30, -0.7, 1.);
    TH1F *minphoid_DY_histo       = new TH1F("minphoid_DY_histo", " ", 30, -0.7, 1.);
    TH1F *minphoid_diboson_histo  = new TH1F("minphoid_diboson_histo", " ", 30, -0.7, 1.);
    TH1F *minphoid_top_histo      = new TH1F("minphoid_top_histo", " ", 30, -0.7, 1.);
    TH1F *minphoid_gjet_histo     = new TH1F("minphoid_gjet_histo", " ", 30, -0.7, 1.);
    TH1F *minphoid_origgjet_histo = new TH1F("minphoid_origgjet_histo", " ", 30, -0.7, 1.);

    // SM Higgs 
    TH1F *maxphoid_zh_histo = new TH1F("maxphoid_zh_histo", " ", 30, -0.7, 1.);
    TH1F *maxphoid_wh_histo = new TH1F("maxphoid_wh_histo", " ", 30, -0.7, 1.);

    TH1F *minphoid_zh_histo = new TH1F("minphoid_zh_histo", " ", 30, -0.7, 1.);
    TH1F *minphoid_wh_histo = new TH1F("minphoid_wh_histo", " ", 30, -0.7, 1.);

    //* Data processing
    //* Store information Max photon ID locates in sideband region of data in vector: MaxPhoID_Data_SidebandRegion
    //* This information will be used in generating gamma plus jet background (data-dirven method)  


    //* Import data, each file needs to fill all the file path of each era
    // example:
    vector<string> filetypelist_data = {
        filepath17 + "/data/2017UL_data.root",
        filepath18 + "/data/2018UL_data.root",
        filepath16preVFP + "/data/2016preVFPUL_data.root",
        filepath16postVFP + "/data/2016postVFPUL_data.root"
    };
    // vector<string> filetypelist_data = {filepath17 + "/data/2017UL_data.root"};

    // Store information Max photon ID locates in sideband region of data in vector: MaxPhoID_Data_SidebandRegion
    // This information will be used in generating gamma plus jet background (data-dirven method)
    vector<float> maxphoid_sideregion_data_17;
    vector<float> maxphoid_sideregion_data_18;
    vector<float> maxphoid_sideregion_data_16preVFP;
    vector<float> maxphoid_sideregion_data_16postVFP;

    // Construct array of each years histograms: data
    TH1F *maxphoid_data_subhisto[4];
    TH1F *minphoid_data_subhisto[4];                                                                                          

    // Reading data file and extract tree contents.
    for (unsigned int data_entry = 0; data_entry < filetypelist_data.size(); data_entry++) {
        string filename = filetypelist_data.at(data_entry);
        TFile *file = TFile::Open(filename.c_str());
        TTree *tree;  
        cout << "Import Data Filename: " << filename << "\n";
        file->GetObject("tagsDumper/trees/Data_13TeV_RECO_VH_MET_Tag0", tree);
        SettingBranch_Photon(tree);
        SettingBranch_MET(tree);
        SettingBranch_Jet(tree);

        // Booking the subhistogram for each era;
        maxphoid_data_subhisto[data_entry] = new TH1F(Form("maxphoid_data_subhisto_%d", data_entry), " ", 30, -0.7, 1.);
        minphoid_data_subhisto[data_entry] = new TH1F(Form("minphoid_data_subhisto_%d", data_entry), " ", 30, -0.7, 1.);

        // Loop over events
        //for (unsigned int evt_entry=0; evt_entry < 100; evt_entry++) {
        for (unsigned int evt_entry=0; evt_entry < tree->GetEntries(); evt_entry++) {
            tree->GetEntry(evt_entry);
            Position4_t photon1, photon2, diphoton;
            float max_phoid, min_phoid;

            photon1.SetCoordinates(dipho_leadPt, dipho_leadEta, dipho_leadPhi, dipho_leadE);
            photon2.SetCoordinates(dipho_subleadPt, dipho_subleadEta, dipho_subleadPhi, dipho_subleadE);
            diphoton = photon1 + photon2;
            max_phoid = max(dipho_leadIDMVA, dipho_subleadIDMVA);
            min_phoid = min(dipho_leadIDMVA, dipho_subleadIDMVA);

            // Event Selection: kinematic
            if ( !(event_preselection(photon1, photon2, met_Pt, met_Phi, "bkg"))) continue;
            
            // Store the information of data's max photon ID in sideband region.
            if ((min_phoid > -1. && min_phoid < -0.7) && (max_phoid > -0.7 && max_phoid < 1.)) {
                switch(data_entry) {
                    case 0:
                        maxphoid_sideregion_data_17.push_back(max_phoid); 
                        break;
                    case 1:
                        maxphoid_sideregion_data_18.push_back(max_phoid);
                        break;
                    case 2:
                        maxphoid_sideregion_data_16preVFP.push_back(max_phoid);
                        break;
                    case 3:
                        maxphoid_sideregion_data_16postVFP.push_back(max_phoid);
                }
            }

            // Event Selection: photon id
            if (min_phoid < -0.7 || max_phoid < -0.7) continue;

            // Fill the histograms
            maxphoid_data_subhisto[data_entry]->Fill(max_phoid);
            minphoid_data_subhisto[data_entry]->Fill(min_phoid);
        }
        // Add the subhistogram into main histograms
        maxphoid_data_histo->Add(maxphoid_data_subhisto[data_entry]);
        minphoid_data_histo->Add(minphoid_data_subhisto[data_entry]);

        file->Close();
    }

    // *Signal MC processing (zh/wh)
    vector<string> filetypelist_zh = {
        filepath17 + "/zh/2017UL_zh.root",
        filepath18 + "/zh/2018UL_zh.root",
        filepath16preVFP + "/zh/2016preVFPUL_zh.root",
        filepath16postVFP + "/zh/2016postVFPUL_zh.root"
    };
    vector<string> filetypelist_wh = {
        filepath17 + "/wh/2017UL_wh.root",
        filepath18 + "/wh/2018UL_wh.root",
        filepath16preVFP + "/wh/2016preVFPUL_wh.root",
        filepath16postVFP + "/wh/2016postVFPUL_wh.root"
    };
    vector<vector<string>> sig_list = {filetypelist_zh, filetypelist_wh};

    string sigmc_path = "tagsDumper/trees";
    vector<string> sigmc_signame = {"/zh_125_13TeV_RECO_VH_MET_Tag0", "/wh_125_13TeV_RECO_VH_MET_Tag0"};
    
    // Looping the filetype_list and reading all the signal file
    for (unsigned int sig_entry = 0; sig_entry < sig_list.size(); sig_entry++) {
        // Construct array of each years histograms: background.
        TH1F *maxphoid_sig_subhisto[4];
        TH1F *minphoid_sig_subhisto[4];

        for (unsigned int era_entry = 0; era_entry < sig_list[sig_entry].size(); era_entry++) {
            string filename = sig_list[sig_entry][era_entry];
            TFile *file = new TFile(filename.c_str());
            TTree *tree;
            string mc_route = sigmc_path + sigmc_signame[sig_entry];
            cout << "Import Signal Filename: " << filename << "\n";
            if(!(isFileExists_ifstream(filename))){
                cout << "Reading Error!" << "\n";
                cout << "Please check import file route." << "\n";
                return 0;
                break;
            }
            file->GetObject(mc_route.c_str(), tree);

            SettingBranch_Photon(tree);
            SettingBranch_MET(tree);
            SettingBranch_Jet(tree);

            // Booking the subhistogram for each file in specific type background list
            maxphoid_sig_subhisto[era_entry] = new TH1F(Form("maxphoid_sig_subhisto_%d", era_entry), " ", 30, -0.7, 1.);
            minphoid_sig_subhisto[era_entry] = new TH1F(Form("minphoid_sig_subhisto_%d", era_entry), " ", 30, -0.7, 1.);

            // Loop over the events
            //for (unsigned int evt_entry=0; evt_entry < 100; evt_entry++) {
            for (unsigned int evt_entry=0; evt_entry < tree->GetEntries(); evt_entry++) {
                tree->GetEntry(evt_entry);

                Position4_t photon1, photon2, diphoton;
                float max_phoid, min_phoid;

                photon1.SetCoordinates(dipho_leadPt, dipho_leadEta, dipho_leadPhi, dipho_leadE);
                photon2.SetCoordinates(dipho_subleadPt, dipho_subleadEta, dipho_subleadPhi, dipho_subleadE);
                diphoton = photon1 + photon2;
                max_phoid = max(dipho_leadIDMVA, dipho_subleadIDMVA);
                min_phoid = min(dipho_leadIDMVA, dipho_subleadIDMVA);

                // Event Selection: kinematic
                if ( !(event_preselection(photon1, photon2, met_Pt, met_Phi, "sig"))) continue;

                // Event Selection: photon id
                if (min_phoid < -0.7 || max_phoid < -0.7) continue;

                // Calulate event weight
                float evt_weight = weight * UL_Lumi[era_entry];

                // Fill the hsitograms
                maxphoid_sig_subhisto[era_entry]->Fill(max_phoid, evt_weight);
                minphoid_sig_subhisto[era_entry]->Fill(min_phoid, evt_weight); 
            }

            // Add the subhistogram into main histograms
            switch(sig_entry) {
                case 0: // zh
                    maxphoid_zh_histo->Add(maxphoid_sig_subhisto[era_entry]);
                    minphoid_zh_histo->Add(minphoid_sig_subhisto[era_entry]);
                    break;
                case 1: // wh
                    maxphoid_wh_histo->Add(maxphoid_sig_subhisto[era_entry]);
                    minphoid_wh_histo->Add(minphoid_sig_subhisto[era_entry]);
                    break;
            }
            file->Close();
        }
    }

    // *Background MC processing (without the gamma plus jet)
    vector<string> filetypelist_diphoton = {filepath17 + "/diphoton/2017UL_diphoton.root",
                                            filepath18 + "/diphoton/2018UL_diphoton.root", 
                                            filepath16preVFP + "/diphoton/2016preVFPUL_diphoton.root",
                                            filepath16postVFP + "/diphoton/2016postVFPUL_diphoton.root"};

    vector<string> filetypelist_ggh      = {filepath17 + "/ggh125/2017UL_ggh125.root",
                                            filepath18 + "/ggh125/2018UL_ggh125.root",
                                            filepath16preVFP + "/ggh125/2016preVFPUL_ggh125.root",
                                            filepath16postVFP + "/ggh125/2016postVFPUL_ggh125.root"};

    vector<string> filetypelist_tth      = {filepath17 + "/tth125/2017UL_tth125.root", 
                                            filepath18 + "/tth125/2018UL_tth125.root",
                                            filepath16preVFP + "/tth125/2016preVFPUL_tth125.root",
                                            filepath16postVFP + "/tth125/2016postVFPUL_tth125.root"};

    vector<string> filetypelist_vbf      = {filepath17 + "/vbf125/2017UL_vbf125.root",
                                            filepath18 + "/vbf125/2018UL_vbf125.root",
                                            filepath16preVFP + "/vbf125/2016preVFPUL_vbf125.root",
                                            filepath16postVFP + "/vbf125/2016postVFPUL_vbf125.root"};

    vector<string> filetypelist_DY       = {filepath17 + "/DY/2017UL_DY.root",
                                            filepath18 + "/DY/2018UL_DY.root",
                                            filepath16preVFP + "/DY/2016preVFPUL_DY.root",
                                            filepath16postVFP + "/DY/2016postVFPUL_DY.root"};

    vector<string> filetypelist_diboson  = {filepath17 + "/diboson/2017UL_diboson.root",
                                            filepath18 + "/diboson/2018UL_diboson.root",
                                            filepath16preVFP + "/diboson/2016preVFPUL_diboson.root",
                                            filepath16postVFP + "/diboson/2016postVFPUL_diboson.root"};

    vector<string> filetypelist_top      = {filepath17 + "/top/2017UL_top.root",
                                            filepath17 + "/top/2017UL_top.root", //TODO repacle UL18 here
                                            filepath16preVFP + "/top/2016preVFPUL_top.root",
                                            filepath16postVFP + "/top/2016postVFPUL_top.root"};

    vector<string> filetypelist_origgjet = {filepath17 + "/gjet/2017UL_gjet.root",
                                            filepath18 + "/gjet/2018UL_gjet.root",
                                            // filepath17 + "/gjet/2017UL_gjet.root",
                                            filepath16preVFP + "/gjet/2016preVFPUL_gjet.root",
                                            filepath16postVFP + "/gjet/2016postVFPUL_gjet.root"};
                                        

    vector<vector<string>> bkg_list = {filetypelist_diphoton,
                                       filetypelist_ggh,
                                       filetypelist_tth,
                                       filetypelist_vbf,
                                       filetypelist_DY,
                                       filetypelist_diboson,
                                       filetypelist_top,
                                       filetypelist_origgjet};
    string mc_path = "tagsDumper/trees";
    vector<string> mc_bkgname = {"/diphoton_13TeV_RECO_VH_MET_Tag0",
                                 "/ggh_125_13TeV_RECO_VH_MET_Tag0",
                                 "/tth_125_13TeV_RECO_VH_MET_Tag0",
                                 "/vbf_125_13TeV_RECO_VH_MET_Tag0",
                                 "/DY_13TeV_RECO_VH_MET_Tag0",
                                 "/diboson_13TeV_RECO_VH_MET_Tag0",
                                 "/top_13TeV_RECO_VH_MET_Tag0",
                                 "/gjets_13TeV_RECO_VH_MET_Tag0"
                                };
    
    // Looping the filetype_list and reading all the background file
    for (unsigned int bkg_entry = 0; bkg_entry < bkg_list.size(); bkg_entry++) {
        // Construct array of each years histograms: background.
        TH1F *maxphoid_bkg_subhisto[4];
        TH1F *minphoid_bkg_subhisto[4];

        for (unsigned int era_entry = 0; era_entry < bkg_list[bkg_entry].size(); era_entry++) {
            string filename = bkg_list[bkg_entry][era_entry];
            TFile *file = new TFile(filename.c_str());
            TTree *tree;
            string mc_route = mc_path + mc_bkgname[bkg_entry];
            cout << "Import Background Filename: " << filename << "\n";
            if (!(isFileExists_ifstream(filename))) {
                cout << "Reading Error!" << "\n";
                cout << "Please check import file route." << "\n";
                return 0;
                break;
            } 
            file->GetObject(mc_route.c_str(), tree);

            SettingBranch_Photon(tree);
            SettingBranch_MET(tree);
            SettingBranch_Jet(tree);

            // Booking the subhistogram for each file in specific type background list
            maxphoid_bkg_subhisto[era_entry] = new TH1F(Form("maxphoid_bkg_subhisto_%d", era_entry), " ", 30, -0.7, 1.);
            minphoid_bkg_subhisto[era_entry] = new TH1F(Form("minphoid_bkg_subhisto_%d", era_entry), " ", 30, -0.7, 1.);

            // Loop over the events
            // for (unsigned int evt_entry=0; evt_entry < 100; evt_entry++) {
            for (unsigned int evt_entry=0; evt_entry < tree->GetEntries(); evt_entry++) {
                tree->GetEvent(evt_entry);

                Position4_t photon1, photon2, diphoton;
                float max_phoid, min_phoid;
                
                photon1.SetCoordinates(dipho_leadPt, dipho_leadEta, dipho_leadPhi, dipho_leadE);
                photon2.SetCoordinates(dipho_subleadPt, dipho_subleadEta, dipho_subleadPhi, dipho_subleadE);
                diphoton = photon1 + photon2;
                max_phoid = max(dipho_leadIDMVA, dipho_subleadIDMVA);
                min_phoid = min(dipho_leadIDMVA, dipho_subleadIDMVA);

                // Event Selection: kinematic
                if ( !(event_preselection(photon1, photon2, met_Pt, met_Phi, "bkg"))) continue;

                // Event Selection: photon id
                if (min_phoid < -0.7 || max_phoid < -0.7) continue;

                // Calulate event weight
                float evt_weight = weight * UL_Lumi[era_entry];

                // Fill the hsitograms
                maxphoid_bkg_subhisto[era_entry]->Fill(max_phoid, evt_weight);
                minphoid_bkg_subhisto[era_entry]->Fill(min_phoid, evt_weight); 
            }

            // Add the subhistogram into main histograms
            switch (bkg_entry) {
                case 0: // diphoton
                    maxphoid_diphoton_histo->Add(maxphoid_bkg_subhisto[era_entry]);
                    minphoid_diphoton_histo->Add(minphoid_bkg_subhisto[era_entry]);
                    break;
                case 1: // ggh
                    maxphoid_ggh_histo->Add(maxphoid_bkg_subhisto[era_entry]);
                    minphoid_ggh_histo->Add(minphoid_bkg_subhisto[era_entry]);
                    break;
                case 2: // tth
                    maxphoid_tth_histo->Add(maxphoid_bkg_subhisto[era_entry]);
                    minphoid_tth_histo->Add(maxphoid_bkg_subhisto[era_entry]);
                    break;
                case 3: // vbf
                    maxphoid_vbf_histo->Add(maxphoid_bkg_subhisto[era_entry]);
                    minphoid_vbf_histo->Add(minphoid_bkg_subhisto[era_entry]);
                    break;
                case 4: // Drell-Yen
                    maxphoid_DY_histo->Add(maxphoid_bkg_subhisto[era_entry]);
                    minphoid_DY_histo->Add(minphoid_bkg_subhisto[era_entry]);
                    break;
                case 5: // diboson
                    maxphoid_diboson_histo->Add(maxphoid_bkg_subhisto[era_entry]);
                    minphoid_diboson_histo->Add(minphoid_bkg_subhisto[era_entry]);
                    break;
                case 6: // top
                    maxphoid_top_histo->Add(maxphoid_bkg_subhisto[era_entry]);
                    minphoid_top_histo->Add(minphoid_bkg_subhisto[era_entry]);
                    break;
                case 7: // original gamma plus jet (QCD)
                    maxphoid_origgjet_histo->Add(maxphoid_bkg_subhisto[era_entry]);
                    minphoid_origgjet_histo->Add(minphoid_bkg_subhisto[era_entry]);
                    break;
            }
            file->Close();
        }
    } 
    // Fixed background for calaulating scale factor of diphoton and gamma plus jet background
    TH1F *maxphoid_fixedbkg_histo = new TH1F("maxPhoID_fixedbkg_histo", " ", 30, -0.7, 1.);
    maxphoid_fixedbkg_histo->Add(maxphoid_ggh_histo);
    maxphoid_fixedbkg_histo->Add(maxphoid_tth_histo);
    maxphoid_fixedbkg_histo->Add(maxphoid_vbf_histo);
    maxphoid_fixedbkg_histo->Add(maxphoid_DY_histo);
    maxphoid_fixedbkg_histo->Add(maxphoid_diboson_histo);
    maxphoid_fixedbkg_histo->Add(maxphoid_top_histo);
    TH1F *minphoid_fixedbkg_histo = new TH1F("minPhoID_fixedbkg_histo", " ", 30, -0.7, 1.);
    minphoid_fixedbkg_histo->Add(minphoid_ggh_histo);
    minphoid_fixedbkg_histo->Add(minphoid_tth_histo);
    minphoid_fixedbkg_histo->Add(minphoid_vbf_histo);
    minphoid_fixedbkg_histo->Add(minphoid_DY_histo);
    minphoid_fixedbkg_histo->Add(minphoid_diboson_histo);
    minphoid_fixedbkg_histo->Add(minphoid_top_histo);


    // Background MC processing (gamma plus jet, which will using data-driven method)
    // In this part we need to using data-dirven method to describe gamma + jets background.
    // We will using the sideband region(min photon id between -0.7 and -1., Max photon id bigger than 0.7) of data
    // to replace the gamma + jet background in signal-like region(min and max photon id between -0.7 and 1.)
    // In the end, we will using fitting method to recalculating scale factor for gamma plus jet and diphoton background.

    // Firstly, for each Maxphoton ID we need to generate a corresponding Min photon ID from fake photon PDF, which is generating from the
    // gamma plus jets event. After get the Min photon ID, we need to calculate the corresponding pre-event weight
    vector<string> filetypelist_gjet = {filepath17 + "/gjet/2017UL_gjet.root",
                                        filepath18 + "/gjet/2018UL_gjet.root",
                                        filepath16preVFP + "/gjet/2016preVFPUL_gjet.root",
                                        filepath16postVFP + "/gjet/2016postVFPUL_gjet.root"}; 

    // Booking histogram for gjet in each era
    TH1F *maxphoid_gjet_subhisto[4];
    TH1F *minphoid_gjet_subhisto[4];

    // Booking histogram and realtive subhistogram for fake photon ID from gamma plus jets
    TH1F *fakephotongjet_histo = new TH1F("fakephotongjet_histo", " ", 30, -0.9, 1.);
    TH1F *fakephotongjet_subhisto[4];

    // Reading the gamma plus jets files to get fake photon ID PDF.
    for (unsigned int era_entry=0; era_entry < filetypelist_gjet.size(); era_entry++) {
        string filename = filetypelist_gjet.at(era_entry);
        TFile *file = new TFile(filename.c_str());
        TTree *tree;
        string mc_route = mc_path + "/gjets_13TeV_RECO_VH_MET_Tag0";
        cout << "Import Background Filename: " << filename << "\n";
        if (!(isFileExists_ifstream(filename))) {
            cout << "Reading Error!" << "\n";
            cout << "Please check import file route." << "\n";
            return 0;
            break;
        } 
        file->GetObject(mc_route.c_str(), tree);
        SettingBranch_Photon(tree);
        SettingBranch_MET(tree);
        float dipho_lead_prompt, dipho_sublead_prompt;
        tree->SetBranchAddress("dipho_lead_prompt", &dipho_lead_prompt);
        tree->SetBranchAddress("dipho_sublead_prompt", &dipho_sublead_prompt);

        fakephotongjet_subhisto[era_entry] = new TH1F(Form("fakephotongjet_subhisto_%d", era_entry), " ", 30, -0.9, 1.);

        // Loop over the events
        //for (unsigned int evt_entry=0; evt_entry < 100; evt_entry++) {
        for (unsigned int evt_entry=0; evt_entry < tree->GetEntries(); evt_entry++) {
            tree->GetEntry(evt_entry);

        
            Position4_t photon1, photon2;
            photon1.SetCoordinates(dipho_leadPt, dipho_leadEta, dipho_leadPhi, dipho_leadE);
            photon2.SetCoordinates(dipho_subleadPt, dipho_subleadEta, dipho_subleadPhi, dipho_subleadE);

            // Event Selection: kinematic
            if ( !(event_preselection(photon1, photon2, met_Pt, met_Phi, "bkg"))) continue;
            // Event Selection: photon id
            if (dipho_leadIDMVA < -0.9 || dipho_subleadIDMVA < -0.9) continue;

            // Selecting the fake photon candidates
            float evt_weight = weight * UL_Lumi[era_entry]; 
            if (dipho_lead_prompt != 1 && dipho_sublead_prompt != 1) {
                fakephotongjet_subhisto[era_entry]->Fill(min(dipho_leadIDMVA, dipho_subleadIDMVA), evt_weight);
            } else if (dipho_lead_prompt != 1 && dipho_sublead_prompt == 1) {
                fakephotongjet_subhisto[era_entry]->Fill(dipho_leadIDMVA, evt_weight);
            } else if (dipho_lead_prompt == 1 && dipho_sublead_prompt != 1) {
                fakephotongjet_subhisto[era_entry]->Fill(dipho_subleadIDMVA, evt_weight);
            } else {
                continue;
            }
        }
        fakephotongjet_histo->Add(fakephotongjet_subhisto[era_entry]);
        file->Close();
    }

    // Normalise the fake photon histo
    // And next we try to use 7th order polynomial to fit histogram to get fake photon PDF.
    fakephotongjet_histo->Scale(1. / fakephotongjet_histo->Integral());
    TF1 *fakephotonPDF_fit = new TF1("fakephotonPDF_fit", "pol7", -0.9, 1.);
    fakephotongjet_histo->Fit(fakephotonPDF_fit);

    // Here we using max photon id in data sideband region with pre-event weight to simulate gamma plus jets background's max photon id
    // And the min photon is generate from fake photon PDF within region [-0.7, max photon id]
    for (unsigned int era_entry = 0; era_entry < filetypelist_gjet.size(); era_entry++) {
            
        // Booking the subhistogram
        maxphoid_gjet_subhisto[era_entry] = new TH1F(Form("maxphoid_gjet_subhisto_%d", era_entry), " ", 30, -0.7, 1.);
        minphoid_gjet_subhisto[era_entry] = new TH1F(Form("minphoid_gjet_subhisto_%d", era_entry), " ", 30, -0.7, 1.);

        vector<float> maxphoid_sideregion_data;
        switch(era_entry) {
            case 0:
                maxphoid_sideregion_data = maxphoid_sideregion_data_17;
                break;
            case 1:
                maxphoid_sideregion_data = maxphoid_sideregion_data_18;
                break;
            case 2:
                maxphoid_sideregion_data = maxphoid_sideregion_data_16preVFP;
                break;
            case 3:
                maxphoid_sideregion_data = maxphoid_sideregion_data_16postVFP;
        }
        
        // Getting max photon id and min photon id in data sideband region.
        for (unsigned int evt_entry=0; evt_entry < maxphoid_sideregion_data.size(); evt_entry++) {
            float max_phoid, min_phoid;
            float preevent_weight;
            max_phoid = maxphoid_sideregion_data.at(evt_entry);
            preevent_weight = (fakephotonPDF_fit->Integral(-0.7, max_phoid) / fakephotonPDF_fit->Integral(-0.9, -0.7));
            maxphoid_gjet_subhisto[era_entry]->Fill(max_phoid, preevent_weight);

            // min photon ID is generate from Fake photon PDF in a range of [side-band cut value = -0.7, max_phoid]
            min_phoid = fakephotonPDF_fit->GetRandom(-0.7, max_phoid);
            minphoid_gjet_subhisto[era_entry]->Fill(min_phoid, preevent_weight);
        }

        maxphoid_gjet_histo->Add(maxphoid_gjet_subhisto[era_entry]);
        minphoid_gjet_histo->Add(minphoid_gjet_subhisto[era_entry]);
    }

    // In this section we try to calculate scale factor for gamma plus jets and diphoton backgrounds.
    // By altering gamma plus jets and diphoton background which will fit to data simultaneously.
    // Recording the data yield
    float yd_data     = maxphoid_data_histo -> Integral();
    float yd_diphoton = maxphoid_diphoton_histo -> Integral();
    float yd_fixedbkg = maxphoid_fixedbkg_histo -> Integral();
    float yd_gjet     = maxphoid_gjet_histo -> Integral();

    vector<float> yield_set = {yd_data, yd_fixedbkg, yd_diphoton, yd_gjet};
    vector<TH1*> maxphoid_set = {maxphoid_data_histo, maxphoid_fixedbkg_histo, maxphoid_diphoton_histo, maxphoid_gjet_histo};
    vector<TH1*> minphoid_set = {minphoid_data_histo, minphoid_fixedbkg_histo, minphoid_diphoton_histo, minphoid_gjet_histo};

    mc_fitting(maxphoid_set, minphoid_set, yield_set);

    // Setting output file
    // The output file will store the max and min photon id for each type of file.
    TFile *phoid_file = new TFile("drawing_plot/phid_file.root", "RECREATE");
    maxphoid_data_histo     -> Write();
    maxphoid_zh_histo       -> Write();
    maxphoid_wh_histo       -> Write();
    maxphoid_diphoton_histo -> Write();
    maxphoid_ggh_histo      -> Write();
    maxphoid_tth_histo      -> Write();              
    maxphoid_vbf_histo      -> Write();                         
    maxphoid_DY_histo       -> Write();                            
    maxphoid_diboson_histo  -> Write();  
    maxphoid_gjet_histo     -> Write();  
    maxphoid_top_histo      -> Write();  
    maxphoid_origgjet_histo -> Write();  

    minphoid_data_histo     -> Write();
    minphoid_zh_histo       -> Write();
    minphoid_wh_histo       -> Write();
    minphoid_diphoton_histo -> Write();
    minphoid_ggh_histo      -> Write();
    minphoid_tth_histo      -> Write();              
    minphoid_vbf_histo      -> Write();                         
    minphoid_DY_histo       -> Write();                            
    minphoid_diboson_histo  -> Write();
    minphoid_gjet_histo     -> Write();
    minphoid_top_histo      -> Write();  
    minphoid_origgjet_histo -> Write();

    fakephotongjet_histo    -> Write(); 
    fakephotonPDF_fit       -> Write(); 

    phoid_file->Close();
    return 0;
}



void SettingBranch_Photon(TTree *tree) {
    tree->SetBranchAddress("weight", &weight);
    tree->SetBranchAddress("dipho_leadPt", &dipho_leadPt);
    tree->SetBranchAddress("dipho_leadEta", &dipho_leadEta);
    tree->SetBranchAddress("dipho_leadPhi", &dipho_leadPhi);
    tree->SetBranchAddress("dipho_leadE", &dipho_leadE);
    tree->SetBranchAddress("dipho_leadR9", &dipho_leadR9);
    tree->SetBranchAddress("dipho_lead_sieie", &dipho_lead_sieie);
    tree->SetBranchAddress("dipho_lead_hoe", &dipho_lead_hoe);
    tree->SetBranchAddress("dipho_lead_sigmaEoE", &dipho_lead_sigmaEoE);
    tree->SetBranchAddress("dipho_leadIDMVA", &dipho_leadIDMVA);
    tree->SetBranchAddress("leadSCeta", &leadSCeta);
    tree->SetBranchAddress("dipho_subleadPt", &dipho_subleadPt);
    tree->SetBranchAddress("dipho_subleadEta", &dipho_subleadEta);
    tree->SetBranchAddress("dipho_subleadPhi", &dipho_subleadPhi);
    tree->SetBranchAddress ("dipho_subleadE", &dipho_subleadE);
    tree->SetBranchAddress("dipho_subleadR9", &dipho_subleadR9);
    tree->SetBranchAddress("dipho_sublead_sieie", &dipho_sublead_sieie);
    tree->SetBranchAddress("dipho_sublead_hoe", &dipho_sublead_hoe);
    tree->SetBranchAddress("dipho_sublead_sigmaEoE", &dipho_sublead_sigmaEoE);
    tree->SetBranchAddress("dipho_subleadIDMVA", &dipho_subleadIDMVA);
    tree->SetBranchAddress("subleadSCeta", &subleadSCeta);
}

void SettingBranch_MET(TTree *tree) {
    tree->SetBranchAddress("met_Pt", &met_Pt);
    tree->SetBranchAddress("met_Phi", &met_Phi);
    tree->SetBranchAddress("met_sumEt", &met_sumEt);
    tree->SetBranchAddress("met_Sig", &met_Sig);
    tree->SetBranchAddress("met_RealSig", &met_RealSig);
}

void SettingBranch_Jet(TTree *tree) {
    tree->SetBranchAddress("n_jets", &n_jets);
    for (int jet_num = 0; jet_num < 15; jet_num++) {
        tree->SetBranchAddress(Form("jet%d_Pt", jet_num + 1), &jet_Pt[jet_num]);
        tree->SetBranchAddress(Form("jet%d_Eta", jet_num + 1), &jet_Eta[jet_num]);
        tree->SetBranchAddress(Form("jet%d_Phi", jet_num + 1), &jet_Phi[jet_num]);
        tree->SetBranchAddress(Form("jet%d_E", jet_num + 1), &jet_E[jet_num]);
        tree->SetBranchAddress(Form("jet%d_deepbtag", jet_num + 1), &jet_deepbtag[jet_num]);
    }
}