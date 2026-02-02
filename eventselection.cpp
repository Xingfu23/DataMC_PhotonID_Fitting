#include <algorithm>
#include <iostream>
#include <string>
#include <vector>
#include <fstream>

#include "Math/GenVector/LorentzVector.h"
#include "Math/GenVector/PtEtaPhiE4D.h"
#include "interface/eventselection.h"

using namespace std;
using Position4_t = ROOT::Math::LorentzVector<ROOT::Math::PtEtaPhiE4D<float>>;

bool event_preselection(Position4_t a1, Position4_t a2, float met_Pt, float met_Phi, string mctype){
    int indicator = 0;
    Position4_t diphoton = a1 + a2;

    if ((a1.Pt() / diphoton.M() < 0.333) || (a2.Pt() / diphoton.M() < 0.2)) indicator += 1;
    if (mctype == "sig"){
        if (diphoton.M() < 120. || diphoton.M() > 130.) indicator += 1;
    } else if (mctype == "bkg"){
        if (diphoton.M() > 120. && diphoton.M() < 130.) indicator += 1;
    } else{
        cout << "ERROR: unknown mctype, please put 'bkg' or 'sig' in mctype" << "\n";
    }
    if (diphoton.M() == 0.) indicator += 1;
    if (a1.Pt() < 30. || a2.Pt() < 25. || met_Pt < 50.) indicator += 1;
    if (fabs(a1.Eta() > 2.5) || (fabs(a1.Eta()) < 1.57 && fabs(a1.Eta()) > 1.44)) indicator += 1;
    if (fabs(a2.Eta() > 2.5) || (fabs(a2.Eta()) < 1.57 && fabs(a2.Eta()) > 1.44)) indicator += 1;
    if (fabs(diphoton.Phi() - met_Phi) < 2.) indicator += 1;

    bool result = (indicator == 0) ? true : false;
    return result;
}

bool isFileExists_ifstream(std::string& name) {
    std::ifstream f(name.c_str());
    return f.good();
}

// bool event_preselection_bkg(Position4_t a1, Position4_t a2, float met_Pt, float met_Phi){
//     int indicator = 0;
//     Position4_t diphoton = a1 + a2;

//     if ((a1.Pt() / diphoton.M() < 0.333) || (a2.Pt() / diphoton.M() < 0.2)) indicator += 1;
//     if (diphoton.M() > 120. && diphoton.M() < 130.) indicator += 1;
//     if (diphoton.M() == 0.) indicator += 1;
//     if (a1.Pt() < 30. || a2.Pt() < 25. || met_Pt < 50.) indicator += 1;
//     if (fabs(a1.Eta() > 2.5) || (fabs(a1.Eta()) < 1.57 && fabs(a1.Eta()) > 1.44)) indicator += 1;
//     if (fabs(a2.Eta() > 2.5) || (fabs(a2.Eta()) < 1.57 && fabs(a2.Eta()) > 1.44)) indicator += 1;
//     if (fabs(diphoton.Phi() - met_Phi) < 2.) indicator += 1;

//     bool result = (indicator == 0) ? true : false;
//     return result;
// }

// bool event_preselection_sig(Position4_t a1, Position4_t a2, float met_Pt, float met_Phi){
//     int indicator = 0;
//     Position4_t diphoton = a1 + a2;

//     if ((a1.Pt() / diphoton.M() < 0.333) || (a2.Pt() / diphoton.M() < 0.2)) indicator += 1;
//     if (diphoton.M() < 120. || diphoton.M() > 130.) indicator += 1;
//     if (diphoton.M() == 0.) indicator += 1;
//     if (a1.Pt() < 30. || a2.Pt() < 25. || met_Pt < 50.) indicator += 1;
//     if (fabs(a1.Eta() > 2.5) || (fabs(a1.Eta()) < 1.57 && fabs(a1.Eta()) > 1.44)) indicator += 1;
//     if (fabs(a2.Eta() > 2.5) || (fabs(a2.Eta()) < 1.57 && fabs(a2.Eta()) > 1.44)) indicator += 1;
//     if (fabs(diphoton.Phi() - met_Phi) < 2.) indicator += 1;

//     bool result = (indicator == 0) ? true : false;
//     return result;
// }

