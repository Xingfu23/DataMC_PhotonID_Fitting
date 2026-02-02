#ifndef __EVENTSELECTION_H__
#define __EVENTSELECTION_H__

#include <algorithm>
#include <iostream>
#include <string>
#include <vector>
#include <fstream>

#include "Math/GenVector/LorentzVector.h"
#include "Math/GenVector/PtEtaPhiE4D.h"

using namespace std;
using Position4_t = ROOT::Math::LorentzVector<ROOT::Math::PtEtaPhiE4D<float>>;

bool event_preselection(Position4_t a1, Position4_t a2, float met_Pt, float met_Phi, string mctype);
bool isFileExists_ifstream(std::string& name);
// bool event_preselection_bkg(Position4_t a1, Position4_t a2, float met_Pt, float met_Phi);
// bool event_preselection_sig(Position4_t a1, Position4_t a2, float met_Pt, float met_Phi);


#endif  // __EVENTSELECTION_H