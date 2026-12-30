#include "inc/GlauberEvent.h"
#include "TVectorD.h"
#include <iostream>
#include <string>
#include "TApplication.h"
#include "TFile.h"
#include "TString.h"
#include "TGraph2D.h"
#include "TStyle.h"
#include "TFile.h"
//#define _THREEGEV_
//#define _SEVENTWOGEV_
//define _SEVENTWOGEVMINBIAS_
//#define _NINETWOGEV_
#define _ELEVENFIVEGEV_
//#define _THIRTEENSEVENGEV_

using namespace std;

// Current process for running this script is to run the bash script 
// "runDataFitting.cxx" which actually just runs the RunGlauberSimulation
// script, and then load this file, and run the 
void RunDataFitting(int N, const int A, double_t a, double_t NN_crossSection, const char *fName, Option_t *option, Int_t startBin, const int pointsK, const int pointsMu, double kMin, double kMax, double muMin, double muMax){
    TGraph2D *ChiSquaredGrid = new TGraph2D();
    double_t hardness = 0;
    double_t binwidth = 1;
    TH1D *dataHist = nullptr;
    #ifdef _THREEGEV_
    TFile *f = new TFile("../data/forIan.root");
    dataHist = (TH1D*)f->Get("primaryTrackMultD");
    NN_crossSection = 28.1;
    #endif
    #ifdef _SEVENTWOGEV_
    //TFile *f = new TFile("../data/Multiplicity_26p5GeV_FXT_2020_yellow.root");
    TFile *f = new TFile("../data/TOFMult_7p2GeV_FXT_cut.root");
    dataHist = (TH1D*)f->Get("YellowBeamSyncD");
    #endif
    #ifdef _SEVENTWOGEVMINBIAS_
    TFile *f = new TFile("../data/TOFMult_7p2GeV_FXT_epde_cut.root");
    dataHist = (TH1D*)f->Get("primaryTrackMultD");
    #endif 
    #ifdef _NINETWOGEV_
    TFile *f = new TFile("../data/PrimaryTrackMult_2025_03_06_Proton_44p5GeV.root");
    dataHist = (TH1D*)f->Get("primaryTrackMultD");
    #endif
    #ifdef _ELEVENFIVEGEV_
    TFile *f = new TFile("../data/READYprimaryTrackMultiplicity_mbetof_yellowBeamSync_2024_11_21.root");
    dataHist = (TH1D*)f->Get("mb_etofD");  
    #endif
    #ifdef _THIRTEENSEVENGEV_
    TFile *f = new TFile("../data/PrimaryTrackMult_2025_03_06_Proton_100GeV.root");
    dataHist = (TH1D*)f->Get("primaryTrackMultD");
    #endif
    TFile *F = new TFile(fName, "UPDATE");
    TString opt = option;
    opt.ToLower();
    Bool_t progress = kFALSE;
    Bool_t hists = kFALSE;
    Bool_t trees = kFALSE;
    if(opt.Contains("progress")){progress = kTRUE;}
    if(opt.Contains("hists")){hists = kTRUE;}
    if(opt.Contains("trees")){trees = kTRUE;}
    if(progress){cout << "Simulation Progress: " << endl;}

    GlauberEvent *gEvent = new GlauberEvent(A, a, NN_crossSection, option);
    //gEvent->RebinMultiplicity(2);
    for(int i = 0; i < N; i++){
        gEvent->Collide();
        if(progress){
            if(i%(N/100) == 0) {cout << i/(N/100)<< "%" << endl;
        }
        }
    }
    if(progress){
        cout << "100%" << endl;
        cout << N << " collisions done!" << endl;
    }
    if(hists){
    TH1D *bHist = new TH1D();
    bHist = (TH1D*)gEvent->GetbHist();
    TH1D *Npart = new TH1D();
    Npart = (TH1D*)gEvent->GetNpartHist();
    TH1D *Ncoll = new TH1D();
    Ncoll = (TH1D*)gEvent->GetNcollHist();
    }
    if(trees){
        TTree *GlauberTree = new TTree();
        GlauberTree = (TTree*)gEvent->GetTree();
    }
    gEvent->SetStartBin(startBin);

    double_t stepK = (kMax-kMin)/pointsK;
    double_t stepMu = (muMax-muMin)/pointsMu;
    double_t muVal, kVal, ChiSquaredVal;

    cout << "Fitting Progress: " << endl;
    
    for(int muIter = 0; muIter < pointsMu; muIter++){
        muVal = muMin + muIter*stepMu;
        for(int kIter = 0; kIter < pointsK; kIter++){
            kVal = kMin + kIter*stepK;
            gEvent->GenerateMultiplicity(kVal, muVal, hardness); // last parameter is hardness
            //gEvent->GenerateMultiplicity(muVal, kVal);
            ChiSquaredVal = gEvent->ChiSquared(dataHist, binwidth); // last parameter is bin width
            ChiSquaredGrid->AddPoint(muVal, kVal, ChiSquaredVal);
            cout << "mu: " << muVal << " k: " << kVal << " Chi Squared: " << ChiSquaredVal << endl;
        }
    }
    cout << "Done!" << endl;

    const int range = ChiSquaredGrid->GetN();
    int sortedChiSquared[range];
    TMath::Sort(range, ChiSquaredGrid->GetZ(), sortedChiSquared);
    double_t optimalMu, optimalK;
    optimalMu = ChiSquaredGrid->GetX()[sortedChiSquared[range-1]];
    optimalK = ChiSquaredGrid->GetY()[sortedChiSquared[range-1]];
    cout << "Optimal Mu Value: " << optimalMu << " Optimal K value: " << optimalK << endl;
    gStyle->SetPalette(1);
    ChiSquaredGrid->SetTitle(" ; #mu; k; #chi^{2}");
    ChiSquaredGrid->SetMarkerStyle(20); 
    ChiSquaredGrid->SetMarkerSize(1);
    ChiSquaredGrid->Draw("pcol");
    
    /*cout << "Ready to draw? Press Enter to continue..." << endl;
    cin.ignore();
    cin.get();
    dataHist->Draw("histE1"); */
    gEvent->GenerateMultiplicity(optimalK, optimalMu, hardness);
    gEvent->Normalize();
    //gEvent->GetMultiplicityHist()->Draw("histE1same");
    dataHist->Write();
    TVectorD optimalParameters(3);
    optimalParameters[0] = optimalK;
    optimalParameters[1] = optimalMu;
    optimalParameters[2] = hardness;
    
    optimalParameters.Write("optimalParameters");
    F->Write();
}

int main(int argc, char* argv[]){
    if (argc != 14){
        std::cerr << "Usage: " << argv[0]
                  << " <N> <A> <a> <NN_crossSection> <filename> <option> <startBin> <pointsK> <pointsMu> <kMin> <kMax> <muMin> <muMax>" << std::endl;
        return 1;
    }
    // Parse args BEFORE TApplication (it modifies argc/argv)
    int N = std::stoi(argv[1]);
    int A = std::stoi(argv[2]);
    double a = std::stod(argv[3]);
    double NN_crossSection = std::stod(argv[4]);
    const char* fName = argv[5];
    const char* option = argv[6];
    Int_t startBin = std::stoi(argv[7]);
    int pointsK = std::stoi(argv[8]);
    int pointsMu = std::stoi(argv[9]);
    double kMin = std::stod(argv[10]);
    double kMax = std::stod(argv[11]);
    double muMin = std::stod(argv[12]);
    double muMax = std::stod(argv[13]);
    
    TApplication app("app", &argc, argv);
    RunDataFitting(N, A, a, NN_crossSection, fName, option, startBin, pointsK, pointsMu, kMin, kMax, muMin, muMax);
    return 0;
}

