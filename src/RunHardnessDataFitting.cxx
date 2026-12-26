#include "GlauberEvent.cxx"
#include "TVectorD.h"
#include "TFile.h"
#include "TString.h"
#include "TGraph2D.h"
#include "TStyle.h"
#include "TF1.h"
#include <vector>

//#define _THREEGEV_
//#define _NINETWOGEV_
//define _ELEVENFIVEGEVMB_
#define _ELEVENFIVEGEVYBS_
//#define _THIRTEENSEVENGEV_

void RunHardnessDataFitting(int N, const int A, double_t a, double_t NN_crossSection, const char *fName, Option_t *option, Int_t startBin, double kMin, double kMax, double xMin, double xMax, int pointsK, int pointsMu, int pointsX){
    //double pointsK = 10, pointsMu = 20, pointsX = 10;
    Int_t binWidth = 1;
    
    TH1D *dataHist = nullptr;
    #ifdef _THREEGEV_
    TFile *f = new TFile("../data/forIan.root");
    dataHist = (TH1D*)f->Get("primaryTrackMultD");
    NN_crossSection = 28.1;
    #endif
    #ifdef _NINETWOGEV_
    TFile *f = new TFile("../data/PrimaryTrackMult_2025_03_06_Proton_44p5GeV.root");
    dataHist = (TH1D*)f->Get("primaryTrackMultD");
    #endif
    #ifdef _ELEVENFIVEGEVMB_
    TFile *f = new TFile("../data/READYprimaryTrackMultiplicity_mbetof_yellowBeamSync_2024_11_21.root");
    dataHist = (TH1D*)f->Get("mb_etofD");   
    #endif
    #ifdef _ELEVENFIVEGEVYBS_
    TFile *f = new TFile("../data/READYprimaryTrackMultiplicity_mbetof_yellowBeamSync_2024_11_21.root");
    dataHist = (TH1D*)f->Get("yellowBeamSyncD");   
    #endif
    #ifdef _THIRTEENSEVENGEV_
    TFile *f = new TFile("../data/PrimaryTrackMult_2025_03_06_Proton_100GeV.root");
    dataHist = (TH1D*)f->Get("primaryTrackMultD");
    #endif

    TFile *F = new TFile(fName, "UPDATE"); // file where the fit is stored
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

    TF1 *hardnessFit = new TF1("hardnessFit", "[0] + [1]*x + [2]*x*x", 0, 1);
    hardnessFit->SetParameter(0, 0.640162);
    hardnessFit->SetParameter(1, -0.962282);
    hardnessFit->SetParameter(2, 0.44165);

    double_t stepX = (xMax-xMin)/pointsX;
    double_t stepK = (kMax-kMin)/pointsK;
    double_t xVal, kVal, muVal, muMin, stepMu, ChiSquaredVal;

    vector<vector<double>> fitVector;
    vector<double> fitResults;
    cout << "Fitting Progress: " << endl;

    for(int xIterator = 0; xIterator < pointsX; xIterator++){
        xVal = xMin + stepX*xIterator;
        muMin = hardnessFit->Eval(xVal) - (hardnessFit->Eval(xVal)/2);
        stepMu = (2 * hardnessFit->Eval(xVal)) / pointsMu;
        for(int kIterator = 0; kIterator < pointsK; kIterator++){
            kVal = kMin + stepK*kIterator;
            for(int muIterator = 0; muIterator < pointsMu; muIterator++){
                muVal = muMin + stepMu*muIterator;
                gEvent->GenerateMultiplicity(kVal, muVal, xVal);
                ChiSquaredVal = gEvent->ChiSquared(dataHist, binWidth);
                fitResults = {kVal, muVal, xVal, ChiSquaredVal};
                fitVector.push_back(fitResults);
                cout << "mu: " << muVal << " k: " << kVal << " Hardness: " << xVal << " Chi Squared: " << ChiSquaredVal << endl;
            }
        }
    }
    cout << "Done!" << endl;

    const int range = fitVector.size();
    vector<double> chiSquaredVector;
    for(int i = 0; i < range; i++){
        chiSquaredVector.push_back(fitVector[i][3]);
    }
    int sortedChiSquared[range];
    TMath::Sort(range, chiSquaredVector.data(), sortedChiSquared);
    double optimalK, optimalMu, optimalX;
    optimalK = fitVector[sortedChiSquared[range-1]][0];
    optimalMu = fitVector[sortedChiSquared[range-1]][1];
    optimalX = fitVector[sortedChiSquared[range-1]][2];

    cout << "Optimal Mu Value: " << optimalMu << " Optimal K value: " << optimalK <<  " Optimal X Value: " << optimalX << endl;

    gEvent->GenerateMultiplicity(optimalK, optimalMu, optimalX);
    gEvent->Normalize();

    dataHist->Write();
    TVectorD optimalParameters(3);
    optimalParameters[0] = optimalK;
    optimalParameters[1] = optimalMu;
    optimalParameters[2] = optimalX;
    
    optimalParameters.Write("optimalParameters");
    F->Write();
}