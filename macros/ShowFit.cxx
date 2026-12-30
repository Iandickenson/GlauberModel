#include "../src/GlauberEvent.cxx"


void ShowFit(double_t k, double_t mu, double_t x, GlauberEvent *gSim, Int_t startbin = 20, Int_t binWidth=1){
    TFile *f = new TFile("data/TOFMult_7p2GeV_FXT_epde_cut.root", "open");
    TH1D *dataHist = (TH1D*)f->Get("primaryTrackMultD");
    //TFile *f = new TFile("../data/READYprimaryTrackMultiplicity_mbetof_yellowBeamSync_2024_11_21.root");
    //TH1D *dataHist = (TH1D*)f->Get("yellowBeamSyncD");
    gSim->GenerateMultiplicity(k, mu, x);
    gSim->RebinMultiplicity(binWidth);
    gSim->Normalize(startbin);
    if(dataHist->GetBinCenter(2)-dataHist->GetBinCenter(1) != binWidth){
        dataHist->Rebin(binWidth/(dataHist->GetBinCenter(2)-dataHist->GetBinCenter(1)));
    }
    //dataHist->Rebin(binWidth);
    gSim->Normalize(dataHist);
    
    //dataHist->Draw("histE1");
    TH1D *simHist = (TH1D*)gSim->GetMultiplicityHist();
    simHist->SetLineColor(kRed);
    (gSim->GetMultiplicityHist())->Draw("histE1same");
}

