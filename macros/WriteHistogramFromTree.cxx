#include "../src/GlauberEvent.cxx"

void WriteHistogramFromTree(TTree *gTree){
    double N = gTree->GetEntries();
    Int_t npart;
    Int_t ncoll;
    double_t B;
    gTree->SetBranchAddress("Participants", &npart);
    gTree->SetBranchAddress("Collisions", &ncoll);
    gTree->SetBranchAddress("b", &B);
    
        TH1D *bHist = new TH1D("bhist", "Impact Parameter", 40, 0, 18);
        Int_t NpartRange = 450;
        TH1D *NpartHist = new TH1D("Npart", "Number of Participants", NpartRange, 0, NpartRange);
        TH1D *NcollHist = new TH1D("Ncoll", "Number of Collisions", 2500, 0, 2500);

        bHist->SetTitle("Impact Parameter");
        bHist->GetXaxis()->SetTitle("b (fm)");
        bHist->GetYaxis()->SetTitle("Counts");

        NcollHist->SetTitle("Number of Collisions");
        NcollHist->GetXaxis()->SetTitle("Ncoll");
        NcollHist->GetYaxis()->SetTitle("Counts");

        NpartHist->SetTitle("Number of Participants");
        NpartHist->GetXaxis()->SetTitle("Npart");
        NpartHist->GetYaxis()->SetTitle("Counts");
    for(int i = 0; i < N; i++){
        gTree->GetEntry(i);
        bHist->Fill(B);
        NcollHist->Fill(ncoll);
        NpartHist->Fill(npart);
    }
    NcollHist->Draw("hist");
}