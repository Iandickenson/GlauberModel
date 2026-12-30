#include "../src/GlauberEvent.cxx"
#include "TVector.h"
#include "TCanvas.h"
#include "TLatex.h"
#include <numeric>

// Function to calculate ChiSquared
std::vector<double> CalculatePoles(TH1D* dataHist, TH1D* simHist) {
    double range = dataHist->GetNbinsX();
    //if (range < simHist->GetNbinsX()) {
    //   range = simHist->GetNbinsX();
    //}
    range = simHist->GetNbinsX();

    std::vector<double> poles;
    for (int i = 1; i <= range; ++i) {
        double observed = dataHist->GetBinContent(i);
        double expected = simHist->GetBinContent(i);
        double error = dataHist->GetBinError(i) + simHist->GetBinError(i);
        if (error == 0 || expected < 1e-5) {
            poles.push_back(0);
            continue;
        } // Avoid division by zero
        poles.push_back(pow((observed - expected) / error, 1));
        //cout << "i: " << i << " Observed: " << observed << " Expected: " << expected << " Error: " << error << " Pole: " << poles.back() << endl;
    }
    return poles;
}

void Normalize(TH1D* h, int startBin){
  double normFactor = 1./h->Integral(startBin, h->GetNbinsX());
  h->Scale(normFactor); 
}

//void StandardizedPole(TH1D* dataHist, TH1D* simHist, int startBin, TVectorD NBDParameters) {
void StandardizedPole(TFile* dataFile, TFile* simFile, int startBin=20) {

    TH1D* dataHist = new TH1D();
    if(dataFile->Get("primaryTrackMultD") == nullptr) {
      cout << "Enter data hist name: " << endl;
      string dname;
      getline(cin, dname);
      dataHist = (TH1D*)(dataFile->Get(dname.c_str())->Clone());
    } else {
      TH1D* dataHist = (TH1D*)(dataFile->Get("primaryTrackMultD")->Clone());
    }
    TH1D* simHist = (TH1D*)(simFile->Get("gMultiplicityHist")->Clone());
    TVectorD NBDParameters = *((TVectorD*)simFile->Get("optimalParameters")->Clone());

    if (!dataHist || !simHist) {
        std::cerr << "Invalid histograms provided!" << std::endl;
        return;
    }
    if (dataHist->GetBinWidth(1) != simHist->GetBinWidth(1)) {
        std::cerr << "Data and simulation histograms have different bin widths!" << std::endl;
        return;
    }
    if (NBDParameters.GetNoElements() != 3) {
        std::cerr << "NBDParameters does not have 3 elements!" << std::endl;
        return;
    } 

    int binWidth = dataHist->GetBinWidth(1);

    // Normalize
    Normalize(dataHist, startBin/binWidth);
    Normalize(simHist, startBin/binWidth);
    // Calculate ChiSquared
    std::vector<double> poles = CalculatePoles(dataHist, simHist);
    int NDF = 0;
    for (const double& val : poles) {
        if (val != 0) {
            NDF++;
        }
    }
    NDF -= 2; // Subtracting the number of parameters in the fit


    double chiSquared = std::accumulate(poles.begin() + (startBin/binWidth) - 1, poles.end(), 0.0, [](double sum, double val) {
        return sum + val * val;
    }); // Using a lambda function to square the poles and sum them. The last argument in accumulate
        // is the operation to sum with. 
    double chiSquaredNDF = chiSquared / NDF;
    std::cout << "ChiSquared: " << chiSquared << std::endl;
    std::cout << "ChiSquared/NDF: "  << chiSquaredNDF << std::endl;

    // Draw histograms
    TCanvas* c1 = new TCanvas("c1", "Histograms and Poles", 800, 800);
    c1->Divide(1, 2);

    // Upper pad for histograms
    c1->cd(1);
    gPad->SetPad(0.0, 0.3, 1.0, 1.0);
    gPad->SetLogy();
    gPad->SetBottomMargin(0.1);
    gStyle->SetOptStat(0);
    dataHist->SetLineColor(kBlue);
    simHist->SetLineColor(kRed);
    dataHist->Draw("histE1");
    simHist->Draw("histE1same");
    dataHist->SetXTitle("Multiplicity");
    dataHist->SetYTitle("Counts (normalized)");
    // Display ChiSquared/NDF on the upper pad
    TLatex latex;
    latex.SetNDC();
    latex.SetTextSize(0.04);
    /*latex.DrawLatex(0.60, 0.85, Form("Red = simulated multiplicity"));
    latex.DrawLatex(0.60, 0.80, Form("k = %.2f, #mu = %.4f", NBDParameters[0], NBDParameters[1]));
    latex.DrawLatex(0.60, 0.75, Form("Blue = data multiplicity"));
    latex.DrawLatex(0.60, 0.70, Form("ChiSquared/NDF: %.2f", chiSquaredNDF));*/
    latex.SetTextAlign(31); // Align text to the right
    latex.DrawLatex(0.875, 0.85, Form("Red = simulated multiplicity"));
    latex.DrawLatex(0.875, 0.80, Form("Blue = data multiplicity"));
    latex.DrawLatex(0.875, 0.75, Form("k = %.2f, #mu = %.4f, x = %.4f", NBDParameters[0], NBDParameters[1], NBDParameters[2]));
    latex.DrawLatex(0.875, 0.70, Form("#Chi^2/NDF: %.2f", chiSquaredNDF));
    latex.DrawLatex(0.875, 0.65, Form("Efficiency: %.2f%%", 100*dataHist->Integral(2,500)/simHist->Integral(2,500)));

    // Lower pad for poles
    c1->cd(2);
    gPad->SetPad(0.0, 0.0, 1.0, 0.3);
    gPad->SetTopMargin(0.02);
    gPad->SetBottomMargin(0.3);
    gStyle->SetOptStat(0);
    
    // Create a histogram for poles
    int nBins = dataHist->GetNbinsX();
    TH1D* polesHist = new TH1D("polesHist", "Normalized Residuals", nBins, dataHist->GetXaxis()->GetXmin(), dataHist->GetXaxis()->GetXmax());
    
    for (int i = startBin/binWidth; i <= nBins; ++i) {
        polesHist->SetBinContent(i, poles[i-1]);
    }
    polesHist->SetLineColor(kBlack);
    polesHist->SetMarkerSize(0.5);
    polesHist->SetMarkerStyle(20);
    polesHist->SetMinimum(-5); // Set minimum y value
    polesHist->SetMaximum(5); // Set maximum y value
    polesHist->Draw("P");
    // Draw a horizontal line at y=0
    TLine* line = new TLine(polesHist->GetXaxis()->GetXmin(), 0, polesHist->GetXaxis()->GetXmax(), 0);
    line->SetLineColor(kBlack);
    line->SetLineStyle(1); 
    line->Draw();

    // Update canvas
    c1->Update();
    /*dataHist->SetLineColor(kBlue);
    simHist->SetLineColor(kRed);
    dataHist->Draw("histE1");
    simHist->Draw("histE1same");*/

    // Save canvas to file
    //c1->SaveAs("histograms.png");

    // Clean up
    //delete c1;
}
