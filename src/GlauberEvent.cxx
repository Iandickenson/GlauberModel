#include <cmath>
#include <stdio.h>
#include <iostream>
#include <numeric>
#include "TH1D.h"
#include "TRandom3.h"
#include "TF1.h"
#include "TTree.h"
#include "TGraph.h"
#include "../inc/GlauberEvent.h"
using namespace std;
//Default constructor
GlauberEvent::GlauberEvent(){
    g_nNucleons = 0;
    gNN_crossSection = 0;
    gSkinDepth = 0;
    gCollision_d = 0;
    gNuclearRadius = 0;
    

    gRandom = new TRandom3();

    makehists = kFALSE;

    g_bHist = NULL;
    g_Npart = NULL;
    g_Ncoll = NULL;
    gTree = NULL;
}

//Destructor
GlauberEvent::~GlauberEvent(){
    delete gRandom;
    if(makehists){
        delete g_bHist;
        delete g_Npart;
        delete g_Ncoll;
    }
    if(maketrees){
        delete gTree;
    }
    // delete all pointers allocated with new
}

//Optional Constructor
GlauberEvent::GlauberEvent(const int A, double_t a, double_t NN_crossSection, Option_t *option){
    // Nucleus quantities
    g_nNucleons = A;
    gNN_crossSection = NN_crossSection;
    gSkinDepth = a;

    gCollision_d = pow(gNN_crossSection/(10*M_PI), 0.5); // Condition for collisions
                                                         // between nucleons (factor
                                                         // of 10 in denominator is the
                                                         // conversion from mb to fm^2)

    // Positions of nucleons in nuclei
    g_xNucleusA.resize(g_nNucleons);
    g_xNucleusB.resize(g_nNucleons);
    g_yNucleusA.resize(g_nNucleons);
    g_yNucleusB.resize(g_nNucleons);
    // Placeholder spherical coordinates
    gNucleons_r.resize(g_nNucleons);
    g_phi.resize(g_nNucleons);
    g_theta.resize(g_nNucleons);
    // Random number generator
    gRandom = new TRandom3();
    gRandom->SetSeed(0);

    // Distributions
    gNuclearRadius = 1.07 * std::pow(A, 1./3.);
    gWoodsSaxonPDF = new TF1("gWoodSaxonPDF","x*x / (1.+ TMath::Exp((x-[0])/[1]))", 0 , 10);
    gWoodsSaxonPDF->SetParameter(0, gNuclearRadius);
    gWoodsSaxonPDF->SetParameter(1, gSkinDepth);

    gImpactParameterPDF = new TF1("gImpactParameterPDF", "2*TMath::Pi()*x", 0, 18);

    gNegativeBinomial = new TF1("NBD", "(TMath::Gamma(x + [0]) / (TMath::Gamma(x + 1)*TMath::Gamma([0]))) * ((TMath::Power([1]/[0], x))/(TMath::Power(([1]/[0]) + 1, x + [0])))", 0, 10);
    gNegativeBinomial->SetParameter(0, gK);
    gNegativeBinomial->SetParameter(1, gMu); 
    gNegativeBinomial->SetNpx(500);

    // Variables to be modified by other functions (i.e. )
    gParticipants = 0;
    gCollisions = 0;
    gImpactParameter = 0;
    gIsParticipant = false;
    gIsCollision = false;
    gStartBin = 1;
       
    // Option to write histograms 
    TString opt = option;
    opt.ToLower();
    makehists = kFALSE;
    maketrees = kFALSE;
    if(opt.Contains("hists")){makehists = kTRUE;}
    if(opt.Contains("trees")){maketrees = kTRUE;}
    g_bHist = NULL;
    g_Npart = NULL;
    g_Ncoll = NULL;
    gTree = NULL;
    if(makehists){
        g_bHist = new TH1D("bhist", "Impact Parameter", 40, 0, 18);
        Int_t NpartRange = g_nNucleons*2 + 50;
        g_Npart = new TH1D("Npart", "Number of Participants", NpartRange, 0, NpartRange);
        g_Ncoll = new TH1D("Ncoll", "Number of Collisions", 2500, 0, 2500);

        g_bHist->SetTitle("Impact Parameter");
        g_bHist->GetXaxis()->SetTitle("b (fm)");
        g_bHist->GetYaxis()->SetTitle("Counts");

        g_Ncoll->SetTitle("Number of Collisions");
        g_Ncoll->GetXaxis()->SetTitle("Ncoll");
        g_Ncoll->GetYaxis()->SetTitle("Counts");

        g_Npart->SetTitle("Number of Participants");
        g_Npart->GetXaxis()->SetTitle("Npart");
        g_Npart->GetYaxis()->SetTitle("Counts");

        g_MultiplicityHist = new TH1D("gMultiplicityHist", "Multiplicity Distribution", 1500, 0, 1500);}   
        g_MultiplicityHist->GetXaxis()->SetTitle("Multiplicity");
        g_MultiplicityHist->GetYaxis()->SetTitle("Counts");
    if(maketrees){
        gTree = new TTree("gTree", "Glauber Tree");
        gTree->Branch("b", &gImpactParameter, "b/D");
        gTree->Branch("Participants", &gParticipants, "Participants/I");
        gTree->Branch("Collisions", &gCollisions, "Collisions/I");
    }
}

//GlauberEvent::WoodsSaxonsPDF(){

//}

void GlauberEvent::Collide(){
    // Randomly distribute the nucleons in each pair of nuclei and then loop through 
    // all nucleons to check collisions, participants, and fill impact parameter.
    // Sets values in member variables of GlauberEvent
    
    CollisionReset();
    
    vector<Bool_t> checksA;                                                   // ensure that we do not double 
    vector<Bool_t> checksB;                                                   // count participants 
    checksA.resize(g_nNucleons);
    checksB.resize(g_nNucleons);
    
    
    // Setting impact parameter 
    gImpactParameter = gImpactParameterPDF->GetRandom();

    // Filling each nucleus 
      // do some operations on g_xNucleusA, g_yNucleusB,...
      
    FillNucleus(g_xNucleusA, g_yNucleusA, "nuca");
    FillNucleus(g_xNucleusB, g_yNucleusB, "nucb");
    // Set impact parameter randomly and adjust nuclear positions
    
    for(int iteratorA = 0; iteratorA < g_nNucleons; iteratorA++){

        for(int iteratorB = 0; iteratorB < g_nNucleons; iteratorB++){
            gNucleonDistance = GetNucleonDistance(iteratorA, iteratorB, g_xNucleusA, g_xNucleusB, g_yNucleusA, g_yNucleusB);
            if(gNucleonDistance < gCollision_d){
                gIsCollision = true;
                gCollisions++;
                if(checksA[iteratorA] == false){
                    gParticipants++;
                    checksA[iteratorA] = true;
                }
                if(checksB[iteratorB] == false){
                    gParticipants++;
                    checksB[iteratorB] = true;
                }
            }
        }
    }

    if(makehists){

        if(gIsCollision){
            g_bHist->Fill(gImpactParameter);
        }
        g_Npart->Fill(gParticipants);
        g_Ncoll->Fill(gCollisions);
    }
    if(maketrees){
        gTree->Fill();
    }

}

void GlauberEvent::DrawCollision(){
    TGraph *RedParticipants = new TGraph();
    TGraph *RedSpectators = new TGraph(g_nNucleons, g_xNucleusA.data(), g_yNucleusA.data());

    TGraph *BlueParticipants = new TGraph();
    TGraph *BlueSpectators = new TGraph(g_nNucleons, g_xNucleusB.data(), g_yNucleusB.data());
    
    // Set nucleons as either spectators or participants
    for(int iRed = 0; iRed < g_nNucleons; iRed++){
        for(int jBlue = 0; jBlue < g_nNucleons; jBlue++){
            gNucleonDistance = GetNucleonDistance(iRed, jBlue, g_xNucleusA, g_xNucleusB, g_yNucleusA, g_yNucleusB);
            if(gNucleonDistance < gCollision_d){
                RedParticipants->AddPoint(g_xNucleusA[iRed], g_yNucleusA[iRed]);
                BlueParticipants->AddPoint(g_xNucleusB[jBlue], g_yNucleusB[jBlue]);
            }
        }
    }
    // For simplicity, we initalized the spectators as all nucleons (see above) so we 
    // can show the participants by just drawing over the spectators.
    RedSpectators->SetMarkerStyle(20);
    RedSpectators->SetMarkerSize(2);
    RedSpectators->SetMarkerColor(46);
    RedSpectators->GetXaxis()->CenterTitle();
    RedSpectators->GetXaxis()->SetTitle("x (fm)");
    RedSpectators->SetMinimum(-18);
    RedSpectators->SetMaximum(18);
    RedSpectators->GetXaxis()->SetLimits(-18,18);
    RedSpectators->GetYaxis()->CenterTitle();
    RedSpectators->GetYaxis()->SetTitle("y (fm)");
    RedSpectators->Draw("AP");

    BlueSpectators->SetMarkerStyle(20);
    BlueSpectators->SetMarkerSize(2);
    BlueSpectators->SetMarkerColor(38);
    BlueSpectators->Draw("P");

    RedParticipants->SetMarkerStyle(20);
    RedParticipants->SetMarkerSize(2);
    RedParticipants->SetMarkerColor(2);
    RedParticipants->Draw("P");

    BlueParticipants->SetMarkerStyle(20);
    BlueParticipants->SetMarkerSize(2);
    BlueParticipants->SetMarkerColor(4);
    BlueParticipants->Draw("P");
}

void GlauberEvent::CollisionReset(){
    gParticipants = 0;
    gCollisions = 0;
    gImpactParameter = 0;
    gIsParticipant = false;
    gIsCollision = false;
}

void GlauberEvent::FillNucleus(vector<double_t> &nucleusX, vector<double_t> &nucleusY, Option_t *optionb){
    
    TString whichNuc = optionb;
    whichNuc.ToLower();
    Bool_t isNucA = kFALSE;
    Bool_t isNucB = kFALSE;
    if(whichNuc.Contains("nuca")){
        isNucA = kTRUE;
    }
    else if(whichNuc.Contains("nucb")){
        isNucB = kTRUE;
    }
    else {
        cout <<"ERROR: GlauberEvent::FillNucleus - incorrect nucleus specified" <<endl;
        exit(EXIT_FAILURE);
    }
    
    for(int nucIterator = 0; nucIterator < g_nNucleons; nucIterator++){
        gNucleons_r[nucIterator] = gWoodsSaxonPDF->GetRandom();

        g_phi[nucIterator] = gRandom->Uniform(0, 2.*M_PI);
        g_theta[nucIterator] = acos(gRandom->Uniform(-1,1));

        if(isNucA){
        nucleusX[nucIterator] = gNucleons_r[nucIterator]*sin(g_theta[nucIterator])*cos(g_phi[nucIterator]) + (gImpactParameter/2);
        }
        if(isNucB){
        nucleusX[nucIterator] = gNucleons_r[nucIterator]*sin(g_theta[nucIterator])*cos(g_phi[nucIterator]) - (gImpactParameter/2);
        }
        nucleusY[nucIterator] = gNucleons_r[nucIterator]*sin(g_theta[nucIterator])*sin(g_phi[nucIterator]);
    }

}

void GlauberEvent::GenerateMultiplicity(){
    gMaxNcoll = g_Ncoll->GetNbinsX();
    for(int ncollIterator = 1; ncollIterator < gMaxNcoll; ncollIterator++){
        // Remember that the histogram bins are offset by 1 so bin 1 corresponds
        // to a value of 0 collisions not 1 collision
        gMultCollisions = ncollIterator - 1;
        gBinContent = g_Ncoll->GetBinContent(ncollIterator);
        for(int binIterator = 0; binIterator < gBinContent; binIterator++){
            thisMultiplicity = 0;
            for(int collisionIterator = 0; collisionIterator < gMultCollisions; collisionIterator++){
                thisMultiplicity += gNegativeBinomial->GetRandom();
            }
            g_MultiplicityHist->Fill(thisMultiplicity);
        }
    }
    // Sumw2 the multiplicity histogram only if it hasn't been done yet
    if ( ((TArrayD *)g_MultiplicityHist->GetSumw2())->GetSize() == 0){
    g_MultiplicityHist->Sumw2();
    }
}
void GlauberEvent::GenerateMultiplicity(double_t k, double_t mu){
    SetNegativeBinomialParameters(k, mu);
    GenerateMultiplicity();
}
// THIS IS THE PREFERRED METHOD OF SIMULATING PARTICLE PRODUCTION
// IT REQUIRES YOU TO WRITE THE GLAUBER MODEL AS A TREE AND USES THREE PARAMETERS
// 1: k, the NBD width parameter 2: mu, the average multiplicity 3: x, the hardness parameter
void GlauberEvent::GenerateMultiplicity(double_t k, double_t mu, double_t x){
    if(gTree == NULL){
        cout <<"ERROR: GlauberEvent::GenerateMultiplicityTree - gTree was not created" <<endl;
        exit(EXIT_FAILURE);
    }
    SetNegativeBinomialParameters(k, mu);
    double_t Na;
    Int_t ncoll;
    Int_t npart; 
    gTree->SetBranchAddress("Participants", &npart);
    gTree->SetBranchAddress("Collisions", &ncoll);
    
    //Set Branch adresses
    for(int eventIterator = 0; eventIterator < gTree->GetEntries(); eventIterator++){
        thisMultiplicity = 0;
        gTree->GetEntry(eventIterator);
        Na = (x*ncoll) + ((1-x)*npart);
        //Na = ncoll;
        for(int multIterator = 0; multIterator < Na; multIterator++){
            thisMultiplicity += gNegativeBinomial->GetRandom();
        }
        // fill multiplicity hist with Na
        g_MultiplicityHist->Fill(thisMultiplicity);
    }
    if ( ((TArrayD *)g_MultiplicityHist->GetSumw2())->GetSize() == 0){
    g_MultiplicityHist->Sumw2();
    }
}
void GlauberEvent::RebinMultiplicity(Int_t binWidth){
    g_MultiplicityHist->Rebin(binWidth);
}
void GlauberEvent::SetNegativeBinomialParameters(double_t k, double_t mu)
{
    gK = k;
    gMu = mu;
    gNegativeBinomial->SetParameter(0, gK);
    gNegativeBinomial->SetParameter(1, gMu);
}

//Normalizing the multiplicity hist starting from the first bin
void GlauberEvent::Normalize(){
    gNormFactor = 1./g_MultiplicityHist->Integral(gStartBin, g_MultiplicityHist->GetNbinsX());
    g_MultiplicityHist->Scale(gNormFactor);
    gMultIsNormalized = true;
}

void GlauberEvent::Normalize(Int_t startBin){
    gStartBin = startBin;
    Normalize();
}

void GlauberEvent::Normalize(TH1D *dataHist){
    gNormFactor = 1./dataHist->Integral(gStartBin, dataHist->GetNbinsX());
    dataHist->Scale(gNormFactor);
    gDataIsNormalized = true;
}

double_t GlauberEvent::ChiSquared(TH1D *dataHist){
    double_t sumCS, num, denom;
    Int_t range = g_MultiplicityHist->GetNbinsX();

    if(g_MultiplicityHist == NULL){GenerateMultiplicity();} // Make sure the multiplicity histogram has been made
    // Sumw2 dataHist only if it hasn't been already
    if ( ((TArrayD *)dataHist->GetSumw2())->GetSize() == 0){
    dataHist->Sumw2();
    }
    Normalize(); //Normalizes Glauber multiplicity
    
    Normalize(dataHist);
    
    if(range < dataHist->GetNbinsX()){range = dataHist->GetNbinsX();}
    for(int i = gStartBin; i < range+1; i++){
        denom = dataHist->GetBinContent(i) + g_MultiplicityHist->GetBinContent(i);
        if(denom==0){continue;}
        num = dataHist->GetBinContent(i) - g_MultiplicityHist->GetBinContent(i);

        sumCS += pow(num, 2)/denom;
    }

    return sumCS;
}
double_t GlauberEvent::ChiSquared(TH1D *dataHist, Int_t binWidth){
    double_t sumCS, num, denom;
    if(g_MultiplicityHist == NULL){GenerateMultiplicity();}
    
    // Making sure not to rebin the data multiple times
    if(dataHist->GetBinCenter(2)-dataHist->GetBinCenter(1) != binWidth){
        dataHist->Rebin(binWidth/(dataHist->GetBinCenter(2)-dataHist->GetBinCenter(1)));
    }
    if(g_MultiplicityHist->GetBinCenter(2)-g_MultiplicityHist->GetBinCenter(1) != binWidth){
        g_MultiplicityHist->Rebin(binWidth/(g_MultiplicityHist->GetBinCenter(2)-g_MultiplicityHist->GetBinCenter(1)));
    }
    // Setting the correct starting bin for the chosen binwidth
    Int_t range = g_MultiplicityHist->GetNbinsX();

    // Sumw2 dataHist only if it hasn't been already
    if ( ((TArrayD *)dataHist->GetSumw2())->GetSize() == 0){
    dataHist->Sumw2();
    }
    Normalize(); //Normalizes Glauber multiplicity
    
    Normalize(dataHist);
    
    //if(range < dataHist->GetNbinsX()){range = dataHist->GetNbinsX();}
    
    /*for(int i = gStartBin; i < range+1; i++){
        denom = (dataHist->GetBinError(i)) + (g_MultiplicityHist->GetBinError(i));
        if(denom==0){
            //cout << "denom: " << denom << " i: " << i << " dataHist: " << dataHist->GetBinContent(i) << " g_MultiplicityHist: " << g_MultiplicityHist->GetBinContent(i) << endl;
            continue;}
        num = (dataHist->GetBinContent(i)) - (g_MultiplicityHist->GetBinContent(i));

        sumCS += pow(num/denom, 2);
        cout << "i: " << i << "num: " << num << " denom: " << denom << " CS: " << pow(num/denom,2) << endl;
    }*/
   // New method
    std::vector<double> poles;
    for (int i = gStartBin/binWidth; i <= range; ++i) {
        double observed = dataHist->GetBinContent(i);
        double expected = g_MultiplicityHist->GetBinContent(i);
        double error = dataHist->GetBinError(i) + g_MultiplicityHist->GetBinError(i);
        if (error == 0) {
            poles.push_back(0);
            continue;
        } // Avoid division by zero
        poles.push_back(pow((observed - expected) / error, 1));
        //cout << "i: " << i << " observed: "  << observed << " expected: " << expected << " error: " << error << " pole: " << poles.back() << endl;
    }
    sumCS = accumulate(poles.begin(), poles.end(), 0.0, [](double sum, double val) {
        return sum + val * val;
    });
    return sumCS;
}
// Sets starting bin for fitting
void GlauberEvent::SetStartBin(Int_t startbin){
    gStartBin = startbin;
}
// Returns number of participants in current Glauber event
Int_t GlauberEvent::GetNparticipants(){
    return gParticipants;
}
// Returns number of collisions in current Glauber event
Int_t GlauberEvent::GetNcollisions(){
    return gCollisions;
}
// Returns impact parameter of current Glauber event
double_t GlauberEvent::GetImpactParameter(){
    return gImpactParameter;
}
double_t GlauberEvent::GetNucleonDistance(int nucAiterator, int nucBiterator, vector<double_t> &xNucleusA, vector<double_t> &xNucleusB, vector<double_t> &yNucleusA, vector<double_t> &yNucleusB){
    return pow((xNucleusB[nucBiterator]-xNucleusA[nucAiterator])*(xNucleusB[nucBiterator]-xNucleusA[nucAiterator]) + (yNucleusB[nucBiterator]-yNucleusA[nucAiterator])*(yNucleusB[nucBiterator]-yNucleusA[nucAiterator]), 0.5);
}
