
#ifndef GLAUBEREVENT_HH
#define GLAUBEREVENT_HH

#include <cmath>
#include "TRandom3.h"
#include "TF1.h"
#include "TH1D.h"
#include "TTree.h"

using namespace std;

class GlauberEvent : public TObject{

    private:
        Int_t g_nNucleons;
        double_t gNN_crossSection;
        double_t gSkinDepth;
        double_t gCollision_d;
        double_t gNuclearRadius;

        double_t gImpactParameter;
        double_t gNucleonDistance;

        Int_t gParticipants;
        Int_t gCollisions;

        Bool_t gIsParticipant;
        Bool_t gIsCollision;

        std::vector<double_t> g_xNucleusA;
        std::vector<double_t> g_xNucleusB;
        std::vector<double_t> g_yNucleusA;
        std::vector<double_t> g_yNucleusB;

        std::vector<double_t> gNucleons_r; //Placeholder nucleon positions 
        std::vector<double_t> g_phi; // used to generate r, phi, theta, 
        std::vector<double_t> g_theta; // then fills x and y with corresponding 
                                       // cartesian coordinates

        TRandom3 *gRandom;

        TF1 *gWoodsSaxonPDF;
        TF1 *gImpactParameterPDF;

        TH1D *g_bHist;
        TH1D *g_Ncoll;
        TH1D *g_Npart;

        TTree *gTree;
        
        //Multiplicity quantities
        TH1D *g_MultiplicityHist;

        double_t gMu;
        double_t gK;

        TF1 *gNegativeBinomial;

            // Auxilliary variables
        double_t gBinContent;
        double_t gMaxNcoll;
        double_t thisMultiplicity;
        Int_t gMultCollisions;
        double_t gNormFactor;
        Int_t gStartBin;
        Bool_t gMultIsNormalized;
        Bool_t gDataIsNormalized;


        Bool_t makehists;
        Bool_t maketrees;

    public:
        GlauberEvent();
        GlauberEvent(const int A, double_t a, double_t NN_crossSection, Option_t *option);
        ~GlauberEvent();

        //Glauber 
        void DrawCollision();
        void CollisionReset();
        void Collide();
        void FillNucleus(std::vector<double_t> &nucleusX, std::vector<double_t> &nucleusY, Option_t *optionb);

        //Multiplicity
        void GenerateMultiplicity();
        void GenerateMultiplicity(double_t k, double_t mu);
        void GenerateMultiplicity(double_t k, double_t mu, double_t x);
        void RebinMultiplicity(Int_t binWidth);
        void SetNegativeBinomialParameters(double_t mu, double_t k);
        void Normalize();
        void Normalize(Int_t startBin);
        void Normalize(TH1D *dataHist);

        //Fitting
        double_t ChiSquared(TH1D *dataHist);
        double_t ChiSquared(TH1D *dataHist, Int_t binWidth);

        //Set functions
        void SetStartBin(Int_t startbin);

        //Get functions
        double_t GetNucleonDistance(int nucAiterator, int nucBiterator, vector<double_t> &xNucleusA, vector<double_t> &xNucleusB, vector<double_t> &yNucleusA, vector<double_t> &yNucleusB);
        double_t GetImpactParameter();
        Int_t GetNcollisions();
        Int_t GetNparticipants();
        TH1D* GetbHist(){return g_bHist;};
        TH1D* GetNpartHist(){return g_Npart;};
        TH1D* GetNcollHist(){return g_Ncoll;};
        TH1D* GetMultiplicityHist(){return g_MultiplicityHist;};
        TTree* GetTree(){return gTree;};
        Int_t GetNnucleons(){return g_nNucleons;};
        double_t GetNNcrossSection(){return gNN_crossSection;};
        double_t GetSkinDepth(){return gSkinDepth;};
        
    ClassDef(GlauberEvent,1);
};

#endif
