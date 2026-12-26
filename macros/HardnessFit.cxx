#include "TFile.h"
#include "TVectorD.h"
#include <vector>

{
    TFile *f1 = new TFile("x1.root", "update");
    TFile *f09 = new TFile("x09.root", "update");
    TFile *f08 = new TFile("x08.root", "update");
    TFile *f07 = new TFile("x07.root", "update");
    TFile *f06 = new TFile("x06.root", "update");
    TFile *f05 = new TFile("x05.root", "update");
    TFile *f04 = new TFile("x04.root", "update");
    TFile *f03 = new TFile("x03.root", "update");
    TFile *f02 = new TFile("x02.root", "update");
    TFile *f01 = new TFile("x01.root", "update");
    TFile *f001 = new TFile("x001.root", "update");

    vector<TFile*> files = {f001, f01, f02, f03, f04, f05, f06, f07, f08, f09, f1};
    TVectorD *parameters;
    TGraph *gr = new TGraph();
    double x, mu;

    for(int i = 0; i < 11; i++){
        parameters = (TVectorD*)files[i]->Get("optimalParameters");
        x = (*parameters)[2];
        mu = (*parameters)[1];
        gr->AddPoint(x, mu);
    }

    gr->SetMarkerStyle(20);
    gr->SetMarkerSize(1);
    //gr->SetMarkerColor(46);

    gr->Draw();

}