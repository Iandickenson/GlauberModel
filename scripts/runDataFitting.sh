#!/bin/bash

#User-Defined Input Variables 
#echo "Number of events: "
#read N
N=10000
#dataHistptr=mb_etofD
A=197
a=0.535
#sigmaNN=31.39 #13.7 GeV sqrt s 
#sigmaNN=31.1 #11.5 GeV sqrt s
#sigmaNN=30.83 #9.2 GeV sqrt s
sigmaNN=30.39 #7.2 GeV sqrt s
#sigmaNN=28.1 #3.0 GeV sqrt s
echo "File name: "
read fName
option=histsprogresstrees
normStartBin=50
pointsK=15
pointsMu=20
kMin=1
kMax=16
muMin=0.58
muMax=0.65


#Run the Glauber Model and fit it with the above options
root -l ../src/RunDataFitting.cxx\($N\,$A\,$a\,$sigmaNN\,\"$fName\",\"$option\"\,$normStartBin\,$pointsK\,$pointsMu\,$kMin\,$kMax\,$muMin\,$muMax\)

mv $fName ../simulations
#mv $fName ../hardnessScan
