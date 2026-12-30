#!/bin/bash

N=100000
A=197
a=0.535

#sigmaNN=31.39 #13.7 GeV sqrt s 
sigmaNN=31.1 #11.5 GeV sqrt s
#sigmaNN=30.83 #9.2 GeV sqrt s
#sigmaNN=28.1 #3.0 GeV sqrt s

echo "File name: "
read fName
option=histsprogresstrees
normStartBin=50
kMin=1
kMax=11
#muMin=0.15
#muMax=0.35
xMin=0.0005
xMax=0.0015
pointsK=10
pointsMu=20
pointsX=10

#Run the Glauber Model and fit it with the above options
cd "$(dirname "$0")/.."
./build/run_hardness_data_fitting $N $A $a $sigmaNN "$fName" "$option" $normStartBin $kMin $kMax $xMin $xMax $pointsK $pointsMu $pointsX

mv $fName ../simulations