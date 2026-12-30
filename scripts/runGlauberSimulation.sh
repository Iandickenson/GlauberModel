#!/bin/bash

#User-Defined Input Variables 
echo "Number of events: "
read N
#N=1000000
A=197
a=0.535
sigmaNN=31.1
echo "File name: "
read fName
option=treeshistsprogress



#Run the Glauber Model With the Above Options
cd "$(dirname "$0")/.."
./build/run_glauber_simulation $N $A $a $sigmaNN "$fName" "$option"

mv $fName ../simulations