#!/bin/bash
HOME=/afs/desy.de/user/h/heucheld
#------ Software required for X-ray Gridpix Simulation #--------
#Source full LCG103 release from cvmfs + Garfield Environment
source /cvmfs/sft.cern.ch/lcg/views/LCG_103/x86_64-centos9-gcc11-opt/setup.sh
export LD_LIBRARY_PATH=$LD_LIBRABRY_PATH:/cvmfs/sft.cern.ch/lcg/views/LCG_103/x86_64-centos9-gcc11-opt/lib
#-----------------------------------------------------------------------

/afs/desy.de/user/h/heucheld/software/GridPix_xray_simulation/build/simulation /afs/desy.de/user/h/heucheld/software/GridPix_xray_simulation/gas_files/He_CO2_97_3_400torr_20C_1000Vcm.gas 12 1 2 5 7000 He CO2 97 3 20 400 1000 1 1.570796 4684857631 14076 8595 15000 1 1 1 1
