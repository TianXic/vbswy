# README of VBSWgamma analysis framework

Contacts: john.patrick.mc.gowan@cern.ch, benjamin.paul.honan@cern.ch

## Setup and compile

### For the first time

Create the folders.
```
mkdir sw
cd sw
mkdir build run source
```
**Consider all paths below are relative to sw/**

Check out HGamCore and VBSWgamma.
```
cd source/
git clone --recursive ssh://git@gitlab.cern.ch:7999/vbswy/HGamCore.git
git clone ssh://git@gitlab.cern.ch:7999/vbswy/VBSWgamma.git
```

Fill the following contents into `source/CMakeLists.txt`
```
# Copyright (C) 2002-2017 CERN for the benefit of the ATLAS collaboration
#
# This is a template for a CMakeLists.txt file that can be used in a client
# project (work area) to set up building ATLAS packages against the configured
# release.
#

# Set the minimum required CMake version:
cmake_minimum_required( VERSION 3.2 FATAL_ERROR )
project( WorkDir LANGUAGES CXX VERSION 21.2.240 )

# If there's a directory called AtlasCMake in the project,
# and the user didn't specify AtlasCMake_DIR yet, then let's
# give it a default value.
if( IS_DIRECTORY ${CMAKE_SOURCE_DIR}/Build/AtlasCMake AND
      NOT AtlasCMake_DIR AND NOT ENV{AtlasCMake_DIR} )
   set( AtlasCMake_DIR ${CMAKE_SOURCE_DIR}/Build/AtlasCMake )
endif()

# If there's a directory called AtlasLCG in the project,
# and the user didn't specify LCG_DIR yet, then let's
# give it a default value.
if( IS_DIRECTORY ${CMAKE_SOURCE_DIR}/Build/AtlasLCG AND
      NOT LCG_DIR AND NOT ENV{LCG_DIR} )
   set( LCG_DIR ${CMAKE_SOURCE_DIR}/Build/AtlasLCG )
endif()

# Pick up a local version of the AtlasCMake code if it exists:
find_package( AtlasCMake QUIET )

# Find the project that we depend on:
find_package( AnalysisBase )

# Set up CTest:
atlas_ctest_setup()

# Set up a work directory project:
atlas_project( WorkDir 21.2.240
   USE AnalysisBase 21.2.240
    )

# Set up the runtime environment setup script(s):
lcg_generate_env( SH_FILE ${CMAKE_BINARY_DIR}/${ATLAS_PLATFORM}/env_setup.sh )
install( FILES ${CMAKE_BINARY_DIR}/${ATLAS_PLATFORM}/env_setup.sh
   DESTINATION . )

# Set up CPack:
atlas_cpack_setup()
```

Setup HGamCore.
```
cd source/HGamCore
git checkout vbswy-v00-hgamma_hzy_slc7_v1
cd -
```
This HGamCore is forked from the original repo.
It is customised for the VBS Wgamma analysis.
The branch `hgamma_hzy_slc7_v1` (d3e7086b6e95dbee812d1765ece223622ff59684) on Feb 14 2020 from the original repo is used.

Setup environment.
```
cd build/
export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
source ${ATLAS_LOCAL_ROOT_BASE}/user/atlasLocalSetup.sh
asetup 21.2.100,AnalysisBase
```

Compile.
```
cd build/
cmake ../source
make -j4
```

### For every time after

Setup the environment.
```
cd build/
export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
source ${ATLAS_LOCAL_ROOT_BASE}/user/atlasLocalSetup.sh
asetup 21.2.149,AnalysisBase
source x86_64-*/setup.sh
```

Compile.
```
cd build/
cmake ../source
make -j4
```

## Run

Always make sure the setup is well done and the compile is successful.
```
cd run/
```
Then we run the binaries.

### Run local

Run a single file with max number of events constrained for a quick test.
```
runVBSWgamma VBSWgamma/VBSWgamma.config your_single_DAOD.root NumEvents: 2000
```

Run a list of files
```
runVBSWgamma VBSWgamma/VBSWgamma.config InputFileList: file_list.txt
```
where the file_list.txt simply saves the full paths of single input DAOD files row by row.

### Run with the grid

Setup panda first
```
lsetup panda
```

Run like beblow
```
runVBSWgamma VBSWgamma/VBSWgamma.config GridDS: mc16_13TeV.363270.MGaMcAtNloPy8EG_EWKVgamma.deriv.DAOD_STDM4.e7591_e5984_s3126_r9364_r9315_p3975 OutputDS: user.xiaohu.test_v04.363270.p3975

```
where one needs to change the outputDS differently for each subimssion.
Change `xiaohu` to your username.

### NEW: MC2MC calibration config files
In order to use JET Precision Reduced Flavor Uncertainties and MC2MC calibrations from the JET/MET group, the MC2MC calibration along with the shower model must be specified for samples that do not use Pythia 8 showering. Specific config files for sh221, sh222, and sh2211 which implement this can be found in  ```data/VBSWgamma_{sh221,sh222,sh2211}.config``` and ```data/VBSWgamma_{sh221,sh222,sh2211}.config```

## Find the outputs



## Productions

The framework serves the charge to produce common ntuples for the analysis group.
When the status of the repo is ready, please make tags before launching the production.
The readiness includes the codes to run and the lists of data/MC samples to submit under the folder data/.
At the moment, the naming of tags follows vbswy-tree-v00.
The same tag needs making in both VBSWgamma and HGamCore.
**NOTE: tages are based on master of VBSWgamma and vbswy-v00-hgamma_hzy_slc7_v1 of HGamCore.**

Once the tags are made, one can follow this workflow.

Move to ths tag for production in both VBSWgamma and HGamCore.
```
git checkout tags/vbswy-tree-v00
```

Compile the repo locally under build/.

Go to run/ and submit the production for each sample to run.
```
runVBSWgamma VBSWgamma/VBSWgamma.config GridDS: mc16_13TeV.363270.MGaMcAtNloPy8EG_EWKVgamma.deriv.DAOD_STDM4.e7591_e5984_s3126_r9364_r9315_p3975 OutputDS: user.xiaohu.vbswy-tree-v00-run0.363270.mc16a.p3975
```
The important thing here is to make properly consistent output dataset names.
`user.xiaohu.vbswy-tree-v00-run0.363270.mc16a.p3975` includes the tag name `vbswy-tree-v00`, DSID of the sample `363270`,
run number (`run0`, run1 etc. just in case of failure when resubmissions are needed) and `mc16a`.
For data, the output dataset names can be
user.xiaohu.vbswy-tree-v00-run0.data17_periodI.p3975 .

After submissions, don't forget to get back to the branches for your daily development.
