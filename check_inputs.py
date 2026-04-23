import os
import sys
import re

def get_dsid(sample):
  dsid = "empty"
  if 'data' in sample:
    dsid = "data"
  if ('mc16' in sample) and ('r9364' in sample):
    dsid = sample[11:17]
  if ('mc16' in sample) and ('r10201' in sample):
    dsid = sample[11:17]
  if ('mc16' in sample) and ('r10724' in sample):
    dsid = sample[11:17]
  return dsid

mcperiods = {"mc16a": "284500",
            "mc16d": "300000",
            "mc16e": "310000"}

for mcperiod in mcperiods:
  with open("data/"+mcperiod+"_VBSWy_STDM4.txt") as f:
    samples = [sample.rstrip() for sample in f]

  for sample in samples:
    #ignore empty lines
    if (sample == ""):
      continue
    dsid = get_dsid(sample)
    #check for prw file
    prwcheck = os.path.isfile("data/prw/pileup_chan"+dsid+"_run"+mcperiods[mcperiod]+".root")
    if not prwcheck:
      print("Please add PRW file for sample " +sample+" to VBSWgamma/data/prw")
      sys.exit(1)
    #check prw file is added to config
    prwconfigcheck = 0
    prwsystconfigcheck = 0
    for line in open("data/VBSWgamma.config", 'r'):
      if "pileup_chan"+dsid+"_run"+mcperiods[mcperiod]+".root" in line:
        prwconfigcheck = 1
        continue
    for line in open("data/VBSWgamma_SYSTS.config", 'r'):
      if "pileup_chan"+dsid+"_run"+mcperiods[mcperiod]+".root" in line:
        prwsystconfigcheck = 1
        continue
    if (prwconfigcheck+prwsystconfigcheck !=2):
      print("Please add prw file for "+sample+" to VBSWgamma.config and VBSWgamma_SYSTS.config")
      exit(1)
    #check for info in MCSamples.config
    entries = 0
    for line in open("data/MCSamples.config", 'r'):
      if "SampleName."+dsid in line:
	entries = entries+1
	continue
      if "CrossSection."+dsid in line:
	entries = entries+1
	continue
      if "kFactor."+dsid in line:
	entries = entries+1
	continue
      if "GeneratorEfficiency."+dsid in line:
	entries = entries+1
	continue
      if (entries ==4):
	break
    if (entries ==4):
      continue
    else:
     print("Please make sure SampleName, CrossSection, kFactor, and GeneratorEfficiency are added to MCSamples.config for sample "+sample)
     sys.exit(1)	
