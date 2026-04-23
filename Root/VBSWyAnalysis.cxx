#include <AsgTools/MessageCheck.h>
#include <VBSWgamma/VBSWyAnalysis.h>
#include "xAODCutFlow/CutBookkeeper.h"
#include "xAODCutFlow/CutBookkeeperContainer.h"
#include "xAODMetaData/FileMetaData.h"
#include "xAODJet/JetConstituentVector.h"
#include <bitset>

#include "PhotonVertexSelection/PhotonVertexHelpers.h" //Added by Xi Wang, used for muon z0 calculation
#include "xAODTracking/TrackParticlexAODHelpers.h" //Added by Xi Wang, used for muon d0 calculation

typedef ElementLink<xAOD::TruthParticleContainer> TruthLink_t;

// in order to distribute the algo to workers
// avoid using it with prive namespace
ClassImp(VBSWyAnalysis)

VBSWyAnalysis :: VBSWyAnalysis (const char *name )
    : HgammaAnalysis (name),
	  m_Wy2jEventClassifier(nullptr)
{
  // Here you put any code for the base initialization of variables,
  // e.g. initialize all pointers to 0.  This is also where you
  // declare all properties for your algorithm.  Note that things like
  // resetting statistics variables or booking histograms should
  // rather go into the initialize() function.

  ATH_MSG_INFO("VBSWyAnalysis algorithm is constructed");

}


// HGamAnalysisFramework will call its initialize
// derived classes are required to do in createOutput()
//EL::StatusCode VBSWyAnalysis :: initialize ()
//{
  // Here you do everything that needs to be done at the very
  // beginning on each worker node, e.g. create histograms and output
  // trees.  This method gets called before any input files are
  // connected.
//  return EL::StatusCode::SUCCESS;
//}

EL::StatusCode VBSWyAnalysis :: fileExecute ()
{
  if (isTruth1){
    return StatusCode::SUCCESS;
  }

  const xAOD::CutBookkeeperContainer *completeCBC = nullptr;
  const xAOD::CutBookkeeper *allEvents = nullptr;
  //wk()->xaodEvent()->retrieveMetaInput(completeCBC, "CutBookkeepers");
  ANA_CHECK(wk()->xaodEvent()->retrieveMetaInput(completeCBC, "CutBookkeepers"));
  int maxCycle = -1;

  for (auto cbk : *completeCBC){
    if (cbk->name() == "AllExecutedEvents" && cbk->inputStream() == "StreamAOD" && cbk->cycle() > maxCycle){
      allEvents = cbk;
      maxCycle = cbk->cycle();
    }
  }
  
  if (allEvents == nullptr){
    return StatusCode::FAILURE;
  }

  for (auto cbk : *completeCBC){
    if (cbk->name() == "AllExecutedEvents" && cbk->inputStream() == "StreamAOD" && cbk->cycle() == maxCycle){
      double sumw = cbk->sumOfEventWeights();
      sum_of_weights += sumw;
    }
  }
  return StatusCode::SUCCESS;
}

EL::StatusCode VBSWyAnalysis :: createOutput()
{
  // Here you setup the histograms needed for you analysis. This method
  // gets called after the Handlers are initialized, so that the systematic
  // registry is already filled.

  //histoStore()->createTH1F("m_yy", 60, 110, 140);
  HG::Config conf       = *config();


  DoZjetsTree = conf.getBool("DoZjetsTree",false);
  DoDijetTree = conf.getBool("DoDijetTree",false);
  DoTruthCutflow = conf.getBool("DoTruthCutflow",false);
  isTruth1 = conf.getBool("IsTruth1",false);

  auto _file = wk()->getOutputFile("MxAOD");
  thetree = new TTree("vbswy","TTree for the VBSWgamma analysis");
  thetree->SetDirectory( _file );
  initialize_tree( thetree );
  
  if (DoZjetsTree){
    zjets_tree = new TTree("zjets_tree","TTree for fake lepton with fake factor method");
    zjets_tree->SetDirectory(_file);
    initialize_zjets_tree( zjets_tree );

    ffcutflow = new TH1F();
    ffcutflow->SetName("ffcutflow");
    ffcutflow->SetTitle("ffcutflow");
    ffcutflow->SetDirectory( _file );

    ffcutflow_weight = new TH1F();
    ffcutflow_weight->SetName("ffcutflow_weight");
    ffcutflow_weight->SetTitle("ffcutflow_weight");
    ffcutflow_weight->SetDirectory( _file );
  }

  if (DoDijetTree){
    dijet_tree = new TTree("dijet_tree","TTree for fake lepton with fake factor method using dijet events");
    dijet_tree->SetDirectory(_file);
    initialize_dijet_tree( dijet_tree );

    djcutflow = new TH1F();
    djcutflow->SetName("djcutflow");
    djcutflow->SetTitle("djcutflow");
    djcutflow->SetDirectory( _file );

    djcutflow_weight = new TH1F();
    djcutflow_weight->SetName("djcutflow_weight");
    djcutflow_weight->SetTitle("djcutflow_weight");
    djcutflow_weight->SetDirectory( _file );
  }

  if (DoTruthCutflow){
    truthcutflow = new TH1F();
    truthcutflow->SetName("truthcutflow");
    truthcutflow->SetTitle("truthcutflow");
    truthcutflow->SetDirectory( _file );
  }

  if (DoEfakegamTree){
    efakegam_tree = new TTree("efakegam_tree","TTree for electron fake photon with fake factor method");
    efakegam_tree->SetDirectory(_file);
    initialize_efakegam_tree( efakegam_tree );

    efgcutflow = new TH1F();
    efgcutflow->SetName("efgcutflow");
    efgcutflow->SetTitle("efgcutflow");
    efgcutflow->SetDirectory( _file );

    efgcutflow_weight = new TH1F();
    efgcutflow_weight->SetName("efgcutflow_weight");
    efgcutflow_weight->SetTitle("efgcutflow_weight");
    efgcutflow_weight->SetDirectory( _file );
  }

  for (auto sys: getSystematics()){
    if (HG::isMC() && !isGlobalWeightTheorySyst(sys.name().c_str()) && !isGlobalWeightSyst(sys.name().c_str())){
      std::string systname = sys.name().c_str();
      if (systname == "") { 
        systname = "nominal";
      }
      TTree *systtree = new TTree(("vbswy_"+systname).c_str(),(systname+"_tree").c_str());
      systtree->SetDirectory( _file );
      initialize_syst_tree( systtree );
      systtrees.push_back(systtree);
    }
  }

  ATH_MSG_INFO("Create TTree vbswy and connect to output stream MxAOD");
  DAOD_tree = new TTree("DAOD_tree","TTree for lumi, XS and Sum_of_Weights");
  DAOD_tree->SetDirectory(_file);
  DAOD_tree->Branch("dsid",&dsid);
  DAOD_tree->Branch("luminosity",&luminosity);
  DAOD_tree->Branch("xsection",&xsection);
  DAOD_tree->Branch("geneff",&geneff);
  DAOD_tree->Branch("kfactor",&kfactor);
  DAOD_tree->Branch("xsbrfiltereff",&xsbrfiltereff);
  DAOD_tree->Branch("sum_of_weights",&sum_of_weights);
  DAOD_tree->Branch("th_weightnames",&th_weightnames);
  DAOD_tree->Branch("tree_syst_weightnames",&tree_syst_weightnames);
  DAOD_tree->Branch("global_syst_weightnames",&global_syst_weightnames);


  _file = nullptr;
  ANA_CHECK(loadORTool());

  return EL::StatusCode::SUCCESS;
}

EL::StatusCode VBSWyAnalysis :: execute ()
{
  if (!isTruth1){
    HgammaAnalysis::execute();
  }

  int i = 0;
  for (auto sys: getSystematics()){
    if (!isGlobalWeightTheorySyst(sys.name().c_str()) && !isGlobalWeightSyst(sys.name().c_str())){
      //std::cout<<"Executing tree for systematic: "<<sys.name().c_str()<<std::endl;
      if ((i == 0) || HG::isMC()){ 
        execute_tree(i, sys);
      }
      i++;
    }
  }

  return EL::StatusCode::SUCCESS;
}

EL::StatusCode VBSWyAnalysis :: execute_tree (int tree_index, const CP::SystematicSet sys)
{
  // Here you do everything that needs to be done on every single
  // events, e.g. read input variables, apply cuts, and fill
  // histograms and trees.  This is where most of your actual analysis
  // code will go.

  // use HGam wrapper as much as possible
  // only use EventInfo when the function is not supported in the wrapper
  const xAOD::EventInfo *eventInfo = nullptr;
  ANA_CHECK (evtStore()->retrieve (eventInfo, "EventInfo"));

  ////////////////////////////
  //      MC TRUTH INFO     //
  ////////////////////////////
  if (HG::isMC() && (tree_index == 0)) {
    initialize_truth_leaves();
    xAOD::TruthParticleContainer photons_truth = truthHandler()->getPhotons();
    xAOD::JetContainer jets_truth = truthHandler()->getJets();
    xAOD::TruthParticleContainer muons_truth = truthHandler()->getMuons();
    xAOD::TruthParticleContainer neutrinos_truth = truthHandler()->getNeutrinos();
    xAOD::TruthParticleContainer electrons_truth = truthHandler()->getElectrons();
    xAOD::MissingETContainer met_truth_container = truthHandler()->getMissingET();

    xAOD::TruthParticleContainer photons_truth_sel = truthHandler()->applyPhotonSelection(photons_truth);
    xAOD::JetContainer jets_truth_sel = truthHandler()->applyJetSelection(jets_truth);
    xAOD::TruthParticleContainer muons_truth_sel = truthHandler()->applyMuonSelection(muons_truth);
    xAOD::TruthParticleContainer neutrinos_truth_sel = truthHandler()->applyNeutrinoSelection(neutrinos_truth);
    xAOD::TruthParticleContainer electrons_truth_sel = truthHandler()->applyElectronSelection(electrons_truth);
    xAOD::MissingETContainer met_truth_container_sel = truthHandler()->applyMissingETSelection(met_truth_container);
    // initialize histograms
    truthcutflow->Fill("Has containers",1);
    truthcutflow->Fill("Photon Selected",0);
    truthcutflow->Fill("Lepton Selected",0);
    truthcutflow->Fill("Jets Selected",0);
    truthcutflow->Fill("Passed overlap photon",0);
    truthcutflow->Fill("Pass overlap lepton",0);
    truthcutflow->Fill("Pass overlap jets",0);
    truthcutflow->Fill("Photon acceptance",0);
    truthcutflow->Fill("Lepton acceptance",0);
    truthcutflow->Fill("ly_mass",0);
    truthcutflow->Fill("MET",0);
    truthcutflow->Fill("mTW",0);
    truthcutflow->Fill("B veto",0);
    truthcutflow->Fill("Two jets",0);
    truthcutflow->Fill("Jet pT",0);
    truthcutflow->Fill("Mjj",0);
    truthcutflow->Fill("dR",0);
    truthcutflow->Fill("dPhi",0);
    truthcutflow->Fill("dYjj",0);
    truthcutflow->Fill("No gapjets",0);
    truthcutflow->Fill("ly_xi < 0.35",0);
    
    SG::AuxElement::Accessor<float> rapidity_dressed("rapidity_dressed");
    SG::AuxElement::Accessor<float> eta_dressed("eta_dressed");
    SG::AuxElement::Accessor<float> phi_dressed("phi_dressed");
    SG::AuxElement::Accessor<unsigned int> classifierParticleType("classifierParticleType");
    SG::AuxElement::Accessor<unsigned int> classifierParticleOrigin("classifierParticleOrigin");
    SG::AuxElement::Accessor<float> etcone20("etcone20");
    SG::AuxElement::Accessor<float> etcone40("etcone40");
    SG::AuxElement::Accessor<float> ptcone20("ptcone20");
    //SG::AuxElement::Accessor<float> TruthIsoCentralEventShape_rho("TruthIsoCentralEventShape_rho");
    //SG::AuxElement::Accessor<float> TruthIsoForwardEventShape_rho("TruthIsoForwardEventShape_rho");


    //rho_truth_central = TruthIsoCentralEventShape_rho(*eventInfo) * HG::invGeV;
    //rho_truth_forward = TruthIsoForwardEventShape_rho(*eventInfo) * HG::invGeV;
     
    std::sort( photons_truth_sel.begin(), photons_truth_sel.end(), order_pT );
    std::sort( electrons_truth_sel.begin(), electrons_truth_sel.end(), order_pT );
    std::sort( muons_truth_sel.begin(), muons_truth_sel.end(), order_pT );
    std::sort( jets_truth_sel.begin(), jets_truth_sel.end(), order_pT );
    std::sort( neutrinos_truth_sel.begin(), neutrinos_truth_sel.end(), order_pT );

    int init = 0;
    if (photons_truth_sel.size() > 0){
      truthcutflow->Fill("Photon Selected",1);
      if (muons_truth_sel.size()+electrons_truth_sel.size() > 0){
        truthcutflow->Fill("Lepton Selected",1);
	if (jets_truth_sel.size() > 1){
	  truthcutflow->Fill("Jets Selected",1);
          init = 1;
	}
      }
    }


    truthHandler()->removeOverlap(photons_truth_sel, jets_truth_sel, electrons_truth_sel, muons_truth_sel);
    ANA_MSG_DEBUG("Truth-level OR done");

    int pass_or = 0;
    if (init){
      if (photons_truth_sel.size() > 0){
	truthcutflow->Fill("Passed overlap photon",1);
	if (muons_truth_sel.size()+electrons_truth_sel.size() > 0){
	  truthcutflow->Fill("Pass overlap lepton",1);
	  if (jets_truth_sel.size() > 1){
	    truthcutflow->Fill("Pass overlap jets",1);
            pass_or = 1;
	  }
	}
      }
    }

    
    TLorentzVector j0_truth;
    TLorentzVector j1_truth;
    TLorentzVector jj_truth;
    TLorentzVector gam_truth;
    TLorentzVector gam2_truth;
    TLorentzVector lep_truth_tlv;
    TLorentzVector lepgam_truth;
    TLorentzVector nu_truth_tlv;
    TLorentzVector lepnu_truth_tlv;
    TLorentzVector w_from_MET_truth;
    TLorentzVector wy_from_MET_truth;

    if (electrons_truth_sel.size() > 0){
      e_truth_charge = electrons_truth_sel[0]->charge();
      e_truth_pt = electrons_truth_sel[0]->auxdata<float>("pt_dressed") * HG::invGeV;
      e_truth_eta = electrons_truth_sel[0]->auxdata<float>("eta_dressed");
      e_truth_phi = electrons_truth_sel[0]->auxdata<float>("phi_dressed");
      e_truth_e = electrons_truth_sel[0]->auxdata<float>("e_dressed") * HG::invGeV;

      if (electrons_truth_sel.size() > 1){
        e2_truth_charge = electrons_truth_sel[1]->charge();
        e2_truth_pt = electrons_truth_sel[1]->auxdata<float>("pt_dressed") * HG::invGeV;
        e2_truth_eta = electrons_truth_sel[1]->auxdata<float>("eta_dressed");
        e2_truth_phi = electrons_truth_sel[1]->auxdata<float>("phi_dressed");
        e2_truth_e = electrons_truth_sel[1]->auxdata<float>("e_dressed") * HG::invGeV;
      }
    }

    if (muons_truth_sel.size() > 0){
      mu_truth_charge = muons_truth_sel[0]->charge();
      mu_truth_pt = muons_truth_sel[0]->auxdata<float>("pt_dressed") * HG::invGeV;
      mu_truth_eta = muons_truth_sel[0]->auxdata<float>("eta_dressed");
      mu_truth_phi = muons_truth_sel[0]->auxdata<float>("phi_dressed");
      mu_truth_e = muons_truth_sel[0]->auxdata<float>("e_dressed") * HG::invGeV;

      if (muons_truth_sel.size() > 1){
        mu2_truth_charge = muons_truth_sel[1]->charge();
        mu2_truth_pt = muons_truth_sel[1]->auxdata<float>("pt_dressed") * HG::invGeV;
        mu2_truth_eta = muons_truth_sel[1]->auxdata<float>("eta_dressed");
        mu2_truth_phi = muons_truth_sel[1]->auxdata<float>("phi_dressed");
        mu2_truth_e = muons_truth_sel[1]->auxdata<float>("e_dressed") * HG::invGeV;
      }
    }

    if (photons_truth_sel.size() > 0){
      pass_onegam_truth = 1;
      gam_truth = photons_truth_sel[0]->p4();
      gam_truth_pt = gam_truth.Pt() * HG::invGeV;
      gam_truth_eta = gam_truth.Eta();
      gam_truth_phi = gam_truth.Phi();
      gam_truth_rap = gam_truth.Rapidity();
      gam_truth_e = gam_truth.E() * HG::invGeV;

      gam_truth_topoETcone20 = (etcone20(*photons_truth_sel[0])) *.001;
      gam_truth_topoETcone40 = (etcone40(*photons_truth_sel[0])) *.001;
      gam_truth_pTcone20 = ptcone20(*photons_truth_sel[0]) *.001;

      if (photons_truth_sel.size() > 1){
        gam2_truth = photons_truth_sel[1]->p4();
        gam2_truth_pt = gam2_truth.Pt() * HG::invGeV;
        gam2_truth_eta = gam2_truth.Eta();
        gam2_truth_phi = gam2_truth.Phi();
        gam2_truth_e = gam2_truth.E() * HG::invGeV;
      }
    }


    lep_n_truth += electrons_truth_sel.size();
    lep_n_truth += muons_truth_sel.size();
    e_n_truth = electrons_truth_sel.size();
    mu_n_truth = muons_truth_sel.size();

    pass_onelep_truth = ( lep_n_truth == 1 );

    if( pass_onelep_truth ){
      if (muons_truth_sel.size() == 0 && electrons_truth_sel.size() > 0){
        is_Wenu_truth = 1;
        lep_truth_charge = electrons_truth_sel[0]->charge();
        pass_trigger_pt_truth = (e_truth_pt > 24.);
        lep_truth_pt = e_truth_pt;
        lep_truth_phi = e_truth_phi;
        lep_truth_eta = e_truth_eta;
        lep_truth_e = e_truth_e;
        lep_truth_tlv.SetPtEtaPhiE(electrons_truth_sel[0]->auxdata<float>("pt_dressed"),e_truth_eta,e_truth_phi,electrons_truth_sel[0]->auxdata<float>("e_dressed"));
        lep_truth_m = lep_truth_tlv.M() * HG::invGeV;
        lep_truth_rap = lep_truth_tlv.Rapidity();
      }
      else if (muons_truth_sel.size() > 0 && electrons_truth_sel.size() == 0){
        is_Wmunu_truth = 1;
        lep_truth_charge = muons_truth_sel[0]->charge();
        pass_trigger_pt_truth = (mu_truth_pt > 20.);
        lep_truth_pt = mu_truth_pt;
        lep_truth_phi = mu_truth_phi;
        lep_truth_eta = mu_truth_eta;
        lep_truth_e = mu_truth_e;
        lep_truth_tlv.SetPtEtaPhiE(muons_truth_sel[0]->auxdata<float>("pt_dressed"),mu_truth_eta,mu_truth_phi,muons_truth_sel[0]->auxdata<float>("e_dressed"));
        lep_truth_m = lep_truth_tlv.M() * HG::invGeV;
        lep_truth_rap = lep_truth_tlv.Rapidity();
      }
      else{
        is_Wenu_truth = (e_truth_pt > mu_truth_pt);
        is_Wmunu_truth = (mu_truth_pt > e_truth_pt);
        if (is_Wenu_truth){
	  lep_truth_pt = e_truth_pt;
	  lep_truth_phi = e_truth_phi;
	  lep_truth_eta = e_truth_eta;
	  lep_truth_e = e_truth_e;
	  lep_truth_tlv.SetPtEtaPhiE(electrons_truth_sel[0]->auxdata<float>("pt_dressed"),e_truth_eta,e_truth_phi,electrons_truth_sel[0]->auxdata<float>("e_dressed"));
	  lep_truth_m = lep_truth_tlv.M() * HG::invGeV;
	  lep_truth_rap = lep_truth_tlv.Rapidity();
        } else{
	  lep_truth_pt = mu_truth_pt;
	  lep_truth_phi = mu_truth_phi;
	  lep_truth_eta = mu_truth_eta;
	  lep_truth_e = mu_truth_e;
	  lep_truth_tlv.SetPtEtaPhiE(muons_truth_sel[0]->auxdata<float>("pt_dressed"),mu_truth_eta,mu_truth_phi,muons_truth_sel[0]->auxdata<float>("e_dressed"));
	  lep_truth_m = lep_truth_tlv.M() * HG::invGeV;
	  lep_truth_rap = lep_truth_tlv.Rapidity();
        }
        lep_truth_charge = ( (is_Wenu_truth) ? electrons_truth_sel[0]->charge() : muons_truth_sel[0]->charge());
        pass_trigger_pt_truth = ((e_truth_pt > 24.) || (mu_truth_pt > 20.));
      }

      if ( pass_onegam_truth ){
        truth_dR_ly = lep_truth_tlv.DeltaR(gam_truth);

        lepgam_truth = lep_truth_tlv + gam_truth;
        ly_truth_rap = lepgam_truth.Rapidity();
        ly_truth_phi = lepgam_truth.Phi();
        ly_truth_eta = lepgam_truth.Eta();
        ly_truth_m = lepgam_truth.M() * HG::invGeV;
        ly_truth_pt = lepgam_truth.Pt() * HG::invGeV;
        ly_truth_e = lepgam_truth.E() * HG::invGeV;
        pass_ly_Z_veto_truth = ( (lepgam_truth.M() * HG::invGeV < (91.18 - 10.0) ) || (lepgam_truth.M() * HG::invGeV > (91.18 + 10.0) ) );
      }
    } // end if onelep
    else{
      pass_trigger_pt_truth = false;
    }

    if (neutrinos_truth_sel.size() > 0){
      nu_truth_tlv = neutrinos_truth_sel[0]->p4();
      nu_truth_pt = nu_truth_tlv.Pt() * HG::invGeV;
      nu_truth_eta = nu_truth_tlv.Eta();
      nu_truth_phi = nu_truth_tlv.Phi();
      nu_truth_e = nu_truth_tlv.E() * HG::invGeV;
      if (pass_onelep_truth){
        lepnu_truth_tlv = lep_truth_tlv + nu_truth_tlv;
        lepnu_truth_m = lepnu_truth_tlv.M() * HG::invGeV;
      }
    }

    if (met_truth_container_sel.size() > 0){
      xAOD::MissingET* refmet_truth = met_truth_container_sel["NonInt"]; // MET from neutrinos i.e. 'Non-Int'eracting particles
      met_truth_phi = refmet_truth->phi();
      met_truth = refmet_truth->met() * HG::invGeV;
      met_x_truth = refmet_truth->mpx() * HG::invGeV;
      met_y_truth = refmet_truth->mpy() * HG::invGeV;
    }

    if (jets_truth_sel.size() >= 2){
      pass_twojet_truth =1;
      j0_truth = jets_truth_sel[0]->p4();
      j0_truth_pt = j0_truth.Pt() * HG::invGeV;
      j0_truth_rap = j0_truth.Rapidity();
      j0_truth_eta = j0_truth.Eta();
      j0_truth_phi = j0_truth.Phi();
      j0_truth_e = j0_truth.E() * HG::invGeV;

      j1_truth = jets_truth_sel[1]->p4();
      j1_truth_pt = j1_truth.Pt() * HG::invGeV; 
      j1_truth_rap = j1_truth.Rapidity();
      j1_truth_eta = j1_truth.Eta();
      j1_truth_phi = j1_truth.Phi();
      j1_truth_e = j1_truth.E() * HG::invGeV;

      jj_truth = j0_truth + j1_truth;
      jj_truth_m = jj_truth.M() * HG::invGeV;
      jj_truth_pt = jj_truth.Pt() * HG::invGeV;
      jj_truth_drap = fabs( j0_truth_rap - j1_truth_rap );
      jj_truth_deta = fabs( j0_truth_eta - j1_truth_eta );
      jj_truth_dphi = j0_truth.DeltaPhi(j1_truth);
      jj_truth_dr = sqrt(jj_truth_dphi*jj_truth_dphi + jj_truth_drap*jj_truth_drap);

      double phi_fwd_truth_jj = (j0_truth_rap > j1_truth_rap) ? (j0_truth_phi) : (j1_truth_phi);
      double phi_bwd_truth_jj = (j0_truth_rap <= j1_truth_rap) ? (j0_truth_phi) : (j1_truth_phi);
      jj_truth_dphi_signed = mpi_pi(phi_fwd_truth_jj - phi_bwd_truth_jj);

      double phi_fwd_truth_lepgam = (lep_truth_rap > gam_truth_rap) ? (lep_truth_phi) : (gam_truth_phi);
      double phi_bwd_truth_lepgam = (lep_truth_rap <= gam_truth_rap) ? (lep_truth_phi) : (gam_truth_phi);
      lepgam_truth_dphi_signed = mpi_pi(phi_fwd_truth_lepgam - phi_bwd_truth_lepgam);

      std::vector<TLorentzVector> jlist_truth;
      for( auto _truth_jet : jets_truth_sel ){
        auto truth_jet = _truth_jet->p4();
        jlist_truth.push_back( truth_jet );
      }
      truth_ngapjets = get_truth_ngapjet( jlist_truth );

      if ( pass_onegam_truth ){
        gam_truth_xi = abs(gam_truth.Rapidity()-0.5*(j0_truth_rap+j1_truth_rap)) / jj_truth_drap ;
        if ( pass_onelep_truth ){
          ly_truth_xi = abs(ly_truth_rap-0.5*(j0_truth_rap + j1_truth_rap)) / jj_truth_drap;
          truth_dR_ly_jj = lepgam_truth.DeltaR(jj_truth); 
          truth_dPhi_ly_jj = lepgam_truth.DeltaPhi(jj_truth);
        }
      }

      if ( pass_onelep_truth ){
        lep_truth_xi = abs(lep_truth_tlv.Rapidity()-0.5*(j0_truth_rap+j1_truth_rap)) / jj_truth_drap ;
      }

    }// jets

    xAOD::JetContainer jets_btagged_truth = truthHandler()->applyBJetSelection(jets_truth_sel); //default working point
    n_bjets_truth = jets_btagged_truth.size();

    double j0gam_dphi_truth = j0_truth.DeltaPhi(gam_truth);
    double j0gam_dy_truth = fabs(j0_truth.Rapidity() - gam_truth.Rapidity());
    j0gam_truth_dr = sqrt(j0gam_dphi_truth*j0gam_dphi_truth+j0gam_dy_truth*j0gam_dy_truth);

    double j1gam_dphi_truth = j1_truth.DeltaPhi(gam_truth);
    double j1gam_dy_truth = fabs(j1_truth.Rapidity() - gam_truth.Rapidity());
    j1gam_truth_dr = sqrt(j1gam_dphi_truth*j1gam_dphi_truth+j1gam_dy_truth*j1gam_dy_truth);

    double j0lep_dphi_truth = j0_truth.DeltaPhi(lep_truth_tlv);
    double j0lep_dy_truth = fabs(j0_truth.Rapidity() - lep_truth_tlv.Rapidity());
    j0lep_truth_dr = sqrt(j0lep_dphi_truth*j0lep_dphi_truth+j0lep_dy_truth*j0lep_dy_truth);

    double j1lep_dphi_truth = j1_truth.DeltaPhi(lep_truth_tlv);
    double j1lep_dy_truth = fabs(j1_truth.Rapidity() - lep_truth_tlv.Rapidity());
    j1lep_truth_dr = sqrt(j1lep_dphi_truth*j1lep_dphi_truth+j1lep_dy_truth*j1lep_dy_truth);

    double lepgam_dphi_truth = lep_truth_tlv.DeltaPhi(gam_truth);
    double lepgam_dy_truth = fabs(lep_truth_tlv.Rapidity() - gam_truth.Rapidity());
    lepgam_truth_dr = sqrt(lepgam_dphi_truth*lepgam_dphi_truth+lepgam_dy_truth*lepgam_dy_truth);

    pass_dr_truth = ( abs(jj_truth_dr > 0.4) && abs(j0gam_truth_dr > 0.4) && abs(j1gam_truth_dr > 0.4) && abs(j0lep_truth_dr > 0.4) && abs(j1lep_truth_dr > 0.4) && abs(lepgam_truth_dr) > 0.4 );

    if ( met_truth_container_sel.size() > 0){
      if (pass_twojet_truth){
        j0met_truth_dphi = abs(mpi_pi(j0_truth_phi - met_truth_phi)); 
        j1met_truth_dphi = abs(mpi_pi(j1_truth_phi - met_truth_phi)); 
        pass_dphi_truth = ( abs(j0met_truth_dphi > 0.4) && abs(j1met_truth_dphi > 0.4) );
      }
      if ( pass_onelep_truth ){
        w_from_MET_truth = HG::leptonic_W(lep_truth_tlv, met_x_truth*HG::GeV, met_y_truth*HG::GeV, met_truth*HG::GeV); //from HGamAnalysisFramework/HGamVariables.h
        w_from_MET_truth_pt_BUGGED = w_from_MET_truth.Pt() * HG::invGeV;
        w_from_MET_truth_eta_BUGGED = w_from_MET_truth.Eta();
        w_truth_mT = TMath::Sqrt(2*(lep_truth_pt)*(TMath::Abs(met_truth))*(1-TMath::Cos(TMath::Abs((met_truth_phi)-(lep_truth_phi))))) ;
        w_from_MET_truth_rap_BUGGED = w_from_MET_truth.Rapidity();
        w_from_MET_truth_E_BUGGED = w_from_MET_truth.E() * HG::invGeV;
        w_from_MET_truth_phi_BUGGED = w_from_MET_truth.Phi();
        if (pass_twojet_truth ){
          w_from_MET_truth_xi_BUGGED = abs(w_from_MET_truth_rap_BUGGED-0.5*(j0_truth_rap + j1_truth_rap)) / jj_truth_drap;
        }
        if ( pass_onegam_truth ){
          truth_dR_Wy_BUGGED = w_from_MET_truth.DeltaR(gam_truth); 
          wy_from_MET_truth = w_from_MET_truth + gam_truth;
          wy_from_MET_truth_m_BUGGED = wy_from_MET_truth.M() * HG::invGeV;
          wy_from_MET_truth_pt_BUGGED = wy_from_MET_truth.Pt() * HG::invGeV;
          wy_from_MET_truth_eta_BUGGED = wy_from_MET_truth.Eta();
          wy_from_MET_truth_rap_BUGGED = wy_from_MET_truth.Rapidity();
          wy_from_MET_truth_E_BUGGED = wy_from_MET_truth.E() * HG::invGeV;
          wy_from_MET_truth_phi_BUGGED = wy_from_MET_truth.Phi();
          if ( pass_twojet_truth ){
            wy_from_MET_truth_xi_BUGGED = abs(wy_from_MET_truth_rap_BUGGED-0.5*(j0_truth_rap + j1_truth_rap)) / jj_truth_drap;
            truth_dR_Wy_jj_BUGGED = wy_from_MET_truth.DeltaR(jj_truth); 
            truth_dPhi_Wy_jj_BUGGED = wy_from_MET_truth.DeltaPhi(jj_truth);
          }
        } // photons
      } // leptons
    } // met



    //Cutflow
    if (init && pass_or){
      if (pass_onegam_truth && (gam_truth_pt > 22) && (gam_truth_eta > - 2.37) && (gam_truth_eta < 2.37)){
	truthcutflow->Fill("Photon acceptance",1);
	if (pass_onelep_truth && (lep_truth_pt > 30) && (lep_truth_eta > -2.5) && (lep_truth_eta < 2.5)){
	  truthcutflow->Fill("Lepton acceptance",1);
	  if (pass_ly_Z_veto_truth){
	    truthcutflow->Fill("ly_mass",1);
	    if (met_truth > 30.0){
	      truthcutflow->Fill("MET",1);
	      if (w_truth_mT > 30.0){
		truthcutflow->Fill("mTW",1);
		if (n_bjets_truth == 0){
		  truthcutflow->Fill("B veto",1);
		  if (pass_twojet_truth){
		    truthcutflow->Fill("Two jets",1);
		    if ((j0_truth_pt > 50.0) && (j1_truth_pt > 50.0)){
		      truthcutflow->Fill("Jet pT",1);
		      if (jj_truth_m > 1000){
			truthcutflow->Fill("Mjj",1);
			if (pass_dr_truth){
			  truthcutflow->Fill("dR",1);
			  if (pass_dphi_truth){
			    truthcutflow->Fill("dPhi",1);
			    if (jj_truth_drap > 2){
			      truthcutflow->Fill("dYjj",1);
			      if (truth_ngapjets == 0){
				truthcutflow->Fill("No gapjets",1);
				if (ly_truth_xi <= 0.35){
				  truthcutflow->Fill("ly_xi < 0.35",1);
				}
			      }
			    }
			  }
			}
		      }
		    }
		  }
		}
	      }
	    }
	  }
	} 
      }
    }
    


  }// isMc

  if (isTruth1){
    return EL::StatusCode::SUCCESS;
  }


  if (!HG::isMC()){
    gErrorIgnoreLevel = kError;
  }
  //Apply the systematic variation
  //std::cout<<"RUNNING ON SYST: "<<sys.name().c_str()<<std::endl;
  applySystematicVariation(sys);

  // Important to keep this, so that internal tools / event variables
  // are filled properly.
  
  initialize_leaves();

  runnumber = eventHandler()->runNumber ();
  eventnumber = eventInfo->eventNumber ();
  // TODO
  n_primary_vertex = eventHandler()->numberOfPrimaryVertices();
  pass_primary_vertex = eventHandler()->passVertex(eventInfo);
  mu = eventHandler()->mu();
  //if (!pass_primary_vertex){
  //  return EL::StatusCode::SUCCESS;
  //}


  // Sample Overlap Removal
  // W+jets - Remove events in OR
  if (HG::isMC() && ((eventHandler()->mcChannelNumber() >= 364156) && (eventHandler()->mcChannelNumber() <= 364197))){
    pass_vy_OR = !(eventHandler()->inVGammaOR_1lep());
  }
  // W+jets (Sherpa 2.2.11) - Remove events in OR
  if (HG::isMC() && ((eventHandler()->mcChannelNumber() >= 700338) && (eventHandler()->mcChannelNumber() <= 700349))){
    pass_vy_OR = !(eventHandler()->inVGammaOR_1lep());
  }
  // QCD W+gamma - Remove events not in OR
  if (HG::isMC() && ((eventHandler()->mcChannelNumber() >= 700015) && (eventHandler()->mcChannelNumber() <= 700017))){
    pass_vy_OR = eventHandler()->inVGammaOR_1lep();
  }
  // QCD W+gamma (Sherpa 2.2.11) - Remove events not in OR
  if (HG::isMC() && ((eventHandler()->mcChannelNumber() >= 700402) && (eventHandler()->mcChannelNumber() <= 700404))){
    pass_vy_OR = eventHandler()->inVGammaOR_1lep();
  }
  // QCD W+gamma (MGPy8EG) - Remove events not in OR
  if (HG::isMC() && ((eventHandler()->mcChannelNumber() >= 504678) && (eventHandler()->mcChannelNumber() <= 504680))){
    pass_vy_OR = eventHandler()->inVGammaOR_1lep();
  }
  // ttbar - Remove events in OR for nonallhad sample
  if (HG::isMC() && (eventHandler()->mcChannelNumber() == 410470)){
    pass_vy_OR = ((!eventHandler()->inVGammaOR_1lep()) && (!eventHandler()->inVGammaOR_2lep()));
  }
  // ttbar - Remove events in OR for di-lepton sample 
  if (HG::isMC() && (eventHandler()->mcChannelNumber() == 410472)){
    pass_vy_OR = !eventHandler()->inVGammaOR_2lep();
  }
  // ttgamma - Remove events not in OR
  if (HG::isMC() && (eventHandler()->mcChannelNumber() == 410389)){
    pass_vy_OR = eventHandler()->inVGammaOR_1lep();
  }
  // Z+jets - Remove events in OR
  if (HG::isMC() && ((eventHandler()->mcChannelNumber() >= 364100) && (eventHandler()->mcChannelNumber() <= 364141))){
    pass_vy_OR = !(eventHandler()->inVGammaOR_2lep());
  }
  // Z+jets (Sherpa 2.2.11) - Remove events in OR
  if (HG::isMC() && ((eventHandler()->mcChannelNumber() >= 700320) && (eventHandler()->mcChannelNumber() <= 700334))){
    pass_vy_OR = !(eventHandler()->inVGammaOR_2lep());
  }
  // QCD Z+gamma - Remove events not in OR
  if (HG::isMC() && ((eventHandler()->mcChannelNumber() >= 700011) && (eventHandler()->mcChannelNumber() <= 700013))){
    pass_vy_OR = eventHandler()->inVGammaOR_2lep();
  }
  // QCD Z+gamma (Sherpa 2.2.11) - Remove events not in OR
  // (Z(->nunu)+gamma is not overlap removed)
  if (HG::isMC() && ((eventHandler()->mcChannelNumber() >= 700398) && (eventHandler()->mcChannelNumber() <= 700400))){
    pass_vy_OR = eventHandler()->inVGammaOR_2lep();
  }
  // VBFZ - Remove events in OR
  if (HG::isMC() && ((eventHandler()->mcChannelNumber() >= 308092) && (eventHandler()->mcChannelNumber() <= 308094))){
    pass_vy_OR = !(eventHandler()->inVGammaOR_2lep());
  }
  // EWK Z+gamma - Remove events not in OR
  if (HG::isMC() && ((eventHandler()->mcChannelNumber() >= 363266) && (eventHandler()->mcChannelNumber() <= 363268))){
    pass_vy_OR = eventHandler()->inVGammaOR_2lep();
  }
  // VBFW - Remove events in OR
  if (HG::isMC() && ((eventHandler()->mcChannelNumber() >= 308096) && (eventHandler()->mcChannelNumber() <= 308098))){
    pass_vy_OR = !(eventHandler()->inVGammaOR_1lep());
  }
  // EWK W+gamma - Remove events not in OR
  if (HG::isMC() && ((eventHandler()->mcChannelNumber() >= 363270) && (eventHandler()->mcChannelNumber() <= 363272))){
    pass_vy_OR = eventHandler()->inVGammaOR_1lep();
  }
  // tW - Remove events in OR
  if (HG::isMC() && ((eventHandler()->mcChannelNumber() == 410646) || (eventHandler()->mcChannelNumber() == 410647) || (eventHandler()->mcChannelNumber() == 410644) || (eventHandler()->mcChannelNumber() == 410645) || (eventHandler()->mcChannelNumber() == 410658) || (eventHandler()->mcChannelNumber() == 410659))){
    pass_vy_OR = !(eventHandler()->inVGammaOR_1lep());
  }
  // tWgamma - Remove events not in OR
  if (HG::isMC() && ((eventHandler()->mcChannelNumber() == 412006) || (eventHandler()->mcChannelNumber() == 500334))){
    pass_vy_OR = eventHandler()->inVGammaOR_1lep();
  }


  //////////////////////
  // object selection //
  //////////////////////
  // photon objects
  // TODO add collect_photon_all,cleaning,crack,id,iso etc.
  // record photon_n for object selections each event TODO
  xAOD::PhotonContainer photons_all = photonHandler()->getCorrectedContainer(); // calibration all photons
  xAOD::PhotonContainer photons_sel = photonHandler()->applySelection(photons_all); // config now apply all

  // electron objects
  // TODO add collect_photon_all,cleaning,crack,id,iso etc.
  // record photon_n for object selections each event TODO
  xAOD::ElectronContainer electrons_all = electronHandler()->getCorrectedContainer(); // calibration
  xAOD::ElectronContainer electrons_sel = electronHandler()->applySelection(electrons_all); // config now apply all

  // muon objects
  // TODO add collect_photon_all,cleaning,crack,id,iso etc.
  // record photon_n for object selections each event TODO
  xAOD::MuonContainer muons_all = muonHandler()->getCorrectedContainer(); // calibration
  xAOD::MuonContainer muons_sel = muonHandler()->applySelection(muons_all); // config now apply all cuts
  
// jet objects
  xAOD::JetContainer jets_all = jetHandlerPFlow()->getCorrectedContainer(); // calibration
  xAOD::JetContainer jets_sel = jetHandlerPFlow()->applySelection( jets_all ); // config now all cuts apply

  // met (need all jets)
  xAOD::MissingETContainer mets = etmissHandler()->getCorrectedContainer(&photons_sel, &jets_all, &electrons_sel, &muons_sel);

  // Apply the overlap removal.
  // Container pointers can be NULL if you aren't using them, but the corresponding flag needs to be set in configuration (e.g. orFlags.doTaus = false).
  // ANA_CHECK orTool->removeOverlaps(electrons, muons, jets, taus, photons, fatjets) );
  ANA_CHECK( or_toolbox.masterTool->removeOverlaps( &electrons_sel, &muons_sel, &jets_sel, nullptr, &photons_sel, nullptr ) );
  // the above only decorates, now actually remove them
  or_clean( &electrons_sel, or_outputLabel, or_outputPassValue);
  or_clean( &muons_sel, or_outputLabel, or_outputPassValue);
  or_clean( &jets_sel, or_outputLabel, or_outputPassValue);
  or_clean( &photons_sel, or_outputLabel, or_outputPassValue);
  ANA_MSG_DEBUG("standard OR done");


  // pt ordering
  std::sort( photons_sel.begin(), photons_sel.end(), order_pT );
  std::sort( electrons_sel.begin(), electrons_sel.end(), order_pT );
  std::sort( muons_sel.begin(), muons_sel.end(), order_pT );
  std::sort( jets_sel.begin(), jets_sel.end(), order_pT );


  // SF -> weight
  // TODO SF etc.
  SG::AuxElement::Accessor<float> scaleFactor("scaleFactor");
  SG::AuxElement::Accessor<float> scaleFactor_btag60("SF_DL1r_FixedCutBEff_60");
  SG::AuxElement::Accessor<float> scaleFactor_btag70("SF_DL1r_FixedCutBEff_70");
  SG::AuxElement::Accessor<float> scaleFactor_btag77("SF_DL1r_FixedCutBEff_77");
  SG::AuxElement::Accessor<float> scaleFactor_btag85("SF_DL1r_FixedCutBEff_85");
  if( HG::isMC() ){
    th_syst_weights = eventHandler()->altmcWeights();
    if ((eventHandler()->mcChannelNumber() >= 363268) && (eventHandler()->mcChannelNumber() <= 363272)){ // Correct for buggy nominal weight names in MG+Py8 samples
      weight_mc = eventHandler()->mcWeight("45");
    }
    else if (eventHandler()->mcChannelNumber() == 412006){
      weight_mc = th_syst_weights.at(85);
    }
    else{
      weight_mc = eventHandler()->mcWeight(); // mcweight[0], otherwise set m_mcWeightIndex NominalWeightIndex.DSID
    }
    weight_prw = eventHandler()->pileupWeight();
    weight_vertex = eventHandler()->vertexWeight();
    if (electrons_sel.size() + muons_sel.size() > 0){
      trigger_sf = eventHandler()->triggerScaleFactor(&electrons_sel,&muons_sel);
    }
    if (photons_sel.size()!=0) {
      weight_gam *= scaleFactor(*photons_sel[0]);
    }
    if (muons_sel.size()!=0){
      weight_m *= scaleFactor(*muons_sel[0]);
    }
    if (electrons_sel.size()!=0){
      weight_e *= scaleFactor(*electrons_sel[0]);
    }
    if (jets_sel.size() !=0){
      for (auto _jet : jets_sel){
	 weight_btag60 *= scaleFactor_btag60(*_jet);
	 weight_btag70 *= scaleFactor_btag70(*_jet);
	 weight_btag77 *= scaleFactor_btag77(*_jet);
	 weight_btag85 *= scaleFactor_btag85(*_jet);
      }
    }
    weight_jvt = jetHandlerPFlow()->weightJvt(jets_sel);
    weight_fjvt = jetHandlerPFlow()->weightFJvt(jets_sel);
    weight_all = weight_all * weight_prw * weight_m * weight_e * weight_gam * weight_jvt * weight_btag85 * trigger_sf;
    Int_t mcChanNumber  = eventHandler()->mcChannelNumber();
    if(m_mcSampleName.IsNull()) m_mcSampleName = getMCSampleName(mcChanNumber);
    if (m_mcSampleName.Contains("Py8") || m_mcSampleName.Contains("Pythia8")){
      const xAOD::TruthEventContainer *truthEvents = nullptr;
      if (event()->retrieve(truthEvents, m_truthEventContName.Data()).isFailure()) {
	      HG::fatal("VBSWyAnalysis::execute(): Can't access TruthEvents");
      }
      if(truthEvents->size()==0)	{
	      HG::fatal("VBSWyAnalysis::execute(): TruthEvents container is empty");
      }
      if(mcChanNumber==363271 || mcChanNumber==363270 )	{ //muon and electron signal samples
	      m_Wy2jEventClassifier->Classify(truthEvents, true); //does Wy2j event classification
	      Wy2jEventType    = m_Wy2jEventClassifier->GetHSEventType();
	      Wy2jEventFSPartN = m_Wy2jEventClassifier->GetHSEventFSPartN();
      }
      else	{
	      m_Wy2jEventClassifier->Classify(truthEvents); //only retrieves hard event final state (on-shell) particles
      }
      std::vector<const xAOD::TruthParticle*> fsPrtPtr = m_Wy2jEventClassifier->GetFSParticles();
      for(auto iprt : fsPrtPtr)	{
	      fs_prt_id.push_back(iprt->pdgId());
	      fs_prt_mass.push_back(iprt->m());
      }
    }

  } // otherwise weight_mc = 1

  /////////////////////
  // event selection //
  /////////////////////

  // no cut
  pass_init = 1;
  pass_all = pass_init;
  if( pass_init && (tree_index == 0)) cutflow_fill("init", 1, weight_all);

  pass_duplicate = !eventHandler()->isDuplicate();
  pass_all &= pass_duplicate;
  //if (!pass_duplicate){
  //  return EL::StatusCode::SUCCESS;
  //}

  // pass data quality checks
  // GRL LAr Tile etc.
  pass_dq = eventHandler()->passDQ();
  pass_all &= pass_dq;
  if( pass_all && (tree_index == 0)) cutflow_fill("data quatlity", 1, weight_all);
  //if (!pass_dq){
  //  return EL::StatusCode::SUCCESS;
  //}

  // triggrs
  pass_trigger = eventHandler()->passTriggers();
  pass_all &= pass_trigger;
  if( pass_all && (tree_index == 0)) cutflow_fill("trigger", 1, weight_all);

  // event cleaning with jet
  // https://twiki.cern.ch/twiki/bin/view/AtlasProtected/HowToCleanJetsR21
  // "If you use the standard loose cleaning working point, you are advised to simply veto events for which the eventClean flag is 0."
  static SG::AuxElement::ConstAccessor<char> eventClean_LooseBadJet("DFCommonJets_eventClean_LooseBad");
  if( eventClean_LooseBadJet(*eventInfo) )  pass_jetclean = 1;
  else pass_jetclean = 0;

  //if (!pass_jetclean){
  //  return EL::StatusCode::SUCCESS;
  //}
  pass_all &= pass_jetclean;
  if( pass_all && (tree_index == 0)) cutflow_fill("jet clean", 1, weight_all);

  //Primary vertex
  const xAOD::VertexContainer *vertexCont = 0;
  const xAOD::Vertex *pvx=nullptr;
  if (!(wk()->xaodEvent()->retrieve(vertexCont, "PrimaryVertices").isFailure())) {
    pvx = xAOD::PVHelpers::getHardestVertex(vertexCont);
    if (pvx != nullptr) {
      pv_z = pvx->z();
    }
  }

  // photons
  gam_n = photons_sel.size();
  TLorentzVector gam, gam2;
  SG::AuxElement::Accessor<int> conversionType("conversionType");
  SG::AuxElement::Accessor<float> topoetcone20_SC("topoetcone20_SC");
  SG::AuxElement::Accessor<float> topoetcone40_SC("topoetcone40_SC");
  SG::AuxElement::Accessor<float> topoetcone20("topoetcone20");
  SG::AuxElement::Accessor<float> topoetcone40("topoetcone40");
  SG::AuxElement::Accessor<float> ptcone20("ptcone20");
  SG::AuxElement::Accessor<float> ptvarcone30("ptvarcone30");
  SG::AuxElement::Accessor<float> ptcone20_TightTTVA_pt1000("ptcone20_TightTTVA_pt1000");
  SG::AuxElement::Accessor<float> ptcone20_TightTTVA_pt500("ptcone20_TightTTVA_pt500");
  SG::AuxElement::Accessor<float> ptvarcone30_TightTTVA_pt1000("ptvarcone30_TightTTVA_pt1000");
  SG::AuxElement::Accessor<float> ptvarcone30_TightTTVA_pt500("ptvarcone30_TightTTVA_pt500");
  SG::AuxElement::Accessor<float> neflowisol20("neflowisol20");

  SG::AuxElement::Accessor<char> isTight("isTight");
  SG::AuxElement::Accessor<float> convtrk1nPixHits("convtrk1nPixHits");
  SG::AuxElement::Accessor<float> convtrk1nSCTHits("convtrk1nSCTHits");
  SG::AuxElement::Accessor<float> convtrk2nPixHits("convtrk2nPixHits");
  SG::AuxElement::Accessor<float> convtrk2nSCTHits("convtrk2nSCTHits");
  SG::AuxElement::Accessor<float> Rconv("Rconv");
  SG::AuxElement::Accessor<float> zconv("zconv");
  SG::AuxElement::Accessor<float> truthConvRadius("truthRconv");
  
  if ( gam_n >= 1){
    pass_onegam = 1;
    gam = photons_sel[0]->p4();
    gam_convtype = conversionType(*photons_sel[0]);
    gam_topoETcone20 = (topoetcone20_SC(*photons_sel[0])) *.001;
    gam_topoETcone40_SC = (topoetcone40_SC(*photons_sel[0])) *.001;
    gam_topoETcone40 = (topoetcone40(*photons_sel[0])) *.001;


    gam_pTcone20 = ptcone20_TightTTVA_pt1000(*photons_sel[0]) * .001;
    gam_idTight = isTight(*photons_sel[0]);
    gam_convtrk1nSCThits = convtrk1nSCTHits(*photons_sel[0]);
    gam_convtrk2nSCThits = convtrk2nSCTHits(*photons_sel[0]);
    gam_convtrk1nPixhits = convtrk1nPixHits(*photons_sel[0]);
    gam_convtrk2nPixhits = convtrk2nPixHits(*photons_sel[0]);
    gam_convR = Rconv(*photons_sel[0]);
    gam_convz = zconv(*photons_sel[0]);
    gam_truthconvR = truthConvRadius(*photons_sel[0]);
    if (photonHandler()->passLoosePrime(photons_sel[0],2)){
      gam_isLoosePrime2 = 1;
    }
    if (photonHandler()->passLoosePrime(photons_sel[0],3)){
      gam_isLoosePrime3 = 1;
    }
    if (photonHandler()->passLoosePrime(photons_sel[0],4)){
      gam_idLoose = 1;
    }
    if (photonHandler()->passLoosePrime(photons_sel[0],5)){
      gam_isLoosePrime5 = 1;
    }
    if (photonHandler()->passLoosePrime(photons_sel[0],6)){
      gam_isLoosePrime4a = 1;
    }
    // If photon is converted, get z and z resolution of conversion vertex
    // photon points back to
    if (gam_convtype > 0 && (tree_index == 0)){
      std::pair<float,float> convpointer = photonHandler()->getConversionVertex(photons_sel[0]);
      gam_pointz = convpointer.first;
      gam_pointdz = convpointer.second;
    }
    if ( gam_n >= 2 ){ // only get 2nd photon info for nominal tree
      gam2 = photons_sel[1]->p4();
      gam2_convtype = conversionType(*photons_sel[1]);
      gam2_topoETcone20 = (topoetcone20_SC(*photons_sel[1])) *.001;
      gam2_topoETcone40 = (topoetcone40_SC(*photons_sel[1])) *.001;
      gam2_pTcone20 = ptcone20_TightTTVA_pt1000(*photons_sel[1]) * .001;
      gam2_idTight = isTight(*photons_sel[1]);
      gam2_convtrk1nSCThits = convtrk1nSCTHits(*photons_sel[1]);
      gam2_convtrk2nSCThits = convtrk2nSCTHits(*photons_sel[1]);
      gam2_convtrk1nPixhits = convtrk1nPixHits(*photons_sel[1]);
      gam2_convtrk2nPixhits = convtrk2nPixHits(*photons_sel[1]);
      gam2_convR = Rconv(*photons_sel[1]);
      gam2_convz = zconv(*photons_sel[1]);
      gam2_truthconvR = truthConvRadius(*photons_sel[1]);
      if (photonHandler()->passLoosePrime(photons_sel[1],2)){
        gam2_isLoosePrime2 = 1;
      }
      if (photonHandler()->passLoosePrime(photons_sel[1],3)){
        gam2_isLoosePrime3 = 1;
      }
      if (photonHandler()->passLoosePrime(photons_sel[1],4)){
        gam2_idLoose = 1;
      }
      if (photonHandler()->passLoosePrime(photons_sel[1],5)){
        gam2_isLoosePrime5 = 1;
      }
      if (photonHandler()->passLoosePrime(photons_sel[1],6)){
        gam2_isLoosePrime4a = 1;
      }
      // If photon is converted, get z and z resolution of conversion vertex
      // photon points back to
      if (gam2_convtype > 0 ){
        std::pair<float,float> convpointer = photonHandler()->getConversionVertex(photons_sel[1]);
        gam2_pointz = convpointer.first;
        gam2_pointdz = convpointer.second;
      }
    } // end 2nd gamma if
  } // end 1 gamma if
  pass_all &= pass_onegam;
  if( pass_all && (tree_index == 0)) cutflow_fill("one photon", 1, weight_all);

  // electrons
  //SG::AuxElement::Accessor<char> isTight("isTight");
  SG::AuxElement::Accessor<char> isLoose("isLoose");
  e_idTight = 0; e_idMedium = 0; e_idLoose = 0; 
  TLorentzVector ele, ele2, ele3, Ze1e2, Ze1e3, Ze2e3;
  std::vector<TString> trigger_liste = {"HLT_e24_lhmedium_L1EM20VH", "HLT_e60_lhmedium","HLT_e120_lhloose","HLT_e26_lhtight_nod0_ivarloose","HLT_e60_lhmedium_nod0","HLT_e140_lhloose_nod0"};
  e_n = electrons_sel.size();
  if (electrons_sel.size()>=1){
    e_topoetcone20 = topoetcone20(*electrons_sel[0]);
    e_pTcone20 = ptcone20(*electrons_sel[0]);
    e_pTvarcone30 = ptvarcone30(*electrons_sel[0]);
    e_pTcone20_pt1000 = ptcone20_TightTTVA_pt1000(*electrons_sel[0]);
    e_pTcone20_pt500 = ptcone20_TightTTVA_pt500(*electrons_sel[0]);
    e_pTvarcone30_pt1000 = ptvarcone30_TightTTVA_pt1000(*electrons_sel[0]);
    e_pTvarcone30_pt500 = ptvarcone30_TightTTVA_pt500(*electrons_sel[0]);
    e_neflowisol20 = neflowisol20(*electrons_sel[0]);

    ele = electrons_sel[0]->p4();
    e_charge = electrons_sel[0]->charge();
    e_pt = ele.Pt() * HG::invGeV;
    e_eta = ele.Eta();
    e_phi = ele.Phi();
    e_e = ele.E() * HG::invGeV;
    for (auto trig : trigger_liste)
    {
      pass_triggermatch_e = pass_triggermatch_e || (eventHandler()->passTriggerMatch_SingleElectron(trig, *electrons_sel[0]));
    }

    if(electronHandler()->passPIDCut(electrons_sel[0],"Tight")){
      e_idTight = 1;
    }
    if(electronHandler()->passPIDCut(electrons_sel[0],"Medium")){
      e_idMedium = 1;
    }
    if(electronHandler()->passPIDCut(electrons_sel[0],"Loose")){
      e_idLoose = 1;
    }
    if(electronHandler()->passIsoCut(electrons_sel[0],electronHandler()->getIsoType("Tight_VarRad"))){
      e_isoTightVarRad = 1;
    }
    if(electronHandler()->passIsoCut(electrons_sel[0],electronHandler()->getIsoType("Loose_VarRad"))){
      e_isoLooseVarRad = 1;
    }

    // 1st electron IP cuts
    const xAOD::TrackParticle *tp_e = electrons_sel[0]->trackParticle();

    if (tp_e != nullptr) {

      double d0sig = xAOD::TrackingHelpers::d0significance(tp_e, eventInfo->beamPosSigmaX(), eventInfo->beamPosSigmaY(), eventInfo->beamPosSigmaXY());
      e_d0sig = d0sig;
      if (pvx != nullptr) {
        double z0 = tp_e->z0() + tp_e->vz() - pvx->z();
        z0 = z0 * sin(tp_e->theta());
        e_z0 = z0;
      }
    } // end if tp_e ! = 0

    if (fabs(e_z0) < 0.5 && fabs(e_d0sig) < 5.0){
      e_passIP = 1;
    }

    //Subleading electron likelihood and isolation
    if (electrons_sel.size()>=2){ // only do 2nd e for nom. tree
      for (auto trig : trigger_liste)
      {
        pass_triggermatch_e2 = pass_triggermatch_e2 || (eventHandler()->passTriggerMatch_SingleElectron(trig, *electrons_sel[1]));
      }
      if(electronHandler()->passPIDCut(electrons_sel[1],"Tight")){
        e2_idTight = 1;
      }
      if(electronHandler()->passPIDCut(electrons_sel[1],"Medium")){
        e2_idMedium = 1;
      }
      if(electronHandler()->passPIDCut(electrons_sel[1],"Loose")){
        e2_idLoose = 1;
      }
      if(electronHandler()->passIsoCut(electrons_sel[1],electronHandler()->getIsoType("Tight_VarRad"))){
        e2_isoTightVarRad = 1;
      }
      if(electronHandler()->passIsoCut(electrons_sel[1],electronHandler()->getIsoType("Loose_VarRad"))){
        e2_isoLooseVarRad = 1;
      }
    
      ele2 = electrons_sel[1]->p4();
      e2_charge = electrons_sel[1]->charge();
      e2_pt = ele2.Pt() * HG::invGeV;
      e2_eta = ele2.Eta();
      e2_phi = ele2.Phi();
      e2_e = ele2.E() * HG::invGeV;

      Ze1e2 = ele + ele2;
      Ze1e2mass = Ze1e2.M() * HG::invGeV;
      if( e_charge != e2_charge && abs(Ze1e2mass-91.18) < 10. )pass_Ze1e2 = 1;

      // 2nd electron IP cuts
      tp_e = electrons_sel[1]->trackParticle();

      if (tp_e != nullptr) {

        double d0sig = xAOD::TrackingHelpers::d0significance(tp_e, eventInfo->beamPosSigmaX(), eventInfo->beamPosSigmaY(), eventInfo->beamPosSigmaXY());
        e2_d0sig = d0sig;
        if (pvx != nullptr) {
          double z0 = tp_e->z0() + tp_e->vz() - pvx->z();
          z0 = z0 * sin(tp_e->theta());
          e2_z0 = z0;
        }
      } // end if tp_e ! = 0
      
      if (fabs(e2_z0) < 0.5 && fabs(e2_d0sig) < 5.0){
        e2_passIP = 1;
      }

      if (electrons_sel.size()>=3){
        for (auto trig : trigger_liste)
        {
          pass_triggermatch_e3 = pass_triggermatch_e3 || (eventHandler()->passTriggerMatch_SingleElectron(trig, *electrons_sel[2]));
        }
        if(electronHandler()->passPIDCut(electrons_sel[2],"Tight")){
          e3_idTight = 1;
        }
        if(electronHandler()->passPIDCut(electrons_sel[2],"Medium")){
          e3_idMedium = 1;
        }
        if(electronHandler()->passPIDCut(electrons_sel[2],"Loose")){
          e3_idLoose = 1;
        }
        if(electronHandler()->passIsoCut(electrons_sel[2],electronHandler()->getIsoType("Tight_VarRad"))){
          e3_isoTightVarRad = 1;
        }
        if(electronHandler()->passIsoCut(electrons_sel[2],electronHandler()->getIsoType("Loose_VarRad"))){
          e3_isoLooseVarRad = 1;
        }
      
        ele3 = electrons_sel[2]->p4();
        e3_charge = electrons_sel[2]->charge();
        e3_pt = ele3.Pt() * HG::invGeV;
        e3_eta = ele3.Eta();
        e3_phi = ele3.Phi();
        e3_e = ele3.E() * HG::invGeV;

        Ze1e3 = ele + ele3;
        Ze1e3mass = Ze1e3.M() * HG::invGeV;
        if( e_charge != e3_charge && abs(Ze1e3mass-91.18) < 10. )pass_Ze1e3 = 1;

        Ze2e3 = ele2 + ele3;
        Ze2e3mass = Ze2e3.M() * HG::invGeV;
        if( e2_charge != e3_charge && abs(Ze2e3mass-91.18) < 10. )pass_Ze2e3 = 1;

        // 3nd electron IP cuts
        tp_e = electrons_sel[2]->trackParticle();

        if (tp_e != nullptr) {

          double d0sig = xAOD::TrackingHelpers::d0significance(tp_e, eventInfo->beamPosSigmaX(), eventInfo->beamPosSigmaY(), eventInfo->beamPosSigmaXY());
          e3_d0sig = d0sig;
          if (pvx != nullptr) {
            double z0 = tp_e->z0() + tp_e->vz() - pvx->z();
            z0 = z0 * sin(tp_e->theta());
            e3_z0 = z0;
          }
        } // end if tp_e ! = 0
        
        if (fabs(e3_z0) < 0.5 && fabs(e3_d0sig) < 5.0){
          e3_passIP = 1;
        }
      } // end if e selected >=3
    } // end if e selected >=2
  } // end of electrons
  lep_n += electrons_sel.size();

  // muons
  mu_n = muons_sel.size();
  TLorentzVector mu, mu2, mu3, Zm1m2, Zm1m3, Zm2m3;
  std::vector<TString> trigger_listmu = {"HLT_mu20_iloose_L1MU15", "HLT_mu26_ivarmedium", "HLT_mu50"};
  std::vector<TString> trigger_listmu1 = {"HLT_mu20_iloose_L1MU15", "HLT_mu26_ivarmedium"};
  std::vector<TString> trigger_listmu2 = {"HLT_mu50"};

  lep_n += muons_sel.size();
  if( muons_sel.size() >= 1 ) {
    mu_topoetcone20 = topoetcone20(*muons_sel[0]);
    mu_pTcone20 = ptcone20(*muons_sel[0]);
    mu_pTvarcone30 = ptvarcone30(*muons_sel[0]);
    mu_pTcone20_pt1000 = ptcone20_TightTTVA_pt1000(*muons_sel[0]);
    mu_pTcone20_pt500 = ptcone20_TightTTVA_pt500(*muons_sel[0]);
    mu_pTvarcone30_pt1000 = ptvarcone30_TightTTVA_pt1000(*muons_sel[0]);
    mu_pTvarcone30_pt500 = ptvarcone30_TightTTVA_pt500(*muons_sel[0]);
    mu_neflowisol20 = neflowisol20(*muons_sel[0]);

    mu = muons_sel[0]->p4();
    mu_charge = muons_sel[0]->charge();
    mu_pt = mu.Pt() * HG::invGeV;
    mu_eta = mu.Eta();
    mu_phi = mu.Phi();
    mu_e = mu.E() * HG::invGeV;

    for (auto trig : trigger_listmu)
    {
      pass_triggermatch_mu = pass_triggermatch_mu || (eventHandler()->passTriggerMatch_SingleMuon(trig, *muons_sel[0]));
    }

    pass_triggercheck_mu50 = 1;
    for (auto trig : trigger_listmu1)
    {
      pass_triggercheck_mu50 = pass_triggercheck_mu50 && (!(eventHandler()->passTriggerMatch_SingleMuon(trig, *muons_sel[0])));
    }

    for (auto trig : trigger_listmu2)
    {
      pass_triggercheck_mu50 = pass_triggercheck_mu50 && (eventHandler()->passTriggerMatch_SingleMuon(trig, *muons_sel[0]));
    }

    if(muonHandler()->passPIDCut(muons_sel[0],"Loose")){
      mu_idLoose = 1;
    }
    if(muonHandler()->passPIDCut(muons_sel[0],"Medium")){
      mu_idMedium = 1;
    }
    if(muonHandler()->passPIDCut(muons_sel[0],"Tight")){
      mu_idTight = 1;
    }
    if(muonHandler()->passIsoCut(muons_sel[0],muonHandler()->getIsoType("PflowLoose_VarRad"))){
      mu_isoPflowLoose_VarRad = 1;
    }
    if(muonHandler()->passIsoCut(muons_sel[0],muonHandler()->getIsoType("PflowTight_VarRad"))){
      mu_isoPflowTight_VarRad = 1;
    }

    // 1st muon IP cuts
    const xAOD::TrackParticle *tp_mu = muons_sel[0]->primaryTrackParticle();

    if (tp_mu != nullptr) {
      
      // d0significance apply for all muon types
      if (!(tp_mu->definingParametersCovMatrixVec().size() == 0) ) {

        if (!(tp_mu->definingParametersCovMatrixVec().at(0) <= 0.)) {

          double d0sig = xAOD::TrackingHelpers::d0significance(tp_mu, eventInfo->beamPosSigmaX(), eventInfo->beamPosSigmaY(), eventInfo->beamPosSigmaXY());
          mu_d0sig = d0sig;
          //d0/z0 apply for all muon types except standalone muons
          if (!(muons_sel[0]->muonType() == xAOD::Muon::MuonStandAlone)) {
              if (pvx != nullptr) {

                double z0 = tp_mu->z0() + tp_mu->vz() - pvx->z();
                z0 = z0 * sin(tp_mu->theta());
                mu_z0 = z0;
              }
          }
        }
      }
    } // end if tp_mu ! = 0

    if (fabs(mu_z0) < 0.5 && fabs(mu_d0sig) < 3.0){
      mu_passIP = 1;
    }
     
    if( muons_sel.size() >= 2 ) {
      for (auto trig : trigger_listmu)
        {
          pass_triggermatch_mu2 = pass_triggermatch_mu2 || (eventHandler()->passTriggerMatch_SingleMuon(trig, *muons_sel[1]));
        }

      if(muonHandler()->passPIDCut(muons_sel[1],"Loose")){
        mu2_idLoose = 1;
      }
      if(muonHandler()->passPIDCut(muons_sel[1],"Medium")){
        mu2_idMedium = 1;
      }
      if(muonHandler()->passPIDCut(muons_sel[1],"Tight")){
        mu2_idTight = 1;
      }
      if(muonHandler()->passIsoCut(muons_sel[1],muonHandler()->getIsoType("PflowLoose_VarRad"))){
	mu2_isoPflowLoose_VarRad = 1;
      }
      if(muonHandler()->passIsoCut(muons_sel[1],muonHandler()->getIsoType("PflowTight_VarRad"))){
	mu2_isoPflowTight_VarRad = 1;
      }

      mu2 = muons_sel[1]->p4();
      mu2_charge = muons_sel[1]->charge();
      mu2_pt = mu2.Pt() * HG::invGeV;
      mu2_eta = mu2.Eta();
      mu2_phi = mu2.Phi();
      mu2_e = mu2.E() * HG::invGeV;

      Zm1m2 = mu + mu2;
      Zm1m2mass = Zm1m2.M() * HG::invGeV;
      if( mu_charge != mu2_charge && abs(Zm1m2mass-91.18) < 10.)pass_Zm1m2 = 1;

      // 2nd muon IP cuts
      tp_mu = muons_sel[1]->primaryTrackParticle();

      if (tp_mu != nullptr) {
      
        // d0significance apply for all muon types
        if (!(tp_mu->definingParametersCovMatrixVec().size() == 0) ) {

          if (!(tp_mu->definingParametersCovMatrixVec().at(0) <= 0.)) {

            double d0sig = xAOD::TrackingHelpers::d0significance(tp_mu, eventInfo->beamPosSigmaX(), eventInfo->beamPosSigmaY(), eventInfo->beamPosSigmaXY());
            mu2_d0sig = d0sig;
            //d0/z0 apply for all muon types except standalone muons
            if (!(muons_sel[1]->muonType() == xAOD::Muon::MuonStandAlone)) {
              if (pvx != nullptr) {

                double z0 = tp_mu->z0() + tp_mu->vz() - pvx->z();
                z0 = z0 * sin(tp_mu->theta());
                mu2_z0 = z0;
              }
            }
          }
        }
      } // end if tp_mu ! = 0
      if (fabs(mu2_z0) < 0.5 && fabs(mu2_d0sig) < 3.0){
        mu2_passIP = 1;
      }
      if (muons_sel.size() >= 3){
        for (auto trig : trigger_listmu)
          {
            pass_triggermatch_mu3 = pass_triggermatch_mu3 || (eventHandler()->passTriggerMatch_SingleMuon(trig, *muons_sel[2]));
          }

        if(muonHandler()->passPIDCut(muons_sel[2],"Loose")){
          mu3_idLoose = 1;
        }
        if(muonHandler()->passPIDCut(muons_sel[2],"Medium")){
          mu3_idMedium = 1;
        }
        if(muonHandler()->passPIDCut(muons_sel[2],"Tight")){
          mu3_idTight = 1;
        }
	if(muonHandler()->passIsoCut(muons_sel[2],muonHandler()->getIsoType("PflowLoose_VarRad"))){
	  mu3_isoPflowLoose_VarRad = 1;
	}
	if(muonHandler()->passIsoCut(muons_sel[2],muonHandler()->getIsoType("PflowTight_VarRad"))){
	  mu3_isoPflowTight_VarRad = 1;
	}

        mu3 = muons_sel[2]->p4();
        mu3_charge = muons_sel[2]->charge();
        mu3_pt = mu3.Pt() * HG::invGeV;
        mu3_eta = mu3.Eta();
        mu3_phi = mu3.Phi();
        mu3_e = mu3.E() * HG::invGeV;

        Zm1m3 = mu + mu3;
        Zm1m3mass = Zm1m3.M() * HG::invGeV;
        if( mu_charge != mu3_charge && abs(Zm1m3mass-91.18) < 10.)pass_Zm1m3 = 1;

        Zm2m3 = mu2 + mu3;
        Zm2m3mass = Zm2m3.M() * HG::invGeV;
        if( mu2_charge != mu3_charge && abs(Zm2m3mass-91.18) < 10.)pass_Zm2m3 = 1;
        // 3nd muon IP cuts
        tp_mu = muons_sel[2]->primaryTrackParticle();

        if (tp_mu != nullptr) {
        
          // d0significance apply for all muon types
          if (!(tp_mu->definingParametersCovMatrixVec().size() == 0) ) {

            if (!(tp_mu->definingParametersCovMatrixVec().at(0) <= 0.)) {

              double d0sig = xAOD::TrackingHelpers::d0significance(tp_mu, eventInfo->beamPosSigmaX(), eventInfo->beamPosSigmaY(), eventInfo->beamPosSigmaXY());
              mu3_d0sig = d0sig;
              //d0/z0 apply for all muon types except standalone muons
              if (!(muons_sel[2]->muonType() == xAOD::Muon::MuonStandAlone)) {
                if (pvx != nullptr) {

                  double z0 = tp_mu->z0() + tp_mu->vz() - pvx->z();
                  z0 = z0 * sin(tp_mu->theta());
                  mu3_z0 = z0;
                }
              }
            }
          }
        } // end if tp_mu ! = 0
        if (fabs(mu3_z0) < 0.5 && fabs(mu3_d0sig) < 3.0){
          mu3_passIP = 1;
        }

      }// end if >= 3muons
    } // end if >= 2 muons

  } // end if >=1 muon
  
  // leptons
  pass_onelep = ( lep_n >= 1 );
  pass_all &= pass_onelep;
  if( pass_all && (tree_index == 0)) cutflow_fill("one lepton", 1, weight_all);

  //truth matching
  if (HG::isMC()){ 
    SG::AuxElement::Accessor<int> truthType("truthType");
    SG::AuxElement::Accessor<int> truthOrigin("truthOrigin");
    if (gam_n > 0){
      gam_truth_type = truthType(*photons_sel[0]);
      gam_truth_origin = truthOrigin(*photons_sel[0]);
      gam_truth_type_condensed = get_gam_truth_type_condensed(gam_truth_type, gam_truth_origin); 
      if (gam_n > 1){
        gam2_truth_type = truthType(*photons_sel[1]);
        gam2_truth_origin = truthOrigin(*photons_sel[1]);
        gam2_truth_type_condensed = get_gam_truth_type_condensed(gam2_truth_type, gam2_truth_origin);
      }
    }
    if (muons_sel.size() > 0) {
      mu_truth_type = truthType(*muons_sel[0]);
      mu_truth_origin = truthOrigin(*muons_sel[0]);
      if(muons_sel.size() > 1) {
        mu2_truth_type = truthType(*muons_sel[1]);
        mu2_truth_origin = truthOrigin(*muons_sel[1]);
        if(muons_sel.size() > 2) {
          mu3_truth_type = truthType(*muons_sel[2]);
          mu3_truth_origin = truthOrigin(*muons_sel[2]);
        }
      }
      if (is_Wmunu) {
        TruthLink_t link = muons_sel[0]->auxdata<TruthLink_t>("truthParticleLink");
        if (lep_n > 1){
          if (lep2_same_flav){
            lep2_truth_type = truthType(*muons_sel[1]);
            lep2_truth_origin = truthOrigin(*muons_sel[1]);
          }
          else{
            lep2_truth_type = truthType(*electrons_sel[0]);
            lep2_truth_origin = truthOrigin(*electrons_sel[0]);
          }
        }
      }
    }
    if (electrons_sel.size() > 0){
      e_truth_type = truthType(*electrons_sel[0]);
      e_truth_origin = truthOrigin(*electrons_sel[0]);
      if(electrons_sel.size() > 1) {
        e2_truth_type = truthType(*electrons_sel[1]);
        e2_truth_origin = truthOrigin(*electrons_sel[1]);
        if(electrons_sel.size() > 2) {
          e3_truth_type = truthType(*electrons_sel[2]);
          e3_truth_origin = truthOrigin(*electrons_sel[2]);
        }
      }
      if (is_Wenu){
        TruthLink_t link = electrons_sel[0]->auxdata<TruthLink_t>("truthParticleLink");
        if (lep_n > 1){
          if (lep2_same_flav){
            lep2_truth_type = truthType(*electrons_sel[1]);
            lep2_truth_origin = truthOrigin(*electrons_sel[1]);
          }
          else{
            lep2_truth_type = truthType(*muons_sel[0]);
            lep2_truth_origin = truthOrigin(*muons_sel[0]);
          }
        }
      }
    }
  } // end truth matching

  // met (need all jets)
  //xAOD::MissingETContainer mets = etmissHandler()->getCorrectedContainer(&photons_sel, &jets_all, &electrons_sel, &muons_sel);
  xAOD::MissingET* refmet = mets["TST"];
  met_x = refmet->mpx() * HG::invGeV;
  met_y = refmet->mpy() * HG::invGeV;
  met_phi = refmet->phi();
  met = refmet->met() * HG::invGeV;

  // TODO using W mass constraints
  TLorentzVector lep, lep2;
  TLorentzVector w, w2;
  TLorentzVector wy;
  TLorentzVector ly;
  TLorentzVector ll;
  if( pass_onelep ){
    if (muons_sel.size() == 0 && electrons_sel.size() > 0){
      is_Wenu = 1;
      lep = electrons_sel[0]->p4();
      lep_charge = electrons_sel[0]->charge();
    }
    else if (muons_sel.size() > 0 && electrons_sel.size() == 0){
      is_Wmunu = 1;
      lep = muons_sel[0]->p4();
      lep_charge = muons_sel[0]->charge();
    }
    else{
      is_Wenu = (electrons_sel[0]->pt() > muons_sel[0]->pt());
      is_Wmunu = (muons_sel[0]->pt() > electrons_sel[0]->pt());
      lep = ( (is_Wenu) ? electrons_sel[0]->p4() : muons_sel[0]->p4() );
      lep_charge = ( (is_Wenu) ? electrons_sel[0]->charge() : muons_sel[0]->charge());
    }
    if (lep_n > 1){
      if (is_Wenu){
        if (muons_sel.size() == 0){
          lep2 = electrons_sel[1]->p4();
          lep2_charge = electrons_sel[1]->charge();
          lep2_same_flav = 1;
        }
        else if (electrons_sel.size() == 1){
          lep2 = muons_sel[0]->p4();
          lep2_charge = muons_sel[0]->charge();
          lep2_same_flav = 0;
        }
        else if (electrons_sel[1]->pt() > muons_sel[0]->pt()){
          lep2 = electrons_sel[1]->p4();
          lep2_charge = electrons_sel[1]->charge();
          lep2_same_flav = 1;
        }
        else if (electrons_sel[1]->pt() < muons_sel[0]->pt()){
          lep2 = muons_sel[0]->p4();
          lep2_charge = muons_sel[0]->charge();
          lep2_same_flav = 0;
        }
      }
      else if (is_Wmunu){
        if (electrons_sel.size() == 0){
          lep2 = muons_sel[1]->p4();
          lep2_charge = muons_sel[1]->charge();
          lep2_same_flav = 1;
        }
        else if (muons_sel.size() == 1){
          lep2 = electrons_sel[0]->p4();
          lep2_charge = electrons_sel[0]->charge();
          lep2_same_flav = 0;
        }
        else if (muons_sel[1]->pt() > electrons_sel[0]->pt()){
          lep2 = muons_sel[1]->p4();
          lep2_charge = muons_sel[1]->charge();
          lep2_same_flav = 1;
        }
        else if (muons_sel[1]->pt() < electrons_sel[0]->pt()){
          lep2 = electrons_sel[0]->p4();
          lep2_charge = electrons_sel[0]->charge();
          lep2_same_flav = 0;
        }
      }
    }

    if (lep_n > 1){
      if ( lep2_same_flav && ((is_Wenu && e2_passIP) || (is_Wmunu && mu2_passIP))){ // pass veto if subleading same flavour leptons don't pass loose id and don't pass loose iso
        pass_second_lepton_veto = ( (is_Wenu) ? (
        !e2_idLoose) : (
        !mu2_idLoose) );
      }
      else if (!lep2_same_flav && ((is_Wenu && mu_passIP) || (is_Wmunu && e_passIP))){ // pass veto if leading opposite flavour leptons don't pass loose id and don't pass loose iso
        pass_second_lepton_veto = ( (is_Wmunu ) ? (
        !e_idLoose) : (
        !mu_idLoose) );
      }
      ll = lep + lep2;
      ll_m = ll.M() * HG::invGeV;
      ll_pt = ll.Pt() * HG::invGeV;
    }

    w = HG::leptonic_W(lep, met_x*HG::GeV, met_y*HG::GeV, met*HG::GeV); //from HGamAnalysisFramework/HGamVariables.h
    w2 = HG::leptonic_W(lep2, met_x*HG::GeV, met_y*HG::GeV, met*HG::GeV); //from HGamAnalysisFramework/HGamVariables.h
    wy = w + gam;

    if ( pass_onegam ){
      ly = lep + gam;
      pass_ly_Z_veto = ( (ly.M() * HG::invGeV < (91.18 - 10.0) ) || (ly.M() * HG::invGeV > (91.18 + 10.0) ) );
      dR_Wy_BUGGED = w.DeltaR(gam);
      dR_ly = lep.DeltaR(gam);
    }
    if ( lep_n>1 ){
      dR_ll = lep.DeltaR(lep2);
    }
  }

  pass_metcut = ( met > 25 );
  pass_all &= pass_metcut;
  if( pass_all && (tree_index == 0)) cutflow_fill("missingET", 1, weight_all);

  // actual jets
  SG::AuxElement::Accessor<char> passFJVT("passFJVT");
  xAOD::JetContainer jets_btagged_default = jetHandlerPFlow()->applyBJetSelection(jets_sel); //default working point
  xAOD::JetContainer jets_btagged_60 = jetHandlerPFlow()->applyBJetSelection(jets_sel, "DL1r_FixedCutBEff_60");
  xAOD::JetContainer jets_btagged_70 = jetHandlerPFlow()->applyBJetSelection(jets_sel, "DL1r_FixedCutBEff_70");
  xAOD::JetContainer jets_btagged_77 = jetHandlerPFlow()->applyBJetSelection(jets_sel, "DL1r_FixedCutBEff_77");
  xAOD::JetContainer jets_btagged_85 = jetHandlerPFlow()->applyBJetSelection(jets_sel, "DL1r_FixedCutBEff_85");
  xAOD::JetContainer jets_btagged_continuous = jetHandlerPFlow()->applyBJetSelection(jets_sel, "DL1r_Continuous");
  n_bjets = jets_btagged_default.size();
  n_bjets_60 = jets_btagged_60.size();
  n_bjets_70 = jets_btagged_70.size();
  n_bjets_77 = jets_btagged_77.size();
  n_bjets_85 = jets_btagged_85.size();
  n_bjets_continuous = jets_btagged_continuous.size();
  TLorentzVector j0, j1, jj;
  j_n = jets_sel.size();
  if (j_n == 1){
    j0 = jets_sel[0]->p4();
    j0_JVT = jetHandler()->passJVTCut(jets_sel[0]);
    j0_FJVT = passFJVT(*jets_sel[0]);

  }
  if( j_n >= 2 ){
    pass_twojet = 1;
    pass_all &= pass_twojet;
    if( pass_all && (tree_index == 0)) cutflow_fill("two jet", 1, weight_all);

    j0 = jets_sel[0]->p4();
    j0_JVT = jetHandler()->passJVTCut(jets_sel[0]);
    j0_FJVT = passFJVT(*jets_sel[0]);
    j1 = jets_sel[1]->p4();
    j1_JVT = jetHandler()->passJVTCut(jets_sel[1]);
    j1_FJVT = passFJVT(*jets_sel[1]);
    jj = j0 + j1;
    if (pass_onelep && pass_onegam){
      dR_Wy_jj_BUGGED = wy.DeltaR(jj); 
      dPhi_Wy_jj_BUGGED = wy.DeltaPhi(jj);
      dR_ly_jj = ly.DeltaR(jj); 
      dPhi_ly_jj = ly.DeltaPhi(jj);
    }
    if (lep_n>1){
      dR_ll_jj = ll.DeltaR(jj);
      dPhi_ll_jj = ll.DeltaPhi(jj);
    }
    pass_mjj = ( jj.M() * HG::invGeV > 700 );
    pass_all &= pass_mjj;
    if( pass_all && (tree_index == 0)) cutflow_fill("mjj > 700", 1, weight_all);
  }
  pass_fjvt = 1;
  for (auto jet: jets_sel){
    pass_fjvt *= passFJVT(*jet);
  }

  


  /////////////////////
  //  tree filling   //
  /////////////////////
  // the ones that are not yet filled //

  //
  
  if( pass_onelep ){
    lep_pt = lep.Pt() * HG::invGeV;
    lep_eta = lep.Eta();
    lep_phi = lep.Phi();
    lep_rap = lep.Rapidity();
    lep_e = lep.E() * HG::invGeV;
    lep_m = lep.M() * HG::invGeV;
    if (lep_n > 1){
      lep2_pt = lep2.Pt() * HG::invGeV;
      lep2_eta = lep2.Eta();
      lep2_phi = lep2.Phi();
      lep2_e = lep2.E() * HG::invGeV;
      lep2_m = lep2.M() * HG::invGeV;
    }

    w_pt_BUGGED = w.Pt() * HG::invGeV;
    w_eta_BUGGED = w.Eta();
    w_phi_BUGGED = w.Phi();
    w_e_BUGGED = w.E() * HG::invGeV;
    w_m_BUGGED = w.M() * HG::invGeV;
    w_mt = TMath::Sqrt(2*(lep_pt)*(TMath::Abs(met))*(1-TMath::Cos(TMath::Abs((met_phi)-(lep_phi)))));

    if( pass_onegam ){
        wy_rap_BUGGED = wy.Rapidity();
        wy_phi_BUGGED = wy.Phi();
        wy_m_BUGGED = wy.M() * HG::invGeV;
        wy_pt_BUGGED = wy.Pt() * HG::invGeV;

        ly_rap = ly.Rapidity();
        ly_eta = ly.Eta();
        ly_phi = ly.Phi();
        ly_m = ly.M() * HG::invGeV;
        ly_pt = ly.Pt() * HG::invGeV;
        ly_e = ly.E() * HG::invGeV;
    }
    if (lep_n >1){
        w2_pt_BUGGED = w2.Pt() * HG::invGeV;
        w2_eta_BUGGED = w2.Eta();
        w2_phi_BUGGED = w2.Phi();
        w2_e_BUGGED = w2.E() * HG::invGeV;
        w2_m_BUGGED = w2.M() * HG::invGeV;
        w2_mt = TMath::Sqrt(2*(lep2_pt)*(TMath::Abs(met))*(1-TMath::Cos(TMath::Abs((met_phi)-(lep2_phi)))));
   
    }
  }

  if( pass_onegam ){
    gam_pt = gam.Pt() * HG::invGeV;
    gam_eta = gam.Eta();
    gam_phi = gam.Phi();
    gam_rap = gam.Rapidity();
    gam_e = gam.E() * HG::invGeV;
    gam_iso = gam_topoETcone40 - (.022 * gam_pt);
    if( photonHandler()->passIsoCut(photons_sel[0], HG::Iso::FixedCutTightCaloOnly) )   {
      gam_isoTight = 1;
      }
    else{
      gam_isoLoose = 1;
    }
    if (gam_n > 1){
      gam2_pt = gam2.Pt() * HG::invGeV;
      gam2_eta = gam2.Eta();
      gam2_phi = gam2.Phi();
      gam2_e = gam2.E() * HG::invGeV;
      if( photonHandler()->passIsoCut(photons_sel[1], HG::Iso::FixedCutTightCaloOnly) ) {
        gam2_isoTight = 1;
      }
      else{
        gam2_isoLoose = 1;
      }
    }
  }


  std::vector<TLorentzVector> jlist;

  for( auto _jet : jets_sel ){
    auto jet = _jet->p4();
    jlist.push_back(jet);
    j_pt.push_back( jet.Pt() * HG::invGeV );
	j_eta.push_back( jet.Eta() );
	j_phi.push_back( jet.Phi() );
    j_e.push_back( jet.E() * HG::invGeV );
  }
  
  if ( j_n == 1){
    j0_pt = j0.Pt() * HG::invGeV;
    j0_eta = j0.Eta();
    j0_phi = j0.Phi();
    j0_rap = j0.Rapidity();
    j0_e = j0.E() * HG::invGeV;
    j0lep_dphi = j0.DeltaPhi(lep);
    double j0lep_dy = fabs(j0.Rapidity() - lep.Rapidity());
    j0lep_dr = sqrt(j0lep_dphi*j0lep_dphi+j0lep_dy*j0lep_dy);
    double j0lep_dy2 = fabs(j0.Eta() - lep.Eta());
    j0lep_dr2 = sqrt(j0lep_dphi*j0lep_dphi+j0lep_dy2*j0lep_dy2);
  }
  if( pass_twojet ){
    j0_pt = j0.Pt() * HG::invGeV;
	j0_eta = j0.Eta();
	j0_phi = j0.Phi();
	j0_rap = j0.Rapidity();
	j0_e = j0.E() * HG::invGeV;

    j1_pt = j1.Pt() * HG::invGeV;
	j1_eta = j1.Eta();
	j1_phi = j1.Phi();
	j1_rap = j1.Rapidity();
	j1_e = j1.E() * HG::invGeV;

    jj_pt = jj.Pt() * HG::invGeV;
	jj_eta = jj.Eta();
	jj_phi = jj.Phi();
	jj_rap = jj.Rapidity();
	jj_e = jj.E() * HG::invGeV;

	jj_m = jj.M() * HG::invGeV;
        if (jj_m > 500 && (!HG::isMC())){
          isBlind = 1;
        }
	jj_deta = fabs( j0_eta - j1_eta );
	jj_drap = fabs( j0_rap - j1_rap );
	jj_dphi = j0.DeltaPhi( j1 );
	jj_dr = sqrt(jj_dphi*jj_dphi + jj_drap*jj_drap);

        double phi_fwd_jj = (j0_rap > j1_rap) ? (j0_phi) : (j1_phi);
        double phi_bwd_jj = (j0_rap <= j1_rap) ? (j0_phi) : (j1_phi);
        jj_dphi_signed = mpi_pi(phi_fwd_jj - phi_bwd_jj);

        double phi_fwd_lepgam = (lep_rap > gam_rap) ? (lep_phi) : (gam_phi);
        double phi_bwd_lepgam = (lep_rap <= gam_rap) ? (lep_phi) : (gam_phi);
        lepgam_dphi_signed = mpi_pi(phi_fwd_lepgam - phi_bwd_lepgam);

        double j0gam_dphi = j0.DeltaPhi(gam);
        double j0gam_dy = fabs(j0.Rapidity() - gam.Rapidity());
        j0gam_dr = sqrt(j0gam_dphi*j0gam_dphi+j0gam_dy*j0gam_dy);

        double j1gam_dphi = j1.DeltaPhi(gam);
        double j1gam_dy = fabs(j1.Rapidity() - gam.Rapidity());
        j1gam_dr = sqrt(j1gam_dphi*j1gam_dphi+j1gam_dy*j1gam_dy);

        for (int iPhot = 0; iPhot < gam_n; iPhot++){
          auto photon = photons_sel[iPhot];
          double j0photon_dphi = j0.DeltaPhi(photon->p4());
          double j0photon_dy = fabs(j0.Rapidity() - gam.Rapidity());
          double j0photon_dr = sqrt(j0photon_dphi*j0photon_dphi+j0photon_dy*j0photon_dy);
          if (iPhot == 0){
            j0gam_dr_min = j0photon_dr;
          }
          else if (j0photon_dr < j0gam_dr_min){
            j0gam_dr_min = j0photon_dr;
          }

          double j1photon_dphi = j1.DeltaPhi(photon->p4());
          double j1photon_dy = fabs(j1.Rapidity() - gam.Rapidity());
          double j1photon_dr = sqrt(j1photon_dphi*j1photon_dphi+j1photon_dy*j1photon_dy);
          if (iPhot == 0){
            j1gam_dr_min = j1photon_dr;
          }
          else if (j1photon_dr < j1gam_dr_min){
            j1gam_dr_min = j1photon_dr;
          }
        }

        j0lep_dphi = j0.DeltaPhi(lep);
        double j0lep_dy = fabs(j0.Rapidity() - lep.Rapidity());
        j0lep_dr = sqrt(j0lep_dphi*j0lep_dphi+j0lep_dy*j0lep_dy);
        double j0lep_dy2 = fabs(j0.Eta() - lep.Eta());
        j0lep_dr2 = sqrt(j0lep_dphi*j0lep_dphi+j0lep_dy2*j0lep_dy2);

        j1lep_dphi = j1.DeltaPhi(lep);
        double j1lep_dy = fabs(j1.Rapidity() - lep.Rapidity());
        j1lep_dr = sqrt(j1lep_dphi*j1lep_dphi+j1lep_dy*j1lep_dy);
        double j1lep_dy2 = fabs(j1.Eta() - lep.Eta());
        j1lep_dr2 = sqrt(j1lep_dphi*j1lep_dphi+j1lep_dy2*j1lep_dy2);

        double lepgam_dphi = lep.DeltaPhi(gam);
        double lepgam_dy = fabs(lep.Rapidity() - gam.Rapidity());
        lepgam_dr = sqrt(lepgam_dphi*lepgam_dphi+lepgam_dy*lepgam_dy);

        pass_dr = ( abs(jj_dr > 0.4) && abs(j0gam_dr > 0.4) && abs(j1gam_dr > 0.4) && abs(j0lep_dr > 0.4) && abs(j1lep_dr > 0.4) && abs(lepgam_dr) > 0.4 );
        if (lep_n>1){
          double j0lep2_dphi = j0.DeltaPhi(lep2);
          double j0lep2_dy = fabs(j0.Rapidity() - lep2.Rapidity());
          j0lep2_dr = sqrt(j0lep2_dphi*j0lep2_dphi+j0lep2_dy*j0lep2_dy);

          double j1lep2_dphi = j1.DeltaPhi(lep2);
          double j1lep2_dy = fabs(j1.Rapidity() - lep2.Rapidity());
          j1lep2_dr = sqrt(j1lep2_dphi*j1lep2_dphi+j1lep2_dy*j1lep2_dy);

          double leplep2_dphi = lep.DeltaPhi(lep2);
          double leplep2_dy = fabs(lep.Rapidity() - lep2.Rapidity());
          leplep2_dr = sqrt(leplep2_dphi*leplep2_dphi+leplep2_dy*leplep2_dy);

          pass_dr_lep2 = ( abs(jj_dr > 0.4) && abs(j0lep2_dr > 0.4) && abs(j1lep2_dr > 0.4) && abs(j0lep_dr > 0.4) && abs(j1lep_dr > 0.4) && abs(leplep2_dr) > 0.4 );
           
        }

    j0met_dphi = abs(mpi_pi(j0.Phi() - met_phi)); 
    j1met_dphi = abs(mpi_pi(j1.Phi() - met_phi)); 
    pass_dphi = ( abs(j0met_dphi > 0.4) && abs(j1met_dphi > 0.4) );

    n_gapjets = get_ngapjet( jlist );

    if ( pass_onelep ) {
      w_xi_BUGGED = abs(w.Rapidity()-0.5*(j0.Rapidity()+j1.Rapidity())) / jj_drap;
      lep_xi = abs(lep.Rapidity()-0.5*(j0.Rapidity()+j1.Rapidity())) / jj_drap;
      lep2_xi = abs(lep2.Rapidity()-0.5*(j0.Rapidity()+j1.Rapidity())) / jj_drap;
      if ( pass_onegam ){
        wy_xi_BUGGED = abs(wy.Rapidity()-0.5*(j0.Rapidity()+j1.Rapidity())) / jj_drap;
        ly_xi = abs(ly.Rapidity()-0.5*(j0.Rapidity()+j1.Rapidity())) / jj_drap;
      }
      if ( lep_n>1 ){
        ll_xi = abs(ll.Rapidity()-0.5*(j0.Rapidity()+j1.Rapidity())) / jj_drap;
      }
    }

    if ( pass_onegam ) {
        gam_xi = abs(gam.Rapidity()-0.5*(j0.Rapidity()+j1.Rapidity())) / jj_drap;
    }
  }
  
  //Get NN scores
  std::map<std::string, std::map<std::string, double> > inputs;
  inputs["node_0"] = {{"variable_0",gam_pt},
                          {"variable_1",lep_pt},
                          {"variable_2",ly_pt},
                          {"variable_3",w_mt},
                          {"variable_4",dPhi_ly_jj},
                          {"variable_5",dR_ly_jj},
                          {"variable_6",gam_xi},
                          {"variable_7",ly_xi},
                          {"variable_8",dR_ly},
                          {"variable_9",j0_pt},
                          {"variable_10",j0_eta},
                          {"variable_11",j0gam_dr},
                          {"variable_12",jj_deta}};

  std::map<std::string, std::map<std::string, double> > truth_inputs;
  truth_inputs["node_0"] = {{"variable_0",gam_truth_pt},
                          {"variable_1",lep_truth_pt},
                          {"variable_2",ly_truth_pt},
                          {"variable_3",w_truth_mT},
                          {"variable_4",truth_dPhi_ly_jj},
                          {"variable_5",truth_dR_ly_jj},
                          {"variable_6",gam_truth_xi},
                          {"variable_7",ly_truth_xi},
                          {"variable_8",truth_dR_ly},
                          {"variable_9",j0_truth_pt},
                          {"variable_10",j0_truth_eta},
                          {"variable_11",j0gam_truth_dr},
                          {"variable_12",jj_truth_deta}};


  if (HG::isMC()){
    std::map<std::string, double> nn_outputs;
    std::map<std::string, double> nn_truth_outputs;
    if (eventnumber%2 == 1){
      nn_outputs = even_nn->compute(inputs);
      nn_truth_outputs = even_nn->compute(truth_inputs);
    }
    else{
      nn_outputs = odd_nn->compute(inputs);
      nn_truth_outputs = odd_nn->compute(truth_inputs);
    }
    nn_score = nn_outputs["out_0"];
    nn_truth_score = nn_truth_outputs["out_0"];
   }
   else{
     std::map<std::string, double> nn_outputs1;
     std::map<std::string, double> nn_outputs2;
     nn_outputs1 = even_nn->compute(inputs);
     nn_outputs2 = odd_nn->compute(inputs);
     nn_score = (nn_outputs1["out_0"]+nn_outputs2["out_0"])/2;
   }

   //Get NN scores
   std::map<std::string, std::map<std::string, double> > inputs_ll2;
   inputs_ll2["node_0"] = {{"variable_0",lep2_pt},
			   {"variable_1",lep_pt},
			   {"variable_2",ll_pt},
			   {"variable_3",w_mt},
			   {"variable_4",dPhi_ll_jj},
			   {"variable_5",dR_ll_jj},
			   {"variable_6",lep2_xi},
			   {"variable_7",ll_xi},
			   {"variable_8",dR_ll},
			   {"variable_9",j0_pt},
			   {"variable_10",j0_eta},
			   {"variable_11",j0lep2_dr},
			   {"variable_12",jj_deta}};


   //Get NN scores
   std::map<std::string, std::map<std::string, double> > inputs_l2l;
   inputs_l2l["node_0"] = {{"variable_0",lep_pt},
			   {"variable_1",lep2_pt},
			   {"variable_2",ll_pt},
			   {"variable_3",w2_mt},
			   {"variable_4",dPhi_ll_jj},
			   {"variable_5",dR_ll_jj},
			   {"variable_6",lep_xi},
			   {"variable_7",ll_xi},
			   {"variable_8",dR_ll},
			   {"variable_9",j0_pt},
			   {"variable_10",j0_eta},
			   {"variable_11",j0lep_dr},
			   {"variable_12",jj_deta}};


   if (HG::isMC()){
     std::map<std::string, double> nn_outputs_ll2;
     std::map<std::string, double> nn_outputs_l2l;
     if (eventnumber%2 == 1){
       nn_outputs_ll2 = even_nn->compute(inputs_ll2);
       nn_outputs_l2l= even_nn->compute(inputs_l2l);
     }
     else{
       nn_outputs_ll2 = odd_nn->compute(inputs_ll2);
       nn_outputs_l2l = odd_nn->compute(inputs_l2l);
     }
     nn_score_ll2 = nn_outputs_ll2["out_0"];
     nn_score_l2l = nn_outputs_l2l["out_0"];
   }
   else{
     std::map<std::string, double> nn_outputs1_ll2;
     std::map<std::string, double> nn_outputs2_ll2;
     std::map<std::string, double> nn_outputs1_l2l;
     std::map<std::string, double> nn_outputs2_l2l;
     nn_outputs1_ll2 = even_nn->compute(inputs_ll2);
     nn_outputs2_ll2 = odd_nn->compute(inputs_ll2);
     nn_score_ll2 = (nn_outputs1_ll2["out_0"]+nn_outputs2_ll2["out_0"])/2;

     nn_outputs1_l2l = even_nn->compute(inputs_l2l);
     nn_outputs2_l2l = odd_nn->compute(inputs_l2l);
     nn_score_l2l = (nn_outputs1_l2l["out_0"]+nn_outputs2_l2l["out_0"])/2;

   }
   //Uncomment to see key values in nn_output map
   //std::map<std::string, double>::iterator it;
   //for (it = nn_outputs.begin(); it != nn_outputs.end(); it++)
   //{
   //  std::cout << it->first    // string (key)
   //            << ':'
   //            << it->second   // string's value 
   //            << std::endl;
   //}

   // RECO
   pass_baseline_e = ( (pass_onegam)&&(pass_trigger)&&(pass_triggermatch_e)&&(pass_twojet)&&(pass_primary_vertex)&&(pass_duplicate)&&
		       (pass_dq)&&(pass_jetclean)&&(pass_vy_OR)&&(is_Wenu)&&(pass_onelep)&&
		       (e_passIP)&&(gam_idTight)&&(gam_isoTight)&&(e_isoTightVarRad==1.0)&&(e_idTight==1.0)&&
		       (pass_second_lepton_veto)&&(gam_pt>22.0)&&(lep_pt > 30.0)&&(met > 30.0)&&
		       (lep_eta > -2.5)&&(lep_eta < 2.5)&&(gam_eta > -2.37)&&(gam_eta < 2.37)&&
		       (w_mt > 30.0)&&(pass_ly_Z_veto)&&(pass_dphi)&&(pass_dr)&&
		       (j0_pt > 50.0)&&(j1_pt > 50.0)&&(n_bjets_85 == 0) );

   pass_baseline_mu = ( (pass_onegam)&&(pass_trigger)&&(pass_triggermatch_mu)&&(pass_twojet)&&(pass_primary_vertex)&&(pass_duplicate)&&
			(pass_dq)&&(pass_jetclean)&&(pass_vy_OR)&&(is_Wmunu)&&(pass_onelep)&&
			(mu_passIP)&&(gam_idTight)&&(gam_isoTight)&&(mu_isoPflowTight_VarRad==1.0)&&(mu_idTight==1.0)&&
			(pass_second_lepton_veto)&&(gam_pt>22.0)&&(lep_pt > 30.0)&&(met > 30.0)&&
			(lep_eta > -2.5)&&(lep_eta < 2.5)&&(gam_eta > -2.37)&&(gam_eta < 2.37)&&
			(w_mt > 30.0)&&(pass_ly_Z_veto)&&(pass_dphi)&&(pass_dr)&&
			(j0_pt > 50.0)&&(j1_pt > 50.0)&&(n_bjets_85 == 0) );

   pass_baseline_e_loosey = ( (pass_onegam)&&(pass_trigger)&&(pass_triggermatch_e)&&(pass_twojet)&&(pass_primary_vertex)&&(pass_duplicate)&&
		       (pass_dq)&&(pass_jetclean)&&(pass_vy_OR)&&(is_Wenu)&&(pass_onelep)&&
		       (e_passIP)&&(e_isoTightVarRad==1.0)&&(e_idTight==1.0)&&
		       (pass_second_lepton_veto)&&(gam_pt>22.0)&&(lep_pt > 30.0)&&(met > 30.0)&&
		       (lep_eta > -2.5)&&(lep_eta < 2.5)&&(gam_eta > -2.37)&&(gam_eta < 2.37)&&
		       (w_mt > 30.0)&&(pass_ly_Z_veto)&&(pass_dphi)&&(pass_dr)&&
		       (j0_pt > 50.0)&&(j1_pt > 50.0)&&(n_bjets_85 == 0) );

   pass_baseline_mu_loosey = ( (pass_onegam)&&(pass_trigger)&&(pass_triggermatch_mu)&&(pass_twojet)&&(pass_primary_vertex)&&(pass_duplicate)&&
			(pass_dq)&&(pass_jetclean)&&(pass_vy_OR)&&(is_Wmunu)&&(pass_onelep)&&
			(mu_passIP)&&(mu_isoPflowTight_VarRad==1.0)&&(mu_idTight==1.0)&&
			(pass_second_lepton_veto)&&(gam_pt>22.0)&&(lep_pt > 30.0)&&(met > 30.0)&&
			(lep_eta > -2.5)&&(lep_eta < 2.5)&&(gam_eta > -2.37)&&(gam_eta < 2.37)&&
			(w_mt > 30.0)&&(pass_ly_Z_veto)&&(pass_dphi)&&(pass_dr)&&
			(j0_pt > 50.0)&&(j1_pt > 50.0)&&(n_bjets_85 == 0) );

   // TRUTH
  pass_baseline_e_truth = ( (pass_onegam_truth)&&(pass_trigger_pt_truth)&&(pass_twojet_truth)&&
                          (is_Wenu_truth)&&(pass_onelep_truth)&&(gam_truth_pt>22.0)&&(lep_truth_pt > 30.0)&&
                          (met_truth > 30.0)&&(lep_truth_eta > -2.5)&&(lep_truth_eta < 2.5)&&
                          (gam_truth_eta > -2.37)&&(gam_truth_eta < 2.37)&&(w_truth_mT > 30.0)&&
                          (pass_ly_Z_veto_truth)&&(pass_dphi_truth)&&(pass_dr_truth)&&(j0_truth_pt > 50.0)&&
                          (j1_truth_pt > 50.0)&&(n_bjets_truth == 0) );

  pass_baseline_mu_truth = ( (pass_onegam_truth)&&(pass_trigger_pt_truth)&&(pass_twojet_truth)&&
                          (is_Wmunu_truth)&&(pass_onelep_truth)&&(gam_truth_pt>22.0)&&(lep_truth_pt > 30.0)&&
                          (met_truth > 30.0)&&(lep_truth_eta > -2.5)&&(lep_truth_eta < 2.5)&&
                          (gam_truth_eta > -2.37)&&(gam_truth_eta < 2.37)&&(w_truth_mT > 30.0)&&
                          (pass_ly_Z_veto_truth)&&(pass_dphi_truth)&&(pass_dr_truth)&&(j0_truth_pt > 50.0)&&
                          (j1_truth_pt > 50.0)&&(n_bjets_truth == 0) );

   pass_baseline_e_invb = ( (pass_onegam)&&(pass_trigger)&&(pass_triggermatch_e)&&(pass_twojet)&&(pass_primary_vertex)&&(pass_duplicate)&&
		       (pass_dq)&&(pass_jetclean)&&(pass_vy_OR)&&(is_Wenu)&&(pass_onelep)&&
		       (e_passIP)&&(gam_idTight)&&(gam_isoTight)&&(e_isoTightVarRad==1.0)&&(e_idTight==1.0)&&
		       (pass_second_lepton_veto)&&(gam_pt>22.0)&&(lep_pt > 30.0)&&(met > 30.0)&&
		       (lep_eta > -2.5)&&(lep_eta < 2.5)&&(gam_eta > -2.37)&&(gam_eta < 2.37)&&
		       (w_mt > 30.0)&&(pass_ly_Z_veto)&&(pass_dphi)&&(pass_dr)&&
		       (j0_pt > 50.0)&&(j1_pt > 50.0)&&(n_bjets_85 > 0) );

   pass_baseline_mu_invb = ( (pass_onegam)&&(pass_trigger)&&(pass_triggermatch_mu)&&(pass_twojet)&&(pass_primary_vertex)&&(pass_duplicate)&&
			(pass_dq)&&(pass_jetclean)&&(pass_vy_OR)&&(is_Wmunu)&&(pass_onelep)&&
			(mu_passIP)&&(gam_idTight)&&(gam_isoTight)&&(mu_isoPflowTight_VarRad==1.0)&&(mu_idTight==1.0)&&
			(pass_second_lepton_veto)&&(gam_pt>22.0)&&(lep_pt > 30.0)&&(met > 30.0)&&
			(lep_eta > -2.5)&&(lep_eta < 2.5)&&(gam_eta > -2.37)&&(gam_eta < 2.37)&&
			(w_mt > 30.0)&&(pass_ly_Z_veto)&&(pass_dphi)&&(pass_dr)&&
			(j0_pt > 50.0)&&(j1_pt > 50.0)&&(n_bjets_85 > 0) );

   pass_baseline_e_loosey_invb = ( (pass_onegam)&&(pass_trigger)&&(pass_triggermatch_e)&&(pass_twojet)&&(pass_primary_vertex)&&(pass_duplicate)&&
		       (pass_dq)&&(pass_jetclean)&&(pass_vy_OR)&&(is_Wenu)&&(pass_onelep)&&
		       (e_passIP)&&(e_isoTightVarRad==1.0)&&(e_idTight==1.0)&&
		       (pass_second_lepton_veto)&&(gam_pt>22.0)&&(lep_pt > 30.0)&&(met > 30.0)&&
		       (lep_eta > -2.5)&&(lep_eta < 2.5)&&(gam_eta > -2.37)&&(gam_eta < 2.37)&&
		       (w_mt > 30.0)&&(pass_ly_Z_veto)&&(pass_dphi)&&(pass_dr)&&
		       (j0_pt > 50.0)&&(j1_pt > 50.0)&&(n_bjets_85 > 0) );

   pass_baseline_mu_loosey_invb = ( (pass_onegam)&&(pass_trigger)&&(pass_triggermatch_mu)&&(pass_twojet)&&(pass_primary_vertex)&&(pass_duplicate)&&
			(pass_dq)&&(pass_jetclean)&&(pass_vy_OR)&&(is_Wmunu)&&(pass_onelep)&&
			(mu_passIP)&&(mu_isoPflowTight_VarRad==1.0)&&(mu_idTight==1.0)&&
			(pass_second_lepton_veto)&&(gam_pt>22.0)&&(lep_pt > 30.0)&&(met > 30.0)&&
			(lep_eta > -2.5)&&(lep_eta < 2.5)&&(gam_eta > -2.37)&&(gam_eta < 2.37)&&
			(w_mt > 30.0)&&(pass_ly_Z_veto)&&(pass_dphi)&&(pass_dr)&&
			(j0_pt > 50.0)&&(j1_pt > 50.0)&&(n_bjets_85 > 0) );

   // TRUTH
  pass_baseline_e_truth_invb = ( (pass_onegam_truth)&&(pass_trigger_pt_truth)&&(pass_twojet_truth)&&
                          (is_Wenu_truth)&&(pass_onelep_truth)&&(gam_truth_pt>22.0)&&(lep_truth_pt > 30.0)&&
                          (met_truth > 30.0)&&(lep_truth_eta > -2.5)&&(lep_truth_eta < 2.5)&&
                          (gam_truth_eta > -2.37)&&(gam_truth_eta < 2.37)&&(w_truth_mT > 30.0)&&
                          (pass_ly_Z_veto_truth)&&(pass_dphi_truth)&&(pass_dr_truth)&&(j0_truth_pt > 50.0)&&
                          (j1_truth_pt > 50.0)&&(n_bjets_truth > 0) );

  pass_baseline_mu_truth_invb = ( (pass_onegam_truth)&&(pass_trigger_pt_truth)&&(pass_twojet_truth)&&
                          (is_Wmunu_truth)&&(pass_onelep_truth)&&(gam_truth_pt>22.0)&&(lep_truth_pt > 30.0)&&
                          (met_truth > 30.0)&&(lep_truth_eta > -2.5)&&(lep_truth_eta < 2.5)&&
                          (gam_truth_eta > -2.37)&&(gam_truth_eta < 2.37)&&(w_truth_mT > 30.0)&&
                          (pass_ly_Z_veto_truth)&&(pass_dphi_truth)&&(pass_dr_truth)&&(j0_truth_pt > 50.0)&&
                          (j1_truth_pt > 50.0)&&(n_bjets_truth > 0) );

  // Convenience control region flags for photon, lepton+photon and MET-reconstructed-w+photon centrality

  // RECO
  pass_cra_y = ( (n_gapjets >= 1) && (gam_xi <= 0.35) );
  pass_cra_ly = ( (n_gapjets >= 1) && (ly_xi <= 0.35) );
  pass_cra_wy_BUGGED = ( (n_gapjets >= 1) && (wy_xi_BUGGED <= 0.35) );

  pass_crb_y = ( (n_gapjets >= 1) && (gam_xi <= 1.0) && (gam_xi > 0.35) );
  pass_crb_ly = ( (n_gapjets >= 1) && (ly_xi <= 1.0) && (ly_xi > 0.35) );
  pass_crb_wy_BUGGED = ( (n_gapjets >= 1) && (wy_xi_BUGGED <= 1.0) && (wy_xi_BUGGED > 0.35) );

  pass_crc_y = ( (n_gapjets == 0) && (gam_xi <= 1.0) && (gam_xi > 0.35) );
  pass_crc_ly = ( (n_gapjets == 0) && (ly_xi <= 1.0) && (ly_xi > 0.35) );
  pass_crc_wy_BUGGED = ( (n_gapjets == 0) && (wy_xi_BUGGED <= 1.0) && (wy_xi_BUGGED > 0.35) );

  pass_sr_y = ( (n_gapjets == 0) && (gam_xi <= 0.35) );
  pass_sr_ly = ( (n_gapjets == 0) && (ly_xi <= 0.35) );
  pass_sr_wy_BUGGED = ( (n_gapjets == 0) && (wy_xi_BUGGED <= 0.35) );

  // TRUTH
  pass_cra_y_truth = ( (truth_ngapjets >= 1) && (gam_truth_xi <= 0.35) );
  pass_cra_ly_truth = ( (truth_ngapjets >= 1) && (ly_truth_xi <= 0.35) );
  pass_cra_wy_truth_BUGGED = ( (truth_ngapjets >= 1) && (wy_from_MET_truth_xi_BUGGED <= 0.35) );

  pass_crb_y_truth = ( (truth_ngapjets >= 1) && (gam_truth_xi <= 1.0) && (gam_truth_xi > 0.35) );
  pass_crb_ly_truth = ( (truth_ngapjets >= 1) && (ly_truth_xi <= 1.0) && (ly_truth_xi > 0.35) );
  pass_crb_wy_truth_BUGGED = ( (truth_ngapjets >= 1) && (wy_from_MET_truth_xi_BUGGED <= 1.0) && (wy_from_MET_truth_xi_BUGGED > 0.35) );

  pass_crc_y_truth = ( (truth_ngapjets == 0) && (gam_truth_xi <= 1.0) && (gam_truth_xi > 0.35) );
  pass_crc_ly_truth = ( (truth_ngapjets == 0) && (ly_truth_xi <= 1.0) && (ly_truth_xi > 0.35) );
  pass_crc_wy_truth_BUGGED = ( (truth_ngapjets == 0) && (wy_from_MET_truth_xi_BUGGED <= 1.0) && (wy_from_MET_truth_xi_BUGGED > 0.35) );

  pass_sr_y_truth = ( (truth_ngapjets == 0) && (gam_truth_xi <= 0.35) );
  pass_sr_ly_truth = ( (truth_ngapjets == 0) && (ly_truth_xi <= 0.35) );
  pass_sr_wy_truth_BUGGED = ( (truth_ngapjets == 0) && (wy_from_MET_truth_xi_BUGGED <= 0.35) );

  pass_reco = (pass_onegam && pass_trigger && pass_twojet);
  pass_truth = (pass_onegam_truth && pass_trigger_pt_truth && pass_twojet_truth);
  
  // Set bits in regions_bits for regions
  if (pass_baseline_e) {region_bits = region_bits | Region::baseline_e;}
  if (pass_baseline_mu) {region_bits = region_bits | Region::baseline_mu;}
  if (pass_baseline_e_invb) {region_bits = region_bits | Region::baseline_e_invb;}
  if (pass_baseline_mu_invb) {region_bits = region_bits | Region::baseline_mu_invb;}
  if (pass_sr_y) {region_bits = region_bits | Region::sr_y;} 
  if (pass_sr_ly) {region_bits = region_bits | Region::sr_ly;} 
  if (pass_sr_wy_BUGGED) {region_bits = region_bits | Region::sr_wy_BUGGED;}
  if (pass_cra_y) {region_bits = region_bits | Region::cra_y;}
  if (pass_cra_ly) {region_bits = region_bits | Region::cra_ly;}
  if (pass_cra_wy_BUGGED) {region_bits = region_bits | Region::cra_wy_BUGGED;}
  if (pass_crb_y) {region_bits = region_bits | Region::crb_y;}
  if (pass_crb_ly) {region_bits = region_bits | Region::crb_ly;}
  if (pass_crb_wy_BUGGED) {region_bits = region_bits | Region::crb_wy_BUGGED;}
  if (pass_crc_y) {region_bits = region_bits | Region::crc_y;}
  if (pass_crc_ly) {region_bits = region_bits | Region::crc_ly;}
  if (pass_crc_wy_BUGGED) {region_bits = region_bits | Region::crc_wy_BUGGED;}

  if (pass_sr_y_truth) {region_bits = region_bits | Region::sr_y_truth;} 
  if (pass_sr_ly_truth) {region_bits = region_bits | Region::sr_ly_truth;} 
  if (pass_sr_wy_truth_BUGGED) {region_bits = region_bits | Region::sr_wy_truth_BUGGED;}
  if (pass_cra_y_truth) {region_bits = region_bits | Region::cra_y_truth;}
  if (pass_cra_ly_truth) {region_bits = region_bits | Region::cra_ly_truth;}
  if (pass_cra_wy_truth_BUGGED) {region_bits = region_bits | Region::cra_wy_truth_BUGGED;}
  if (pass_crb_y_truth) {region_bits = region_bits | Region::crb_y_truth;}
  if (pass_crb_ly_truth) {region_bits = region_bits | Region::crb_ly_truth;}
  if (pass_crb_wy_truth_BUGGED) {region_bits = region_bits | Region::crb_wy_truth_BUGGED;}
  if (pass_crc_y_truth) {region_bits = region_bits | Region::crc_y_truth;}
  if (pass_crc_ly_truth) {region_bits = region_bits | Region::crc_ly_truth;}
  if (pass_crc_wy_truth_BUGGED) {region_bits = region_bits | Region::crc_wy_truth_BUGGED;}

  if (pass_baseline_e_loosey) {region_bits = region_bits | Region::baseline_e_loosey;}
  if (pass_baseline_mu_loosey) {region_bits = region_bits | Region::baseline_mu_loosey;}
  if (pass_baseline_e_loosey_invb) {region_bits = region_bits | Region::baseline_e_loosey_invb;}
  if (pass_baseline_mu_loosey_invb) {region_bits = region_bits | Region::baseline_mu_loosey_invb;}
  if (gam_isLoosePrime2) {region_bits = region_bits | Region::loosey_lp2;} 
  if (gam_isLoosePrime3) {region_bits = region_bits | Region::loosey_lp3;}
  if (gam_idLoose) {region_bits = region_bits | Region::loosey_lp4;}
  if (gam_isLoosePrime5) {region_bits = region_bits | Region::loosey_lp5;}
  if (gam_idTight) {region_bits = region_bits | Region::loosey_idtight;}
  if (pass_reco) {region_bits = region_bits | Region::reco;}
  if (pass_truth) {region_bits = region_bits | Region::truth;}
  if (pass_baseline_e_truth) {region_bits = region_bits | Region::baseline_e_truth;}
  if (pass_baseline_mu_truth) {region_bits = region_bits | Region::baseline_mu_truth;}
  if (pass_baseline_e_truth_invb) {region_bits = region_bits | Region::baseline_e_truth_invb;}
  if (pass_baseline_mu_truth_invb) {region_bits = region_bits | Region::baseline_mu_truth_invb;}
  // if data, clear weight to 1

  //Set bit in selection bits for regions
  if (pass_all) {selection_bits = selection_bits | EventSelections::all;}
  if (pass_fjvt) {selection_bits = selection_bits | EventSelections::fjvt;}
  if (pass_init) {selection_bits = selection_bits | EventSelections::init;}
  if (pass_trigger) {selection_bits = selection_bits | EventSelections::trigger;}
  if (pass_primary_vertex) {selection_bits = selection_bits | EventSelections::primary_vertex;}
  if (pass_dq) {selection_bits = selection_bits | EventSelections::dq;}
  if (pass_duplicate) {selection_bits = selection_bits | EventSelections::duplicate;}
  if (pass_jetclean) {selection_bits = selection_bits | EventSelections::jetclean;}
  if (pass_onelep) {selection_bits = selection_bits | EventSelections::onelep;}
  if (pass_metcut) {selection_bits = selection_bits | EventSelections::metcut;}
  if (pass_onegam) {selection_bits = selection_bits | EventSelections::onegam;}
  if (pass_twojet) {selection_bits = selection_bits | EventSelections::twojet;}
  if (pass_mjj) {selection_bits = selection_bits | EventSelections::mjj;}
  if (pass_second_lepton_veto) {selection_bits = selection_bits | EventSelections::second_lepton_veto;}
  if (pass_ly_Z_veto) {selection_bits = selection_bits | EventSelections::ly_Z_veto;}
  if (pass_dphi) {selection_bits = selection_bits | EventSelections::dphi;}
  if (pass_dr) {selection_bits = selection_bits | EventSelections::dr;}
  if (pass_onelep_truth) {selection_bits = selection_bits | EventSelections::onelep_truth;}
  if (pass_onegam_truth) {selection_bits = selection_bits | EventSelections::onegam_truth;}
  if (pass_trigger_pt_truth) {selection_bits = selection_bits | EventSelections::trigger_pt_truth;}
  if (pass_ly_Z_veto_truth) {selection_bits = selection_bits | EventSelections::ly_Z_veto_truth;}
  if (pass_twojet_truth) {selection_bits = selection_bits | EventSelections::twojet_truth;}
  if (pass_dphi_truth) {selection_bits = selection_bits | EventSelections::dphi_truth;}
  if (pass_dr_truth) {selection_bits = selection_bits | EventSelections::dr_truth;}
  if (pass_vy_OR) {selection_bits = selection_bits | EventSelections::vy_OR;}
  if (is_Wenu) {selection_bits = selection_bits | EventSelections::Wenu;}
  if (is_Wmunu) {selection_bits = selection_bits | EventSelections::Wmunu;}
  if (is_Wenu_truth) {selection_bits = selection_bits | EventSelections::Wenu_truth;}
  if (is_Wmunu_truth) {selection_bits = selection_bits | EventSelections::Wmunu_truth;}

  if (pass_triggermatch_e) {object_bits = object_bits | ObjectSelections::triggermatch_e;}
  if (pass_triggermatch_e2) {object_bits = object_bits | ObjectSelections::triggermatch_e2;}
  if (pass_triggermatch_e3) {object_bits = object_bits | ObjectSelections::triggermatch_e3;}
  if (pass_triggermatch_mu) {object_bits = object_bits | ObjectSelections::triggermatch_mu;}
  if (pass_triggermatch_mu2) {object_bits = object_bits | ObjectSelections::triggermatch_mu2;}
  if (pass_triggermatch_mu3) {object_bits = object_bits | ObjectSelections::triggermatch_mu3;}
  if (e_passIP) {object_bits = object_bits | ObjectSelections::bm_e_passIP;}
  if (e2_passIP) {object_bits = object_bits | ObjectSelections::bm_e2_passIP;}
  if (e3_passIP) {object_bits = object_bits | ObjectSelections::bm_e3_passIP;}
  if (mu_passIP) {object_bits = object_bits | ObjectSelections::bm_mu_passIP;}
  if (mu2_passIP) {object_bits = object_bits | ObjectSelections::bm_mu2_passIP;}
  if (mu3_passIP) {object_bits = object_bits | ObjectSelections::bm_mu3_passIP;}
  if (gam_idLoose) {object_bits = object_bits | ObjectSelections::bm_gam_idLoose;}
  if (gam_idTight) {object_bits = object_bits | ObjectSelections::bm_gam_idTight;}
  if (gam_isoTight) {object_bits = object_bits | ObjectSelections::bm_gam_isoTight;}
  if (gam_isoLoose) {object_bits = object_bits | ObjectSelections::bm_gam_isoLoose;}
  if (gam_isLoosePrime5) {object_bits = object_bits | ObjectSelections::bm_gam_isLoosePrime5;}
  if (gam_isLoosePrime3) {object_bits = object_bits | ObjectSelections::bm_gam_isLoosePrime3;}
  if (gam_isLoosePrime4a) {object_bits = object_bits | ObjectSelections::bm_gam_isLoosePrime4a;}
  if (gam_isLoosePrime5) {object_bits = object_bits | ObjectSelections::bm_gam_isLoosePrime5;}
  if (mu_idLoose) {object_bits = object_bits | ObjectSelections::bm_mu_idLoose;}
  if (mu_idMedium) {object_bits = object_bits | ObjectSelections::bm_mu_idMedium;}
  if (mu_idTight) {object_bits = object_bits | ObjectSelections::bm_mu_idTight;}
  if (mu_isoPflowLoose_VarRad) {object_bits = object_bits | ObjectSelections::bm_mu_isoPflowLoose_VarRad;}
  if (mu_isoPflowTight_VarRad) {object_bits = object_bits | ObjectSelections::bm_mu_isoPflowTight_VarRad;}
  if (mu2_idLoose) {object_bits = object_bits | ObjectSelections::bm_mu2_idLoose;}
  if (mu2_idMedium) {object_bits = object_bits | ObjectSelections::bm_mu2_idMedium;}
  if (mu2_idTight) {object_bits = object_bits | ObjectSelections::bm_mu2_idTight;}
  if (mu2_isoPflowLoose_VarRad) {object_bits = object_bits | ObjectSelections::bm_mu2_isoPflowLoose_VarRad;}
  if (mu2_isoPflowTight_VarRad) {object_bits = object_bits | ObjectSelections::bm_mu2_isoPflowTight_VarRad;}
  if (mu3_idLoose) {object_bits = object_bits | ObjectSelections::bm_mu3_idLoose;}
  if (mu3_idMedium) {object_bits = object_bits | ObjectSelections::bm_mu3_idMedium;}
  if (mu3_idTight) {object_bits = object_bits | ObjectSelections::bm_mu3_idTight;}
  if (mu3_isoPflowLoose_VarRad) {object_bits = object_bits | ObjectSelections::bm_mu3_isoPflowLoose_VarRad;}
  if (mu3_isoPflowTight_VarRad) {object_bits = object_bits | ObjectSelections::bm_mu3_isoPflowTight_VarRad;}
  if (e_idLoose) {object_bits = object_bits | ObjectSelections::bm_e_idLoose;}
  if (e_idMedium) {object_bits = object_bits | ObjectSelections::bm_e_idMedium;}
  if (e_idTight) {object_bits = object_bits | ObjectSelections::bm_e_idTight;}
  if (e_isoLooseVarRad) {object_bits = object_bits | ObjectSelections::bm_e_isoLooseVarRad;}
  if (e_isoTightVarRad) {object_bits = object_bits | ObjectSelections::bm_e_isoTightVarRad;}
  if (e2_idLoose) {object_bits = object_bits | ObjectSelections::bm_e2_idLoose;}
  if (e2_idMedium) {object_bits = object_bits | ObjectSelections::bm_e2_idMedium;}
  if (e2_idTight) {object_bits = object_bits | ObjectSelections::bm_e2_idTight;}
  if (e2_isoLooseVarRad) {object_bits = object_bits | ObjectSelections::bm_e2_isoLooseVarRad;}
  if (e2_isoTightVarRad) {object_bits = object_bits | ObjectSelections::bm_e2_isoTightVarRad;}
  if (e3_idLoose) {object_bits = object_bits | ObjectSelections::bm_e3_idLoose;}
  if (e3_idMedium) {object_bits = object_bits | ObjectSelections::bm_e3_idMedium;}
  if (e3_idTight) {object_bits = object_bits | ObjectSelections::bm_e3_idTight;}
  if (e3_isoLooseVarRad) {object_bits = object_bits | ObjectSelections::bm_e3_isoLooseVarRad;}
  if (e3_isoTightVarRad) {object_bits = object_bits | ObjectSelections::bm_e3_isoTightVarRad;}

  if( !HG::isMC() ) weight_all = 1;

 

  // Do weight systematics only for interesting events
  if (( HG::isMC() && (tree_index == 0))){
    for (auto syst: getSystematics()){
      if (isGlobalWeightSyst(syst.name().c_str())){
	applySystematicVariation(syst);
	xAOD::PhotonContainer photons_all_syst = photonHandler()->getCorrectedContainer(); // calibration all photons
	xAOD::PhotonContainer photons_sel_syst = photonHandler()->applySelection(photons_all_syst ); // config now apply all
	xAOD::ElectronContainer electrons_all_syst = electronHandler()->getCorrectedContainer(); // calibration
	xAOD::ElectronContainer electrons_sel_syst = electronHandler()->applySelection(electrons_all_syst ); // config now apply all
	xAOD::MuonContainer muons_all_syst = muonHandler()->getCorrectedContainer(); // calibration
	xAOD::MuonContainer muons_sel_syst = muonHandler()->applySelection(muons_all_syst ); // config now apply all cuts
	xAOD::JetContainer jets_all_syst  = jetHandlerPFlow()->getCorrectedContainer(); // calibration
	xAOD::JetContainer jets_sel_syst  = jetHandlerPFlow()->applySelection( jets_all_syst  ); // config now all cuts apply
	xAOD::MissingETContainer mets_syst  = etmissHandler()->getCorrectedContainer(&photons_sel_syst , &jets_all_syst , &electrons_sel_syst , &muons_sel_syst );
	ANA_CHECK( or_toolbox.masterTool->removeOverlaps( &electrons_sel_syst , &muons_sel_syst , &jets_sel_syst , nullptr, &photons_sel_syst , nullptr ) );
	or_clean( &electrons_sel_syst , or_outputLabel, or_outputPassValue);
	or_clean( &muons_sel_syst , or_outputLabel, or_outputPassValue);
	or_clean( &jets_sel_syst , or_outputLabel, or_outputPassValue);
	or_clean( &photons_sel_syst , or_outputLabel, or_outputPassValue);
	ANA_MSG_DEBUG("standard OR done");
	//get weights
	double weight_prw_syst = eventHandler()->pileupWeight();
	double weight_vertex_syst = eventHandler()->vertexWeight();
        double trigger_sf_syst = 1;
        if (electrons_sel_syst.size() + muons_sel_syst.size() > 0){
          trigger_sf_syst = eventHandler()->triggerScaleFactor(&electrons_sel_syst,&muons_sel_syst);
        }	
        double weight_gam_syst = 1; 
	double weight_m_syst = 1; 
	double weight_e_syst = 1; 
	double weight_btag60_syst = 1; 
	double weight_btag70_syst = 1; 
	double weight_btag77_syst = 1;
	double weight_btag85_syst = 1; 
	if (photons_sel_syst.size()!=0) {
	  weight_gam_syst *= scaleFactor(*photons_sel_syst[0]);
	}
	if (muons_sel_syst.size()!=0){
	  weight_m_syst *= scaleFactor(*muons_sel_syst[0]);
	}
	if (electrons_sel_syst.size()!=0){
	  weight_e_syst *= scaleFactor(*electrons_sel_syst[0]);
	}
	if (jets_sel_syst.size() !=0){
	  for (auto _jet : jets_sel_syst){
	     weight_btag60_syst *= scaleFactor_btag60(*_jet);
	     weight_btag70_syst *= scaleFactor_btag70(*_jet);
	     weight_btag77_syst *= scaleFactor_btag77(*_jet);
	     weight_btag85_syst *= scaleFactor_btag85(*_jet);
	  }
	}
	double weight_jvt_syst = jetHandlerPFlow()->weightJvt(jets_sel_syst);
	double weight_fjvt_syst = jetHandlerPFlow()->weightFJvt(jets_sel_syst);
	double weight_all_syst = weight_prw_syst * weight_m_syst * weight_e_syst * weight_gam_syst * weight_jvt_syst * weight_btag85_syst * trigger_sf_syst;
	//fill vectors
	weight_all_systs.push_back(weight_all_syst);
	weight_prw_systs.push_back(weight_prw_syst);
	weight_gam_systs.push_back(weight_gam_syst);
        trigger_sf_systs.push_back(trigger_sf_syst);
	weight_jvt_systs.push_back(weight_jvt_syst);
	weight_fjvt_systs.push_back(weight_fjvt_syst);
	weight_e_systs.push_back(weight_e_syst);
	weight_m_systs.push_back(weight_m_syst);
	weight_btag60_systs.push_back(weight_btag60_syst);
	weight_btag70_systs.push_back(weight_btag70_syst);
	weight_btag77_systs.push_back(weight_btag77_syst);
	weight_btag85_systs.push_back(weight_btag85_syst); 
	weight_vertex_systs.push_back(weight_vertex_syst);
	//std::cout<<syst.name().c_str()<<"Weight for shape syst "<<syst.name().c_str()<<": "<<weight_all_syst<<std::endl;
      }
    } // end loop over systs
    //applySystematicVariation(sys); //reapply nominal
  } //end if for doing weight systematics


 // Only fill the tree for interesting events

  if(DoZjetsTree && pass_init && (tree_index == 0))
  {
    ffcutflow->Fill("Init",1);
    ffcutflow_weight->Fill("Init",weight_all);
  }
  pass_z = ( pass_init && pass_vy_OR && pass_jetclean && pass_trigger && pass_primary_vertex && pass_dq && (n_bjets_85 == 0) && pass_duplicate);
  if(DoZjetsTree && pass_z && (tree_index == 0))
  {
    ffcutflow->Fill("pvdqjc",1);
    ffcutflow_weight->Fill("pvdqjc",weight_all);
  }
  pass_z = ( pass_init && (pass_Ze1e2 || pass_Ze1e3 || pass_Ze2e3 || pass_Zm1m2 || pass_Zm1m3 || pass_Zm2m3) && pass_vy_OR && pass_jetclean && pass_trigger && pass_primary_vertex && pass_dq && (n_bjets_85 == 0) && pass_duplicate);
  if(DoZjetsTree && pass_z && (tree_index == 0))
  {
    ffcutflow->Fill("Z_reco",1);
    ffcutflow_weight->Fill("Z_reco",weight_all);
  }
  pass_z = ( pass_init && (pass_Ze1e2 || pass_Ze1e3 || pass_Ze2e3 || pass_Zm1m2 || pass_Zm1m3 || pass_Zm2m3) && lep_n>=3 && pass_vy_OR && pass_jetclean && pass_trigger && pass_primary_vertex && pass_dq && pass_duplicate && (n_bjets_85 == 0));
  if(DoZjetsTree && pass_z && (tree_index == 0))
  {
    ffcutflow->Fill("lep_n>=3",1);
    ffcutflow_weight->Fill("lep_n>=3",weight_all);
  }

  if ( pass_reco || pass_truth ){ 
    if (tree_index == 0){
      thetree->Fill ();
    }
    if (HG::isMC()){
      TTree *syst_tree = systtrees.at(tree_index);
      syst_tree->Fill();
    }
  }

  // Only fill the zjets_tree for interesting events
  if (DoZjetsTree && pass_z && (tree_index == 0)){
    zjets_tree->Fill();
  }

  if (DoDijetTree && pass_init && (tree_index == 0)){
    djcutflow->Fill("Init",1);
    djcutflow_weight->Fill("Init",weight_all);
  }
  if(DoDijetTree && pass_ly_Z_veto && pass_jetclean && pass_trigger && pass_primary_vertex && pass_dq && (n_bjets_85 == 0) && pass_duplicate && (tree_index == 0))
  {
    djcutflow->Fill("basic",1);
    djcutflow_weight->Fill("basic",weight_all);
    if(j_n>=1 && j0_pt>30.0)
    {
      djcutflow->Fill("j0_pt>30",1);
      djcutflow_weight->Fill("j0_pt>30",weight_all);
      if(met<40.0)
      {
        djcutflow->Fill("met<40",1);
        djcutflow_weight->Fill("met<40",weight_all);
        if(w_mt<40.0)
        {
          djcutflow->Fill("wmt<40",1);
          djcutflow_weight->Fill("wmt<40",weight_all);
          if(lep_n==1)
          {
            djcutflow->Fill("lep_n==1",1);
            djcutflow_weight->Fill("lep_n==1",weight_all);
          }
        }
      }
    }
  }

  int pass_dijet = ( pass_init && lep_n==1 && pass_ly_Z_veto && pass_vy_OR && pass_jetclean && pass_trigger && pass_primary_vertex && pass_dq && (n_bjets_85 == 0)  && pass_duplicate && j_n>=1 && j0_pt>30. && met<40.0 && w_mt<40.0);  
  if (DoDijetTree && pass_dijet && (tree_index == 0)){
    dijet_tree->Fill();
  }

 if (DoEfakegamTree && pass_init && (tree_index == 0)){
    efgcutflow->Fill("Init",1);
    efgcutflow_weight->Fill("Init", weight_all);
  }

  if (DoEfakegamTree && pass_init && (tree_index == 0) && pass_vy_OR && pass_jetclean && pass_primary_vertex && pass_dq && pass_duplicate){
    efgcutflow->Fill("basic",1);
    efgcutflow_weight->Fill("basic", weight_all);
    if(e_n>=1){
      efgcutflow->Fill("e_n>=1", 1);
      efgcutflow->Fill("e_n>=1", weight_all);
      if(lep_n>=2 || gam_n>=1){
        efgcutflow->Fill("lep_n>=2 || gam_n>=1", 1);
        efgcutflow->Fill("lep_n>=2 || gam_n>=1", weight_all);
      }
    }
  }
  int pass_efakegam = ( pass_init && e_n>=1 && (lep_n>=2 || gam_n>=1) && pass_vy_OR && pass_jetclean && pass_primary_vertex && pass_dq && pass_duplicate);
  if (DoEfakegamTree && pass_efakegam && (tree_index == 0)){
    efakegam_tree->Fill();
  }


  return EL::StatusCode::SUCCESS;
}

//EL::StatusCode VBSWyAnalysis :: postExecute ()
//{
//  HgammaAnalysis::postExecute(); // keep this line!
//  return EL::StatusCode::SUCCESS;
//}
//
//
//
//EL::StatusCode VBSWyAnalysis::histFinalize ()
//{
//  HgammaAnalysis::histFinalize(); // keep this line!
//  return EL::StatusCode::SUCCESS;
//}

EL::StatusCode VBSWyAnalysis :: initialize () {
	// Here you do everything that you need to do after the first input
	// file has been connected and before the first event is processed,
	// e.g. create additional histograms based on which variables are
	// available in the input files.  You can also create all of your
	// histograms and trees in here, but be aware that this method
	// do not get called if no events are processed.  So any objects
	// you create here will not be available in the output if you have no
	// input events.
	HgammaAnalysis::initialize(); // keep this line!

	HG::Config conf       = *config();
	m_truthEventContName  = conf.getStr("TruthHandler.EventContainerName", "TruthEvents");
	m_Wy2jEventClassifier = new Wy2jEventClassifier();

        //Loading neural networks
        std::ifstream even_nn_json(PathResolverFindCalibFile("VBSWgamma/nn_classifier_even.json"));
        std::ifstream odd_nn_json(PathResolverFindCalibFile("VBSWgamma/nn_classifier_odd.json"));

        try {
          even_nn = std::make_unique<lwt::LightweightGraph>(lwt::parse_json_graph(even_nn_json));
        } catch (std::exception& ex){
          std::cout << ex.what() <<std::endl;
        };
        try {
          odd_nn = std::make_unique<lwt::LightweightGraph>(lwt::parse_json_graph(odd_nn_json));
        } catch (std::exception& ex){
          std::cout << ex.what() <<std::endl;
        };

	return EL::StatusCode::SUCCESS;
}

EL::StatusCode VBSWyAnalysis :: finalize ()
{
  // This method is the mirror image of initialize(), meaning it gets
  // called after the last event has been processed on the worker node
  // and allows you to finish up any objects you created in
  // initialize() before they are written to disk.  This is actually
  // fairly rare, since this happens separately for each worker node.
  // Most of the time you want to do your post-processing on the
  // submission node after all your histogram outputs have been
  // merged.
  if (isTruth1){
    HgammaAnalysis::finalize(); // keep this line!
    return EL::StatusCode::SUCCESS;
  }

  // Fill lumi and XS and sum of weights info
  if( HG::isMC() ){
    luminosity = eventHandler()->integratedLumi(); 
    xsection = HgammaAnalysis::getCrossSection(-1) *1000;
    geneff = HgammaAnalysis::getGeneratorEfficiency(-1);
    kfactor = HgammaAnalysis::getKFactor(-1);
    xsbrfiltereff = HgammaAnalysis::crossSectionBRfilterEff(-1);
    th_weightnames = eventHandler()->altmcWeightNames();
    dsid = eventHandler()->mcChannelNumber();
    for (auto sys: getSystematics()){
      if(!isGlobalWeightTheorySyst(sys.name().c_str()) && !isGlobalWeightSyst(sys.name().c_str())){
        tree_syst_weightnames.push_back(sys.name().c_str());
      }
      if(isGlobalWeightSyst(sys.name().c_str())){
        global_syst_weightnames.push_back(sys.name().c_str());
      }
    }
  }
  DAOD_tree->Fill();

  // fill cutflow to histogram
  // histoStore() only register histograms to wk() in initialize()
  // it is too late now, so DIY
  unsigned int _size = cutflow_label.size();
  auto _h_count = new TH1D("vbswy_cutflow", "vbswy_cutflow", _size, 0, _size);
  auto _h_weight = new TH1D("vbswy_cutflow_weight", "vbswy_cutflow_weight", _size, 0, _size);

  for( unsigned int _i = 1; _i <= _size; ++_i ){
    _h_count->SetBinContent( _i, cutflow_count[_i-1] );
    _h_count->GetXaxis()->SetBinLabel( _i, cutflow_label[_i-1].c_str() );

    _h_weight->SetBinContent( _i, cutflow_weight[_i-1] );
    _h_weight->GetXaxis()->SetBinLabel( _i, cutflow_label[_i-1].c_str() );
  }

  wk()->addOutput( _h_count );
  wk()->addOutput( _h_weight );

  HgammaAnalysis::finalize(); // keep this line!
  // the end of which m_event->finishWritingTo(file)
  // manual closing the file cause warning
  //auto _file = wk()->getOutputFile("MxAOD");
  //_file->ls();
  //_file->Close();

  // handled tree to file, so do NOT delete by hand
  //delete thetree;

  if(m_Wy2jEventClassifier) { delete m_Wy2jEventClassifier; m_Wy2jEventClassifier=nullptr; }

  return EL::StatusCode::SUCCESS;
}

StatusCode VBSWyAnalysis :: loadORTool(){

  ORUtils::ORFlags or_flags("ORTool", "", or_outputLabel);
  or_flags.outputPassValue = or_outputPassValue;
  or_flags.doTaus = false;
  or_flags.doEleEleOR = true;
  or_flags.doMuPFJetOR = true;
  ANA_CHECK( ORUtils::recommendedTools( or_flags, or_toolbox ) );
  ANA_CHECK( or_toolbox.initialize() );

  return StatusCode::SUCCESS;

}

int VBSWyAnalysis :: get_ngapjet( std::vector<TLorentzVector> &jlist ){

 int _n = 0;

 for( unsigned int i=2; i<jlist.size(); ++i ){
   TLorentzVector& _j = jlist[i];
   double _dRapj0 = abs(j0_rap-_j.Rapidity());
   double _dRapj1 = abs(j1_rap-_j.Rapidity());
   if( (_dRapj0<jj_drap) && (_dRapj1<jj_drap) ) ++_n;
 }

 return _n; 

}

int VBSWyAnalysis :: get_truth_ngapjet( std::vector<TLorentzVector> &jlist ){

 int _n = 0;

 for( unsigned int i=2; i<jlist.size(); ++i ){
   TLorentzVector& _j = jlist[i];
   double _dRapj0 = abs(j0_truth_rap-_j.Rapidity());
   double _dRapj1 = abs(j1_truth_rap-_j.Rapidity());
   if( (_dRapj0<jj_truth_drap) && (_dRapj1<jj_truth_drap) ) ++_n;
 }

 return _n;

}

double VBSWyAnalysis :: mpi_pi(double angle){

  while (angle >= TMath::Pi()) angle -= 2*TMath::Pi();
  while (angle < -1*TMath::Pi()) angle += 2*TMath::Pi();

  return angle;

}

int VBSWyAnalysis :: get_gam_truth_type_condensed(int truth_type, int truth_origin)
{
  // 0=unknown, 1=photon, 2=hadron, 3=electron, 4=muon
 
  if (truth_type == 13 || truth_type == 14){
    return 1;
  }
  if (truth_type ==  15 && truth_origin == 9){
    return 1;
  }
  if (truth_type == 15 && truth_origin == 40){
    return 1;
  }
  if (truth_type == 16 && truth_origin == 38){
    return 1;
  }
  if (truth_type == 4 && truth_origin == 6){
    return 2;
  }
  if (truth_type == 4 && truth_origin == 23){
    return 2;    
  }
  if (truth_type == 4 && truth_origin == 24){
    return 2;
  }
  if (truth_type == 4 && truth_origin == 31){
    return 2;
  }
  if (truth_type == 16 && truth_origin == 6){
    return 2;
  }
  if (truth_type == 16 && truth_origin == 23){
    return 2;    
  }
  if (truth_type == 16 && truth_origin == 24){
    return 2;
  }
  if (truth_type == 16 && truth_origin == 31){
    return 2;
  }
  if (truth_type == 16 && truth_origin == 30){
    return 2;
  }
  if (truth_type == 17){
    return 2;
  }
  if (truth_origin == 42){
    return 2;
  }
  if (truth_origin == 26){
    return 2;
  }
  if (truth_origin == 29){
    return 2;
  }
  if (truth_origin == 33){
    return 2;
  }
  if (truth_origin == 25){
    return 2;
  }
  if (truth_origin == 27){
    return 2;
  }
  if (truth_origin == 32){
    return 2;
  }
  if (truth_type == 1){
    return 3;
  }
  if (truth_type == 2){
    return 3;
  }
  if (truth_type == 3){
    return 3;
  }
  if (truth_type == 5){
    return 4;
  }
  if (truth_type == 6){
    return 4;
  }
  if (truth_type == 7){
    return 4;
  }

  return 0;
}

bool VBSWyAnalysis :: isGlobalWeightSyst(std::string syst_name)
{

   if( (syst_name.find("EL_EFF") != std::string::npos) || (syst_name.find("JET_JvtEfficiency") != std::string::npos) || (syst_name.find("JET_fJvtEfficiency") != std::string::npos) ||
       (syst_name.find("MUON_EFF") != std::string::npos) || (syst_name.find("PH_EFF") != std::string::npos)  ||
       (syst_name.find("FT_EFF") != std::string::npos)){
      return true;
    }
    return false;

}


bool VBSWyAnalysis :: isGlobalWeightTheorySyst(std::string syst_name)
{

   if ( syst_name.find("GEN_") != std::string::npos ){
      return true;
    }
    return false;

}
