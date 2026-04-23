#ifndef VBSWgamma_VBSWyAnalysis_H
#define VBSWgamma_VBSWyAnalysis_H

#include <HGamAnalysisFramework/HgammaAnalysis.h>
#include <HGamAnalysisFramework/HGamVariables.h> // for leptonic W reconstruction
#include <VBSWgamma/TreeSkeleton.h>
#include <VBSWgamma/CutflowTool.h>
#include <VBSWgamma/Wy2jEventClassifier.h>
//#include <VBSWgamma/VBSWgammaTool.h>
#include <TLorentzVector.h>
#include <TMinuit.h>
#include <vector>
#include <xAODBase/IParticle.h>
#include <AsgTools/AnaToolHandle.h>
#include <AsgTools/ToolHandle.h>
#include <AsgTools/IAsgTool.h>
#include <AsgTools/MessageCheck.h>
#include <AssociationUtils/OverlapRemovalInit.h>
#include <AssociationUtils/OverlapRemovalDefs.h>
#include <lwtnn/LightweightGraph.hh>
#include <lwtnn/parse_json.hh>

#include <algorithm>


class VBSWyAnalysis : public HgammaAnalysis, public TreeSkeleton, public CutflowTool
{
private:
  // Configuration, and any other types of variables go here.
  //float m_cutValue;
  //TTree *m_myTree;
  //TH1 *m_myHist;


  TTree* thetree = nullptr;
  TTree* DAOD_tree = nullptr;
  TTree* zjets_tree = nullptr;
  TTree* dijet_tree = nullptr;
  TTree* efakegam_tree = nullptr;
  TH1F* ffcutflow = nullptr;
  TH1F* ffcutflow_weight = nullptr;
  TH1F* djcutflow = nullptr;
  TH1F* djcutflow_weight = nullptr;
  TH1F* truthcutflow = nullptr;
  TH1F* efgcutflow = nullptr;
  TH1F* efgcutflow_weight = nullptr;
  std::vector<TTree*> systtrees = {};

  bool DoZjetsTree;
  bool DoDijetTree;
  bool DoTruthCutflow;
  bool isTruth1;
  bool DoEfakegamTree;

  Wy2jEventClassifier* m_Wy2jEventClassifier; //!
  TString m_truthEventContName;
  TString m_mcSampleName;

  const std::string or_outputLabel = "overlaps";
  const bool or_outputPassValue = false;
  ORUtils::ToolBox or_toolbox; //! hide variable from CLING
  StatusCode loadORTool();

  std::unique_ptr<lwt::LightweightGraph> even_nn;
  std::unique_ptr<lwt::LightweightGraph> odd_nn; 

public:
  // this is a standard algorithm constructor
  VBSWyAnalysis () {}
  VBSWyAnalysis (const char *name);
  virtual ~VBSWyAnalysis() {}


  // from HgammaAnalysis
  virtual EL::StatusCode execute () ;
  virtual EL::StatusCode execute_tree (int i, const CP::SystematicSet sys);
  virtual EL::StatusCode initialize () ;
  virtual EL::StatusCode finalize () ;
  virtual EL::StatusCode fileExecute();
  //virtual EL::StatusCode histFinalize () ;
  //virtual EL::StatusCode postExecute () ;
  virtual EL::StatusCode createOutput () ;

  //
  bool isWev = false; // determined by finding in data/MC electron or muon
  bool isWmv = false; // determined by finding in data/MC electron or muon

  double luminosity = 1;
  double xsection = 1;
  double sum_of_weights = 0;
  double geneff = 1;
  double kfactor = 1;
  double xsbrfiltereff = 1;
  double dsid = 0;
  std::vector<std::string> th_weightnames = {};
  std::vector<std::string> tree_syst_weightnames = {};
  std::vector<std::string> global_syst_weightnames = {};

  // tools
  //VBSWgammaTool::descending_pt_class descending_pt;
  //VBSWgammaTool mytool;
  int get_ngapjet( std::vector<TLorentzVector> & jlist );
  int get_truth_ngapjet( std::vector<TLorentzVector> & jlist );
  double mpi_pi(double angle);
  int get_gam_truth_type_condensed(int truth_type, int truth_origin);
  bool isGlobalWeightSyst(std::string syst_name);
  bool isGlobalWeightTheorySyst(std::string syst_name);

  static bool order_pT ( const xAOD::IParticle* p1, const xAOD::IParticle* p2 ){
    return (p1->pt() > p2->pt());
  }

    // https://gitlab.cern.ch/atlas/athena/blob/21.2/PhysicsAnalysis/AnalysisCommon/AssociationUtils/
  template<class T> void or_clean( T* container, const std::string outputLabel, const bool outputPassValue ){
    if( container == nullptr ) return;
    const ort::outputAccessor_t or_accessor(outputLabel);
    for( auto it = container->begin(); it != container->end(); ){
      if( or_accessor(*(*it)) != outputPassValue ) container->erase(it);
      else ++it;
      }
  }

  //enum for control regions
  enum Region {
    baseline_e = long(1) << 0,
    baseline_mu = long(1) << 1,
    sr_y = long(1) << 2, 
    sr_ly = long(1) << 3, 
    sr_wy_BUGGED = long(1) << 4, 
    cra_y = long(1) << 5,
    cra_ly = long(1) << 6, 
    cra_wy_BUGGED = long(1) << 7,
    crb_y = long(1) << 8,
    crb_ly = long(1) << 9,
    crb_wy_BUGGED = long(1) << 10,
    crc_y = long(1) << 11,
    crc_ly = long(1) << 12,
    crc_wy_BUGGED = long(1) << 13,
    sr_y_truth = long(1) << 14, 
    sr_ly_truth = long(1) << 15, 
    sr_wy_truth_BUGGED = long(1) << 16, 
    cra_y_truth = long(1) << 17,
    cra_ly_truth = long(1) << 18, 
    cra_wy_truth_BUGGED = long(1) << 19,
    crb_y_truth = long(1) << 20,
    crb_ly_truth = long(1) << 21,
    crb_wy_truth_BUGGED = long(1) << 22,
    crc_y_truth = long(1) << 23,
    crc_ly_truth = long(1) << 24,
    crc_wy_truth_BUGGED = long(1) << 25,
    baseline_e_loosey = long(1) << 26,
    baseline_mu_loosey = long(1) << 27,
    loosey_lp2 = long(1) << 28,
    loosey_lp3 = long(1) << 29,
    loosey_lp4 = long(1) << 30,
    loosey_lp5 = long(1) << 31,
    loosey_idtight = long(1) << 32,
    reco = long(1) << 33,
    truth = long(1) << 34,
    baseline_e_truth = long(1) << 35,
    baseline_mu_truth = long(1) << 36,
    baseline_e_invb = long(1) << 37,
    baseline_mu_invb = long(1) << 38,
    baseline_e_loosey_invb = long(1) << 39,
    baseline_mu_loosey_invb = long(1) << 40,
    baseline_e_truth_invb = long(1) << 41,
    baseline_mu_truth_invb = long(1) << 42,
  };

  enum EventSelections {
    all = long(1) << 0,
    fjvt = long(1) << 1,
    init = long(1) << 2,
    trigger = long(1) << 3,
    primary_vertex = long(1) << 4,
    dq = long(1) << 5,
    duplicate = long(1) << 6,
    jetclean = long(1) << 7,
    onelep = long(1) << 8,
    metcut = long(1) << 9,
    onegam = long(1) << 10,
    twojet = long(1) << 11,
    mjj = long(1) << 12,
    second_lepton_veto = long(1) << 13,
    ly_Z_veto = long(1) << 14,
    dphi = long(1) << 15,
    dr = long(1) << 16,
    onelep_truth = long(1) << 17,
    onegam_truth = long(1) << 18,
    trigger_pt_truth = long(1) << 19,
    ly_Z_veto_truth = long(1) << 20,
    twojet_truth = long(1) << 21,
    dphi_truth = long(1) << 22,
    dr_truth = long(1) << 23,
    vy_OR = long(1) << 24,
    Wenu = long(1) << 25,
    Wmunu = long(1) << 26,
    Wenu_truth = long(1) << 27,
    Wmunu_truth = long(1) << 28,
  };

  enum ObjectSelections {
    triggermatch_e = long(1) << 1,
    triggermatch_e2 = long(1) << 2,
    triggermatch_e3 = long(1) << 3,
    triggermatch_mu = long(1) << 4,
    triggermatch_mu2 = long(1) << 5,
    triggermatch_mu3 = long(1) << 6,
    bm_e_passIP = long(1) << 7,
    bm_e2_passIP = long(1) << 8,
    bm_e3_passIP = long(1) << 9,
    bm_mu_passIP = long(1) << 10,
    bm_mu2_passIP = long(1) << 11,
    bm_mu3_passIP = long(1) << 12,
    bm_gam_idLoose = long(1) << 13,
    bm_gam_idTight = long(1) << 14,
    bm_gam_isoTight = long(1) << 15,
    bm_gam_isoLoose = long(1) << 16,
    bm_gam_isLoosePrime2 = long(1) << 17,
    bm_gam_isLoosePrime3 = long(1) << 18,
    bm_gam_isLoosePrime4a = long(1) << 19,
    bm_gam_isLoosePrime5 = long(1) << 20,
    bm_mu_idLoose = long(1) << 21,
    bm_mu_idMedium = long(1) << 22,
    bm_mu_idTight = long(1) << 23,
    bm_mu_isoPflowLoose_VarRad = long(1) << 24,
    bm_mu_isoPflowTight_VarRad = long(1) << 25,
    bm_mu2_idLoose = long(1) << 26,
    bm_mu2_idMedium = long(1) << 27,
    bm_mu2_idTight = long(1) << 28,
    bm_mu2_isoPflowLoose_VarRad = long(1) << 29,
    bm_mu2_isoPflowTight_VarRad = long(1) << 30,
    bm_mu3_idLoose = long(1) << 31,
    bm_mu3_idMedium = long(1) << 32,
    bm_mu3_idTight = long(1) << 33,
    bm_mu3_isoPflowLoose_VarRad = long(1) << 34,
    bm_mu3_isoPflowTight_VarRad = long(1) << 35,
    bm_e_idLoose = long(1) << 35,
    bm_e_idMedium = long(1) << 36,
    bm_e_idTight = long(1) << 37,
    bm_e_isoLooseVarRad = long(1) << 38,
    bm_e_isoTightVarRad = long(1) << 39,
    bm_e2_idLoose = long(1) << 40,
    bm_e2_idMedium = long(1) << 41,
    bm_e2_idTight = long(1) << 42,
    bm_e2_isoLooseVarRad = long(1) << 43,
    bm_e2_isoTightVarRad = long(1) << 44,
    bm_e3_idLoose = long(1) << 45,
    bm_e3_idMedium = long(1) << 46,
    bm_e3_idTight = long(1) << 47,
    bm_e3_isoLooseVarRad = long(1) << 47,
    bm_e3_isoTightVarRad = long(1) << 48,
  };
  // in order to distribute the algo to workers
  ClassDef(VBSWyAnalysis, 1);
};

#endif
