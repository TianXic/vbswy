#ifndef VBSWgamma_TreeSkeleton_H 
#define VBSWgamma_TreeSkeleton_H

#include <TTree.h>


class TreeSkeleton : public TObject
// define the structure of the tree
// connect tree leaves to local variables
// do NOT manage the tree or its memory
// IF tree* is a member variable, TObject ClassDef tries to save the tree. Crash!
{
public:
  // this is a standard algorithm constructor
  TreeSkeleton () {;}
  virtual ~TreeSkeleton() {}

  void initialize_tree( TTree* tr ); // call in EL::Algorithm::initialize()
  void initialize_syst_tree( TTree* tr ); // call in EL::Algorithm::initialize()
  void initialize_zjets_tree( TTree* tr ); // call in EL::Algorithm::initialize()
  void initialize_dijet_tree( TTree* tr ); // call in EL::Algorithm::initialize()
  void initialize_efakegam_tree( TTree* tr ); // call in EL::Algorithm::initialize()
  void initialize_leaves(); // call in the beginning of each event in EL::Algorithm::execute()
  void initialize_truth_leaves();
  /////////////////////////////////////////////////////////////
  // local variables that are connected to the tree branches //
  /////////////////////////////////////////////////////////////

  // event basic info
  unsigned int runnumber = 0; ///< Run number
  unsigned long long eventnumber = 0; ///< Event number
  unsigned int dsid = 0; // dsid of mc samples

  // weights
  double weight_all = 1;
  //double weight_xxx electron, muon, FT SF etc.
  double weight_mc = 1; // mc weight
  double weight_prw = 1; // pileup weight
  double weight_gam = 1; // photon sf
  double weight_jvt = 1; // jvt sf
  double weight_fjvt = 1; // fjvt sf
  double weight_e = 1; // electron sf
  double weight_m = 1; // muon sf
  double weight_btag60 = 1;
  double weight_btag70 = 1;
  double weight_btag77 = 1;
  double weight_btag85 = 1;
  double weight_vertex = 1; // vertex weight
  std::vector<double> weight_all_systs = {};
  std::vector<double> weight_prw_systs = {}; // pileup weight
  std::vector<double> weight_gam_systs = {}; // photon sf
  std::vector<double> weight_jvt_systs = {}; // jvt sf
  std::vector<double> weight_fjvt_systs = {}; // fjvt sf
  std::vector<double> weight_e_systs = {}; // electron sf
  std::vector<double> weight_m_systs = {}; // muon sf
  std::vector<double> trigger_sf_systs = {};
  std::vector<double> weight_btag60_systs = {};
  std::vector<double> weight_btag70_systs = {};
  std::vector<double> weight_btag77_systs = {};
  std::vector<double> weight_btag85_systs = {};
  std::vector<double> weight_vertex_systs = {}; // vertex weight
  std::vector<double> th_syst_weights = {};
  double trigger_sf = 1; //trigger sf

  //Signal MC hard event truth type & final state particles
  int Wy2jEventType = 0;
  int Wy2jEventFSPartN = -1;
  std::vector<int> fs_prt_id;
  std::vector<float> fs_prt_mass;

  // flags of passing event selections
  int pass_all = 0; // AND of all the flags
  int pass_init = 0; // all events in derivation
  int pass_trigger = 0;
  int pass_fjvt = 0;
  int pass_triggermatch_e = 0;
  int pass_triggermatch_e2 = 0;
  int pass_triggermatch_e3 = 0;
  int pass_triggermatch_mu = 0;
  int pass_triggercheck_mu50 = 0;
  int pass_triggermatch_mu2 = 0;
  int pass_triggermatch_mu3 = 0;
  int pass_primary_vertex = 0;
  int n_primary_vertex = 0;
  float mu = 0;
  int pass_dq = 0;
  int pass_duplicate = 0;
  int pass_jetclean = 0;
  int pass_onelep = 0; // W->lv
  int pass_metcut = 0; // W->lv
  int pass_onegam = 0; // one photon
  int pass_twojet = 0; // two jets
  int pass_mjj = 0; // mjj > xxx
  int pass_second_lepton_veto = 1;
  int pass_ly_Z_veto = 1;
  int pass_dphi = 0;
  int pass_dr = 0;
  int pass_dr_lep2 = 0;
  int pass_baseline_e_loosey = 0;
  int pass_baseline_e = 0;
  int pass_baseline_mu = 0;
  int pass_baseline_mu_loosey = 0;
  int pass_baseline_e_loosey_invb = 0;
  int pass_baseline_e_invb = 0;
  int pass_baseline_mu_invb = 0;
  int pass_baseline_mu_loosey_invb = 0;
  int pass_reco = 0;
  int isBlind = 0;
  int pass_z = 0;
  int pass_Ze1e2 = 0;
  int pass_Ze1e3 = 0;
  int pass_Ze2e3 = 0;
  int pass_Zm1m2 = 0;
  int pass_Zm1m3 = 0;
  int pass_Zm2m3 = 0;

  int pass_onelep_truth = 0;
  int pass_onegam_truth = 0;
  int pass_trigger_pt_truth = 0;
  int pass_ly_Z_veto_truth = 1;
  int pass_twojet_truth = 0;
  int pass_dr_truth = 0;
  int pass_dphi_truth = 0;
  int pass_baseline_e_truth = 0;
  int pass_baseline_mu_truth = 0;
  int pass_baseline_e_truth_invb = 0;
  int pass_baseline_mu_truth_invb = 0;
  int pass_truth = 0;

  ULong64_t region_bits = 0;
  ULong64_t selection_bits = 0;
  ULong64_t object_bits = 0;
  int pass_cra_y = 0;
  int pass_cra_ly = 0;
  int pass_cra_wy_BUGGED = 0;
  int pass_crb_y = 0;
  int pass_crb_ly = 0;
  int pass_crb_wy_BUGGED = 0;
  int pass_crc_y = 0;
  int pass_crc_ly = 0;
  int pass_crc_wy_BUGGED = 0;
  int pass_sr_y = 0;
  int pass_sr_ly = 0;
  int pass_sr_wy_BUGGED = 0;
  int pass_cra_y_truth = 0;
  int pass_cra_ly_truth = 0;
  int pass_cra_wy_truth_BUGGED = 0;
  int pass_crb_y_truth = 0;
  int pass_crb_ly_truth = 0;
  int pass_crb_wy_truth_BUGGED = 0;
  int pass_crc_y_truth = 0;
  int pass_crc_ly_truth = 0;
  int pass_crc_wy_truth_BUGGED = 0;
  int pass_sr_y_truth = 0;
  int pass_sr_ly_truth = 0;
  int pass_sr_wy_truth_BUGGED = 0;

  float rho_truth_central = 0;
  float rho_truth_forward = 0;
  float n_bjets_truth = 0;
  float j0gam_truth_dr = 0;
  float j1gam_truth_dr = 0;
  float j0lep_truth_dr = 0;
  float j1lep_truth_dr = 0;
  float j0met_truth_dphi = 0;
  float j1met_truth_dphi = 0;
  float lepgam_truth_dr = 0;

  // event type
  int is_Wenu = 0; // is this event W->enu
  int is_Wenu_truth = 0; // event W->enu
  int is_Wmunu = 0; // is this event W->munu
  int is_Wmunu_truth = 0; // event W->munu 

  // variables
  float pv_z = 0;

  int lep_n = 0;
  int lep_n_truth = 0;
  float lep_pt = 0;
  float lep_truth_pt = 0;
  float lep_truth_eta = 0;
  float lep_truth_e = 0;
  float lep_truth_m = 0;
  float lep_truth_xi = 0;
  float lep_eta = 0;
  float lep_phi = 0;
  float lep_rap = 0;
  float lep_truth_phi = 0;
  float lep_truth_rap = 0;
  float lep_e = 0;
  float lep_m = 0;
  float lep_charge = 0;
  float lep_truth_charge = 0;
  int lep_truth_type = -1;
  int lep_truth_origin = -1;
  bool lep_truth = 0;
  float lep2_pt = 0;
  float lep2_eta = 0;
  float lep2_phi = 0;
  float lep2_e = 0;
  float lep2_m = 0;
  float lep2_charge = 0;
  bool lep2_same_flav = 0;

  int e_n = 0;
  int e_n_truth = 0;
  float e_pt = 0;
  float e_eta = 0;
  float e_phi = 0;
  float e_e = 0;
  float e_charge = 0;
  float e2_pt = 0;
  float e2_eta = 0;
  float e2_phi = 0;
  float e2_e = 0;
  float e2_charge = 0;
  float e3_pt = 0;
  float e3_eta = 0;
  float e3_phi = 0;
  float e3_e = 0;
  float e3_charge = 0;
  float Ze1e2mass = 0;
  float Ze1e3mass = 0;
  float Ze2e3mass = 0;
  int mu_n = 0;
  int mu_n_truth = 0;
  float mu_pt = 0;
  float mu_eta = 0;
  float mu_phi = 0;
  float mu_e = 0;
  float mu_charge = 0;
  float mu2_pt = 0;
  float mu2_eta = 0;
  float mu2_phi = 0;
  float mu2_e = 0;
  float mu2_charge = 0;
  float mu3_pt = 0;
  float mu3_eta = 0;
  float mu3_phi = 0;
  float mu3_e = 0;
  float mu3_charge = 0;
  float Zm1m2mass = 0.;
  float Zm1m3mass = 0.;
  float Zm2m3mass = 0.;

  float e_truth_pt = 0;
  float e_truth_eta = 0;
  float e_truth_phi = 0;
  float e_truth_e = 0;
  float e_truth_charge = 0;
  float e2_truth_pt = 0;
  float e2_truth_eta = 0;
  float e2_truth_phi = 0;
  float e2_truth_e = 0;
  float e2_truth_charge = 0;
  float mu_truth_pt = 0;
  float mu_truth_eta = 0;
  float mu_truth_phi = 0;
  float mu_truth_e = 0;
  float mu_truth_charge = 0;
  float nu_truth_pt = 0;
  float nu_truth_eta = 0;
  float nu_truth_phi = 0;
  float nu_truth_e = 0;
  float lepnu_truth_m = 0;
  float mu2_truth_pt = 0;
  float mu2_truth_eta = 0;
  float mu2_truth_phi = 0;
  float mu2_truth_e = 0;
  float mu2_truth_charge = 0;
  float j0_truth_pt = 0;
  float j0_truth_rap = 0;
  float j0_truth_eta = 0;
  float j0_truth_phi = 0;
  float j0_truth_e = 0;
  float j1_truth_pt = 0;
  float j1_truth_rap = 0;
  float j1_truth_eta = 0;
  float j1_truth_phi = 0;
  float j1_truth_e = 0;
  float jj_truth_m = 0;
  float jj_truth_drap = 0;
  float jj_truth_pt = 0;
  float jj_truth_deta = 0;
  float jj_truth_dphi = 0;
  float jj_truth_dphi_signed = 0;
  float lepgam_truth_dphi_signed = 0;
  float jj_truth_dr = 0;
  float truth_ngapjets = 0;
  float truth_dPhi_Wy_jj_BUGGED = 0;
  float truth_dR_Wy_jj_BUGGED = 0;
  float truth_dR_Wy_BUGGED = 0;
  float truth_dPhi_ly_jj = 0;
  float truth_dR_ly_jj = 0;
  float truth_dR_ly = 0;

  float met_x = 0;
  float met_y = 0;
  float met_phi = 0;
  float met = 0;
  float met_eta = 0;
  float met_truth = 0;
  float met_x_truth = 0;
  float met_y_truth = 0;
  float met_truth_phi = 0;

  float w_pt_BUGGED = 0;
  float w_eta_BUGGED = 0;
  float w_phi_BUGGED = 0;
  float w_e_BUGGED = 0;
  float w_m_BUGGED = 0;
  float w_mt = 0;
  float w_xi_BUGGED = 0;
  float w2_pt_BUGGED = 0;
  float w2_eta_BUGGED = 0;
  float w2_phi_BUGGED = 0;
  float w2_e_BUGGED = 0;
  float w2_m_BUGGED = 0;
  float w2_mt = 0;
  float w2_xi_BUGGED = 0;
  float w_from_MET_truth_pt_BUGGED = 0;
  float w_from_MET_truth_eta_BUGGED = 0;
  float w_truth_mT = 0;
  float w_from_MET_truth_rap_BUGGED = 0;
  float w_from_MET_truth_E_BUGGED = 0;
  float w_from_MET_truth_phi_BUGGED = 0;
  float w_from_MET_truth_xi_BUGGED = 0;

  float wy_phi_BUGGED = 0;
  float wy_rap_BUGGED = 0;
  float wy_m_BUGGED = 0;
  float wy_pt_BUGGED = 0;
  float wy_xi_BUGGED =0;
  float ll_phi = 0;
  float ll_rap = 0;
  float ll_m = 0;
  float ll_pt = 0;
  float ll_xi =0;
  float wy_from_MET_truth_m_BUGGED = 0;
  float wy_from_MET_truth_pt_BUGGED = 0;
  float wy_from_MET_truth_eta_BUGGED = 0;
  float wy_from_MET_truth_rap_BUGGED = 0;
  float wy_from_MET_truth_E_BUGGED = 0;
  float wy_from_MET_truth_phi_BUGGED = 0;
  float wy_from_MET_truth_xi_BUGGED = 0;

  float ly_xi = 0;
  float ly_rap = 0;
  float ly_phi = 0;
  float ly_m = 0;
  float ly_pt = 0;
  float ly_eta = 0;
  float ly_e = 0;
  float ly_truth_xi = 0;
  float ly_truth_phi = 0;
  float ly_truth_rap = 0;
  float ly_truth_pt = 0;
  float ly_truth_m = 0;
  float ly_truth_eta = 0;
  float ly_truth_e = 0;

  int gam_n = 0;
  float gam_iso = 0;
  float gam_pt = 0;
  float gam_eta = 0;
  float gam_phi = 0;
  float gam_rap = 0;
  float gam_e = 0;
  float gam_xi = 0;
  float lep_xi = 0;
  float lep2_xi = 0;
  int gam_truth_type = -1;
  int gam_truth_origin = -1;
  int gam_truth_type_condensed = 0;
  float gam_topoETcone20 = 0;
  float gam_topoETcone40 = 0;
  float gam_topoETcone40_SC = 0;
  float gam_pTcone20 = 0;
  float gam_truth_topoETcone20 = 0;
  float gam_truth_topoETcone40 = 0;
  float gam_truth_pTcone20 = 0;
  int gam_convtype = 0;
  bool gam_isLoosePrime2 = 0;
  bool gam_isLoosePrime3 = 0;
  bool gam_idLoose = 0; 
  bool gam_isLoosePrime4a = 0;
  bool gam_isLoosePrime5 = 0;
  bool gam_idTight = 0;
  bool gam_isoTight = 0;
  bool gam_isoLoose = 0;
  float gam_convtrk1nSCThits = 0;
  float gam_convtrk2nSCThits = 0;
  float gam_convtrk1nPixhits = 0;
  float gam_convtrk2nPixhits = 0;
  float gam_convR = 0;
  float gam_convz = 0;
  float gam_truthconvR = 0;
  float gam_pointz = 0;
  float gam_pointdz = 0;
  float gam_truth_pt = 0;
  float gam_truth_eta = 0;
  float gam_truth_phi = 0;
  float gam_truth_rap = 0;
  float gam_truth_e = 0;
  float gam_truth_xi = 0;


  float gam2_pt = 0;
  float gam2_eta = 0;
  float gam2_phi = 0;
  float gam2_e = 0;
  float gam2_xi = 0;
  int gam2_truth_type = -1;
  int gam2_truth_origin = -1;
  int gam2_truth_type_condensed = 0;
  int gam2_bc = -1;
  float gam2_topoETcone20 = 0;
  float gam2_topoETcone40 = 0;
  float gam2_pTcone20 = 0;
  int gam2_convtype = 0;
  bool gam2_isLoosePrime2 = 0;
  bool gam2_isLoosePrime3 = 0;
  bool gam2_idLoose = 0; 
  bool gam2_isLoosePrime4a = 0;
  bool gam2_isLoosePrime5 = 0;
  bool gam2_idTight = 0;
  bool gam2_isoTight = 0;
  bool gam2_isoLoose = 0;
  float gam2_convtrk1nSCThits = 0;
  float gam2_convtrk2nSCThits = 0;
  float gam2_convtrk1nPixhits = 0;
  float gam2_convtrk2nPixhits = 0;
  float gam2_convR = 0;
  float gam2_convz = 0;
  float gam2_truthconvR = 0;
  float gam2_pointz = 0;
  float gam2_pointdz = 0;
  float gam2_truth_pt = 0;
  float gam2_truth_eta = 0;
  float gam2_truth_phi = 0;
  float gam2_truth_e = 0;


  bool pass_vy_OR = 1;


  float e_topoetcone20 = -9999.9;
  float e_pTcone20 = -9999.9;
  float e_pTvarcone30 = -9999.9;
  float e_pTcone20_pt1000 = -9999.9;
  float e_pTcone20_pt500 = -9999.9;
  float e_pTvarcone30_pt1000 = -9999.9;
  float e_pTvarcone30_pt500 = -9999.9;
  float e_neflowisol20 = -9999.9;
  float e_idLoose = 0;
  float e_idMedium = 0;
  float e_idTight = 0;
  float e_isoLooseVarRad = 0;
  float e_isoTightVarRad = 0;
  
  float e_d0sig = -999.0;
  float e_z0 = -999.0;
  float e2_d0sig = -999.0;
  float e2_z0 = -999.0;
  float e2_idLoose = 0;
  float e2_idMedium = 0;
  float e2_idTight = 0;
  float e2_isoLooseVarRad = 0;
  float e2_isoTightVarRad = 0;
  float e3_d0sig = -999.0;
  float e3_z0 = -999.0;
  float e3_idLoose = 0;
  float e3_idMedium = 0;
  float e3_idTight = 0;
  float e3_isoLooseVarRad = 0;
  float e3_isoTightVarRad = 0;
  int e_truth_type = -1;
  int e_truth_origin = -1;
  int e2_truth_type = -1;
  int e2_truth_origin = -1;
  int e3_truth_type = -1;
  int e3_truth_origin = -1;
  int lep2_truth_type = -1;
  int lep2_truth_origin = -1;
  int e_bc = -1;
  bool e_passIP = 0;
  bool e2_passIP = 0;
  bool e3_passIP = 0;
  float mu_topoetcone20 = -9999.9;
  float mu_pTcone20 = -9999.9;
  float mu_pTvarcone30 = -9999.9;
  float mu_pTcone20_pt1000 = -9999.9;
  float mu_pTcone20_pt500 = -9999.9;
  float mu_pTvarcone30_pt1000 = -9999.9;
  float mu_pTvarcone30_pt500 = -9999.9;
  float mu_neflowisol20 = -9999.9;
  bool mu_idLoose = 0;
  bool mu_idMedium = 0; 
  bool mu_idTight = 0; 
  bool mu_isoPflowLoose_VarRad = 0; 
  bool mu_isoPflowTight_VarRad = 0; 
  bool mu2_idLoose = 0;
  bool mu2_idMedium = 0; 
  bool mu2_idTight = 0; 
  bool mu2_isoPflowLoose_VarRad = 0; 
  bool mu2_isoPflowTight_VarRad = 0; 
  bool mu3_idLoose = 0;
  bool mu3_idMedium = 0; 
  bool mu3_idTight = 0; 
  bool mu3_isoPflowLoose_VarRad = 0; 
  bool mu3_isoPflowTight_VarRad = 0; 
  bool mu_passIP = 0;
  bool mu2_passIP = 0;
  bool mu3_passIP = 0;
  float mu_d0sig = -999.0;
  float mu_z0 = -999.0;
  float mu2_d0sig = -999.0;
  float mu2_z0 = -999.0;
  float mu3_d0sig = -999.0;
  float mu3_z0 = -999.0;
  int mu_truth_type = -1;
  int mu_truth_origin = -1;
  int mu2_truth_type = -1;
  int mu2_truth_origin = -1;
  int mu3_truth_type = -1;
  int mu3_truth_origin = -1;
  int mu_bc = -1;

  int j_n = 0;
  float j0_pt = 0;
  float j0_eta = 0;
  float j0_phi = 0;
  float j0_rap = 0;
  float j0_e = 0;
  bool j0_JVT = 0;
  bool j0_FJVT = 0;
  int n_bjets = 0;
  int n_bjets_60 = 0;
  int n_bjets_70 = 0;
  int n_bjets_77 = 0;
  int n_bjets_85 = 0;
  int n_bjets_continuous = 0;
  int n_gapjets = 0;

  float j1_pt = 0;
  float j1_eta = 0;
  float j1_phi = 0;
  float j1_rap = 0;
  float j1_e = 0;
  bool j1_JVT = 0;
  bool j1_FJVT = 0;

  float jj_pt = 0;
  float jj_eta = 0;
  float jj_phi = 0;
  float jj_rap = 0;
  float jj_e = 0;

  float jj_m = 0;
  float jj_deta = 0;
  float jj_dphi = 0;
  float jj_dphi_signed = 0;
  float lepgam_dphi_signed = 0;
  float jj_drap = 0;
  float jj_dr = 0;

  float j0met_dphi = 0;
  float j1met_dphi = 0;
  float j0gam_dr = 0;
  float j0gam_dr_min = 0.; //Initialized to 10 because determined using < 
  float j1gam_dr = 0;
  float j1gam_dr_min = 0.;
  float j0lep_dphi = 0;
  float j1lep_dphi = 0;
  float j0lep_dr = 0;
  float j1lep_dr = 0;
  float j0lep_dr2 = 0;
  float j1lep_dr2 = 0;
  float lepgam_dr = 0;

  float j0lep2_dr = 0;
  float j1lep2_dr = 0;
  float leplep2_dr = 0;

  float dPhi_Wy_jj_BUGGED = 0;
  float dR_Wy_jj_BUGGED = 0;
  float dR_Wy_BUGGED = 0;
  float dPhi_ly_jj = 0;
  float dR_ly_jj = 0;
  float dR_ly = 0;

  float dPhi_ll_jj = 0;
  float dR_ll_jj = 0;
  float dR_ll = 0;

  float nn_score = 0;
  float nn_score_ll2 = 0;
  float nn_score_l2l= 0;
  float nn_truth_score = 0;

  std::vector<float> j_pt;
  std::vector<float> j_eta;
  std::vector<float> j_phi;
  std::vector<float> j_e;

private:

  // in order to distribute the algo to workers
  ClassDef(TreeSkeleton, 1);

};

#endif
