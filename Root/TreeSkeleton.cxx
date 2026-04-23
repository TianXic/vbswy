#include <AsgTools/MessageCheck.h>
#include <VBSWgamma/TreeSkeleton.h>

// in order to distribute the algo to workers
// avoid using it with prive namespace
ClassImp(TreeSkeleton)


void TreeSkeleton :: initialize_tree( TTree* tr ){

  // connect to the external tree
  TTree* thetree = tr;

  // connect local variables to branches

  // event basic info
  thetree->Branch("runnumber", &runnumber);
  thetree->Branch("eventnumber", &eventnumber);
  //thetree->Branch("dsid", &dsid);

  // weights
  thetree->Branch("weight_all", &weight_all);
  //double weight_xxx electron muon FT SF etc.
  thetree->Branch("weight_mc", &weight_mc);
  thetree->Branch("weight_prw", &weight_prw);
  thetree->Branch("weight_gam", &weight_gam);
  thetree->Branch("weight_jvt", &weight_jvt);
  thetree->Branch("weight_fjvt", &weight_fjvt);
  thetree->Branch("weight_e", &weight_e);
  thetree->Branch("weight_m", &weight_m);
  thetree->Branch("weight_btag60", &weight_btag60);
  thetree->Branch("weight_btag70", &weight_btag70);
  thetree->Branch("weight_btag77", &weight_btag77);
  thetree->Branch("weight_btag85", &weight_btag85);
  thetree->Branch("weight_vertex",&weight_vertex);
  thetree->Branch("weight_all_systs", &weight_all_systs);
  //double weight_xxx electron muon FT SF etc.
  thetree->Branch("weight_prw_systs", &weight_prw_systs);
  thetree->Branch("weight_gam_systs", &weight_gam_systs);
  thetree->Branch("weight_jvt_systs", &weight_jvt_systs);
  thetree->Branch("weight_fjvt_systs", &weight_fjvt_systs);
  thetree->Branch("weight_e_systs", &weight_e_systs);
  thetree->Branch("weight_m_systs", &weight_m_systs);
  thetree->Branch("trigger_sf_systs", &trigger_sf_systs);
  thetree->Branch("weight_btag60_systs", &weight_btag60_systs);
  thetree->Branch("weight_btag70_systs", &weight_btag70_systs);
  thetree->Branch("weight_btag77_systs", &weight_btag77_systs);
  thetree->Branch("weight_btag85_systs", &weight_btag85_systs);
  thetree->Branch("weight_vertex_systs",&weight_vertex_systs);
  thetree->Branch("th_syst_weights",&th_syst_weights);
  thetree->Branch("trigger_sf", &trigger_sf);

  thetree->Branch("Wy2jEventType",    &Wy2jEventType);
  thetree->Branch("Wy2jEventFSPartN", &Wy2jEventFSPartN);
  thetree->Branch("fs_prt_id",        &fs_prt_id);
  thetree->Branch("fs_prt_mass",      &fs_prt_mass);

  // flag of pass event selections
  thetree->Branch("n_primary_vertex", &n_primary_vertex);
  thetree->Branch("mu", &mu);
  thetree->Branch("region_bits", &region_bits);
  thetree->Branch("object_bits", &object_bits);
  thetree->Branch("selection_bits", &selection_bits);
  thetree->Branch("isBlind",&isBlind);

  thetree->Branch("rho_truth_central", &rho_truth_central);
  thetree->Branch("rho_truth_forward", &rho_truth_forward);
  thetree->Branch("n_bjets_truth", &n_bjets_truth);
  thetree->Branch("j0gam_truth_dr", &j0gam_truth_dr);
  thetree->Branch("j1gam_truth_dr", &j1gam_truth_dr);
  thetree->Branch("j0lep_truth_dr", &j0lep_truth_dr);
  thetree->Branch("j1lep_truth_dr", &j1lep_truth_dr);
  thetree->Branch("j0met_truth_dphi", &j0met_truth_dphi);
  thetree->Branch("j1met_truth_dphi", &j1met_truth_dphi);
  thetree->Branch("lepgam_truth_dphi_signed", &lepgam_truth_dphi_signed);
  thetree->Branch("lepgam_truth_dr", &lepgam_truth_dr);


  // variables
  thetree->Branch("pv_z", &pv_z);

  thetree->Branch("lep_n", &lep_n);
  thetree->Branch("lep_n_truth", &lep_n_truth);
  thetree->Branch("lep_truth_pt", &lep_truth_pt);
  thetree->Branch("lep_truth_eta", &lep_truth_eta);
  thetree->Branch("lep_truth_e", &lep_truth_e);
  thetree->Branch("lep_truth_m", &lep_truth_m);
  thetree->Branch("lep_pt", &lep_pt);
  thetree->Branch("lep_eta", &lep_eta);
  thetree->Branch("lep_phi", &lep_phi);
  thetree->Branch("lep_rap", &lep_rap);
  thetree->Branch("lep_truth_phi", &lep_truth_phi);
  thetree->Branch("lep_truth_rap", &lep_truth_rap);
  thetree->Branch("lep_truth_xi", &lep_truth_xi);
  thetree->Branch("lep_e", &lep_e);
  thetree->Branch("lep_m", &lep_m);
  thetree->Branch("lep_xi", &lep_xi);
  thetree->Branch("lep_truth_type", &lep_truth_type);
  thetree->Branch("lep_truth_origin", &lep_truth_origin);
  thetree->Branch("lep_truth_charge", &lep_truth_charge);
  thetree->Branch("lep_charge", &lep_charge);
  thetree->Branch("lep_truth", &lep_truth);

  thetree->Branch("lep2_pt", &lep2_pt);
  thetree->Branch("lep2_eta", &lep2_eta);
  thetree->Branch("lep2_phi", &lep2_phi);
  thetree->Branch("lep2_e", &lep2_e);
  thetree->Branch("lep2_m", &lep2_m);
  thetree->Branch("lep2_charge", &lep2_charge);
  thetree->Branch("lep2_same_flav", &lep2_same_flav);

  thetree->Branch("e_n", &e_n);
  thetree->Branch("e_pt", &e_pt);
  thetree->Branch("e_eta", &e_eta);
  thetree->Branch("e_phi", &e_phi);
  thetree->Branch("e_e", &e_e);
  thetree->Branch("e_charge", &e_charge);
  thetree->Branch("e2_pt", &e2_pt);
  thetree->Branch("e2_eta", &e2_eta);
  thetree->Branch("e2_phi", &e2_phi);
  thetree->Branch("e2_e", &e2_e);
  thetree->Branch("e2_charge", &e2_charge);
  thetree->Branch("e_truth_pt", &e_truth_pt);
  thetree->Branch("e_truth_eta", &e_truth_eta);
  thetree->Branch("e_truth_phi", &e_truth_phi);
  thetree->Branch("e_truth_e", &e_truth_e);
  thetree->Branch("e_truth_charge", &e_truth_charge);
  thetree->Branch("e2_truth_pt", &e2_truth_pt);
  thetree->Branch("e2_truth_eta", &e2_truth_eta);
  thetree->Branch("e2_truth_phi", &e2_truth_phi);
  thetree->Branch("e2_truth_e", &e2_truth_e);
  thetree->Branch("e2_truth_charge", &e2_truth_charge);
  thetree->Branch("mu_n", &mu_n);
  thetree->Branch("mu_pt", &mu_pt);
  thetree->Branch("mu_eta", &mu_eta);
  thetree->Branch("mu_phi", &mu_phi);
  thetree->Branch("mu_e", &mu_e);
  thetree->Branch("mu_charge", &mu_charge);
  thetree->Branch("mu2_pt", &mu2_pt);
  thetree->Branch("mu2_eta", &mu2_eta);
  thetree->Branch("mu2_phi", &mu2_phi);
  thetree->Branch("mu2_e", &mu2_e);
  thetree->Branch("mu2_charge", &mu2_charge);
  thetree->Branch("mu_truth_pt", &mu_truth_pt);
  thetree->Branch("mu_truth_eta", &mu_truth_eta);
  thetree->Branch("mu_truth_phi", &mu_truth_phi);
  thetree->Branch("mu_truth_e", &mu_truth_e);
  thetree->Branch("mu_truth_charge", &mu_truth_charge);
  thetree->Branch("nu_truth_pt", &nu_truth_pt);
  thetree->Branch("nu_truth_eta", &nu_truth_eta);
  thetree->Branch("nu_truth_phi", &nu_truth_phi);
  thetree->Branch("nu_truth_e", &nu_truth_e);
  thetree->Branch("lepnu_truth_m", &nu_truth_e);
  thetree->Branch("mu2_truth_pt", &mu2_truth_pt);
  thetree->Branch("mu2_truth_eta", &mu2_truth_eta);
  thetree->Branch("mu2_truth_phi", &mu2_truth_phi);
  thetree->Branch("mu2_truth_e", &mu2_truth_e);
  thetree->Branch("mu2_truth_charge", &mu2_truth_charge);
  thetree->Branch("j0_truth_pt", &j0_truth_pt);
  thetree->Branch("j0_truth_rap", &j0_truth_rap);
  thetree->Branch("j0_truth_eta", &j0_truth_eta);
  thetree->Branch("j0_truth_phi", &j0_truth_phi);
  thetree->Branch("j0_truth_e", &j0_truth_e);
  thetree->Branch("j1_truth_pt", &j1_truth_pt);
  thetree->Branch("j1_truth_rap", &j1_truth_rap);
  thetree->Branch("j1_truth_eta", &j1_truth_eta);
  thetree->Branch("j1_truth_phi", &j1_truth_phi);
  thetree->Branch("j1_truth_e", &j1_truth_e);
  thetree->Branch("jj_truth_m", &jj_truth_m);
  thetree->Branch("jj_truth_pt", &jj_truth_pt);
  thetree->Branch("jj_truth_drap", &jj_truth_drap);
  thetree->Branch("jj_truth_deta", &jj_truth_deta);
  thetree->Branch("jj_truth_dphi", &jj_truth_dphi);
  thetree->Branch("jj_truth_dphi_signed", &jj_truth_dphi_signed);
  thetree->Branch("jj_truth_dr", &jj_truth_dr);
  thetree->Branch("truth_ngapjets", &truth_ngapjets);
  thetree->Branch("truth_dPhi_Wy_jj_BUGGED", &truth_dPhi_Wy_jj_BUGGED);
  thetree->Branch("truth_dR_Wy_jj_BUGGED", &truth_dR_Wy_jj_BUGGED);
  thetree->Branch("truth_dR_Wy_BUGGED", &truth_dR_Wy_BUGGED);
  thetree->Branch("truth_dPhi_ly_jj", &truth_dPhi_ly_jj);
  thetree->Branch("truth_dR_ly_jj", &truth_dR_ly_jj);
  thetree->Branch("truth_dR_ly", &truth_dR_ly);

  thetree->Branch("e_truth_type", &e_truth_type);
  thetree->Branch("e_truth_origin", &e_truth_origin);
  thetree->Branch("e_bc",&e_bc);
  thetree->Branch("lep2_truth_type", &lep2_truth_type);
  thetree->Branch("lep2_truth_origin", &lep2_truth_origin);
  
  thetree->Branch("met_x", &met_x);
  thetree->Branch("met_y", &met_y);
  thetree->Branch("met_phi", &met_phi);
  thetree->Branch("met", &met);
  thetree->Branch("met_eta", &met_eta);
  thetree->Branch("met_truth", &met_truth);
  thetree->Branch("met_x_truth", &met_x_truth);
  thetree->Branch("met_y_truth", &met_y_truth);
  thetree->Branch("met_truth_phi", &met_truth_phi);
 
  thetree->Branch("w_pt_BUGGED", &w_pt_BUGGED);
  thetree->Branch("w_eta_BUGGED", &w_eta_BUGGED);
  thetree->Branch("w_phi_BUGGED", &w_phi_BUGGED);
  thetree->Branch("w_e_BUGGED", &w_e_BUGGED);
  thetree->Branch("w_m_BUGGED", &w_m_BUGGED);
  thetree->Branch("w_mt", &w_mt);
  thetree->Branch("w_xi_BUGGED", &w_xi_BUGGED);
  thetree->Branch("w_from_MET_truth_pt_BUGGED", &w_from_MET_truth_pt_BUGGED);
  thetree->Branch("w_from_MET_truth_eta_BUGGED", &w_from_MET_truth_eta_BUGGED);
  thetree->Branch("w_truth_mT", &w_truth_mT);
  thetree->Branch("w_from_MET_truth_rap_BUGGED", &w_from_MET_truth_rap_BUGGED);
  thetree->Branch("w_from_MET_truth_E_BUGGED", &w_from_MET_truth_E_BUGGED);
  thetree->Branch("w_from_MET_truth_phi_BUGGED", &w_from_MET_truth_phi_BUGGED);
  thetree->Branch("w_from_MET_truth_xi_BUGGED", &w_from_MET_truth_xi_BUGGED);

  thetree->Branch("wy_phi_BUGGED", &wy_phi_BUGGED);
  thetree->Branch("wy_rap_BUGGED", &wy_rap_BUGGED);
  thetree->Branch("wy_m_BUGGED", &wy_m_BUGGED);
  thetree->Branch("wy_pt_BUGGED", &wy_pt_BUGGED);
  thetree->Branch("wy_xi_BUGGED", &wy_xi_BUGGED);
  thetree->Branch("wy_from_MET_truth_pt_BUGGED", &wy_from_MET_truth_pt_BUGGED);
  thetree->Branch("wy_from_MET_truth_m_BUGGED", &wy_from_MET_truth_m_BUGGED);
  thetree->Branch("wy_from_MET_truth_eta_BUGGED", &wy_from_MET_truth_eta_BUGGED);
  thetree->Branch("wy_from_MET_truth_rap_BUGGED", &wy_from_MET_truth_rap_BUGGED);
  thetree->Branch("wy_from_MET_truth_E_BUGGED", &wy_from_MET_truth_E_BUGGED);
  thetree->Branch("wy_from_MET_truth_phi_BUGGED", &wy_from_MET_truth_phi_BUGGED);
  thetree->Branch("wy_from_MET_truth_xi_BUGGED", &wy_from_MET_truth_xi_BUGGED);

  thetree->Branch("ly_phi", &ly_phi);
  thetree->Branch("ly_rap", &ly_rap);
  thetree->Branch("ly_eta", &ly_eta);
  thetree->Branch("ly_m", &ly_m);
  thetree->Branch("ly_pt", &ly_pt);
  thetree->Branch("ly_xi", &ly_xi);
  thetree->Branch("ly_e", &ly_e);
  thetree->Branch("ly_truth_phi", &ly_truth_phi);
  thetree->Branch("ly_truth_rap", &ly_truth_rap);
  thetree->Branch("ly_truth_eta", &ly_truth_eta);
  thetree->Branch("ly_truth_m", &ly_truth_m);
  thetree->Branch("ly_truth_pt", &ly_truth_pt);
  thetree->Branch("ly_truth_xi", &ly_truth_xi);
  thetree->Branch("ly_truth_e", &ly_truth_e);

  thetree->Branch("gam_n", &gam_n);
  thetree->Branch("gam_iso", &gam_iso); 
  thetree->Branch("gam_pt", &gam_pt);
  thetree->Branch("gam_eta", &gam_eta);
  thetree->Branch("gam_phi", &gam_phi);
  thetree->Branch("gam_rap", &gam_rap);
  thetree->Branch("gam_e", &gam_e);
  thetree->Branch("gam_xi", &gam_xi);
  thetree->Branch("gam_truth_type", &gam_truth_type);
  thetree->Branch("gam_truth_origin", &gam_truth_origin);
  thetree->Branch("gam_truth_type_condensed", &gam_truth_type_condensed);
  thetree->Branch("gam_truth_pt", &gam_truth_pt);
  thetree->Branch("gam_truth_eta", &gam_truth_eta);
  thetree->Branch("gam_truth_phi", &gam_truth_phi);
  thetree->Branch("gam_truth_rap", &gam_truth_rap);
  thetree->Branch("gam_truth_e", &gam_truth_e);
  thetree->Branch("gam_truth_xi", &gam_truth_xi);
  thetree->Branch("gam_topoETcone20",&gam_topoETcone20);
  thetree->Branch("gam_topoETcone40",&gam_topoETcone40);
  thetree->Branch("gam_topoETcone40_SC",&gam_topoETcone40_SC);
  thetree->Branch("gam_pTcone20",&gam_pTcone20);
  thetree->Branch("gam_truth_topoETcone20",&gam_truth_topoETcone20);
  thetree->Branch("gam_truth_topoETcone40",&gam_truth_topoETcone40);
  thetree->Branch("gam_truth_pTcone20",&gam_truth_pTcone20);
  thetree->Branch("gam_convtype",&gam_convtype);
  thetree->Branch("gam_convtrk1nSCThits",&gam_convtrk1nSCThits);
  thetree->Branch("gam_convtrk2nSCThits",&gam_convtrk2nSCThits);
  thetree->Branch("gam_convtrk1nPixhits",&gam_convtrk1nPixhits);
  thetree->Branch("gam_convtrk2nPixhits",&gam_convtrk2nPixhits);
  thetree->Branch("gam_convR",&gam_convR);
  thetree->Branch("gam_convz",&gam_convz);
  thetree->Branch("gam_truthconvR",&gam_truthconvR);
  thetree->Branch("gam_pointz",&gam_pointz);
  thetree->Branch("gam_pointdz",&gam_pointdz);

  
  thetree->Branch("e_topoetcone20",&e_topoetcone20);
  thetree->Branch("e_pTcone20",&e_pTcone20);
  thetree->Branch("e_pTvarcone30",&e_pTvarcone30);
  thetree->Branch("e_pTcone20_pt1000",&e_pTcone20_pt1000);
  thetree->Branch("e_pTcone20_pt500",&e_pTcone20_pt500);
  thetree->Branch("e_pTvarcone30_pt1000",&e_pTvarcone30_pt1000);
  thetree->Branch("e_pTvarcone30_pt500",&e_pTvarcone30_pt500);
  thetree->Branch("e_neflowisol20",&e_neflowisol20);
  thetree->Branch("e_d0sig",&e_d0sig);
  thetree->Branch("e_z0",&e_z0);
  thetree->Branch("e2_d0sig",&e2_d0sig);
  thetree->Branch("e2_z0",&e2_z0);


  thetree->Branch("mu_topoetcone20",&mu_topoetcone20);
  thetree->Branch("mu_pTcone20",&mu_pTcone20);
  thetree->Branch("mu_pTvarcone30",&mu_pTvarcone30);
  thetree->Branch("mu_pTcone20_pt1000",&mu_pTcone20_pt1000);
  thetree->Branch("mu_pTcone20_pt500",&mu_pTcone20_pt500);
  thetree->Branch("mu_pTvarcone30_pt1000",&mu_pTvarcone30_pt1000);
  thetree->Branch("mu_pTvarcone30_pt500",&mu_pTvarcone30_pt500);
  thetree->Branch("mu_neflowisol20",&mu_neflowisol20);
  thetree->Branch("mu_d0sig",&mu_d0sig);
  thetree->Branch("mu_z0",&mu_z0);
  thetree->Branch("mu2_d0sig",&mu2_d0sig);
  thetree->Branch("mu2_z0",&mu2_z0);
  thetree->Branch("mu_truth_type", &mu_truth_type);
  thetree->Branch("mu_truth_origin", &mu_truth_origin);
  thetree->Branch("mu_bc",&mu_bc);
 
  thetree->Branch("j_n", &j_n);
  thetree->Branch("j0_pt", &j0_pt);
  thetree->Branch("j0_eta", &j0_eta);
  thetree->Branch("j0_phi", &j0_phi);
  thetree->Branch("j0_rap", &j0_rap);
  thetree->Branch("j0_e", &j0_e);
  thetree->Branch("j0_JVT", &j0_JVT);
  thetree->Branch("j0_FJVT", &j0_FJVT);
  thetree->Branch("n_bjets",&n_bjets);
  thetree->Branch("n_bjets_60",&n_bjets_60);
  thetree->Branch("n_bjets_70",&n_bjets_70);
  thetree->Branch("n_bjets_77",&n_bjets_77);
  thetree->Branch("n_bjets_85",&n_bjets_85);
  thetree->Branch("n_bjets_continuous",&n_bjets_continuous);
  thetree->Branch("n_gapjets",&n_gapjets);

  thetree->Branch("j1_pt", &j1_pt);
  thetree->Branch("j1_eta", &j1_eta);
  thetree->Branch("j1_phi", &j1_phi);
  thetree->Branch("j1_rap", &j1_rap);
  thetree->Branch("j1_e", &j1_e);
  thetree->Branch("j1_JVT", &j1_JVT);
  thetree->Branch("j1_FJVT", &j1_FJVT);

  thetree->Branch("jj_pt", &jj_pt);
  thetree->Branch("jj_eta", &jj_eta);
  thetree->Branch("jj_phi", &jj_phi);
  thetree->Branch("jj_rap", &jj_rap);
  thetree->Branch("jj_e", &jj_e);

  thetree->Branch("jj_m", &jj_m);
  thetree->Branch("jj_deta", &jj_deta);
  thetree->Branch("jj_dphi", &jj_dphi);
  thetree->Branch("jj_dphi_signed", &jj_dphi_signed);
  thetree->Branch("jj_drap", &jj_drap);
  thetree->Branch("jj_dr", &jj_dr);

  thetree->Branch("j0met_dphi", &j0met_dphi);
  thetree->Branch("j1met_dphi", &j1met_dphi);
  thetree->Branch("j0gam_dr", &j0gam_dr);
  thetree->Branch("j0gam_dr_min", &j0gam_dr_min);
  thetree->Branch("j1gam_dr", &j1gam_dr);
  thetree->Branch("j1gam_dr_min", &j1gam_dr_min);
  thetree->Branch("j0lep_dr", &j0lep_dr);
  thetree->Branch("j1lep_dr", &j1lep_dr);
  thetree->Branch("lepgam_dr", &lepgam_dr);
  thetree->Branch("lepgam_dphi_signed", &lepgam_dphi_signed);

  thetree->Branch("j_pt", &j_pt);
  thetree->Branch("j_eta", &j_eta);
  thetree->Branch("j_phi", &j_phi);
  thetree->Branch("j_e", &j_e);

  thetree->Branch("dPhi_Wy_jj_BUGGED",&dPhi_Wy_jj_BUGGED);
  thetree->Branch("dR_Wy_jj_BUGGED",&dR_Wy_jj_BUGGED);
  thetree->Branch("dR_Wy_BUGGED",&dR_Wy_BUGGED);
  thetree->Branch("dPhi_ly_jj",&dPhi_ly_jj);
  thetree->Branch("dR_ly_jj",&dR_ly_jj);
  thetree->Branch("dR_ly",&dR_ly);

  thetree->Branch("nn_score",&nn_score);
  thetree->Branch("nn_truth_score",&nn_truth_score);

}

void TreeSkeleton :: initialize_syst_tree( TTree* tr ){

  // connect to the external tree
  TTree* thetree = tr;

  //thetree->Branch("dsid", &dsid);
  // connect local variables to branches

  // event basic info
  thetree->Branch("runnumber", &runnumber);
  thetree->Branch("eventnumber", &eventnumber);
  thetree->Branch("weight_all", &weight_all);
  //double weight_xxx electron muon FT SF etc.
  thetree->Branch("weight_mc", &weight_mc);
  thetree->Branch("weight_fjvt", &weight_fjvt);

  // flag of pass event selections
  thetree->Branch("region_bits", &region_bits);
  thetree->Branch("object_bits", &object_bits);
  thetree->Branch("selection_bits", &selection_bits);
  
  // variablesi
  thetree->Branch("gam_iso", &gam_iso);
  thetree->Branch("gam_topoETcone40", &gam_topoETcone40);
  thetree->Branch("gam_topoETcone40_SC", &gam_topoETcone40_SC);
  thetree->Branch("gam_truth_type", &gam_truth_type);
  thetree->Branch("gam_truth_origin", &gam_truth_origin); 

  // kinematic
  thetree->Branch("ly_xi", &ly_xi);
  thetree->Branch("gam_xi", &gam_xi);
  thetree->Branch("lep_xi", &lep_xi);
  thetree->Branch("n_gapjets",&n_gapjets);
  thetree->Branch("ly_m", &ly_m);
  thetree->Branch("w_mt", &w_mt);
  thetree->Branch("lep_pt", &lep_pt);
  thetree->Branch("dPhi_ly_jj", &dPhi_ly_jj);
  thetree->Branch("dR_ly_jj", &dR_ly_jj);
  thetree->Branch("dR_ly", &dR_ly);
  thetree->Branch("ly_pt", &ly_pt);
  thetree->Branch("gam_pt", &gam_pt); 
  thetree->Branch("gam_e", &gam_e); 
  thetree->Branch("lep_pt", &lep_pt); 
  thetree->Branch("j0_pt", &j0_pt);
  thetree->Branch("j0_eta", &j0_eta);
  thetree->Branch("j0gam_dr", &j0gam_dr);
  thetree->Branch("j0gam_dr_min", &j0gam_dr_min);
  thetree->Branch("jj_m", &jj_m);
  thetree->Branch("jj_drap", &jj_drap);
  thetree->Branch("jj_deta", &jj_deta);
  thetree->Branch("jj_pt", &jj_pt);
  thetree->Branch("jj_dphi_signed", &jj_dphi_signed);
  thetree->Branch("lepgam_dphi_signed", &lepgam_dphi_signed);
  thetree->Branch("lepgam_dr",&lepgam_dr);
  thetree->Branch("nn_score",&nn_score);

  thetree->Branch("gam_truth_topoETcone40", &gam_truth_topoETcone40);
  thetree->Branch("ly_truth_xi", &ly_truth_xi);
  thetree->Branch("gam_truth_xi", &gam_truth_xi);
  thetree->Branch("truth_ngapjets",&truth_ngapjets);
  thetree->Branch("ly_truth_m", &ly_truth_m);
  thetree->Branch("ly_truth_pt", &ly_truth_pt);
  thetree->Branch("gam_truth_pt", &gam_truth_pt); 
  thetree->Branch("gam_truth_e", &gam_truth_e); 
  thetree->Branch("lep_truth_pt", &lep_truth_pt); 
  thetree->Branch("j0_truth_pt", &j0_truth_pt);
  thetree->Branch("jj_truth_m", &jj_truth_m);
  thetree->Branch("jj_truth_drap", &jj_truth_drap);
  thetree->Branch("jj_truth_pt", &jj_truth_pt);
  thetree->Branch("jj_truth_dphi_signed", &jj_truth_dphi_signed);
  thetree->Branch("lepgam_truth_dphi_signed", &lepgam_truth_dphi_signed);
  thetree->Branch("lepgam_truth_dr",&lepgam_truth_dr);
  thetree->Branch("nn_truth_score",&nn_truth_score);

}

void TreeSkeleton :: initialize_zjets_tree( TTree* tr ){
  
  // connect to the external tree
  TTree* zjets_tree = tr;

  // connect local variables to branches

  // event basic info
  zjets_tree->Branch("runnumber", &runnumber);
  zjets_tree->Branch("eventnumber", &eventnumber);
  //zjets_tree->Branch("dsid", &dsid);

  // weights
  zjets_tree->Branch("weight_all", &weight_all);
  //double weight_xxx electron muon FT SF etc.
  zjets_tree->Branch("weight_mc", &weight_mc);
  zjets_tree->Branch("weight_prw", &weight_prw);
  zjets_tree->Branch("weight_gam", &weight_gam);
  zjets_tree->Branch("weight_jvt", &weight_jvt);
  zjets_tree->Branch("weight_fjvt", &weight_fjvt);
  zjets_tree->Branch("weight_e", &weight_e);
  zjets_tree->Branch("weight_m", &weight_m);
  zjets_tree->Branch("weight_btag60", &weight_btag60);
  zjets_tree->Branch("weight_btag70", &weight_btag70);
  zjets_tree->Branch("weight_btag77", &weight_btag77);
  zjets_tree->Branch("weight_btag85", &weight_btag85);
  zjets_tree->Branch("weight_vertex",&weight_vertex);
  zjets_tree->Branch("weight_all_systs", &weight_all_systs);
  //double weight_xxx electron muon FT SF etc.
  zjets_tree->Branch("weight_prw_systs)", &weight_prw_systs);
  zjets_tree->Branch("weight_gam_systs)", &weight_gam_systs);
  zjets_tree->Branch("weight_jvt_systs)", &weight_jvt_systs);
  zjets_tree->Branch("weight_fjvt_systs)", &weight_fjvt_systs);
  zjets_tree->Branch("weight_e_systs)", &weight_e_systs);
  zjets_tree->Branch("weight_m_systs)", &weight_m_systs);
  zjets_tree->Branch("trigger_sf_systs)", &trigger_sf_systs);
  zjets_tree->Branch("weight_btag60_systs)", &weight_btag60_systs);
  zjets_tree->Branch("weight_btag70_systs)", &weight_btag70_systs);
  zjets_tree->Branch("weight_btag77_systs)", &weight_btag77_systs);
  zjets_tree->Branch("weight_btag85_systs)", &weight_btag85_systs);
  zjets_tree->Branch("weight_vertex_systs)",&weight_vertex_systs);
  zjets_tree->Branch("th_syst_weights",&th_syst_weights);
  zjets_tree->Branch("trigger_sf", &trigger_sf);
  zjets_tree->Branch("pass_triggermatch_e", &pass_triggermatch_e);
  zjets_tree->Branch("pass_triggermatch_e2", &pass_triggermatch_e2);
  zjets_tree->Branch("pass_triggermatch_e3", &pass_triggermatch_e3);
  zjets_tree->Branch("pass_triggermatch_mu", &pass_triggermatch_mu);
  zjets_tree->Branch("pass_triggermatch_mu2", &pass_triggermatch_mu2);
  zjets_tree->Branch("pass_triggermatch_mu3", &pass_triggermatch_mu3);
  zjets_tree->Branch("pass_Ze1e2", &pass_Ze1e2);
  zjets_tree->Branch("pass_Ze1e3", &pass_Ze1e3);
  zjets_tree->Branch("pass_Ze2e3", &pass_Ze2e3);
  zjets_tree->Branch("Ze1e2mass", &Ze1e2mass);
  zjets_tree->Branch("Ze1e3mass", &Ze1e3mass);
  zjets_tree->Branch("Ze2e3mass", &Ze2e3mass);
  zjets_tree->Branch("pass_Zm1m2", &pass_Zm1m2);
  zjets_tree->Branch("pass_Zm1m3", &pass_Zm1m3);
  zjets_tree->Branch("pass_Zm2m3", &pass_Zm2m3);
  zjets_tree->Branch("Zm1m2mass", &Zm1m2mass);
  zjets_tree->Branch("Zm1m3mass", &Zm1m3mass);
  zjets_tree->Branch("Zm2m3mass", &Zm2m3mass);

  zjets_tree->Branch("pass_onegam", &pass_onegam);
  zjets_tree->Branch("pass_twojet", &pass_twojet);
  zjets_tree->Branch("pass_mjj", &pass_mjj);
  zjets_tree->Branch("pass_second_lepton_veto", &pass_second_lepton_veto);
  zjets_tree->Branch("pass_trigger", &pass_trigger);
  zjets_tree->Branch("pass_fjvt", &pass_fjvt);
  zjets_tree->Branch("pass_dphi", &pass_dphi);
  zjets_tree->Branch("pass_dr", &pass_dr);
  zjets_tree->Branch("gam_n", &gam_n);
  zjets_tree->Branch("gam_iso", &gam_iso); 
  zjets_tree->Branch("gam_pt", &gam_pt);
  zjets_tree->Branch("gam_eta", &gam_eta);
  zjets_tree->Branch("gam_phi", &gam_phi);
  zjets_tree->Branch("gam_rap", &gam_rap);
  zjets_tree->Branch("gam_e", &gam_e);
  zjets_tree->Branch("gam_xi", &gam_xi);
  zjets_tree->Branch("gam_idTight",&gam_idTight);
  zjets_tree->Branch("gam_isoTight",&gam_isoTight);

  zjets_tree->Branch("lep_n", &lep_n);
  zjets_tree->Branch("lep_n_truth", &lep_n_truth);
  zjets_tree->Branch("e_n", &e_n);
  zjets_tree->Branch("e_n_truth", &e_n_truth);
  zjets_tree->Branch("e_pt", &e_pt);
  zjets_tree->Branch("e_eta", &e_eta);
  zjets_tree->Branch("e_phi", &e_phi);
  zjets_tree->Branch("e_e", &e_e);
  zjets_tree->Branch("e_charge", &e_charge);
  zjets_tree->Branch("e2_pt", &e2_pt);
  zjets_tree->Branch("e2_eta", &e2_eta);
  zjets_tree->Branch("e2_phi", &e2_phi);
  zjets_tree->Branch("e2_e", &e2_e);
  zjets_tree->Branch("e2_charge", &e2_charge);
  zjets_tree->Branch("e3_pt", &e3_pt);
  zjets_tree->Branch("e3_eta", &e3_eta);
  zjets_tree->Branch("e3_phi", &e3_phi);
  zjets_tree->Branch("e3_e", &e3_e);
  zjets_tree->Branch("e3_charge", &e3_charge);
  zjets_tree->Branch("mu_n", &mu_n);
  zjets_tree->Branch("mu_n_truth", &mu_n_truth);
  zjets_tree->Branch("mu_pt", &mu_pt);
  zjets_tree->Branch("mu_eta", &mu_eta);
  zjets_tree->Branch("mu_phi", &mu_phi);
  zjets_tree->Branch("mu_e", &mu_e);
  zjets_tree->Branch("mu_charge", &mu_charge);
  zjets_tree->Branch("mu2_pt", &mu2_pt);
  zjets_tree->Branch("mu2_eta", &mu2_eta);
  zjets_tree->Branch("mu2_phi", &mu2_phi);
  zjets_tree->Branch("mu2_e", &mu2_e);
  zjets_tree->Branch("mu2_charge", &mu2_charge);
  zjets_tree->Branch("mu3_pt", &mu3_pt);
  zjets_tree->Branch("mu3_eta", &mu3_eta);
  zjets_tree->Branch("mu3_phi", &mu3_phi);
  zjets_tree->Branch("mu3_e", &mu3_e);
  zjets_tree->Branch("mu3_charge", &mu3_charge);

  zjets_tree->Branch("e_truth_type", &e_truth_type);
  zjets_tree->Branch("e_truth_origin", &e_truth_origin);
  zjets_tree->Branch("e2_truth_type", &e2_truth_type);
  zjets_tree->Branch("e2_truth_origin", &e2_truth_origin);
  zjets_tree->Branch("e3_truth_type", &e3_truth_type);
  zjets_tree->Branch("e3_truth_origin", &e3_truth_origin);
  zjets_tree->Branch("met_x", &met_x);
  zjets_tree->Branch("met_y", &met_y);
  zjets_tree->Branch("met_phi", &met_phi);
  zjets_tree->Branch("met", &met);
  zjets_tree->Branch("met_eta", &met_eta);

  zjets_tree->Branch("e_idLoose",&e_idLoose);
  zjets_tree->Branch("e_idMedium",&e_idMedium);
  zjets_tree->Branch("e_idTight",&e_idTight);
  zjets_tree->Branch("e_isoTightVarRad",&e_isoTightVarRad);
  zjets_tree->Branch("e_isoLooseVarRad",&e_isoLooseVarRad);
  zjets_tree->Branch("e_passIP",&e_passIP);
  zjets_tree->Branch("e_d0sig",&e_d0sig);
  zjets_tree->Branch("e_z0",&e_z0);
  zjets_tree->Branch("e2_idLoose",&e2_idLoose);
  zjets_tree->Branch("e2_idMedium",&e2_idMedium);
  zjets_tree->Branch("e2_idTight",&e2_idTight);
  zjets_tree->Branch("e2_isoTightVarRad",&e2_isoTightVarRad);
  zjets_tree->Branch("e2_isoLooseVarRad",&e2_isoLooseVarRad);
  zjets_tree->Branch("e2_passIP",&e2_passIP);
  zjets_tree->Branch("e2_d0sig",&e2_d0sig);
  zjets_tree->Branch("e2_z0",&e2_z0);
  zjets_tree->Branch("e3_idLoose",&e3_idLoose);
  zjets_tree->Branch("e3_idMedium",&e3_idMedium);
  zjets_tree->Branch("e3_idTight",&e3_idTight);
  zjets_tree->Branch("e3_isoTightVarRad",&e3_isoTightVarRad);
  zjets_tree->Branch("e3_isoLooseVarRad",&e3_isoLooseVarRad);
  zjets_tree->Branch("e3_passIP",&e3_passIP);
  zjets_tree->Branch("e3_d0sig",&e3_d0sig);
  zjets_tree->Branch("e3_z0",&e3_z0);

  zjets_tree->Branch("mu_idLoose",&mu_idLoose);
  zjets_tree->Branch("mu_idMedium",&mu_idMedium);
  zjets_tree->Branch("mu_idTight",&mu_idTight);
  zjets_tree->Branch("mu_isoPflowTight_VarRad",&mu_isoPflowTight_VarRad);
  zjets_tree->Branch("mu_isoPflowLoose_VarRad",&mu_isoPflowLoose_VarRad);
  zjets_tree->Branch("mu_passIP",&mu_passIP);
  zjets_tree->Branch("mu_d0sig",&mu_d0sig);
  zjets_tree->Branch("mu_z0",&mu_z0);
  zjets_tree->Branch("mu2_idLoose",&mu2_idLoose);
  zjets_tree->Branch("mu2_idMedium",&mu2_idMedium);
  zjets_tree->Branch("mu2_idTight",&mu2_idTight);
  zjets_tree->Branch("mu2_isoPflowTight_VarRad",&mu2_isoPflowTight_VarRad);
  zjets_tree->Branch("mu2_isoPflowLoose_VarRad",&mu2_isoPflowLoose_VarRad);
  zjets_tree->Branch("mu2_passIP",&mu2_passIP);
  zjets_tree->Branch("mu2_d0sig",&mu2_d0sig);
  zjets_tree->Branch("mu2_z0",&mu2_z0);
  zjets_tree->Branch("mu3_idLoose",&mu3_idLoose);
  zjets_tree->Branch("mu3_idMedium",&mu3_idMedium);
  zjets_tree->Branch("mu3_idTight",&mu3_idTight);
  zjets_tree->Branch("mu3_isoPflowTight_VarRad",&mu3_isoPflowTight_VarRad);
  zjets_tree->Branch("mu3_isoPflowLoose_VarRad",&mu3_isoPflowLoose_VarRad);
  zjets_tree->Branch("mu3_passIP",&mu3_passIP);
  zjets_tree->Branch("mu3_d0sig",&mu3_d0sig);
  zjets_tree->Branch("mu3_z0",&mu3_z0);
  zjets_tree->Branch("mu_truth_type", &mu_truth_type);
  zjets_tree->Branch("mu_truth_origin", &mu_truth_origin);
  zjets_tree->Branch("mu2_truth_type", &mu2_truth_type);
  zjets_tree->Branch("mu2_truth_origin", &mu2_truth_origin);
  zjets_tree->Branch("mu3_truth_type", &mu3_truth_type);
  zjets_tree->Branch("mu3_truth_origin", &mu3_truth_origin);
  zjets_tree->Branch("n_bjets",&n_bjets);
  zjets_tree->Branch("n_gapjets",&n_gapjets);
  zjets_tree->Branch("jj_m", &jj_m);
  zjets_tree->Branch("jj_dr", &jj_dr);
  zjets_tree->Branch("j0_pt", &j0_pt);
  zjets_tree->Branch("j1_pt", &j1_pt);
  zjets_tree->Branch("nn_score",&nn_score);
}

void TreeSkeleton :: initialize_dijet_tree( TTree* tr ){

  // connect to the external tree
  TTree* dijet_tree = tr;

  // connect local variables to branches

  // event basic info
  dijet_tree->Branch("runnumber", &runnumber);
  dijet_tree->Branch("eventnumber", &eventnumber);
  //dijet_tree->Branch("dsid", &dsid);

  // weights
  dijet_tree->Branch("weight_all", &weight_all);
  //double weight_xxx electron muon FT SF etc.
  dijet_tree->Branch("weight_mc", &weight_mc);
  dijet_tree->Branch("weight_prw", &weight_prw);
  dijet_tree->Branch("weight_gam", &weight_gam);
  dijet_tree->Branch("weight_jvt", &weight_jvt);
  dijet_tree->Branch("weight_fjvt", &weight_fjvt);
  dijet_tree->Branch("weight_e", &weight_e);
  dijet_tree->Branch("weight_m", &weight_m);
  dijet_tree->Branch("weight_btag60", &weight_btag60);
  dijet_tree->Branch("weight_btag70", &weight_btag70);
  dijet_tree->Branch("weight_btag77", &weight_btag77);
  dijet_tree->Branch("weight_btag85", &weight_btag85);
  dijet_tree->Branch("weight_vertex",&weight_vertex);
  dijet_tree->Branch("weight_all_systs", &weight_all_systs);
  dijet_tree->Branch("weight_prw_systs", &weight_prw_systs);
  dijet_tree->Branch("weight_gam_systs", &weight_gam_systs);
  dijet_tree->Branch("weight_jvt_systs", &weight_jvt_systs);
  dijet_tree->Branch("weight_fjvt_systs", &weight_fjvt_systs);
  dijet_tree->Branch("weight_e_systs", &weight_e_systs);
  dijet_tree->Branch("weight_m_systs", &weight_m_systs);
  dijet_tree->Branch("trigger_sf_systs", &trigger_sf_systs);
  dijet_tree->Branch("weight_btag60_systs", &weight_btag60_systs);
  dijet_tree->Branch("weight_btag70_systs", &weight_btag70_systs);
  dijet_tree->Branch("weight_btag77_systs", &weight_btag77_systs);
  dijet_tree->Branch("weight_btag85_systs", &weight_btag85_systs);
  dijet_tree->Branch("weight_vertex_systs",&weight_vertex_systs);
  dijet_tree->Branch("th_syst_weights",&th_syst_weights);
  dijet_tree->Branch("trigger_sf", &trigger_sf);
  dijet_tree->Branch("pass_triggermatch_e", &pass_triggermatch_e);
  dijet_tree->Branch("pass_triggermatch_mu", &pass_triggermatch_mu);
  dijet_tree->Branch("pass_triggercheck_mu50", &pass_triggercheck_mu50);

  dijet_tree->Branch("pass_onegam", &pass_onegam);
  dijet_tree->Branch("pass_twojet", &pass_twojet);
  dijet_tree->Branch("pass_mjj", &pass_mjj);
  dijet_tree->Branch("pass_second_lepton_veto", &pass_second_lepton_veto);
  dijet_tree->Branch("pass_trigger", &pass_trigger);
  dijet_tree->Branch("pass_fjvt", &pass_fjvt);
  dijet_tree->Branch("pass_dphi", &pass_dphi);
  dijet_tree->Branch("pass_dr", &pass_dr);
  dijet_tree->Branch("gam_n", &gam_n);
  dijet_tree->Branch("gam_iso", &gam_iso); 
  dijet_tree->Branch("gam_pt", &gam_pt);
  dijet_tree->Branch("gam_eta", &gam_eta);
  dijet_tree->Branch("gam_phi", &gam_phi);
  dijet_tree->Branch("gam_rap", &gam_rap);
  dijet_tree->Branch("gam_e", &gam_e);
  dijet_tree->Branch("gam_xi", &gam_xi);
  dijet_tree->Branch("gam_idTight",&gam_idTight);
  dijet_tree->Branch("gam_isoTight",&gam_isoTight);

  dijet_tree->Branch("lep_n", &lep_n);
  dijet_tree->Branch("lep_n_truth", &lep_n_truth);
  dijet_tree->Branch("e_n", &e_n);
  dijet_tree->Branch("e_n_truth", &e_n_truth);
  dijet_tree->Branch("e_pt", &e_pt);
  dijet_tree->Branch("e_eta", &e_eta);
  dijet_tree->Branch("e_phi", &e_phi);
  dijet_tree->Branch("e_e", &e_e);
  dijet_tree->Branch("e_charge", &e_charge);
  dijet_tree->Branch("mu_n", &mu_n);
  dijet_tree->Branch("mu_n_truth", &mu_n_truth);
  dijet_tree->Branch("mu_pt", &mu_pt);
  dijet_tree->Branch("mu_pTcone20",&mu_pTcone20);
  dijet_tree->Branch("mu_pTvarcone30",&mu_pTvarcone30);
  dijet_tree->Branch("mu_eta", &mu_eta);
  dijet_tree->Branch("mu_phi", &mu_phi);
  dijet_tree->Branch("mu_e", &mu_e);
  dijet_tree->Branch("mu_charge", &mu_charge);

  dijet_tree->Branch("e_truth_type", &e_truth_type);
  dijet_tree->Branch("e_truth_origin", &e_truth_origin);
  dijet_tree->Branch("met_x", &met_x);
  dijet_tree->Branch("met_y", &met_y);
  dijet_tree->Branch("met_phi", &met_phi);
  dijet_tree->Branch("met", &met);
  dijet_tree->Branch("met_eta", &met_eta);
  dijet_tree->Branch("w_mt", &w_mt);

  dijet_tree->Branch("e_idLoose",&e_idLoose);
  dijet_tree->Branch("e_idMedium",&e_idMedium);
  dijet_tree->Branch("e_idTight",&e_idTight);
  dijet_tree->Branch("e_isoTightVarRad",&e_isoTightVarRad);
  dijet_tree->Branch("e_isoLooseVarRad",&e_isoLooseVarRad);
  dijet_tree->Branch("e_passIP",&e_passIP);
  dijet_tree->Branch("e_d0sig",&e_d0sig);
  dijet_tree->Branch("e_z0",&e_z0);

  dijet_tree->Branch("mu_idLoose",&mu_idLoose);
  dijet_tree->Branch("mu_idMedium",&mu_idMedium);
  dijet_tree->Branch("mu_idTight",&mu_idTight);
  dijet_tree->Branch("mu_isoPflowTight_VarRad",&mu_isoPflowTight_VarRad);
  dijet_tree->Branch("mu_isoPflowLoose_VarRad",&mu_isoPflowLoose_VarRad);
  dijet_tree->Branch("mu_passIP",&mu_passIP);
  dijet_tree->Branch("mu_d0sig",&mu_d0sig);
  dijet_tree->Branch("mu_z0",&mu_z0);
  dijet_tree->Branch("mu_truth_type", &mu_truth_type);
  dijet_tree->Branch("mu_truth_origin", &mu_truth_origin);
  dijet_tree->Branch("n_bjets",&n_bjets);
  dijet_tree->Branch("n_gapjets",&n_gapjets);
  dijet_tree->Branch("jj_m", &jj_m);
  dijet_tree->Branch("j_n", &j_n);
  dijet_tree->Branch("jj_dr", &jj_dr);
  dijet_tree->Branch("j0_pt", &j0_pt);
  dijet_tree->Branch("j0_eta", &j0_eta);
  dijet_tree->Branch("j0_phi", &j0_phi);
  dijet_tree->Branch("j0_e", &j0_e);
  dijet_tree->Branch("j1_pt", &j1_pt);
  dijet_tree->Branch("j1_eta", &j1_eta);
  dijet_tree->Branch("j1_phi", &j1_phi);
  dijet_tree->Branch("j1_e", &j1_e);
  dijet_tree->Branch("j0lep_dr", &j0lep_dr);
  dijet_tree->Branch("j1lep_dr", &j1lep_dr);
  dijet_tree->Branch("j0lep_dr2", &j0lep_dr2);
  dijet_tree->Branch("j1lep_dr2", &j1lep_dr2);
  dijet_tree->Branch("j0lep_dphi", &j0lep_dphi);  
  dijet_tree->Branch("j1lep_dphi", &j1lep_dphi);  
  dijet_tree->Branch("nn_score", &nn_score);
}

void TreeSkeleton :: initialize_efakegam_tree( TTree* tr ){

  // connect to the external tree
  TTree* efakegam_tree = tr;

  // connect local variables to branches

  // event basic info
  efakegam_tree->Branch("runnumber", &runnumber);
  efakegam_tree->Branch("eventnumber", &eventnumber);
  //dijet_tree->Branch("dsid", &dsid);

  // weights
  efakegam_tree->Branch("weight_all", &weight_all);
  //double weight_xxx electron muon FT SF etc.
  efakegam_tree->Branch("weight_mc", &weight_mc);
  efakegam_tree->Branch("weight_prw", &weight_prw);
  efakegam_tree->Branch("weight_gam", &weight_gam);
  efakegam_tree->Branch("weight_jvt", &weight_jvt);
  efakegam_tree->Branch("weight_fjvt", &weight_fjvt);
  efakegam_tree->Branch("weight_e", &weight_e);
  efakegam_tree->Branch("weight_m", &weight_m);
  efakegam_tree->Branch("weight_btag60", &weight_btag60);
  efakegam_tree->Branch("weight_btag70", &weight_btag70);
  efakegam_tree->Branch("weight_btag77", &weight_btag77);
  efakegam_tree->Branch("weight_btag85", &weight_btag85);
  efakegam_tree->Branch("weight_vertex",&weight_vertex);

  efakegam_tree->Branch("pass_triggermatch_e", &pass_triggermatch_e);
  efakegam_tree->Branch("pass_triggermatch_mu", &pass_triggermatch_mu);
  efakegam_tree->Branch("pass_triggermatch_e2", &pass_triggermatch_e2);
  efakegam_tree->Branch("pass_triggermatch_mu2", &pass_triggermatch_mu2);

  // flag of pass event selections
  efakegam_tree->Branch("pass_all", &pass_all);
  efakegam_tree->Branch("pass_fjvt", &pass_fjvt);
  efakegam_tree->Branch("pass_init", &pass_init);
  efakegam_tree->Branch("pass_trigger", &pass_trigger);
  efakegam_tree->Branch("pass_primary_vertex", &pass_primary_vertex);
  efakegam_tree->Branch("n_primary_vertex", &n_primary_vertex);
  efakegam_tree->Branch("mu", &mu);
  efakegam_tree->Branch("pass_dq", &pass_dq);
  efakegam_tree->Branch("pass_duplicate", &pass_duplicate);
  efakegam_tree->Branch("pass_jetclean", &pass_jetclean);
  efakegam_tree->Branch("pass_onelep", &pass_onelep);
  efakegam_tree->Branch("pass_metcut", &pass_metcut);
  efakegam_tree->Branch("pass_onegam", &pass_onegam);
  efakegam_tree->Branch("pass_twojet", &pass_twojet);
  efakegam_tree->Branch("pass_mjj", &pass_mjj);
  efakegam_tree->Branch("pass_second_lepton_veto", &pass_second_lepton_veto);
  efakegam_tree->Branch("pass_ly_Z_veto", &pass_ly_Z_veto);
  efakegam_tree->Branch("pass_dphi", &pass_dphi);
  efakegam_tree->Branch("pass_dr", &pass_dr);
  efakegam_tree->Branch("pass_dr_lep2", &pass_dr_lep2);
  efakegam_tree->Branch("pass_baseline_e", &pass_baseline_e);
  efakegam_tree->Branch("pass_baseline_e_loosey", &pass_baseline_e_loosey);
  efakegam_tree->Branch("pass_baseline_mu", &pass_baseline_mu);
  efakegam_tree->Branch("pass_baseline_mu_loosey", &pass_baseline_mu_loosey);
  efakegam_tree->Branch("pass_reco", &pass_reco);
  efakegam_tree->Branch("region_bits", &region_bits);
  efakegam_tree->Branch("object_bits", &object_bits);
  efakegam_tree->Branch("selection_bits", &selection_bits);
  efakegam_tree->Branch("isBlind",&isBlind);

 // Control Region Flags
  efakegam_tree->Branch("pass_cra_y", &pass_cra_y);
  efakegam_tree->Branch("pass_cra_ly", &pass_cra_ly);
  efakegam_tree->Branch("pass_cra_wy_BUGGED", &pass_cra_wy_BUGGED);
  efakegam_tree->Branch("pass_crb_y", &pass_crb_y);
  efakegam_tree->Branch("pass_crb_ly", &pass_crb_ly);
  efakegam_tree->Branch("pass_crb_wy_BUGGED", &pass_crb_wy_BUGGED);
  efakegam_tree->Branch("pass_crc_y", &pass_crc_y);
  efakegam_tree->Branch("pass_crc_ly", &pass_crc_ly);
  efakegam_tree->Branch("pass_crc_wy_BUGGED", &pass_crc_wy_BUGGED);
  efakegam_tree->Branch("pass_sr_y", &pass_sr_y);
  efakegam_tree->Branch("pass_sr_ly", &pass_sr_ly);
  efakegam_tree->Branch("pass_sr_wy_BUGGED", &pass_sr_wy_BUGGED);

  // event type
  efakegam_tree->Branch("is_Wenu", &is_Wenu);
  efakegam_tree->Branch("is_Wmunu", &is_Wmunu);

  // variables
  efakegam_tree->Branch("pv_z", &pv_z);

  efakegam_tree->Branch("lep_n", &lep_n);
  efakegam_tree->Branch("lep_pt", &lep_pt);
  efakegam_tree->Branch("lep_eta", &lep_eta);
  efakegam_tree->Branch("lep_phi", &lep_phi);
  efakegam_tree->Branch("lep_rap", &lep_rap);
  efakegam_tree->Branch("lep_e", &lep_e);
  efakegam_tree->Branch("lep_m", &lep_m);
  efakegam_tree->Branch("lep_charge", &lep_charge);
  efakegam_tree->Branch("lep_truth", &lep_truth);

  efakegam_tree->Branch("lep2_pt", &lep2_pt);
  efakegam_tree->Branch("lep2_eta", &lep2_eta);
  efakegam_tree->Branch("lep2_phi", &lep2_phi);
  efakegam_tree->Branch("lep2_e", &lep2_e);
  efakegam_tree->Branch("lep2_m", &lep2_m);
  efakegam_tree->Branch("lep2_charge", &lep2_charge);
  efakegam_tree->Branch("lep2_same_flav", &lep2_same_flav);

  efakegam_tree->Branch("e_n", &e_n);
  efakegam_tree->Branch("e_pt", &e_pt);
  efakegam_tree->Branch("e_eta", &e_eta);
  efakegam_tree->Branch("e_phi", &e_phi);
  efakegam_tree->Branch("e_e", &e_e);
  efakegam_tree->Branch("e_charge", &e_charge);
  efakegam_tree->Branch("e2_pt", &e2_pt);
  efakegam_tree->Branch("e2_eta", &e2_eta);
  efakegam_tree->Branch("e2_phi", &e2_phi);
  efakegam_tree->Branch("e2_e", &e2_e);
  efakegam_tree->Branch("e2_charge", &e2_charge);

  efakegam_tree->Branch("mu_n", &mu_n);
  efakegam_tree->Branch("mu_pt", &mu_pt);
  efakegam_tree->Branch("mu_eta", &mu_eta);
  efakegam_tree->Branch("mu_phi", &mu_phi);
  efakegam_tree->Branch("mu_e", &mu_e);
  efakegam_tree->Branch("mu_charge", &mu_charge);
  efakegam_tree->Branch("mu2_pt", &mu2_pt);
  efakegam_tree->Branch("mu2_eta", &mu2_eta);
  efakegam_tree->Branch("mu2_phi", &mu2_phi);
  efakegam_tree->Branch("mu2_e", &mu2_e);
  efakegam_tree->Branch("mu2_charge", &mu2_charge);

  efakegam_tree->Branch("e_truth_type", &e_truth_type);
  efakegam_tree->Branch("e_truth_origin", &e_truth_origin);
  efakegam_tree->Branch("e_bc",&e_bc);
  efakegam_tree->Branch("e2_truth_type", &e2_truth_type);
  efakegam_tree->Branch("e2_truth_origin", &e2_truth_origin);

  efakegam_tree->Branch("mu_truth_type", &mu_truth_type);
  efakegam_tree->Branch("mu_truth_origin", &mu_truth_origin);
  efakegam_tree->Branch("mu_bc",&mu_bc);
  efakegam_tree->Branch("mu2_truth_type", &mu2_truth_type);
  efakegam_tree->Branch("mu2_truth_origin", &mu2_truth_origin);

  efakegam_tree->Branch("lep_truth_type", &lep_truth_type);
  efakegam_tree->Branch("lep_truth_origin", &lep_truth_origin);
  efakegam_tree->Branch("lep2_truth_type", &lep2_truth_type);
  efakegam_tree->Branch("lep2_truth_origin", &lep2_truth_origin);

  efakegam_tree->Branch("met_x", &met_x);
  efakegam_tree->Branch("met_y", &met_y);
  efakegam_tree->Branch("met_phi", &met_phi);
  efakegam_tree->Branch("met", &met);
  efakegam_tree->Branch("met_eta", &met_eta);

  efakegam_tree->Branch("w_pt_BUGGED", &w_pt_BUGGED);
  efakegam_tree->Branch("w_eta_BUGGED", &w_eta_BUGGED);
  efakegam_tree->Branch("w_phi_BUGGED", &w_phi_BUGGED);
  efakegam_tree->Branch("w_e_BUGGED", &w_e_BUGGED);
  efakegam_tree->Branch("w_m_BUGGED", &w_m_BUGGED);
  efakegam_tree->Branch("w_mt", &w_mt);
  efakegam_tree->Branch("w_xi_BUGGED", &w_xi_BUGGED);

  efakegam_tree->Branch("w2_pt_BUGGED", &w2_pt_BUGGED);
  efakegam_tree->Branch("w2_eta_BUGGED", &w2_eta_BUGGED);
  efakegam_tree->Branch("w2_phi_BUGGED", &w2_phi_BUGGED);
  efakegam_tree->Branch("w2_e_BUGGED", &w2_e_BUGGED);
  efakegam_tree->Branch("w2_m_BUGGED", &w2_m_BUGGED);
  efakegam_tree->Branch("w2_mt", &w2_mt);
  efakegam_tree->Branch("w2_xi_BUGGED", &w2_xi_BUGGED);

  efakegam_tree->Branch("wy_phi_BUGGED", &wy_phi_BUGGED);
  efakegam_tree->Branch("wy_rap_BUGGED", &wy_rap_BUGGED);
  efakegam_tree->Branch("wy_m_BUGGED", &wy_m_BUGGED);
  efakegam_tree->Branch("wy_pt_BUGGED", &wy_pt_BUGGED);
  efakegam_tree->Branch("wy_xi_BUGGED", &wy_xi_BUGGED);

  efakegam_tree->Branch("ll_phi", &ll_phi);
  efakegam_tree->Branch("ll_rap", &ll_rap);
  efakegam_tree->Branch("ll_m", &ll_m);
  efakegam_tree->Branch("ll_pt", &ll_pt);
  efakegam_tree->Branch("ll_xi", &ll_xi);

  efakegam_tree->Branch("ly_xi", &ly_xi);
  efakegam_tree->Branch("ly_phi", &ly_phi);
  efakegam_tree->Branch("ly_rap", &ly_rap);
  efakegam_tree->Branch("ly_m", &ly_m);
  efakegam_tree->Branch("ly_pt", &ly_pt);

  efakegam_tree->Branch("gam_n", &gam_n);
  efakegam_tree->Branch("gam_iso", &gam_iso);
  efakegam_tree->Branch("gam_pt", &gam_pt);
  efakegam_tree->Branch("gam_eta", &gam_eta);
  efakegam_tree->Branch("gam_phi", &gam_phi);
  efakegam_tree->Branch("gam_rap", &gam_rap);
  efakegam_tree->Branch("gam_e", &gam_e);
  efakegam_tree->Branch("gam_xi", &gam_xi);
  efakegam_tree->Branch("lep_xi", &lep_xi);
  efakegam_tree->Branch("lep2_xi", &lep2_xi);
  efakegam_tree->Branch("gam_truth_type", &gam_truth_type);
  efakegam_tree->Branch("gam_truth_origin", &gam_truth_origin);
  efakegam_tree->Branch("gam_truth_type_condensed", &gam_truth_type_condensed);
  efakegam_tree->Branch("gam_truth_pt", &gam_truth_pt);
  efakegam_tree->Branch("gam_truth_eta", &gam_truth_eta);
  efakegam_tree->Branch("gam_truth_phi", &gam_truth_phi);
  efakegam_tree->Branch("gam_truth_rap", &gam_truth_rap);
  efakegam_tree->Branch("gam_truth_e", &gam_truth_e);
  efakegam_tree->Branch("gam_truth_xi", &gam_truth_xi);
  efakegam_tree->Branch("gam_isLoosePrime2", &gam_isLoosePrime2);
  efakegam_tree->Branch("gam_isLoosePrime3", &gam_isLoosePrime3);
  efakegam_tree->Branch("gam_idLoose", &gam_idLoose);
  efakegam_tree->Branch("gam_isLoosePrime4a", &gam_isLoosePrime4a);
  efakegam_tree->Branch("gam_isLoosePrime5", &gam_isLoosePrime5);
  efakegam_tree->Branch("gam_topoETcone20",&gam_topoETcone20);
  efakegam_tree->Branch("gam_topoETcone40",&gam_topoETcone40);
  efakegam_tree->Branch("gam_pTcone20",&gam_pTcone20);
  efakegam_tree->Branch("gam_truth_topoETcone20",&gam_truth_topoETcone20);
  efakegam_tree->Branch("gam_truth_topoETcone40",&gam_truth_topoETcone40);
  efakegam_tree->Branch("gam_truth_pTcone20",&gam_truth_pTcone20);
  efakegam_tree->Branch("gam_idTight",&gam_idTight);
  efakegam_tree->Branch("gam_isoTight",&gam_isoTight);
  efakegam_tree->Branch("gam_isoLoose",&gam_isoLoose);
  efakegam_tree->Branch("gam_convtype",&gam_convtype);
  efakegam_tree->Branch("gam_convtrk1nSCThits",&gam_convtrk1nSCThits);
  efakegam_tree->Branch("gam_convtrk2nSCThits",&gam_convtrk2nSCThits);
  efakegam_tree->Branch("gam_convtrk1nPixhits",&gam_convtrk1nPixhits);
  efakegam_tree->Branch("gam_convtrk2nPixhits",&gam_convtrk2nPixhits);
  efakegam_tree->Branch("gam_convR",&gam_convR);
  efakegam_tree->Branch("gam_convz",&gam_convz);
  efakegam_tree->Branch("gam_truthconvR",&gam_truthconvR);
  efakegam_tree->Branch("gam_pointz",&gam_pointz);
  efakegam_tree->Branch("gam_pointdz",&gam_pointdz);

  efakegam_tree->Branch("gam2_pt", &gam2_pt);
  efakegam_tree->Branch("gam2_eta", &gam2_eta);
  efakegam_tree->Branch("gam2_phi", &gam2_phi);
  efakegam_tree->Branch("gam2_e", &gam2_e);
  efakegam_tree->Branch("gam2_xi", &gam2_xi);
  efakegam_tree->Branch("gam2_truth_type", &gam2_truth_type);
  efakegam_tree->Branch("gam2_truth_origin", &gam2_truth_origin);
  efakegam_tree->Branch("gam2_truth_type_condensed", &gam2_truth_type_condensed);
  efakegam_tree->Branch("gam2_truth_pt", &gam2_truth_pt);
  efakegam_tree->Branch("gam2_truth_eta", &gam2_truth_eta);
  efakegam_tree->Branch("gam2_truth_phi", &gam2_truth_phi);
  efakegam_tree->Branch("gam2_truth_e", &gam2_truth_e);
  efakegam_tree->Branch("gam2_bc",&gam2_bc);
  efakegam_tree->Branch("gam2_isLoosePrime2", &gam2_isLoosePrime2);
  efakegam_tree->Branch("gam2_isLoosePrime3", &gam2_isLoosePrime3);
  efakegam_tree->Branch("gam2_idLoose", &gam2_idLoose);
  efakegam_tree->Branch("gam2_isLoosePrime4a", &gam2_isLoosePrime4a);
  efakegam_tree->Branch("gam2_isLoosePrime5", &gam2_isLoosePrime5);
  efakegam_tree->Branch("gam2_topoETcone20",&gam2_topoETcone20);
  efakegam_tree->Branch("gam2_topoETcone40",&gam2_topoETcone40);
  efakegam_tree->Branch("gam2_pTcone20",&gam2_pTcone20);
  efakegam_tree->Branch("gam2_idTight",&gam2_idTight);
  efakegam_tree->Branch("gam2_isoTight",&gam2_isoTight);
  efakegam_tree->Branch("gam2_isoLoose",&gam2_isoLoose);
  efakegam_tree->Branch("gam2_convtype",&gam2_convtype);
  efakegam_tree->Branch("gam2_convtrk1nSCThits",&gam2_convtrk1nSCThits);
  efakegam_tree->Branch("gam2_convtrk2nSCThits",&gam2_convtrk2nSCThits);
  efakegam_tree->Branch("gam2_convtrk1nPixhits",&gam2_convtrk1nPixhits);
  efakegam_tree->Branch("gam2_convtrk2nPixhits",&gam2_convtrk2nPixhits);
  efakegam_tree->Branch("gam2_convR",&gam2_convR);
  efakegam_tree->Branch("gam2_convz",&gam2_convz);
  efakegam_tree->Branch("gam2_truthconvR",&gam2_truthconvR);
  efakegam_tree->Branch("gam2_pointz",&gam2_pointz);
  efakegam_tree->Branch("gam2_pointdz",&gam2_pointdz);

  efakegam_tree->Branch("pass_vy_OR",&pass_vy_OR);

  efakegam_tree->Branch("e_topoetcone20",&e_topoetcone20);
  efakegam_tree->Branch("e_pTcone20",&e_pTcone20);
  efakegam_tree->Branch("e_pTvarcone30",&e_pTvarcone30);
  efakegam_tree->Branch("e_pTcone20_pt1000",&e_pTcone20_pt1000);
  efakegam_tree->Branch("e_pTcone20_pt500",&e_pTcone20_pt500);
  efakegam_tree->Branch("e_pTvarcone30_pt1000",&e_pTvarcone30_pt1000);
  efakegam_tree->Branch("e_pTvarcone30_pt500",&e_pTvarcone30_pt500);
  efakegam_tree->Branch("e_neflowisol20",&e_neflowisol20);
  efakegam_tree->Branch("e_idLoose",&e_idLoose);
  efakegam_tree->Branch("e_idMedium",&e_idMedium);
  efakegam_tree->Branch("e_idTight",&e_idTight);
  efakegam_tree->Branch("e_isoTightVarRad",&e_isoTightVarRad);
  efakegam_tree->Branch("e_isoLooseVarRad",&e_isoLooseVarRad);
  efakegam_tree->Branch("e2_idLoose",&e2_idLoose);
  efakegam_tree->Branch("e2_idMedium",&e2_idMedium);
  efakegam_tree->Branch("e2_idTight",&e2_idTight);
  efakegam_tree->Branch("e2_isoTightVarRad",&e2_isoTightVarRad);
  efakegam_tree->Branch("e2_isoLooseVarRad",&e2_isoLooseVarRad);
  efakegam_tree->Branch("e_passIP",&e_passIP);
  efakegam_tree->Branch("e2_passIP",&e2_passIP);
  efakegam_tree->Branch("e_d0sig",&e_d0sig);
  efakegam_tree->Branch("e_z0",&e_z0);
  efakegam_tree->Branch("e2_d0sig",&e2_d0sig);
  efakegam_tree->Branch("e2_z0",&e2_z0);

  efakegam_tree->Branch("mu_topoetcone20",&mu_topoetcone20);
  efakegam_tree->Branch("mu_pTcone20",&mu_pTcone20);
  efakegam_tree->Branch("mu_pTvarcone30",&mu_pTvarcone30);
  efakegam_tree->Branch("mu_pTcone20_pt1000",&mu_pTcone20_pt1000);
  efakegam_tree->Branch("mu_pTcone20_pt500",&mu_pTcone20_pt500);
  efakegam_tree->Branch("mu_pTvarcone30_pt1000",&mu_pTvarcone30_pt1000);
  efakegam_tree->Branch("mu_pTvarcone30_pt500",&mu_pTvarcone30_pt500);
  efakegam_tree->Branch("mu_neflowisol20",&mu_neflowisol20);
  efakegam_tree->Branch("mu_idLoose",&mu_idLoose);
  efakegam_tree->Branch("mu_idMedium",&mu_idMedium);
  efakegam_tree->Branch("mu_idTight",&mu_idTight);
  efakegam_tree->Branch("mu_isoPflowTight_VarRad",&mu_isoPflowTight_VarRad);
  efakegam_tree->Branch("mu_isoPflowLoose_VarRad",&mu_isoPflowLoose_VarRad);
  efakegam_tree->Branch("mu2_idLoose",&mu2_idLoose);
  efakegam_tree->Branch("mu2_idMedium",&mu2_idMedium);
  efakegam_tree->Branch("mu2_idTight",&mu2_idTight);
  efakegam_tree->Branch("mu2_isoPflowTight_VarRad",&mu2_isoPflowTight_VarRad);
  efakegam_tree->Branch("mu2_isoPflowLoose_VarRad",&mu2_isoPflowLoose_VarRad);

  efakegam_tree->Branch("mu_passIP",&mu_passIP);
  efakegam_tree->Branch("mu2_passIP",&mu2_passIP);
  efakegam_tree->Branch("mu_d0sig",&mu_d0sig);
  efakegam_tree->Branch("mu_z0",&mu_z0);
  efakegam_tree->Branch("mu2_d0sig",&mu2_d0sig);
  efakegam_tree->Branch("mu2_z0",&mu2_z0);

  efakegam_tree->Branch("j_n", &j_n);
  efakegam_tree->Branch("j0_pt", &j0_pt);
  efakegam_tree->Branch("j0_eta", &j0_eta);
  efakegam_tree->Branch("j0_phi", &j0_phi);
  efakegam_tree->Branch("j0_rap", &j0_rap);
  efakegam_tree->Branch("j0_e", &j0_e);
  efakegam_tree->Branch("j0_JVT", &j0_JVT);
  efakegam_tree->Branch("j0_FJVT", &j0_FJVT);
  efakegam_tree->Branch("n_bjets",&n_bjets);
  efakegam_tree->Branch("n_bjets_60",&n_bjets_60);
  efakegam_tree->Branch("n_bjets_70",&n_bjets_70);
  efakegam_tree->Branch("n_bjets_77",&n_bjets_77);
  efakegam_tree->Branch("n_bjets_85",&n_bjets_85);
  efakegam_tree->Branch("n_bjets_continuous",&n_bjets_continuous);
  efakegam_tree->Branch("n_gapjets",&n_gapjets);

  efakegam_tree->Branch("j1_pt", &j1_pt);
  efakegam_tree->Branch("j1_eta", &j1_eta);
  efakegam_tree->Branch("j1_phi", &j1_phi);
  efakegam_tree->Branch("j1_rap", &j1_rap);
  efakegam_tree->Branch("j1_e", &j1_e);
  efakegam_tree->Branch("j1_JVT", &j1_JVT);
  efakegam_tree->Branch("j1_FJVT", &j1_FJVT);

  efakegam_tree->Branch("jj_pt", &jj_pt);
  efakegam_tree->Branch("jj_eta", &jj_eta);
  efakegam_tree->Branch("jj_phi", &jj_phi);
  efakegam_tree->Branch("jj_rap", &jj_rap);
  efakegam_tree->Branch("jj_e", &jj_e);

  efakegam_tree->Branch("jj_m", &jj_m);
  efakegam_tree->Branch("jj_deta", &jj_deta);
  efakegam_tree->Branch("jj_dphi", &jj_dphi);
  efakegam_tree->Branch("jj_dphi_signed", &jj_dphi_signed);
  efakegam_tree->Branch("jj_drap", &jj_drap);
  efakegam_tree->Branch("jj_dr", &jj_dr);

  efakegam_tree->Branch("j0met_dphi", &j0met_dphi);
  efakegam_tree->Branch("j1met_dphi", &j1met_dphi);
  efakegam_tree->Branch("j0gam_dr", &j0gam_dr);
  efakegam_tree->Branch("j0gam_dr_min", &j0gam_dr_min);
  efakegam_tree->Branch("j1gam_dr", &j1gam_dr);
  efakegam_tree->Branch("j1gam_dr_min", &j1gam_dr_min);
  efakegam_tree->Branch("j0lep_dr", &j0lep_dr);
  efakegam_tree->Branch("j1lep_dr", &j1lep_dr);
  efakegam_tree->Branch("lepgam_dr", &lepgam_dr);
  efakegam_tree->Branch("lepgam_dphi_signed", &lepgam_dphi_signed);

  efakegam_tree->Branch("j0lep2_dr", &j0lep2_dr);
  efakegam_tree->Branch("j1lep2_dr", &j1lep2_dr);
  efakegam_tree->Branch("leplep2_dr", &leplep2_dr);

  efakegam_tree->Branch("j_pt", &j_pt);
  efakegam_tree->Branch("j_eta", &j_eta);
  efakegam_tree->Branch("j_phi", &j_phi);
  efakegam_tree->Branch("j_e", &j_e);

  efakegam_tree->Branch("dPhi_Wy_jj_BUGGED",&dPhi_Wy_jj_BUGGED);
  efakegam_tree->Branch("dR_Wy_jj_BUGGED",&dR_Wy_jj_BUGGED);
  efakegam_tree->Branch("dR_Wy_BUGGED",&dR_Wy_BUGGED);

  efakegam_tree->Branch("dPhi_ll_jj",&dPhi_ll_jj);
  efakegam_tree->Branch("dR_ll_jj",&dR_ll_jj);
  efakegam_tree->Branch("dR_ll",&dR_ll);

  efakegam_tree->Branch("nn_score",&nn_score);
  efakegam_tree->Branch("nn_truth_score",&nn_truth_score);

  efakegam_tree->Branch("nn_score_ll2",&nn_score_ll2);
  efakegam_tree->Branch("nn_score_l2l",&nn_score_l2l);

}


void TreeSkeleton :: initialize_leaves(){

  // this should be called before filling any value to variables
  // such as the begining of execute() of the event selection

  // event basic info
  runnumber = 0; ///< Run number
  eventnumber = 0; ///< Event number
  //dsid = 0;

  // weights
  weight_all = 1;
  //double weight_ electron muon SF etc.
  weight_mc = 1; // mc weight
  weight_prw = 1; // pileup weight
  weight_gam = 1; // photon sf
  weight_jvt = 1;
  weight_fjvt = 1;
  weight_e = 1; // electron sf
  weight_m = 1; // muon sf
  weight_btag60 = 1;  
  weight_btag70 = 1;  
  weight_btag77 = 1;  
  weight_btag85 = 1;  
  weight_vertex = 1; //vertex weight
  weight_all_systs = {};
  weight_prw_systs = {}; // pileup weight
  weight_gam_systs = {}; // photon sf
  weight_jvt_systs = {};
  weight_fjvt_systs = {};
  weight_e_systs = {}; // electron sf
  weight_m_systs = {}; // muon sf
  trigger_sf_systs = {}; // muon sf
  weight_btag60_systs = {};  
  weight_btag70_systs = {};  
  weight_btag77_systs = {};  
  weight_btag85_systs = {};  
  weight_vertex_systs = {}; //vertex weight
  th_syst_weights = {};
  trigger_sf = 1;
  
  Wy2jEventType = 0;
  Wy2jEventFSPartN = -1;
  fs_prt_id.clear();
  fs_prt_mass.clear();

  // flag of pass event selections
  pass_all = 0; // AND of all the flags
  pass_fjvt = 0; 
  pass_init = 0; // all events in derivation
  pass_trigger = 0;
  pass_triggermatch_e = 0;
  pass_triggermatch_e2 = 0;
  pass_triggermatch_e3 = 0;
  pass_triggermatch_mu = 0;
  pass_triggercheck_mu50 = 0;
  pass_triggermatch_mu2 = 0;
  pass_triggermatch_mu3 = 0;
  pass_primary_vertex = 0;
  n_primary_vertex = 0;
  mu = 0;
  pass_dq = 0;
  pass_duplicate = 0;
  pass_jetclean = 0;
  pass_onelep = 0; // W->lv
  pass_metcut = 0; // W->lv
  pass_onegam = 0; // one photon
  pass_twojet = 0; // two jets
  pass_mjj = 0; // mjj > xxx
  pass_second_lepton_veto = 1;
  pass_ly_Z_veto = 1;
  pass_dphi = 0;
  pass_dr = 0;
  pass_dr_lep2 = 0;
  pass_baseline_e = 0;
  pass_baseline_e_loosey = 0;
  pass_baseline_mu = 0;
  pass_baseline_mu_loosey = 0;
  pass_baseline_e_invb = 0;
  pass_baseline_e_loosey_invb = 0;
  pass_baseline_mu_invb = 0;
  pass_baseline_mu_loosey_invb = 0;
  pass_reco = 0;
  isBlind = 0;
  pass_Ze1e2 = 0;
  pass_Ze1e3 = 0;
  pass_Ze2e3 = 0;
  pass_Zm1m2 = 0;
  pass_Zm1m3 = 0;
  pass_Zm2m3 = 0;
  Ze1e2mass = 0;
  Ze1e3mass = 0;
  Ze2e3mass = 0;
  Zm1m2mass = 0;
  Zm1m3mass = 0;
  Zm2m3mass = 0;
  pass_z =0;

  pass_baseline_e_truth = 0;
  pass_baseline_mu_truth = 0;
  pass_baseline_e_truth_invb = 0;
  pass_baseline_mu_truth_invb = 0;
  pass_truth = 0;

  region_bits = 0;
  object_bits = 0;
  selection_bits = 0;
  pass_cra_y = 0;
  pass_cra_ly = 0;
  pass_cra_wy_BUGGED = 0;
  pass_crb_y = 0;
  pass_crb_ly = 0;
  pass_crb_wy_BUGGED = 0;
  pass_crc_y = 0;
  pass_crc_ly = 0;
  pass_crc_wy_BUGGED = 0;
  pass_sr_y = 0;
  pass_sr_ly = 0;
  pass_sr_wy_BUGGED = 0;
  pass_cra_y_truth = 0;
  pass_cra_ly_truth = 0;
  pass_cra_wy_truth_BUGGED = 0;
  pass_crb_y_truth = 0;
  pass_crb_ly_truth = 0;
  pass_crb_wy_truth_BUGGED = 0;
  pass_crc_y_truth = 0;
  pass_crc_ly_truth = 0;
  pass_crc_wy_truth_BUGGED = 0;
  pass_sr_y_truth = 0;
  pass_sr_ly_truth = 0;
  pass_sr_wy_truth_BUGGED = 0;


  // event type
  is_Wenu = 0; // event W->enu
  is_Wmunu = 0; // event W->munu 

  // variables
  pv_z = 0;

  lep_n = 0;
  lep_pt = 0;
  lep_eta = 0;
  lep_phi = 0;
  lep_rap = 0;
  lep_e = 0;
  lep_m = 0;
  lep_charge = 0;
  lep_truth_type = -1;
  lep_truth_origin = -1;

  lep2_pt = 0;
  lep2_eta = 0;
  lep2_phi = 0;
  lep2_e = 0;
  lep2_m = 0;
  lep2_charge = 0;
  lep2_same_flav = 0;
 
  e_n = 0;
  e_pt = 0;
  e_eta = 0;
  e_phi = 0;
  e_e = 0;
  e_charge = 0;
  e2_pt = 0;
  e2_eta = 0;
  e2_phi = 0;
  e2_e = 0;
  e2_charge = 0;
  e3_pt = 0;
  e3_eta = 0;
  e3_phi = 0;
  e3_e = 0;
  e3_charge = 0;
  mu_n = 0;
  mu_pt = 0;
  mu_eta = 0;
  mu_phi = 0;
  mu_e = 0;
  mu_charge = 0;
  mu2_pt = 0;
  mu2_eta = 0;
  mu2_phi = 0;
  mu2_e = 0;
  mu2_charge = 0;
  mu3_pt = 0;
  mu3_eta = 0;
  mu3_phi = 0;
  mu3_e = 0;
  mu3_charge = 0;

  
  met_x = 0;
  met_y = 0;
  met_phi = 0;
  met = 0;
  met_eta = 0;

  w_pt_BUGGED = 0;
  w_eta_BUGGED = 0;
  w_phi_BUGGED = 0;
  w_e_BUGGED = 0;
  w_m_BUGGED = 0;
  w_mt = 0;
  w_xi_BUGGED = 0;
  w2_pt_BUGGED = 0;
  w2_eta_BUGGED = 0;
  w2_phi_BUGGED = 0;
  w2_e_BUGGED = 0;
  w2_m_BUGGED = 0;
  w2_mt = 0;
  w2_xi_BUGGED = 0;

  wy_rap_BUGGED = 0;
  ly_rap =0;
  wy_phi_BUGGED = 0;
  ly_phi = 0;
  wy_m_BUGGED =0;
  ly_m =0;
  ly_e =0;
  wy_pt_BUGGED =0;
  ly_pt =0;
  wy_xi_BUGGED =0;
  ly_xi = 0;
  ll_rap = 0;
  ll_phi = 0;
  ll_m =0;
  ll_pt =0;
  ll_xi =0;

  gam_n = 0;
  gam_iso = 0;
  gam_pt = 0;
  gam_eta = 0;
  gam_phi = 0;
  gam_rap = 0;
  gam_e = 0;
  gam_xi = 0;
  lep_xi = 0;
  lep2_xi = 0;
  gam_isLoosePrime2 = 0;
  gam_isLoosePrime3 = 0;
  gam_idLoose = 0;
  gam_isLoosePrime4a = 0;
  gam_isLoosePrime5 = 0;
  gam_idTight = 0;
  gam_isoTight = 0;
  gam_isoLoose = 0;
  gam_topoETcone20 = 0;
  gam_topoETcone40 = 0;
  gam_topoETcone40_SC = 0;
  gam_pTcone20 = 0;
  gam_convtype = 0;
  gam_convtrk1nSCThits = 0;
  gam_convtrk2nSCThits = 0;
  gam_convtrk1nPixhits = 0;
  gam_convtrk2nPixhits = 0;
  gam_convR = 0;
  gam_convz = 0;
  gam_truthconvR = 0;
  gam_pointz = 0;
  gam_pointdz = 0;

  gam2_pt = 0;
  gam2_eta = 0;
  gam2_phi = 0;
  gam2_e = 0;
  gam2_xi = 0;
  gam2_bc = -1;
  gam2_isLoosePrime2 = 0;
  gam2_isLoosePrime3 = 0;
  gam2_idLoose = 0;
  gam2_isLoosePrime4a = 0;
  gam2_isLoosePrime5 = 0;
  gam2_idTight = 0;
  gam2_isoTight = 0;
  gam2_isoLoose = 0;
  gam2_topoETcone20 = 0;
  gam2_topoETcone40 = 0;
  gam2_pTcone20 = 0;
  gam2_convtype = 0;
  gam2_convtrk1nSCThits = 0;
  gam2_convtrk2nSCThits = 0;
  gam2_convtrk1nPixhits = 0;
  gam2_convtrk2nPixhits = 0;
  gam2_convR = 0;
  gam2_convz = 0;
  gam2_truthconvR = 0;
  gam2_pointz = 0;
  gam2_pointdz = 0;


  pass_vy_OR = 1;

  mu_topoetcone20 = -9999.9;
  mu_pTcone20 = -9999.9;
  mu_pTvarcone30 = -9999.9;
  mu_pTcone20_pt1000 = -9999.9;
  mu_pTcone20_pt500 = -9999.9;
  mu_pTvarcone30_pt1000 =-9999.9;
  mu_pTvarcone30_pt500 = -9999.9;
  mu_neflowisol20 = -9999.9;
  mu_idLoose = 0;
  mu_idMedium = 0;
  mu_idTight = 0;
  mu_isoPflowLoose_VarRad = 0;
  mu_isoPflowTight_VarRad = 0;
  mu2_idLoose = 0;
  mu2_idMedium = 0;
  mu2_idTight = 0;
  mu2_isoPflowLoose_VarRad = 0;
  mu2_isoPflowTight_VarRad = 0;
  mu3_idLoose = 0;
  mu3_idMedium = 0;
  mu3_idTight = 0;
  mu3_isoPflowLoose_VarRad = 0;
  mu3_isoPflowTight_VarRad = 0;
  mu_passIP = 0;
  mu_d0sig = -999.0;
  mu_z0 = -999.0;
  mu2_passIP = 0;
  mu2_d0sig = -999.0;
  mu2_z0 = -999.0;
  mu3_passIP = 0;
  mu3_d0sig = -999.0;
  mu3_z0 = -999.0;


  e_topoetcone20 = -9999.9;
  e_pTcone20 = -9999.9;
  e_pTvarcone30 = -9999.9;
  e_pTcone20_pt1000 = -9999.9;
  e_pTcone20_pt500 = -9999.9;
  e_pTvarcone30_pt1000 =-9999.9;
  e_pTvarcone30_pt500 = -9999.9;
  e_neflowisol20 = -9999.9;
  e_idLoose = 0;
  e_idMedium = 0;
  e_idTight = 0;
  e_isoTightVarRad = 0;
  e_isoLooseVarRad = 0;
  e_passIP = 0;
  e_d0sig = -999.0;
  e_z0 = -999.0;
  e2_idLoose = 0;
  e2_idMedium = 0;
  e2_idTight = 0;
  e2_isoTightVarRad = 0;
  e2_isoLooseVarRad = 0;
  e2_passIP = 0;
  e2_d0sig = -999.0;
  e2_z0 = -999.0;
  e3_idLoose = 0;
  e3_idMedium = 0;
  e3_idTight = 0;
  e3_isoTightVarRad = 0;
  e3_isoLooseVarRad = 0;
  e3_passIP = 0;
  e3_d0sig = -999.0;
  e3_z0 = -999.0;

  j_n = 0;
  j0_pt = 0;
  j0_eta = 0;
  j0_phi = 0;
  j0_rap =0;
  j0_e = 0;
  j0_JVT = 0;
  j0_FJVT = 0;
  n_bjets = 0;
  n_bjets_60 = 0;
  n_bjets_70 = 0;
  n_bjets_77 = 0;
  n_bjets_85 = 0;
  n_bjets_continuous = 0;
  n_gapjets = 0;

  j1_pt = 0;
  j1_eta = 0;
  j1_phi = 0;
  j1_rap =0;
  j1_e = 0;
  j1_JVT = 0;
  j1_FJVT = 0;

  jj_pt = 0;
  jj_eta = 0;
  jj_phi = 0;
  jj_e = 0;

  jj_m = 0;
  jj_deta = 0;
  jj_dphi = 0;
  jj_dphi_signed = 0;
  jj_drap = 0;
  jj_rap =0;
  jj_dr = 0;

  j0met_dphi = 0;
  j1met_dphi = 0;
  j0gam_dr = 0;
  j0gam_dr_min = 0;
  j1gam_dr = 0;
  j1gam_dr_min = 0;
  j0lep_dphi = 0;
  j1lep_dphi = 0;
  j0lep_dr = 0;
  j1lep_dr = 0;
  j0lep_dr2 = 0;
  j1lep_dr2 = 0;
  lepgam_dr = 0;
  lepgam_dphi_signed = 0;

  j0lep2_dr = 0;
  j1lep2_dr = 0;
  leplep2_dr = 0;

  dPhi_Wy_jj_BUGGED = 0;
  dR_Wy_jj_BUGGED = 0;
  dR_Wy_BUGGED = 0;
  dPhi_ly_jj = 0;
  dR_ly_jj = 0;
  dR_ly = 0;

  dPhi_ll_jj = 0;
  dR_ll_jj = 0;
  dR_ll = 0;

  nn_score = 0;
  nn_score_ll2 = 0;
  nn_score_l2l = 0;
  nn_truth_score = 0;

  j_pt.clear();
  j_eta.clear();
  j_phi.clear();
  j_e.clear();

}


void TreeSkeleton :: initialize_truth_leaves()
{

  e_truth_pt = 0;
  e_truth_eta = 0;
  e_truth_phi = 0;
  e_truth_e = 0;
  e_truth_charge = 0;
  e2_truth_pt = 0;
  e2_truth_eta = 0;
  e2_truth_phi = 0;
  e2_truth_e = 0;
  e2_truth_charge = 0;

  mu_truth_pt = 0;
  mu_truth_eta = 0;
  mu_truth_phi = 0;
  mu_truth_e = 0;
  mu_truth_charge = 0;
  mu2_truth_pt = 0;
  mu2_truth_eta = 0;
  mu2_truth_phi = 0;
  mu2_truth_e = 0;
  mu2_truth_charge = 0;

  nu_truth_pt = 0;
  nu_truth_eta = 0;
  nu_truth_phi = 0;
  nu_truth_e = 0;
  lepnu_truth_m = 0;

  pass_onegam_truth = 0;
  gam_truth_pt = 0;
  gam_truth_eta = 0;
  gam_truth_phi = 0;
  gam_truth_rap = 0;
  gam_truth_e = 0;
  gam_truth_xi = 0;

  gam_truth_topoETcone20 = 0;
  gam_truth_topoETcone40 = 0;
  gam_truth_pTcone20 = 0;


  gam2_truth_pt = 0;
  gam2_truth_eta = 0;
  gam2_truth_phi = 0;
  gam2_truth_e = 0;

  gam_truth_type = -1;
  gam_truth_origin = -1;
  gam_truth_type_condensed = -1;

  gam2_truth_type = -1;
  gam2_truth_origin = -1;
  gam2_truth_type_condensed = -1;

  mu_truth_type = -1;
  mu_truth_origin = -1;
  mu2_truth_type = -1;
  mu2_truth_origin = -1;
  mu3_truth_type = -1;
  mu3_truth_origin = -1;

  lep2_truth_type = -1;
  lep2_truth_origin = -1;

  mu_bc = -1;
  lep_truth = 0;

  e_truth_type = -1;
  e_truth_origin = -1;
  e2_truth_type = -1;
  e2_truth_origin = -1;
  e3_truth_type = -1;
  e3_truth_origin = -1;
  e_bc = -1;


  lep_n_truth = 0;
  e_n_truth =0;
  mu_n_truth = 0;
  pass_onelep_truth = 0;
  is_Wenu_truth = 0; // event W->enu
  pass_trigger_pt_truth = 0;
  is_Wmunu_truth = 0; // event W->munu 
  lep_truth_charge = 0;

  lep_truth_pt = 0;
  lep_truth_phi = 0;
  lep_truth_rap = 0;
  lep_truth_eta = 0;
  lep_truth_e = 0;
  lep_truth_m = 0;
  lep_truth_xi = 0;
  pass_ly_Z_veto_truth = 1;

  met_truth = 0;
  met_x_truth = 0;
  met_y_truth = 0;
  met_truth_phi = 0;

  pass_twojet_truth = 0;
  j0_truth_pt = 0;
  j0_truth_rap = 0;
  j0_truth_eta = 0;
  j0_truth_phi = 0;
  j0_truth_e = 0;
  j1_truth_pt = 0;
  j1_truth_rap = 0;
  j1_truth_eta = 0;
  j1_truth_phi = 0;
  j1_truth_e = 0;
  jj_truth_m = 0;
  jj_truth_pt = 0;
  jj_truth_drap = 0;
  jj_truth_deta = 0;
  jj_truth_dphi = 0;
  jj_truth_dphi_signed = 0;
  jj_truth_dr = 0;

  truth_ngapjets = 0;
  ly_truth_xi = 0;
  rho_truth_central = 0;
  rho_truth_forward = 0;
  n_bjets_truth = 0;
  j0gam_truth_dr = 0;
  j1gam_truth_dr = 0;
  j0lep_truth_dr = 0;
  j1lep_truth_dr = 0;
  lepgam_truth_dr = 0;
  lepgam_truth_dphi_signed = 0;
  pass_dr_truth = 0;

  j0met_truth_dphi = 0;
  j1met_truth_dphi = 0;
  pass_dphi_truth = 0;

  w_from_MET_truth_pt_BUGGED = 0;
  w_from_MET_truth_eta_BUGGED = 0;
  w_truth_mT = 0;
  w_from_MET_truth_rap_BUGGED = 0;
  w_from_MET_truth_E_BUGGED = 0;
  w_from_MET_truth_phi_BUGGED = 0;
  w_from_MET_truth_xi_BUGGED = 0;

  truth_dR_Wy_BUGGED = 0;
  wy_from_MET_truth_pt_BUGGED = 0;
  wy_from_MET_truth_m_BUGGED = 0;
  wy_from_MET_truth_eta_BUGGED = 0;
  wy_from_MET_truth_rap_BUGGED = 0;
  wy_from_MET_truth_E_BUGGED = 0;
  wy_from_MET_truth_phi_BUGGED = 0;
  wy_from_MET_truth_xi_BUGGED = 0;

  truth_dR_ly = 0;
  ly_truth_pt = 0;
  ly_truth_m = 0;
  ly_truth_eta = 0;
  ly_truth_rap = 0;
  ly_truth_e = 0;
  ly_truth_phi = 0;

  truth_dR_Wy_jj_BUGGED = 0;
  truth_dPhi_Wy_jj_BUGGED = 0;
  truth_dR_ly_jj = 0;
  truth_dPhi_ly_jj = 0;
}
