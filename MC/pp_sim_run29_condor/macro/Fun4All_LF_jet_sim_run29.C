#ifndef MACRO_FUN4ALL_LF_JET_SIM_RUN29_C
#define MACRO_FUN4ALL_LF_JET_SIM_RUN29_C

#include <filesystem>
#include <fstream>
#include <limits>
#include <iostream>
#include <string>
#include <vector>
#include <stdio.h>
#include <string.h>

#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>
#include <fun4all/Fun4AllInputManager.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>
#include <fun4all/Fun4AllOutputManager.h>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>
#include <ffamodules/HeadReco.h>
#include <ffamodules/SyncReco.h>

#include <phool/PHRandomSeed.h>
#include <phool/recoConsts.h>

#include <TSystem.h>
#include <GlobalVariables.C>
#include <G4Setup_sPHENIX.C>
#include <G4_Input.C>
#include <G4_Mbd.C>
#include <G4_CaloTrigger.C>
#include <G4_Centrality.C>
#include <G4_DSTReader.C>
#include <G4_Global.C>
#include <G4_HIJetReco.C>
#include <G4_Input.C>
#include <G4_Jets.C>
#include <G4_ParticleFlow.C>
#include <G4_Production.C>
#include <G4_TopoClusterReco.C>

#include <Trkr_Clustering.C>
#include <Trkr_LaserClustering.C>
#include <Trkr_Reco.C>
#include <Trkr_RecoInit.C>
#include <Trkr_TruthTables.C>
#include <Trkr_TpcReadoutInit.C>

#include <phgarfield/PHGarfield.h>
#include <tpcconditions/TpcConditionsReco.h>

#include <tpctrackreco/TpcCrossingFinder.h>
#include <tpctrackreco/TpcPolyClusterTrkrClusterConverter.h>
#include <tpctrackreco/TpcPolyTrackSeedConverter.h>
#include <tpctrackreco/Tpc_AssembledTrackReco.h>
#include <tpctrackreco/Tpc_ModuleTrackReco.h>
#include <tpctrackreco/Tpc_PolyClusterizer.h>
#include <tpctrackreco/Tpc_PolyTrackReco.h>
#include <tpctrackreco/Tpc_PolyTrackVertexer.h>

#include <mvtxrawhitqa/MvtxRawHitQA.h>
#include <inttrawhitqa/InttRawHitQA.h>
#include <tpcqa/TpcRawHitQA.h>
#include <trackingqa/InttClusterQA.h>
#include <trackingqa/MicromegasClusterQA.h>
#include <trackingqa/MvtxClusterQA.h>
#include <trackingqa/TpcClusterQA.h>
#include <trackingqa/SiliconSeedsQA.h>
#include <trackingqa/TpcSeedsQA.h>
#include <trackingqa/TrackFittingQA.h>
#include <trackingqa/TpcSiliconQA.h>
#include <trackingqa/VertexQA.h>
#include <trackreco/PHActsTrackProjection.h>
#include <trackreco/DSTClusterPruning.h>

#include <kfparticle_sphenix/KFParticle_sPHENIX.h>
#include <nnscalemap/nnscalemap.h>

#include <mbd/MbdReco.h>
#include <globalvertex/GlobalVertex.h>
#include <g4mbd/MbdDigitization.h>

#include <jetbase/JetReco.h>
#include <jetbase/TowerJetInput.h>
#include <jetbase/JetCalib.h>
#include <jetbase/FastJetAlgo.h>
#include <jetbackground/FastJetAlgoSub.h>
#include <jetbackground/RetowerCEMC.h>

#include <caloreco/CaloTowerCalib.h>
#include <caloreco/CaloTowerStatus.h>
#include <caloreco/RawClusterBuilderTemplate.h>
#include <caloreco/RawClusterDeadHotMask.h>
#include <caloreco/RawClusterPositionCorrection.h>

#include "KFParticle_selections.C"

using namespace KFPARTICLE;

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libfun4allutils.so)
R__LOAD_LIBRARY(libffarawobjects.so)
R__LOAD_LIBRARY(libjetbase.so)
R__LOAD_LIBRARY(libg4jets.so)
R__LOAD_LIBRARY(libjetbackground.so)
R__LOAD_LIBRARY(libcalo_reco.so)
R__LOAD_LIBRARY(libmbd.so)
R__LOAD_LIBRARY(libglobalvertex.so)
R__LOAD_LIBRARY(libg4dst.so)
R__LOAD_LIBRARY(libfun4allraw.so)
R__LOAD_LIBRARY(libg4mbd.so)
R__LOAD_LIBRARY(libmbd_io.so)
R__LOAD_LIBRARY(libPHGarfield.so)
R__LOAD_LIBRARY(libtpctrackreco.so)

void Fun4All_LF_jet_sim_run29(
    const int nEvents = 100,
    const std::string &inputFile0 = "/sphenix/user/xyu3/LFJet/list_run29/MB/g4hits.list",
    const std::string &inputFile1 = "/sphenix/user/xyu3/LFJet/list_run29/MB/dst_calo_cluster.list",
    const std::string &inputFile2 = "/sphenix/user/xyu3/LFJet/list_run29/MB/dst_truth_jet.list",
    const std::string &inputFile3 = "/sphenix/user/xyu3/LFJet/list_run29/MB/dst_mbd_epd.list",
    const std::string &inputTrackerHits = "/sphenix/user/xyu3/LFJet/list_run29/MB/dst_trkr_hit.list",
    const std::string &inputHitTruth = "/sphenix/user/xyu3/LFJet/list_run29/MB/dst_truth.list",
    const std::string &outDir = "./",
    const int nSkip = 0,
    const bool doVertexQA = true
)
{
  int data_or_mc = 1;
  KFPARTICLE::get_trigger_info = false;  // MDC2 has no real-data trigger prescales.
  KFPARTICLE::do_truth_matching = true;  // MDC2 truth recording
  KFPARTICLE::run_total_mc_truth = true; // record total MC truth information
  KFPARTICLE::output_dir = (std::filesystem::path(outDir) / "").string();

  Input::READHITS = true;

  // QA, main switch
  Enable::QA = false;

  // Global options (enabled for all enables subsystems - if implemented)
  //  Enable::ABSORBER = true;
  //  Enable::OVERLAPCHECK = true;
  //  Enable::VERBOSITY = 1;

  // Enable::MBD = true;
  // Enable::MBD_SUPPORT = true; // save hist in MBD/BBC support structure
  // Enable::MBDRECO = Enable::MBD && true;
  Enable::MBDFAKE = false;

  Enable::PIPE = true;
  Enable::PIPE_ABSORBER = false;

  // central tracking
  Enable::MVTX = true;
  Enable::MVTX_CELL = Enable::MVTX && true;
  Enable::MVTX_CLUSTER = Enable::MVTX_CELL && true;
  Enable::MVTX_QA = Enable::MVTX_CLUSTER && Enable::QA && true;

  Enable::INTT = true;
//  Enable::INTT_ABSORBER = true; // enables layerwise support structure readout
//  Enable::INTT_SUPPORT = true; // enable global support structure readout
  Enable::INTT_CELL = Enable::INTT && true;
  Enable::INTT_CLUSTER = Enable::INTT_CELL && true;
  Enable::INTT_QA = Enable::INTT_CLUSTER && Enable::QA && true;

  Enable::TPC = true;
  Enable::TPC_ABSORBER = false;
  Enable::TPC_CELL = Enable::TPC && true;
  Enable::TPC_CLUSTER = Enable::TPC_CELL && true;
  Enable::TPC_QA = Enable::TPC_CLUSTER && Enable::QA && true;

  Enable::MICROMEGAS = true;
  Enable::MICROMEGAS_CELL = Enable::MICROMEGAS && true;
  Enable::MICROMEGAS_CLUSTER = Enable::MICROMEGAS_CELL && true;
  Enable::MICROMEGAS_QA = Enable::MICROMEGAS_CLUSTER && Enable::QA && true;

  Enable::TRACKING_TRACK = (Enable::MICROMEGAS_CLUSTER && Enable::TPC_CLUSTER && Enable::INTT_CLUSTER && Enable::MVTX_CLUSTER) && true;
  Enable::GLOBAL_RECO = (Enable::MBDFAKE || Enable::MBDRECO || Enable::TRACKING_TRACK) && true;
  Enable::TRACKING_EVAL = Enable::TRACKING_TRACK && Enable::GLOBAL_RECO && true;
  Enable::TRACKING_QA = Enable::TRACKING_TRACK && Enable::QA && true;

  // only do track matching if TRACKINGTRACK is also used
  Enable::TRACK_MATCHING = Enable::TRACKING_TRACK && false;
  Enable::TRACK_MATCHING_TREE = Enable::TRACK_MATCHING && false;
  Enable::TRACK_MATCHING_TREE_CLUSTERS = Enable::TRACK_MATCHING_TREE && false;

  // set flags to simulate and correct TPC distortions, specify distortion and correction files
  //G4TPC::ENABLE_STATIC_DISTORTIONS = true;
  //G4TPC::static_distortion_filename = std::string("/sphenix/user/rcorliss/distortion_maps/2023.02/Summary_hist_mdc2_UseFieldMaps_AA_event_0_bX180961051_0.distortion_map.hist.root");
  //G4TPC::ENABLE_STATIC_CORRECTIONS = true;
  //G4TPC::static_correction_filename = std::string("/sphenix/user/rcorliss/distortion_maps/2023.02/Summary_hist_mdc2_UseFieldMaps_AA_smoothed_average.correction_map.hist.root");
  //G4TPC::ENABLE_AVERAGE_CORRECTIONS = false;

  Enable::MVTX_APPLYMISALIGNMENT = true;
  G4TRACKING::SC_CALIBMODE = false;
  // The inputs are already digitized. This setting controls downstream reconstruction.
  TRACKING::streaming_mode = false;
  TRACKING::polyseed = true;

  // Initialize Fun4All server
  Fun4AllServer *se = Fun4AllServer::instance();

  // Register input managers
  Fun4AllDstInputManager *in0 = new Fun4AllDstInputManager("G4Hits");
  in0->AddListFile(inputFile0);
  se->registerInputManager(in0);

  Fun4AllDstInputManager *in1 = new Fun4AllDstInputManager("DST_CALO_CLUSTER");
  in1->AddListFile(inputFile1);
  se->registerInputManager(in1);

  Fun4AllDstInputManager *in2 = new Fun4AllDstInputManager("DST_TRUTH_JET");
  in2->AddListFile(inputFile2);
  se->registerInputManager(in2);

  Fun4AllDstInputManager *in3 = new Fun4AllDstInputManager("DST_MBD_EPD");
  in3->AddListFile(inputFile3);
  se->registerInputManager(in3);
  auto *in_DST_TRKR_HIT = new Fun4AllDstInputManager("DST_TRKR_HIT");
  in_DST_TRKR_HIT->AddListFile(inputTrackerHits);
  se->registerInputManager(in_DST_TRKR_HIT);
  // G4Hits supplies the shared truth nodes. Read the hit-to-truth links from DST_TRUTH.
  auto *in_DST_TRUTH = new Fun4AllDstInputManager("DST_TRUTH");
  in_DST_TRUTH->BranchSelect("DST#G4TruthInfo",0);
  in_DST_TRUTH->BranchSelect("DST#PHHepMCGenEventMap",0);
  in_DST_TRUTH->BranchSelect("DST#G4HIT_BH_1",0);
  in_DST_TRUTH->AddListFile(inputHitTruth);
  se->registerInputManager(in_DST_TRUTH);


  if (in0->GetFileList().empty())
  {
    std::cerr << "No G4Hits input files in " << inputFile0 << std::endl;
    gSystem->Exit(1);
    return;
  }
  const auto &firstDST0 = in0->GetFileList().front();
  const auto RunSegment = Fun4AllUtils::GetRunSegment(firstDST0);
  const int runnumber = RunSegment.first;
  const int segment = RunSegment.second;
  if (runnumber != 29) { std::cerr << "Expected Run 29 input" << std::endl; gSystem->Exit(1); return; }

  recoConsts *rc = recoConsts::instance();
  rc->set_StringFlag("CDB_GLOBALTAG","MDC2");
  rc->set_uint64Flag("TIMESTAMP",runnumber);
  rc->set_IntFlag("RUNNUMBER", runnumber);
  rc->set_IntFlag("RUNSEGMENT", segment);

  int verbosity = 0;
  se->Verbosity(1);
  CDBInterface::instance()->Verbosity(verbosity); 
  Enable::VERBOSITY = verbosity;

  std::stringstream nice_runnumber;
  nice_runnumber << std::setw(8) << std::setfill('0') << std::to_string(runnumber);

  int rounded_up = 100 * (std::ceil((float)(runnumber+0.1) / 100));
  std::stringstream nice_rounded_up;
  nice_rounded_up << std::setw(8) << std::setfill('0') << std::to_string(rounded_up);

  int rounded_down = 100 * (std::floor((float)(runnumber+0.1) / 100));
  std::stringstream nice_rounded_down;
  nice_rounded_down << std::setw(8) << std::setfill('0') << std::to_string(rounded_down);

  std::stringstream nice_segment;
  nice_segment << std::setw(5) << std::setfill('0') << std::to_string(segment);

  std::stringstream nice_skip;
  nice_skip << std::setw(5) << std::setfill('0') << std::to_string(nSkip);

  trailer = "_" + nice_runnumber.str() + "_" + nice_segment.str() + "_" + nice_skip.str() + ".root";

  G4Init();

  //---------------------
  // GEANT4 Detector description
  //---------------------
  if (!Input::READHITS)
  {
    G4Setup();
  }
  else
  {
    LoadTrackingCDBGeometry();
  }

  //------------------
  // Detector Division
  //------------------

  // Record the denominator from the input nodes before reconstruction can discard events.
  if (run_total_mc_truth)
  {
    create_hf_directories(mc_truth_reconstruction_name, mc_truth_output_dir, mc_truth_output_file);
    save_mc_truth_info();
  }

  if ((Enable::MBD && Enable::MBDRECO) || Enable::MBDFAKE) Mbd_Reco();

  // TRKR_HITSET is already available. Keep cluster and track reconstruction only.
  if(Enable::TRACKING_TRACK)
    {
      TrackingInit();
    }
  if (Enable::MVTX_CLUSTER) Mvtx_Clustering();
  if (Enable::INTT_CLUSTER) Intt_Clustering();
  if (Enable::TPC_CLUSTER)
    {
      if(G4TPC::ENABLE_DIRECT_LASER_HITS || G4TPC::ENABLE_CENTRAL_MEMBRANE_HITS)
        {
          TPC_LaserClustering();
        }
      else
        {
          if(!TRACKING::polyseed)
            {
              TPC_Clustering();
            }
        }
      }
  if (Enable::MICROMEGAS_CLUSTER) Micromegas_Clustering();

  if (Enable::TPC_CLUSTER && Enable::TRACKING_TRACK)
  {
    Tracking_Reco();
    build_truthreco_tables();

    if (run_total_mc_truth)
    {
      create_hf_directories(mc_track_match_reconstruction_name, mc_track_match_output_dir, mc_track_match_output_file);
      save_mc_tracking_info();
    }
  }

  // Process calo calib
  Fun4AllInputManager *ingeo = new Fun4AllRunNodeInputManager("DST_GEO");
  std::string geoLocation = CDBInterface::instance()->getUrl("calo_geo");
  ingeo->AddFile(geoLocation);
  se->registerInputManager(ingeo);

  CaloTowerStatus *statusEMC = new CaloTowerStatus("CEMCSTATUS");
  statusEMC->set_detector_type(CaloTowerDefs::CEMC);
  std::string calibName_hotMap = "CEMC_hotTowers_status";
  std::string calibdir = CDBInterface::instance()->getUrl(calibName_hotMap);
  statusEMC->set_directURL_hotMap(calibdir);
  se->registerSubsystem(statusEMC);

  CaloTowerStatus *statusHCalIn = new CaloTowerStatus("HCALINSTATUS");
  statusHCalIn->set_detector_type(CaloTowerDefs::HCALIN);
  se->registerSubsystem(statusHCalIn);

  CaloTowerStatus *statusHCALOUT = new CaloTowerStatus("HCALOUTSTATUS");
  statusHCALOUT->set_detector_type(CaloTowerDefs::HCALOUT);
  se->registerSubsystem(statusHCALOUT);

  CaloTowerCalib *calibEMC = new CaloTowerCalib("CEMCCALIB");
  calibEMC->set_detector_type(CaloTowerDefs::CEMC);
  se->registerSubsystem(calibEMC);

  CaloTowerCalib *calibOHCal = new CaloTowerCalib("HCALOUT");
  calibOHCal->set_detector_type(CaloTowerDefs::HCALOUT);
  se->registerSubsystem(calibOHCal);

  CaloTowerCalib *calibIHCal = new CaloTowerCalib("HCALIN");
  calibIHCal->set_detector_type(CaloTowerDefs::HCALIN);
  se->registerSubsystem(calibIHCal);

  // MBD vertex reco
  //MbdDigitization *mbddigit = new MbdDigitization();
  //se->registerSubsystem(mbddigit);

  MbdReco *mbdreco = new MbdReco();
  se->registerSubsystem(mbdreco);

  // Keep the truth denominator and track matching upstream of the PV veto.
  Global_Reco();
  register_lfjet_vertex(doVertexQA);
  const GlobalVertex::VTXTYPE vertex_type = GlobalVertex::SVTX;

  // Jet reco
  std::string jetreco_input_prefix = "TOWERINFO_CALIB";
  
  RetowerCEMC *_retowerCEMC;
  _retowerCEMC = new RetowerCEMC();
  _retowerCEMC->Verbosity(verbosity);
  _retowerCEMC->set_towerinfo(true);
  _retowerCEMC->set_frac_cut(1);  // fraction of retower that must be masked to mask the full retower. 1=do not apply extra masking
  _retowerCEMC->set_do_rescale(false); // not scale the retowered towers up to account for dead area
  _retowerCEMC->set_towerNodePrefix(jetreco_input_prefix);
  se->registerSubsystem(_retowerCEMC);

  JetReco *_jetRecoUnsub = new JetReco();
  TowerJetInput *incemc = new TowerJetInput(Jet::CEMC_TOWERINFO_RETOWER, jetreco_input_prefix);
  TowerJetInput *inihcal = new TowerJetInput(Jet::HCALIN_TOWERINFO, jetreco_input_prefix);
  TowerJetInput *inohcal = new TowerJetInput(Jet::HCALOUT_TOWERINFO, jetreco_input_prefix);
  incemc->set_GlobalVertexType(vertex_type);
  inihcal->set_GlobalVertexType(vertex_type);
  inohcal->set_GlobalVertexType(vertex_type);
  _jetRecoUnsub->add_input(incemc);
  _jetRecoUnsub->add_input(inihcal);
  _jetRecoUnsub->add_input(inohcal);
  for (int ir = 0; ir < doUnsubJet_radius.size(); ++ir) {
    _jetRecoUnsub->add_algo(new FastJetAlgoSub(Jet::ANTIKT, doUnsubJet_radius[ir]), "AntiKt_unsubtracted_r0" + std::to_string((int)(10*doUnsubJet_radius[ir])));
  }
  _jetRecoUnsub->set_algo_node("ANTIKT");
  _jetRecoUnsub->set_input_node("TOWER");
  _jetRecoUnsub->Verbosity(verbosity);
  se->registerSubsystem(_jetRecoUnsub);

  // Jet energy scale calibration (new method: first pass in (reco pT, EMfrac) x
  // residual (z-vertex, eta) correction). The calibration file is read locally
  // (not from the CDB yet); it holds all radii, each JetCalib instance picks its
  // own radius's objects.
  std::string jesCalibFile = "/sphenix/user/hanpuj/JES_MC_Calibration/offline/JES_Calibration_Final.root";
  for (int ir = 0; ir < doUnsubJet_radius.size(); ++ir) {
    int r10 = (int)(10 * doUnsubJet_radius[ir]);
    JetCalib *jetCalib = new JetCalib("JetCalib0" + std::to_string(r10));
    jetCalib->set_InputNode("AntiKt_unsubtracted_r0" + std::to_string(r10));
    jetCalib->set_OutputNode("AntiKt_unsubtracted_r0" + std::to_string(r10) + "_calib");
    jetCalib->set_JetRadius(doUnsubJet_radius[ir]);
    jetCalib->set_ApplyResidualCalib(true);  // z-vertex + eta residual correction
    jetCalib->set_CalibFile(jesCalibFile);   // local file; remove once the CDB payload is updated
    se->registerSubsystem(jetCalib);
  }

  if (run_pipi_reco)
      create_hf_directories(pipi_reconstruction_name, pipi_output_dir, pipi_output_reco_file);
  if (run_pipi_likesign_reco)
      create_hf_directories(pipi_likesign_reconstruction_name, pipi_likesign_output_dir, pipi_likesign_output_reco_file);
  if (run_Kpi_reco)
      create_hf_directories(Kpi_reconstruction_name, Kpi_output_dir, Kpi_output_reco_file);
  if (run_KK_reco)
      create_hf_directories(KK_reconstruction_name, KK_output_dir, KK_output_reco_file);
  if (run_ppi_reco)
      create_hf_directories(ppi_reconstruction_name, ppi_output_dir, ppi_output_reco_file);
  if (run_ppi_likesign_reco)
      create_hf_directories(ppi_likesign_reconstruction_name, ppi_likesign_output_dir, ppi_likesign_output_reco_file);
  if (run_ee_reco)
      create_hf_directories(ee_reconstruction_name, ee_output_dir, ee_output_reco_file);
  if (run_jet_reco)
      create_hf_directories(jet_reconstruction_name, jet_output_dir, jet_output_reco_file);
  
  if (run_pipi_reco || run_pipi_likesign_reco || run_Kpi_reco || run_KK_reco || run_ppi_reco || run_ppi_likesign_reco || run_ee_reco)
        init_kfp_dependencies();

  if (run_pipi_reco)
      reconstruct_pipi_mass();
  if (run_pipi_likesign_reco)
      reconstruct_pipi_likesign_mass();
  if (run_Kpi_reco)
      reconstruct_Kpi_mass();
  if (run_KK_reco)
      reconstruct_KK_mass();
  if (run_ppi_reco)
      reconstruct_ppi_mass();
  if (run_ppi_likesign_reco)
      reconstruct_ppi_likesign_mass();
  if (run_ee_reco)
      reconstruct_ee_mass();
  if (run_jet_reco)
      save_jet_info(data_or_mc);

  se->skip(nSkip);
  const int runStatus = se->run(nEvents);
  std::cout << "Grouped DST events processed: " << se->EventCounter()
            << " (Fun4All run status " << runStatus << ")" << std::endl;
  se->End();
  se->PrintTimer();
  CDBInterface::instance()->Print();

  if (run_pipi_reco)
      end_kfparticle(pipi_output_reco_file, pipi_output_dir);
  if (run_pipi_likesign_reco)
      end_kfparticle(pipi_likesign_output_reco_file, pipi_likesign_output_dir);
  if (run_Kpi_reco)
      end_kfparticle(Kpi_output_reco_file, Kpi_output_dir);
  if (run_KK_reco)
      end_kfparticle(KK_output_reco_file, KK_output_dir);
  if (run_ppi_reco)
      end_kfparticle(ppi_output_reco_file, ppi_output_dir);
  if (run_ppi_likesign_reco)
      end_kfparticle(ppi_likesign_output_reco_file, ppi_likesign_output_dir);
  if (run_ee_reco)
      end_kfparticle(ee_output_reco_file, ee_output_dir);
  if (run_jet_reco)
      end_kfparticle(jet_output_reco_file, jet_output_dir);
  if (doVertexQA)
      end_kfparticle(vertex_qa_output_reco_file, vertex_qa_output_dir);
  if (run_total_mc_truth)
  {
    end_kfparticle(mc_truth_output_file, mc_truth_output_dir);
    end_kfparticle(mc_track_match_output_file, mc_track_match_output_dir);
  }

  gSystem->Exit(0);
  return;
}
#endif
