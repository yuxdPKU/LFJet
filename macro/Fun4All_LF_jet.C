#include <fun4all/Fun4AllUtils.h>
#include <G4_ActsGeom.C>
#include <G4_Magnet.C>
#include <G4_Mbd.C>
#include <GlobalVariables.C>
#include <Trkr_Clustering.C>
#include <Trkr_LaserClustering.C>
#include <Trkr_Reco.C>
#include <Trkr_RecoInit.C>
#include <Trkr_TpcReadoutInit.C>
#include <QA.C>
#include <Calo_Calib.C>

#include <ffamodules/CDBInterface.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>
#include <fun4all/Fun4AllInputManager.h>
#include <fun4all/Fun4AllOutputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>

#include <phool/recoConsts.h>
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

#include <mbd/MbdReco.h>
#include <globalvertex/GlobalVertex.h>
#include <GlobalVariables.C>
#include <G4_Global.C>

#include <jetbase/JetReco.h>
#include <jetbase/TowerJetInput.h>
#include <jetbackground/RetowerCEMC.h>
#include <jetbase/JetCalib.h>

#include <jetbackground/FastJetAlgoSub.h>
#include <jetbackground/BeamBackgroundFilterAndQA.h>

#include <Calo_Calib.C>
#include <jetbackground/TimingCut.h>

#include <kfparticle_sphenix/KFParticle_sPHENIX.h>

#include <stdio.h>
#include <algorithm>
#include <memory>
#include <filesystem>

#include "KFParticle_selections.C"

#include <nnscalemap/nnscalemap.h>

using namespace KFPARTICLE;

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libphool.so)
R__LOAD_LIBRARY(libcdbobjects.so)
R__LOAD_LIBRARY(libjetbase.so)
R__LOAD_LIBRARY(libjetbackground.so)
R__LOAD_LIBRARY(libmbd.so)
R__LOAD_LIBRARY(libglobalvertex.so)
R__LOAD_LIBRARY(libffarawobjects.so)
R__LOAD_LIBRARY(libg4jets.so)
R__LOAD_LIBRARY(libPHGarfield.so)
R__LOAD_LIBRARY(libtpctrackreco.so)

bool DoUnpacking = false;
bool DoClustering = false;
bool DoSeeding = false;
bool DoFitting = false;

void CheckDstType(const std::string inputDST)
{
    if (inputDST.find("DST_STREAMING_EVENT") != std::string::npos
     || inputDST.find("DST_COMBINED") != std::string::npos)
    {
        DoUnpacking = true;
        DoClustering = true;
        DoSeeding = true;
        DoFitting = true;
    }
    else if (inputDST.find("DST_TRKR_SEED") != std::string::npos)
    {
        DoUnpacking = false;
        DoClustering = false;
        DoSeeding = false;
        DoFitting = true;
    }
    else if (inputDST.find("DST_TRKR_TRACKS") != std::string::npos)
    {
        DoUnpacking = false;
        DoClustering = false;
        DoSeeding = false;
        DoFitting = false;
    }
    return;
}

std::string GetRunInfo(const std::string &filename)
{
    const std::vector<std::string> runspecies_patterns = {"run2pp", "run3pp", "run3auau", "run3oo"};

    boost::char_separator<char> sep("_");
    boost::tokenizer<boost::char_separator<char>> tok(filename, sep);

    for (const auto &t : tok)
    {
        for (const auto &pattern : runspecies_patterns)
        {
            if (t == pattern)
            {
                return t;
            }
        }
    }

    std::cout << "Cannot extract run info from filename!" << std::endl;
    return "";
}

void Fun4All_LF_jet(const int nEvents = 20,
                const std::string trackInput = "/sphenix/u/xyu3/workarea/LFJet/track_list_run3pp_ana591/79510/run3pp-00079510-calo-00000-00000.list",
                const std::string seedInput = "/sphenix/u/xyu3/workarea/LFJet/seed_list_run3pp_ana591/79510/run3pp-00079510-calo-00000-00000.list",
                const std::string outDir = "./",
                const bool use_jetcalo = false,
                const bool use_calofitting = true,
                const bool doVertexQA = true,
                const int nSkip = 0,
                const bool convertSeeds = false)
{
    auto *se = Fun4AllServer::instance();
    se->Verbosity(1);
    auto *rc = recoConsts::instance();

    const auto queueInput = [](Fun4AllDstInputManager &manager, const std::string &input)
    {
        const auto extension = std::filesystem::path(input).extension();
        if (extension == ".list")
        {
            return manager.AddListFile(input);
        }
        return extension == ".root" ? manager.AddFile(input) : -1;
    };

    auto tracks = std::make_unique<Fun4AllDstInputManager>("TrackInputManager");
    auto seeds = std::make_unique<Fun4AllDstInputManager>("SeedInputManager");
    if (queueInput(*tracks, trackInput) != 0 || tracks->GetFileList().empty() ||
        queueInput(*seeds, seedInput) != 0 || seeds->GetFileList().empty())
    {
        std::cerr << "Could not read Track or Seed input. Each must be a .list or .root: "
                  << trackInput << " and " << seedInput << std::endl;
        gSystem->Exit(1);
        return;
    }

    const std::string firstTrack = tracks->GetFileList().front();
    const auto &firstSeed = seeds->GetFileList().front();
    const auto trackRunSegment = Fun4AllUtils::GetRunSegment(firstTrack);
    const auto seedRunSegment = Fun4AllUtils::GetRunSegment(firstSeed);
    const bool trackIsList = std::filesystem::path(trackInput).extension() == ".list";
    const bool seedIsList = std::filesystem::path(seedInput).extension() == ".list";
    const int runnumber = trackRunSegment.first;
    const int segment = trackIsList && !seedIsList ? seedRunSegment.second : trackRunSegment.second;
    const std::string runspecies = GetRunInfo(firstTrack);
    const bool useCaloInput = use_calofitting || use_jetcalo;
    const auto inGroup = [&](decltype(seeds->GetFileList()) files, const std::string &dstPrefix)
    {
        return std::all_of(files.begin(), files.end(), [&](const std::string &file)
        {
            const auto path = std::filesystem::path(file);
            if (path.extension() != ".root" || path.filename().string().rfind(dstPrefix, 0) != 0)
            {
                return false;
            }
            const auto runseg = Fun4AllUtils::GetRunSegment(file);
            return runseg.first == runnumber &&
                   (!useCaloInput || runseg.second / 100 == segment / 100);
        });
    };

    if (runnumber <= 0 || runspecies.empty() || seedRunSegment.first != runnumber ||
        (trackIsList == seedIsList && trackRunSegment != seedRunSegment) ||
        !inGroup(tracks->GetFileList(), "DST_TRKR_TRACKS_") ||
        !inGroup(seeds->GetFileList(), "DST_TRKR_SEED_"))
    {
        std::cerr << "Expected aligned Track and Seed inputs from the same run"
                  << (useCaloInput ? " and Calo group: " : ": ")
                  << trackInput << " and " << seedInput << std::endl;
        gSystem->Exit(1);
        return;
    }

    CheckDstType(firstTrack);
    // Opening the queued head lets Fun4All apply nSkip to the Track stream.
    if (tracks->fileopen(firstTrack) != 0 || seeds->fileopen(firstSeed) != 0)
    {
        gSystem->Exit(1);
        return;
    }
    se->registerInputManager(tracks.release());
    se->registerInputManager(seeds.release());
    std::cout << "Track input: " << trackInput << '\n'
              << "Seed input: " << seedInput << std::endl;

    rc->set_IntFlag("RUNNUMBER", runnumber);
    rc->set_IntFlag("RUNSEGMENT", segment);
    rc->set_uint64Flag("TIMESTAMP", runnumber);

    Enable::CDB = true;
    rc->set_StringFlag("CDB_GLOBALTAG", firstTrack.find("run3pp_ana591_2026p007_v001") != std::string::npos ? "2026p007" : "newcdbtag");
    rc->set_uint64Flag("TIMESTAMP", runnumber);

    std::stringstream nice_runnumber;
    nice_runnumber << std::setw(8) << std::setfill('0') << to_string(runnumber);

    int rounded_up = 100 * (std::ceil((float)(runnumber+0.1) / 100));
    std::stringstream nice_rounded_up;
    nice_rounded_up << std::setw(8) << std::setfill('0') << to_string(rounded_up);

    int rounded_down = 100 * (std::floor((float)(runnumber+0.1) / 100));
    std::stringstream nice_rounded_down;
    nice_rounded_down << std::setw(8) << std::setfill('0') << to_string(rounded_down);

    std::stringstream nice_segment;
    nice_segment << std::setw(5) << std::setfill('0') << to_string(segment);

    std::stringstream nice_skip;
    nice_skip << std::setw(5) << std::setfill('0') << to_string(nSkip);

    if (use_calofitting)
    {
        int ratio_nCalo_over_nTrkr = 100; // number of events per calo DST divided by number of events per tracking DST
        std::stringstream nice_segment_calo;
        nice_segment_calo << std::setw(5) << std::setfill('0') << to_string(segment / ratio_nCalo_over_nTrkr);

        std::string calo_anacdbver = "pro001_pcdb001_v001";
        std::string calo_file = "";
        calo_file = "/sphenix/lustre01/sphnxpro/production/" + runspecies + "/physics/" + calo_anacdbver + "/DST_CALOFITTING/run_" + nice_rounded_down.str() + "_" + nice_rounded_up.str() + "/DST_CALOFITTING_" + runspecies + "_" + calo_anacdbver + "-" + nice_runnumber.str() + "-" + nice_segment_calo.str() + ".root";
        std::cout << "Input calo DST: " << calo_file << std::endl;

        auto hitsincalo = new Fun4AllDstInputManager("CaloInputManager");
        if (hitsincalo->fileopen(calo_file) != 0)
        {
            std::cerr << "Could not open the grouped Calo DST " << calo_file << std::endl;
            gSystem->Exit(1);
            return;
        }
        se->registerInputManager(hitsincalo);
    }

    if (use_jetcalo)
    {
        int ratio_nJet_over_nTrkr = 100; // The skim preserves the input Calo segment number.
        std::stringstream nice_segment_jet;
        nice_segment_jet << std::setw(5) << std::setfill('0') << to_string(segment / ratio_nJet_over_nTrkr);

        std::string jet_anacdbver = "pro001_2025p012_v001";
        std::string jet_file = "";
        jet_file = "/sphenix/lustre01/sphnxpro/production/" + runspecies + "/physics/" + jet_anacdbver + "/DST_JETCALO/run_" + nice_rounded_down.str() + "_" + nice_rounded_up.str() + "/DST_JETCALO_" + runspecies + "_" + jet_anacdbver + "-" + nice_runnumber.str() + "-" + nice_segment_jet.str() + ".root";
        std::cout << "Input jet DST: " << jet_file << std::endl;

        auto hitsinjet = new Fun4AllDstInputManager("DST_JETCALO");
        if (hitsinjet->fileopen(jet_file) != 0 || hitsinjet->HasSyncObject() != 1)
        {
            std::cerr << "Could not open DST_JETCALO with its Sync object: " << jet_file << std::endl;
            gSystem->Exit(1);
            return;
        }
        se->registerInputManager(hitsinjet);
    }

    std::string geofile = CDBInterface::instance()->getUrl("Tracking_Geometry");

    Fun4AllRunNodeInputManager *ingeo = new Fun4AllRunNodeInputManager("GeoIn");
    ingeo->AddFile(geofile);
    se->registerInputManager(ingeo);

    // set flags
    TRACKING::streaming_mode = true;

    Enable::MVTX_APPLYMISALIGNMENT = true;
    ACTSGEOM::mvtx_applymisalignment = Enable::MVTX_APPLYMISALIGNMENT;

    // distortion calibration mode
    /*
     * set to true to enable residuals in the TPC with
     * TPC clusters not participating to the ACTS track fit
     */
    G4TRACKING::SC_CALIBMODE = false;

    TpcReadoutInit(runnumber);
    // these lines show how to override the drift velocity and time offset values set in TpcReadoutInit
    // G4TPC::tpc_drift_velocity_reco = 0.0073844; // cm/ns
    // TpcClusterZCrossingCorrection::_vdrift = G4TPC::tpc_drift_velocity_reco;
    // G4TPC::tpc_tzero_reco = -5*50;  // ns
    std::cout << " run: " << runnumber << " samples: " << TRACKING::reco_tpc_maxtime_sample << " pre: " << TRACKING::reco_tpc_time_presample << " vdrift: " << G4TPC::tpc_drift_velocity_reco << std::endl;

    G4TPC::REJECT_LASER_EVENTS = true;
    // Flag for running the tpc hit unpacker with zero suppression on
    TRACKING::tpc_zero_supp = true;

    G4TPC::sampa_tzero_bias = 0;

    TRACKING::use_slim_tracks = true;

    G4TPC::ENABLE_MODULE_EDGE_CORRECTIONS = false;

    // to turn on the default static corrections, enable the two lines below
    G4TPC::ENABLE_STATIC_CORRECTIONS = false;
    G4TPC::USE_PHI_AS_RAD_STATIC_CORRECTIONS = false;

    // to turn on the average corrections, enable the three lines below
    // note: these are designed to be used only if static corrections are also applied
    G4TPC::ENABLE_AVERAGE_CORRECTIONS = false;
    G4TPC::USE_PHI_AS_RAD_AVERAGE_CORRECTIONS = false;
    // to use a custom file instead of the database file:
    G4TPC::average_correction_filename = CDBInterface::instance()->getUrl("TPC_LAMINATION_FIT_CORRECTION");

    G4MAGNET::magfield_rescale = 1;
    TrackingInit();

    output_dir = (std::filesystem::path(outDir) / "").string();
    trailer = "_" + nice_runnumber.str() + "_" + nice_segment.str() + "_" + nice_skip.str() + ".root";

    if (DoUnpacking)
    {
        for (int felix = 0; felix < 6; felix++)
        {
            Mvtx_HitUnpacking(std::to_string(felix));
        }
        for (int server = 0; server < 8; server++)
        {
            Intt_HitUnpacking(std::to_string(server));
        }
        std::ostringstream ebdcname;
        if (runspecies == "run3pp" || runspecies == "run3auau" || runspecies == "run3oo")
        {
            for (int ebdc = 0; ebdc < 24; ebdc++)
            {
                for (int endpoint = 0; endpoint < 2; endpoint++)
                {
                    ebdcname.str("");
                    if (ebdc < 10)
                    {
                        ebdcname << "0";
                    }
                    ebdcname << ebdc << "_" << endpoint;
                    Tpc_HitUnpacking(ebdcname.str());
                }
            }
        }
        if (runspecies == "run2pp")
        {
            for (int ebdc = 0; ebdc < 24; ebdc++)
            {
                ebdcname.str("");
                if (ebdc < 10)
                {
                    ebdcname << "0";
                }
                ebdcname << ebdc;
                Tpc_HitUnpacking(ebdcname.str());
            }
        }

        Micromegas_HitUnpacking();

        //se->registerSubsystem(new MvtxRawHitQA);
        //se->registerSubsystem(new InttRawHitQA);
        //se->registerSubsystem(new TpcRawHitQA);
    }

    if (DoClustering)
    {
        Mvtx_Clustering();

        Intt_Clustering();

        Tpc_LaserEventIdentifying();

        //TPC_Clustering_run2pp();

        Micromegas_Clustering();

        Reject_Laser_Events();

        //se->registerSubsystem(new MvtxClusterQA);
        //se->registerSubsystem(new InttClusterQA);
        //se->registerSubsystem(new TpcClusterQA);
        //se->registerSubsystem(new MicromegasClusterQA);
    }

    if (DoSeeding)
    {
        Tracking_Reco_SiliconSeed_run2pp();

        auto *converter = new TrackSeedTrackMapConverter("SiliconSeedToSvtxTrackMap");
        converter->setTrackSeedName("SiliconTrackSeedContainer");
        converter->setTrackMapName("SiliconSvtxTrackMap");
        converter->setClusterMapName("TRKR_CLUSTER");
        se->registerSubsystem(converter);

        auto *finder_svx = new PHSimpleVertexFinder("SiliconVertexFinder");
        finder_svx->Verbosity(0);
        finder_svx->setDcaCut(0.5);
        finder_svx->setTrackPtCut(0.1);
        finder_svx->setBeamSpotCutX(-0.2, 0.2);
        finder_svx->setBeamSpotCutY(-0.2, 0.2);
        finder_svx->setRequireMVTX(true);
        finder_svx->setNmvtxRequired(2);
        finder_svx->setRequireINTT(true);
        finder_svx->setNinttRequired(1);
        finder_svx->setTrackQualityCut(10000000000.0);
        finder_svx->setOutlierPairCut(0.75);
        finder_svx->setTrackMapName("SiliconSvtxTrackMap");
        finder_svx->setVertexMapName("SiliconSvtxVertexMap");
        se->registerSubsystem(finder_svx);

        se->registerSubsystem(new TpcConditionsReco());
        // Shared drift model for the crossing finder and the polyclusterizer;
        // must be registered after TpcConditionsReco and before the polyseeding modules.
        auto *garfield = new PHGarfield();
        se->registerSubsystem(garfield);

        se->registerSubsystem(new Tpc_ModuleTrackReco());     // makes TPC_MODULETRACKS
        se->registerSubsystem(new Tpc_AssembledTrackReco());  // makes TPC_ASSEMBLEDTRACKS

        auto *crossingFinder = new TpcCrossingFinder();
        crossingFinder->Verbosity(0);
        crossingFinder->setInputNodeName("TPC_ASSEMBLEDTRACKS");
        crossingFinder->setOutputNodeName("TPC_CROSSING_DECISIONS");
        crossingFinder->setVertexMapNodeName("SiliconSvtxVertexMap");  // optional, configurable
        se->registerSubsystem(crossingFinder);

        auto *cluster = new Tpc_PolyClusterizer();  // makes TPC_POLYCLUSTERS
        se->registerSubsystem(cluster);

        se->registerSubsystem(new Tpc_PolyTrackReco());      // makes TPC_POLYTRACKS
        se->registerSubsystem(new Tpc_PolyTrackVertexer());  // makes TPC_POLYTRACKVERTICES

        se->registerSubsystem(new TpcPolyTrackSeedConverter());           // converts TPC_POLYTRACKS to TpcTrackSeed
        se->registerSubsystem(new TpcPolyClusterTrkrClusterConverter());  // converts TPC_POLYCLUSTERS to TRKR_CLUSTER

        Tracking_Reco_TrackMatching_run2pp();

        auto *clusterPruner = new DSTClusterPruning("DSTClusterPruning");
        clusterPruner->pruneAllSeeds();
        se->registerSubsystem(clusterPruner);
    }

    if (DoFitting)
    {
        Tracking_Reco_SiTpcTrackMatching_run2pp("TRKR_CLUSTER_SEED");
        Tracking_Reco_TrackFit_run2pp("", "TRKR_CLUSTER_SEED");
        Tracking_Reco_Vertex_run2pp("TRKR_CLUSTER_SEED");

        //se->registerSubsystem(new TpcSiliconQA);
        //se->registerSubsystem(new TrackFittingQA);
        //se->registerSubsystem(new VertexQA);
    }

    if (useCaloInput)
    {
        std::cout << "Begin my calo reco" << std::endl;

        MbdReco *mbdreco = new MbdReco();
        se->registerSubsystem(mbdreco);

        Process_Calo_Calib();

        Global_Reco();
        register_lfjet_vertex(doVertexQA);

        if (run_ee_reco)
        {
          bool doEMcalRadiusCorr = true;
          auto projection = new PHActsTrackProjection("CaloProjection");
          if (doEMcalRadiusCorr)
          {
              projection->setLayerRadius(SvtxTrack::CEMC, cemc_proj_radius);
          }
          se->registerSubsystem(projection);
        }

        const GlobalVertex::VTXTYPE vertex_type = GlobalVertex::SVTX;

        //JetReco//
        std::vector<float> doUnsubJet_radius = {0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8};
      
        std::string jetreco_input_prefix = "TOWERINFO_CALIB";
        RetowerCEMC *_retowerCEMC;
        _retowerCEMC = new RetowerCEMC();
        _retowerCEMC->Verbosity(0);
        _retowerCEMC->set_towerinfo(true);
        _retowerCEMC->set_frac_cut(0.5); //fraction of retower that must be masked to mask the full retower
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
        _jetRecoUnsub->Verbosity(0);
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
      
        TimingCut* tc = new TimingCut("AntiKt_unsubtracted_r04", "TimingCutModule", false, "TOWERINFO_CALIB_HCALOUT");
        se->registerSubsystem(tc);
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
    if (useCaloInput && run_jet_reco)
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
    if (useCaloInput && run_jet_reco)
        save_jet_info();

    se->skip(nSkip);
    const int runStatus = se->run(nEvents);
    const bool emptyGroupedRun = se->EventCounter() == 0;
    std::cout << "Grouped DST events processed: " << se->EventCounter()
              << " (Fun4All run status " << runStatus << ")" << std::endl;
    se->End();
    se->PrintTimer();
    CDBInterface::instance()->Print();

    /*
    TString qaname = output_dir + "qaOut/HIST_" + nice_runnumber.str() + "_" + nice_segment.str() + "_" + nice_skip.str() + "_QA.root";
    std::string makeDirectory = "mkdir -p " + output_dir + "qaOut";
    if (run_pipi_reco)
    {
        qaname = pipi_output_dir + "qaOut/HIST_" + nice_runnumber.str() + "_" + nice_segment.str() + "_" + nice_skip.str() + "_QA.root";
        makeDirectory = "mkdir -p " + pipi_output_dir + "qaOut";
    }
    else if (run_pipi_likesign_reco)
    {
        qaname = pipi_likesign_output_dir + "qaOut/HIST_" + nice_runnumber.str() + "_" + nice_segment.str() + "_" + nice_skip.str() + "_QA.root";
        makeDirectory = "mkdir -p " + pipi_likesign_output_dir + "qaOut";
    }
    else if (run_Kpi_reco)
    {
        qaname = Kpi_output_dir + "qaOut/HIST_" + nice_runnumber.str() + "_" + nice_segment.str() + "_" + nice_skip.str() + "_QA.root";
        makeDirectory = "mkdir -p " + Kpi_output_dir + "qaOut";
    }
    else if (run_KK_reco)
    {
        qaname = KK_output_dir + "qaOut/HIST_" + nice_runnumber.str() + "_" + nice_segment.str() + "_" + nice_skip.str() + "_QA.root";
        makeDirectory = "mkdir -p " + KK_output_dir + "qaOut";
    }
    else if (run_ppi_reco)
    {
        qaname = ppi_output_dir + "qaOut/HIST_" + nice_runnumber.str() + "_" + nice_segment.str() + "_" + nice_skip.str() + "_QA.root";
        makeDirectory = "mkdir -p " + ppi_output_dir + "qaOut";
    }
    else if (run_ppi_likesign_reco)
    {
        qaname = ppi_likesign_output_dir + "qaOut/HIST_" + nice_runnumber.str() + "_" + nice_segment.str() + "_" + nice_skip.str() + "_QA.root";
        makeDirectory = "mkdir -p " + ppi_likesign_output_dir + "qaOut";
    }
    else if (run_ee_reco)
    {
        qaname = ee_output_dir + "qaOut/HIST_" + nice_runnumber.str() + "_" + nice_segment.str() + "_" + nice_skip.str() + "_QA.root";
        makeDirectory = "mkdir -p " + ee_output_dir + "qaOut";
    }
    std::cout << "Output QA file: " << qaname << std::endl;
    system(makeDirectory.c_str());
    std::string qaOutputFileName(qaname.Data());
    QA_Output(qaOutputFileName);
    */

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
    if (useCaloInput && run_jet_reco)
        end_kfparticle(jet_output_reco_file, jet_output_dir);
    if (useCaloInput && doVertexQA)
        end_kfparticle(vertex_qa_output_reco_file, vertex_qa_output_dir);

    delete se;

    std::cout << "Finished" << std::endl;
    gSystem->Exit(emptyGroupedRun ? 1 : 0);
}
