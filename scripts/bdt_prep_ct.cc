#include <cstdlib>
#include <iostream>
#include <string>

#include "TFile.h"
#include "TMVA/Config.h"
#include "TMVA/DataLoader.h"
#include "TMVA/Factory.h"
#include "TMVA/TMVAGui.h"
#include "TMVA/Tools.h"
#include "TROOT.h"
#include "TString.h"
#include "TTree.h"

#include <boost/filesystem.hpp>
#include <boost/program_options.hpp>

namespace po = boost::program_options;

// struct MVAVariables {
//     std::vector<const char *> names;
//     std::vector<char> types;
// };
//
// TMVA::DataLoader *prepare_loader(TMVA::DataLoader *loader,
//                                  MVAVariables variables) {
//     return loader;
// }

void bdt_prep_ct(std::string in_file, std::string out_file) {
    std::unique_ptr<TFile> input{TFile::Open(in_file.c_str(), "READ")};

    if (!input || input->IsZombie()) {
        throw std::runtime_error("ERROR: could not open file");
    }

    std::unique_ptr<TFile> output{TFile::Open(out_file.c_str(), "RECREATE")};
    if (!output || output->IsZombie()) {
        throw std::runtime_error("ERROR: could not open file");
    }

    TTree *t_Signal = input->Get<TTree>("bdt/SignalTree");
    if (!t_Signal || t_Signal->IsZombie()) {
        throw std::runtime_error("ERROR: could not read Signal tree");
    }

    TTree *t_Background = input->Get<TTree>("bdt/BackgroundTree");
    if (!t_Background || t_Background->IsZombie()) {
        throw std::runtime_error("ERROR: could not read Background tree");
    }

    double SignalWeight = 1.0;
    double BackgroundWeight = 1.0;

    TMVA::Factory *factory = new TMVA::Factory("ct_test_bdt", output.get());
    TMVA::DataLoader *loader = new TMVA::DataLoader("ct_test_dataset");

    TMVA::gConfig().GetVariablePlotting().fPlotFormat =
        TMVA::Config::VariablePlotting::kPDF;

    loader->AddSignalTree(t_Signal, SignalWeight);
    loader->AddBackgroundTree(t_Background, BackgroundWeight);

    loader->AddVariable("ct_islands_plane0", 'I');
    loader->AddVariable("ct_islands_plane1", 'I');
    loader->AddVariable("ct_islands_plane2", 'I');
    loader->AddVariable("leading_trk_len", "Longest pfp length", "cm", 'F');
    loader->AddVariable("nusep", "Separation from nu vertex", "cm", 'F', 0.0,
                        20.0);
    loader->AddVariable("pfp_angle_1", 'F', 0.01, 7.0);
    loader->AddVariable("pfp_angle_2", 'F', 0.01, 7.0);
    loader->AddVariable("pfp_angle_3", 'F', 0.01, 7.0);
    loader->AddVariable("pfp_angle_4", 'F', 0.01, 7.0);
    loader->AddVariable("pfp_angle_5", 'F', 0.01, 7.0);
    loader->AddVariable("pfp_angle_6", 'F', 0.01, 7.0);

    loader->AddVariable("muon_pid", 'F');
    loader->AddVariable("muon_trk_length", 'F');
    loader->AddVariable("muon_trk_shr_score", 'F');
    loader->AddVariable("muon_photon_bdt_score", 'F');
    loader->AddVariable("pion_pid", 'F');
    loader->AddVariable("pion_trk_length", 'F');
    loader->AddVariable("pion_trk_shr_score", 'F');
    loader->AddVariable("pion_photon_bdt_score", 'F');
    loader->AddVariable("proton_pid", 'F');
    loader->AddVariable("proton_trk_length", 'F');
    loader->AddVariable("proton_trk_shr_score", 'F');
    loader->AddVariable("proton_photon_bdt_score", 'F');

    // Remove entries with error values
    TCut preselection =
        "(nusep <= 35.0) && (leading_trk_len <= 700.0) "
        "&& (pfp_angle_1 >= 0.0) "
        "&& (pfp_angle_2 >= 0.0) && (pfp_angle_3 >= 0.0) && (pfp_angle_4 >= "
        "0.0) && (pfp_angle_5 >= 0.0) && (pfp_angle_6 >= 0.0)";

    loader->PrepareTrainingAndTestTree(preselection, "");

    factory->BookMethod(loader, TMVA::Types::kBDT, "BDT",
                        "!H:!V:"
                        "NTrees=500:"
                        "MinNodeSize=2.5%:"
                        "MaxDepth=3:"
                        "BoostType=Grad:"
                        "Shrinkage=0.10:"
                        "UseBaggedBoost:"
                        "BaggedSampleFraction=0.5:"
                        "nCuts=20:"
                        "DoBoostMonitor");
    factory->BookMethod(loader, TMVA::Types::kBDT, "BDTG", "V:BoostType=Grad");
    factory->BookMethod(loader, TMVA::Types::kLikelihood, "Likelihood");
    factory->BookMethod(loader, TMVA::Types::kKNN, "KNN");

    factory->TrainAllMethods();

    factory->TestAllMethods();

    factory->EvaluateAllMethods();

    output->Write();

    if (!gROOT->IsBatch())
        TMVA::TMVAGui(out_file.c_str());
}

int main(int argc, char **argv) {
    po::options_description desc("Allowed options");
    desc.add_options()("help,h", "output help message")(
        "input,i", po::value<std::string>(), "input file name")(
        "output,o", po::value<std::string>(), "output file name");

    po::positional_options_description p;
    p.add("input", 1);
    p.add("output", 1);

    po::variables_map vm;
    /* po::store(po::parse_command_line(argc, argv, desc), vm); */
    po::store(
        po::command_line_parser(argc, argv).options(desc).positional(p).run(),
        vm);
    po::notify(vm);

    if (vm.count("help")) {
        std::cout << "bdt_prep_ct [OPTIONS] <input> <output>\n";
        std::cout << desc << "\n";
        return 1;
    }

    if (vm.count("input") && vm.count("output")) {
        bdt_prep_ct(vm["input"].as<std::string>(),
                    vm["output"].as<std::string>());
    } else {
        std::cout << "ERROR: provide an input and output file\n";

        std::cout << "bdt_prep_ct [OPTIONS] <input> <output>\n";
        std::cout << desc << "\n";
        return 1;
    }

    return 0;
}
