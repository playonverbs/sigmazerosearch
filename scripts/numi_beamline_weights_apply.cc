/**
 * This file takes an input ROOT TTree and a file containing the NuMI Beamline
 * systematic weights.
 */

#include <cstdlib>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "TFile.h"
#include "TH2F.h"
#include "TROOT.h"
#include "TRotation.h"
#include "TTree.h"
#include "TVector3.h"

#include <boost/filesystem.hpp>
#include <boost/program_options.hpp>

namespace po = boost::program_options;

float get_numi_angle(double px, double py, double pz, std::string direction) {
    TRotation RotDet2Beam;         // Rotations
    TVector3 detxyz, BeamCoords;   // Translations
    std::vector<double> rotmatrix; // Inputs

    // input detector coordinates to translate
    detxyz = {px, py, pz};

    // From beam to detector rotation matrix
    rotmatrix = {0.92103853804025681562,  0.022713504803924120662,
                 0.38880857519374290021,  4.6254001262154668408e-05,
                 0.99829162468141474651,  -0.058427989452906302359,
                 -0.38947144863934973769, 0.053832413938664107345,
                 0.91946400794392302291};

    // Return the TRotation
    TVector3 newX, newY, newZ;
    newX = TVector3(rotmatrix[0], rotmatrix[1], rotmatrix[2]);
    newY = TVector3(rotmatrix[3], rotmatrix[4], rotmatrix[5]);
    newZ = TVector3(rotmatrix[6], rotmatrix[7], rotmatrix[8]);

    // Return the TRotation now det to beam
    RotDet2Beam.RotateAxes(newX, newY, newZ);

    // Rotate to beam coords
    BeamCoords = RotDet2Beam * detxyz;

    TVector3 beamdir = {0, 0, 1};

    // Get the angle wrt to the beam
    if (direction == "beam")
        beamdir = {0, 0, 1};

    // Get the angle wrt to the target to detector direction
    else if (direction == "target") {
        beamdir = {5502, 7259, 67270};
        beamdir = beamdir.Unit(); // Get the direction
    } else {
        std::cerr
            << "Warning unknown angle type specified, you should check this"
            << std::endl;
    }

    double angle = BeamCoords.Angle(beamdir) * 180 / 3.1415926;

    return angle;
}

std::vector<float> get_weights(float nu_e, float nu_angle,
                               std::vector<TH2F> &h_weights) {
    std::vector<float> weights;
    weights.reserve(20);

    for (size_t i = 0; i < h_weights.size(); i++) {
        int binx = h_weights[i].GetXaxis()->FindBin(nu_e);
        int biny = h_weights[i].GetYaxis()->FindBin(nu_angle);
        float weight = h_weights[i].GetBinContent(binx, biny);
        weights.push_back(weight);
    }

    return weights;
}

float check_weight(float weight) {
    if (std::isinf(weight))
        weight = 1.0; // infinite weight
    else if (std::isnan(weight))
        weight = 1.0; // nan weight
    else if (weight > 30.0)
        weight = 1.0; // overly large weight
    else if (weight < 0.0)
        weight = 1.0; // negative weight
    else if (weight < 1e-4)
        weight = 0.0; // approximately zero weight

    return weight;
}

void apply_beamline_weights(std::string in_file, std::string horn_current_mode,
                            std::string beamline_weight_file) {
    if (horn_current_mode == "FHC" || horn_current_mode == "RHC") {
        std::printf("Horn current mode: %s", horn_current_mode.c_str());
    } else {
        // TODO: replace with gentler error instead of segfault
        throw std::runtime_error(
            "ERROR: please provide a valid horn current mode: FHC or RHC");
    }

    std::unique_ptr<TFile> f_beamline(
        TFile::Open(beamline_weight_file.c_str(), "READ"));
    if (!f_beamline || f_beamline->IsZombie()) {
        throw std::runtime_error(
            "ERROR: could not open beamline variations file");
        exit(1);
    }

    std::map<std::string, std::vector<TH2F>> hists{
        {"nue", {}}, {"nuebar", {}}, {"numu", {}}, {"numubar", {}}};

    // iterate through each `run{i}`
    for (size_t i = 1; i <= 20; i++) {
        for (auto &pair : hists) {
            std::string nue_str = "EnergyTheta2D/ratio_run" +
                                  std::to_string(i) + "_" + horn_current_mode +
                                  "_" + pair.first + "_CV_AV_TPC_2D";

            std::printf("%s: %s\n", pair.first.c_str(), nue_str.c_str());

            pair.second.push_back(*f_beamline->Get<TH2F>(nue_str.c_str()));
        }
    }

    f_beamline->Close();

    std::unique_ptr<TFile> input(TFile::Open(in_file.c_str(), "UPDATE"));
    if (!input || input->IsZombie()) {
        throw std::runtime_error("ERROR: could not open input file");
        exit(1);
    }

    TTree *t_Output = input->Get<TTree>("ana/OutputTree");

    int mc_nu_pdg;
    float mc_nu_e;
    float true_nu_px;
    float true_nu_py;
    float true_nu_pz;

    t_Output->SetBranchAddress("mc_nu_pdg", &mc_nu_pdg);
    t_Output->SetBranchAddress("mc_nu_e", &mc_nu_e);
    { // FIXME: compute from scalar momentum and direction branches instead
        t_Output->SetBranchAddress("true_nu_px", &true_nu_px);
        t_Output->SetBranchAddress("true_nu_py", &true_nu_py);
        t_Output->SetBranchAddress("true_nu_pz", &true_nu_pz);
    }

    std::vector<std::string> *sys_names = nullptr;
    std::vector<std::vector<double>> *sys_weights = nullptr;

    t_Output->SetBranchAddress("sys_names", &sys_names);
    t_Output->SetBranchAddress("sys_weights", &sys_weights);

    auto Horn_2kA_index =
        std::find(sys_names->begin(), sys_names->end(), "Horn_2kA");
    if (Horn_2kA_index != sys_names->end()) {
        std::printf("Beamline geometry weights already present.\n");
        input->Close();

        exit(0);
    }

    size_t n_entries = t_Output->GetEntries();

    for (size_t i_evt = 0; t_Output->LoadTree(i_evt) >= 0; ++i_evt) {
        t_Output->GetEntry(i_evt);

        if ((i_evt != 0) && (n_entries >= 10) &&
            (i_evt % (n_entries / 10) == 0)) {
            std::cout << Form("%i0%% Completed...\n",
                              static_cast<int>(i_evt / (n_entries / 10)));
        }

        float nu_angle =
            get_numi_angle(true_nu_px, true_nu_py, true_nu_pz, "beam");

        std::vector<float> weights;
        switch (mc_nu_pdg) {
        case 12:
            weights = get_weights(mc_nu_e, nu_angle, hists.at("nue"));
            break;
        case -12:
            weights = get_weights(mc_nu_e, nu_angle, hists.at("nuebar"));
            break;
        case 14:
            weights = get_weights(mc_nu_e, nu_angle, hists.at("numu"));
            break;
        case -14:
            weights = get_weights(mc_nu_e, nu_angle, hists.at("numubar"));
            break;
        default:
            std::printf("ERROR: cannot get beamline variation weights\n");
            exit(1);
        }

        if (weights.size() != 20) {
            std::printf("ERROR: missing expected beamline variation weights\n");
            exit(1);
        }

        std::vector<double> _weight_Horn_2kA{check_weight(weights[0]),
                                             check_weight(weights[1])};
        std::vector<double> _weight_Horn1_x_3mm{check_weight(weights[2]),
                                                check_weight(weights[3])};
        std::vector<double> _weight_Horn1_y_3mm{check_weight(weights[4]),
                                                check_weight(weights[5])};
        std::vector<double> _weight_Beam_spot_1_1mm{check_weight(weights[6])};
        std::vector<double> _weight_Beam_spot_1_5mm{check_weight(weights[7])};
        std::vector<double> _weight_Horn2_x_3mm{check_weight(weights[8]),
                                                check_weight(weights[9])};
        std::vector<double> _weight_Horn2_y_3mm{check_weight(weights[10]),
                                                check_weight(weights[11])};
        std::vector<double> _weight_Horns_0mm_water{check_weight(weights[12])};
        std::vector<double> _weight_Horns_2mm_water{check_weight(weights[13])};
        std::vector<double> _weight_Beam_shift_x_1mm{check_weight(weights[14]),
                                                     check_weight(weights[15])};
        std::vector<double> _weight_Beam_shift_y_1mm{check_weight(weights[16]),
                                                     check_weight(weights[17])};
        std::vector<double> _weight_Target_z_7mm{check_weight(weights[18]),
                                                 check_weight(weights[19])};

        // add to map
        sys_names->push_back("Horn_2kA");
        sys_weights->push_back(_weight_Horn_2kA);
        sys_names->push_back("Horn1_x_3mm");
        sys_weights->push_back(_weight_Horn1_x_3mm);
        sys_names->push_back("Horn1_y_3mm");
        sys_weights->push_back(_weight_Horn1_y_3mm);
        sys_names->push_back("Beam_spot_1_1mm");
        sys_weights->push_back(_weight_Beam_spot_1_1mm);
        sys_names->push_back("Beam_spot_1_5mm");
        sys_weights->push_back(_weight_Beam_spot_1_5mm);
        sys_names->push_back("Horn2_x_3mm");
        sys_weights->push_back(_weight_Horn2_x_3mm);
        sys_names->push_back("Horn2_y_3mm");
        sys_weights->push_back(_weight_Horn2_y_3mm);
        sys_names->push_back("Horns_0mm_water");
        sys_weights->push_back(_weight_Horns_0mm_water);
        sys_names->push_back("Horns_2mm_water");
        sys_weights->push_back(_weight_Horns_2mm_water);
        sys_names->push_back("Beam_shift_x_1mm");
        sys_weights->push_back(_weight_Beam_shift_x_1mm);
        sys_names->push_back("Beam_shift_y_1mm");
        sys_weights->push_back(_weight_Beam_shift_y_1mm);
        sys_names->push_back("Target_z_7mm");
        sys_weights->push_back(_weight_Target_z_7mm);

        t_Output->Fill();
    }

    if (t_Output->Write() == 0) {
        std::runtime_error("ERROR: could not write updates to file");
    }

    if (input->Write() == 0) {
        std::runtime_error("ERROR: could not write updates to file");
    }
    input->Close();

    std::printf("NuMI Beamline weights successfully appended to %s.\n",
                in_file.c_str());
}

int main(int argc, char **argv) {
    po::options_description desc("Allowed options");
    desc.add_options()("help,h", "output help message")(
        "input,i", po::value<std::string>(), "input file name")(
        "hornmode,m", po::value<std::string>(), "NuMI horn current mode")(
        "weights,w", po::value<std::string>(), "NuMI beamline weights file");

    po::positional_options_description p;
    p.add("input", 1);

    po::variables_map vm;
    po::store(
        po::command_line_parser(argc, argv).options(desc).positional(p).run(),
        vm);
    po::notify(vm);

    // print usage and exit upon encountering a help flag
    if (vm.count("help")) {
        std::cout << "numi_beamline_weights_apply [OPTIONS] <input>\n";
        std::cout << desc << "\n";
        return 1;
    }

    if (vm.count("input") && vm.count("hornmode") && vm.count("weights")) {
        apply_beamline_weights(vm["input"].as<std::string>(),
                               vm["hornmode"].as<std::string>(),
                               vm["weights"].as<std::string>());
    } else {
        std::printf("ERROR: please provide an input file, horn current mode "
                    "and weight file\n");
    }
}
