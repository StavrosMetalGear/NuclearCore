#ifdef _MSC_VER
#include "pch.h"
#endif

#include "GuiApp.h"
#include "NuclearSystem.h"
#include "NumericalSolverNuc.h"
#include "imgui.h"
#include "implot.h"
#include <sstream>
#include <cmath>
#include <vector>
#include <string>

GuiApp::GuiApp() = default;

// ── Plot helpers ───────────────────────────────────────────────────
void GuiApp::clearPlot() { curves.clear(); }

void GuiApp::addCurve(const std::string& label,
                      const std::vector<double>& x,
                      const std::vector<double>& y) {
    curves.push_back({label, x, y});
}

void GuiApp::renderPlot() {
    if (ImPlot::BeginPlot(plotTitle.c_str(), ImVec2(-1, 300))) {
        ImPlot::SetupAxes(plotXLabel.c_str(), plotYLabel.c_str());
        for (auto& c : curves) {
            if (!c.x.empty() && c.x.size() == c.y.size())
                ImPlot::PlotLine(c.label.c_str(), c.x.data(), c.y.data(), (int)c.x.size());
        }
        ImPlot::EndPlot();
    }
}

// ── Simulation names ───────────────────────────────────────────────
static const char* simNames[] = {
    "1. Liquid Drop Model (SEMF)",
    "2. Shell Model",
    "3. Binding Energy Curve",
    "4. Nuclear Radii & Charge Dist.",
    "5. Fermi Gas Model",
    "6. Woods-Saxon Potential",
    "7. Schmidt Lines (Spin/Mag.)",
    "8. Isospin Formalism",
    "9. Nuclear Deformation",
    "10. Pairing Energy",
    "11. Nuclear Level Density",
    "12. Nuclear Moments",
    "13. Alpha Decay",
    "14. Beta Decay (Fermi)",
    "15. Gamma Decay",
    "16. Decay Chains",
    "17. Radiocarbon Dating",
    "18. Neutron Activation",
    "19. Nuclear Isomers",
    "20. Double Beta Decay",
    "21. Proton/Neutron Drip Lines",
    "22. Exotic Decay Modes",
    "23. Cross Sections (Breit-Wigner)",
    "24. Compound Nucleus Model",
    "25. Direct Reactions",
    "26. Nuclear Fission",
    "27. Nuclear Fusion",
    "28. pp Chain",
    "29. CNO Cycle",
    "30. r-Process",
    "31. Spallation",
    "32. Q-Values",
    "33. Relativistic Kinematics",
    "34. Mandelstam Variables",
    "35. Rutherford & Mott",
    "36. Deep Inelastic Scattering",
    "37. Quark Model",
    "38. CKM Matrix",
    "39. Neutrino Oscillations",
    "40. Higgs Mechanism",
    "41. Running Couplings",
    "42. QED Cross Sections",
    "43. Reactor Physics",
    "44. Neutron Diffusion",
    "45. Dosimetry",
    "46. Bethe-Bloch",
    "47. Cherenkov Radiation",
    "48. Synchrotron Radiation",
    "49. Cosmic Ray Showers",
    "50. Monte Carlo Transport"
};

// ── Main render ────────────────────────────────────────────────────
void GuiApp::render() {
    ImGuiIO& io = ImGui::GetIO();
    ImGui::SetNextWindowPos({0, 0});
    ImGui::SetNextWindowSize(io.DisplaySize);
    ImGui::Begin("NuclearCore", nullptr,
        ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoResize |
        ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoBringToFrontOnFocus);

    // ── Sidebar ────────────────────────────────────────────────────
    ImGui::BeginChild("##Sidebar", ImVec2(270, 0), true);
    ImGui::TextColored(ImVec4(0.4f,0.8f,1,1), "NuclearCore");
    ImGui::Separator();
    ImGui::Text("Nuclide:"); ImGui::SameLine();
    ImGui::SetNextItemWidth(60); ImGui::InputInt("Z##side", &Z);
    ImGui::SameLine(); ImGui::SetNextItemWidth(60); ImGui::InputInt("A##side", &A);
    if (Z < 1) Z = 1; if (A < Z) A = Z;
    ImGui::Separator();

    static const char* cats[] = {
        "Nuclear Structure (1-12)", "Radioactive Decay (13-22)",
        "Nuclear Reactions (23-32)", "Particle Physics (33-42)",
        "Applications (43-50)"
    };
    static int catStart[] = {0, 12, 22, 32, 42};
    static int catEnd[]   = {12, 22, 32, 42, 50};
    for (int c = 0; c < 5; ++c) {
        if (ImGui::CollapsingHeader(cats[c])) {
            for (int s = catStart[c]; s < catEnd[c]; ++s) {
                if (ImGui::Selectable(simNames[s], currentSim == s + 1))
                    currentSim = s + 1;
            }
        }
    }
    ImGui::EndChild();

    ImGui::SameLine();

    // ── Main area ──────────────────────────────────────────────────
    ImGui::BeginChild("##Main", ImVec2(0, 0));

    ImGui::BeginChild("##Controls", ImVec2(0, ImGui::GetContentRegionAvail().y * 0.45f), true);
    switch (currentSim) {
        case 1:  renderSim01(); break; case 2:  renderSim02(); break;
        case 3:  renderSim03(); break; case 4:  renderSim04(); break;
        case 5:  renderSim05(); break; case 6:  renderSim06(); break;
        case 7:  renderSim07(); break; case 8:  renderSim08(); break;
        case 9:  renderSim09(); break; case 10: renderSim10(); break;
        case 11: renderSim11(); break; case 12: renderSim12(); break;
        case 13: renderSim13(); break; case 14: renderSim14(); break;
        case 15: renderSim15(); break; case 16: renderSim16(); break;
        case 17: renderSim17(); break; case 18: renderSim18(); break;
        case 19: renderSim19(); break; case 20: renderSim20(); break;
        case 21: renderSim21(); break; case 22: renderSim22(); break;
        case 23: renderSim23(); break; case 24: renderSim24(); break;
        case 25: renderSim25(); break; case 26: renderSim26(); break;
        case 27: renderSim27(); break; case 28: renderSim28(); break;
        case 29: renderSim29(); break; case 30: renderSim30(); break;
        case 31: renderSim31(); break; case 32: renderSim32(); break;
        case 33: renderSim33(); break; case 34: renderSim34(); break;
        case 35: renderSim35(); break; case 36: renderSim36(); break;
        case 37: renderSim37(); break; case 38: renderSim38(); break;
        case 39: renderSim39(); break; case 40: renderSim40(); break;
        case 41: renderSim41(); break; case 42: renderSim42(); break;
        case 43: renderSim43(); break; case 44: renderSim44(); break;
        case 45: renderSim45(); break; case 46: renderSim46(); break;
        case 47: renderSim47(); break; case 48: renderSim48(); break;
        case 49: renderSim49(); break; case 50: renderSim50(); break;
        default: ImGui::Text("Select a simulation from the sidebar."); break;
    }
    ImGui::EndChild();

    // ── Plot area ──────────────────────────────────────────────────
    ImGui::BeginChild("##PlotArea", ImVec2(0, 0));
    renderPlot();
    if (!resultText.empty()) {
        ImGui::Separator();
        ImGui::TextWrapped("%s", resultText.c_str());
    }
    ImGui::EndChild();

    ImGui::EndChild();
    ImGui::End();
}

// ════════════════════════════════════════════════════════════════════
//  SIMULATION RENDER FUNCTIONS  (1 – 50)
// ════════════════════════════════════════════════════════════════════

// ── 1. SEMF ────────────────────────────────────────────────────────
void GuiApp::renderSim01() {
    ImGui::Text("1. Liquid Drop Model (SEMF)");
    if (ImGui::CollapsingHeader("Theory: Semi-Empirical Mass Formula##T01")) {
        ImGui::TextWrapped(
            "The SEMF models nuclear binding energy as a sum of volume, surface, Coulomb, "
            "asymmetry, and pairing terms: B(Z,A) = aV*A - aS*A^(2/3) - aC*Z(Z-1)/A^(1/3) "
            "- aA*(N-Z)^2/A + delta(A,Z). Predicts binding energies, separation energies, "
            "and drip lines.");
    }
    static int mode01 = 0;
    const char* modes01[] = {"B/A vs A", "Separation Energies", "Drip Lines"};
    ImGui::Combo("Mode##Sim01", &mode01, modes01, 3);
    static int Amax01 = 260;
    ImGui::InputInt("A_max##Sim01", &Amax01);
    if (Amax01 < 10) Amax01 = 10;

    if (ImGui::Button("Compute##Sim01")) {
        clearPlot();
        std::ostringstream oss;
        if (mode01 == 0) {
            std::vector<double> xA, yBA;
            nuc.computeSEMFvsA(Amax01, xA, yBA);
            addCurve("B/A (MeV)", xA, yBA);
            plotTitle = "SEMF: B/A vs A"; plotXLabel = "A"; plotYLabel = "B/A (MeV)";
            double B = nuc.bindingEnergySEMF(Z, A);
            oss << "B(" << Z << "," << A << ") = " << B << " MeV, B/A = " << B / A << " MeV";
        } else if (mode01 == 1) {
            std::vector<double> xA, ySn, ySp;
            nuc.computeSeparationEnergy(Z, Amax01, xA, ySn, ySp);
            addCurve("Sn (MeV)", xA, ySn);
            addCurve("Sp (MeV)", xA, ySp);
            plotTitle = "Separation Energies"; plotXLabel = "A"; plotYLabel = "S (MeV)";
            oss << "Neutron and proton separation energies for Z=" << Z;
        } else {
            std::vector<double> xZ, yNn, yNp;
            nuc.computeDripLine(Amax01 / 3, xZ, yNn, yNp);
            addCurve("N (neutron drip)", xZ, yNn);
            addCurve("N (proton drip)", xZ, yNp);
            plotTitle = "Drip Lines"; plotXLabel = "Z"; plotYLabel = "N";
            oss << "Drip lines from SEMF up to Z=" << Amax01 / 3;
        }
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim01"))
        nuc.exportSEMFCSV("semf_output.csv", Amax01);
}

// ── 2. Shell Model ─────────────────────────────────────────────────
void GuiApp::renderSim02() {
    ImGui::Text("2. Shell Model");
    if (ImGui::CollapsingHeader("Theory: Nuclear Shell Model##T02")) {
        ImGui::TextWrapped(
            "Nucleons move in a mean-field potential (harmonic oscillator + spin-orbit). "
            "Magic numbers (2,8,20,28,50,82,126) arise from large shell gaps. "
            "The spin-orbit term V_ls = -kappa * l.s splits levels with j=l+/-1/2.");
    }
    static double V0_02 = 51.0, kappa02 = 0.05;
    static int nMax02 = 5;
    ImGui::InputDouble("V0 (MeV)##Sim02", &V0_02, 1.0, 5.0);
    ImGui::InputDouble("kappa##Sim02", &kappa02, 0.005, 0.01);
    ImGui::SliderInt("n_max##Sim02", &nMax02, 2, 8);

    if (ImGui::Button("Compute##Sim02")) {
        clearPlot();
        std::vector<double> xI, yE;
        std::vector<std::string> lab;
        nuc.computeShellLevels(V0_02, kappa02, nMax02, xI, yE, lab);
        addCurve("Single-particle levels", xI, yE);
        plotTitle = "Shell Model Levels"; plotXLabel = "Level index"; plotYLabel = "E (MeV)";
        std::ostringstream oss;
        oss << "Computed " << xI.size() << " levels. Magic numbers: 2,8,20,28,50,82,126";
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim02"))
        nuc.exportShellModelCSV("shell_model.csv");
}

// ── 3. Binding Energy Curve ────────────────────────────────────────
void GuiApp::renderSim03() {
    ImGui::Text("3. Nuclear Binding Energy Curve");
    if (ImGui::CollapsingHeader("Theory: Binding Energy per Nucleon##T03")) {
        ImGui::TextWrapped(
            "The curve of B/A vs A shows a peak near Fe-56 (~8.8 MeV/nucleon). "
            "Light nuclei gain energy by fusion, heavy nuclei by fission. "
            "The valley of stability follows the most bound isobar for each A.");
    }
    static int mode03 = 0;
    const char* modes03[] = {"B/A vs A", "Isobars for fixed A"};
    ImGui::Combo("Mode##Sim03", &mode03, modes03, 2);

    if (ImGui::Button("Compute##Sim03")) {
        clearPlot();
        std::ostringstream oss;
        if (mode03 == 0) {
            std::vector<double> xA, yBA;
            nuc.computeBindingCurve(xA, yBA);
            addCurve("B/A (MeV)", xA, yBA);
            plotTitle = "Binding Energy Curve"; plotXLabel = "A"; plotYLabel = "B/A (MeV)";
            oss << "Peak near A~56-62 (iron group). B/A_max ~ 8.8 MeV.";
        } else {
            std::vector<double> xZ, yBE;
            nuc.computeStableIsobars(A, xZ, yBE);
            addCurve("B/A for isobars", xZ, yBE);
            plotTitle = "Isobars A=" + std::to_string(A); plotXLabel = "Z"; plotYLabel = "B/A (MeV)";
            oss << "Most bound isobar for A=" << A;
        }
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim03"))
        nuc.exportBindingCurveCSV("binding_curve.csv");
}

// ── 4. Nuclear Radii & Charge Distribution ─────────────────────────
void GuiApp::renderSim04() {
    ImGui::Text("4. Nuclear Radii & Charge Distribution");
    if (ImGui::CollapsingHeader("Theory: Nuclear Size##T04")) {
        ImGui::TextWrapped(
            "Nuclear charge radius follows R = r0*A^(1/3) with r0~1.2 fm. "
            "The charge density is well described by a Fermi (Woods-Saxon) distribution "
            "rho(r) = rho0/(1+exp((r-R)/a)). The elastic form factor |F(q)|^2 "
            "shows diffraction minima related to nuclear size.");
    }
    static int mode04 = 0;
    const char* modes04[] = {"Charge Density", "Form Factor"};
    ImGui::Combo("Mode##Sim04", &mode04, modes04, 2);
    static double qmax04 = 3.0;
    if (mode04 == 1) ImGui::InputDouble("q_max (fm^-1)##Sim04", &qmax04, 0.1, 0.5);

    if (ImGui::Button("Compute##Sim04")) {
        clearPlot();
        std::ostringstream oss;
        double R = nuc.nuclearRadius(A);
        if (mode04 == 0) {
            std::vector<double> xR, yRho;
            nuc.computeChargeDensity(A, xR, yRho);
            addCurve("rho(r)", xR, yRho);
            plotTitle = "Charge Density"; plotXLabel = "r (fm)"; plotYLabel = "rho (fm^-3)";
        } else {
            std::vector<double> xQ, yF;
            nuc.computeFormFactor(A, qmax04, xQ, yF);
            addCurve("|F(q)|^2", xQ, yF);
            plotTitle = "Form Factor"; plotXLabel = "q (fm^-1)"; plotYLabel = "|F(q)|^2";
        }
        oss << "R(A=" << A << ") = " << R << " fm";
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim04"))
        nuc.exportNuclearRadiiCSV("radii_output.csv", A);
}

// ── 5. Fermi Gas Model ─────────────────────────────────────────────
void GuiApp::renderSim05() {
    ImGui::Text("5. Fermi Gas Model");
    if (ImGui::CollapsingHeader("Theory: Nuclear Fermi Gas##T05")) {
        ImGui::TextWrapped(
            "Nucleons are treated as a degenerate Fermi gas confined within the nuclear volume. "
            "The Fermi energy E_F ~ 33 MeV. Kinetic energy per nucleon = 3/5*E_F. "
            "The symmetry energy arises from the difference in Fermi energies of protons and neutrons.");
    }
    if (ImGui::Button("Compute##Sim05")) {
        clearPlot();
        std::vector<double> xR, yD;
        nuc.computeFermiGas(Z, A, xR, yD);
        addCurve("Nucleon density", xR, yD);
        plotTitle = "Fermi Gas Density"; plotXLabel = "r (fm)"; plotYLabel = "rho (fm^-3)";
        std::ostringstream oss;
        double Ef = nuc.fermiEnergy(A);
        double Esym = nuc.symmetryEnergy(Z, A);
        oss << "E_Fermi = " << Ef << " MeV, E_sym = " << Esym << " MeV";
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim05"))
        nuc.exportFermiGasCSV("fermi_gas.csv", Z, A);
}

// ── 6. Woods-Saxon Potential ───────────────────────────────────────
void GuiApp::renderSim06() {
    ImGui::Text("6. Woods-Saxon Potential");
    if (ImGui::CollapsingHeader("Theory: Woods-Saxon##T06")) {
        ImGui::TextWrapped(
            "V(r) = -V0 / (1 + exp((r-R)/a)) is the standard nuclear mean-field potential. "
            "V0 ~ 50 MeV, a ~ 0.65 fm. Bound states are found by solving the radial "
            "Schrodinger equation. Eigenvalues depend on well depth, radius, and diffuseness.");
    }
    static double V0_06 = 50.0, a0_06 = 0.65;
    ImGui::InputDouble("V0 (MeV)##Sim06", &V0_06, 1.0, 5.0);
    ImGui::InputDouble("a (fm)##Sim06", &a0_06, 0.05, 0.1);

    if (ImGui::Button("Compute##Sim06")) {
        clearPlot();
        std::vector<double> xR, yV;
        nuc.computeWoodsSaxonShape(A, V0_06, a0_06, xR, yV);
        addCurve("V(r) (MeV)", xR, yV);
        plotTitle = "Woods-Saxon Potential"; plotXLabel = "r (fm)"; plotYLabel = "V (MeV)";
        std::ostringstream oss;
        oss << "V0 = " << V0_06 << " MeV, a = " << a0_06 << " fm, R = " << nuc.nuclearRadius(A) << " fm";
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim06"))
        nuc.exportWoodsSaxonCSV("woods_saxon.csv", A, V0_06, a0_06);
}

// ── 7. Schmidt Lines ───────────────────────────────────────────────
void GuiApp::renderSim07() {
    ImGui::Text("7. Nuclear Spin & Magnetic Moments");
    if (ImGui::CollapsingHeader("Theory: Schmidt Lines##T07")) {
        ImGui::TextWrapped(
            "The Schmidt model predicts nuclear magnetic moments assuming a single unpaired "
            "nucleon. For protons: g_l=1, g_s=5.586; for neutrons: g_l=0, g_s=-3.826. "
            "Two lines (j=l+1/2, j=l-1/2) bracket experimental values.");
    }
    static int jMax07 = 8;
    ImGui::SliderInt("j_max##Sim07", &jMax07, 2, 12);

    if (ImGui::Button("Compute##Sim07")) {
        clearPlot();
        std::vector<double> xJp, yPp, yPm, xJn, yNp, yNm;
        nuc.computeSchmidtLines(jMax07, xJp, yPp, yPm, xJn, yNp, yNm);
        addCurve("Proton j=l+1/2", xJp, yPp);
        addCurve("Proton j=l-1/2", xJp, yPm);
        addCurve("Neutron j=l+1/2", xJn, yNp);
        addCurve("Neutron j=l-1/2", xJn, yNm);
        plotTitle = "Schmidt Lines"; plotXLabel = "j"; plotYLabel = "mu (mu_N)";
        resultText = "Schmidt lines for protons and neutrons.";
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim07"))
        nuc.exportSchmidtCSV("schmidt_lines.csv");
}

// ── 8. Isospin ─────────────────────────────────────────────────────
void GuiApp::renderSim08() {
    ImGui::Text("8. Isospin Formalism");
    if (ImGui::CollapsingHeader("Theory: Isospin##T08")) {
        ImGui::TextWrapped(
            "Isospin T treats proton/neutron as two states of a nucleon. T3=(Z-N)/2. "
            "Mirror nuclei (Z<->N) have similar binding energies differing mainly by Coulomb. "
            "Isospin multiplets group isobars with the same T.");
    }
    static int mode08 = 0;
    const char* modes08[] = {"Mirror Nuclei", "Isospin Multiplets"};
    ImGui::Combo("Mode##Sim08", &mode08, modes08, 2);
    static int Amax08 = 60, Tmax08 = 5;
    if (mode08 == 0) ImGui::InputInt("A_max##Sim08", &Amax08);
    else ImGui::InputInt("T_max##Sim08", &Tmax08);

    if (ImGui::Button("Compute##Sim08")) {
        clearPlot();
        std::ostringstream oss;
        if (mode08 == 0) {
            std::vector<double> xA, yDB;
            nuc.computeMirrorNuclei(Amax08, xA, yDB);
            addCurve("Delta B (MeV)", xA, yDB);
            plotTitle = "Mirror Nuclei"; plotXLabel = "A"; plotYLabel = "Delta B (MeV)";
            oss << "Coulomb energy difference between mirror nuclei";
        } else {
            std::vector<double> xT3, yT, yM;
            nuc.computeIsospinMultiplets(Tmax08, xT3, yT, yM);
            addCurve("Mass (MeV)", xT3, yM);
            plotTitle = "Isospin Multiplets"; plotXLabel = "T3"; plotYLabel = "Mass (MeV)";
            oss << "Isospin multiplets up to T=" << Tmax08;
        }
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim08"))
        nuc.exportIsospinCSV("isospin.csv");
}

// ── 9. Nuclear Deformation ─────────────────────────────────────────
void GuiApp::renderSim09() {
    ImGui::Text("9. Nuclear Deformation");
    if (ImGui::CollapsingHeader("Theory: Deformation & Nilsson##T09")) {
        ImGui::TextWrapped(
            "Many nuclei are deformed from spherical. The quadrupole deformation beta2 "
            "determines the electric quadrupole moment Q. The Nilsson model shows how "
            "single-particle levels split with deformation, breaking spherical degeneracy.");
    }
    static double beta2_09 = 0.3, betaMax09 = 0.4;
    static int nMax09 = 3;
    static int mode09 = 0;
    const char* modes09[] = {"Quadrupole Moment vs beta2", "Nilsson Diagram"};
    ImGui::Combo("Mode##Sim09", &mode09, modes09, 2);
    if (mode09 == 0)
        ImGui::InputDouble("beta2##Sim09", &beta2_09, 0.05, 0.1);
    else {
        ImGui::InputDouble("beta_max##Sim09", &betaMax09, 0.05, 0.1);
        ImGui::SliderInt("n_max##Sim09", &nMax09, 1, 5);
    }

    if (ImGui::Button("Compute##Sim09")) {
        clearPlot();
        std::ostringstream oss;
        if (mode09 == 0) {
            std::vector<double> xB, yQ;
            for (int i = -20; i <= 20; ++i) {
                double b = i * 0.02;
                xB.push_back(b);
                yQ.push_back(nuc.quadrupoleMoment(Z, A, b));
            }
            addCurve("Q (e fm^2)", xB, yQ);
            plotTitle = "Quadrupole Moment"; plotXLabel = "beta2"; plotYLabel = "Q (e fm^2)";
            oss << "Q(beta2=" << beta2_09 << ") = " << nuc.quadrupoleMoment(Z, A, beta2_09) << " e fm^2";
        } else {
            std::vector<double> xBeta;
            std::vector<std::vector<double>> yLevels;
            nuc.computeNilssonDiagram(betaMax09, nMax09, xBeta, yLevels);
            for (size_t k = 0; k < yLevels.size() && k < 20; ++k)
                addCurve("Level " + std::to_string(k), xBeta, yLevels[k]);
            plotTitle = "Nilsson Diagram"; plotXLabel = "beta"; plotYLabel = "E (MeV)";
            oss << "Nilsson levels: " << yLevels.size() << " shown";
        }
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim09"))
        nuc.exportDeformationCSV("deformation.csv", Z, A);
}

// ── 10. Pairing Energy ─────────────────────────────────────────────
void GuiApp::renderSim10() {
    ImGui::Text("10. Pairing Energy");
    if (ImGui::CollapsingHeader("Theory: Nuclear Pairing##T10")) {
        ImGui::TextWrapped(
            "Nucleons pair in time-reversed orbits, giving even-even nuclei extra binding. "
            "The pairing gap Delta ~ 12/sqrt(A) MeV. Even-even nuclei are more bound than "
            "odd-A, which are more bound than odd-odd nuclei (even-odd mass staggering).");
    }
    static int Amax10 = 260;
    ImGui::InputInt("A_max##Sim10", &Amax10);

    if (ImGui::Button("Compute##Sim10")) {
        clearPlot();
        std::vector<double> xA, yD;
        nuc.computePairingSystematics(Amax10, xA, yD);
        addCurve("Delta (MeV)", xA, yD);
        plotTitle = "Pairing Gap vs A"; plotXLabel = "A"; plotYLabel = "Delta (MeV)";
        std::ostringstream oss;
        oss << "Delta(A=" << A << ") = " << nuc.pairingDelta(A) << " MeV";
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim10"))
        nuc.exportPairingCSV("pairing.csv");
}

// ── 11. Nuclear Level Density ──────────────────────────────────────
void GuiApp::renderSim11() {
    ImGui::Text("11. Nuclear Level Density");
    if (ImGui::CollapsingHeader("Theory: Level Density##T11")) {
        ImGui::TextWrapped(
            "The nuclear level density rho(E) grows exponentially with excitation energy. "
            "Bethe formula: rho = (sqrt(pi)/12)*exp(2*sqrt(a*U))/(a^(1/4)*U^(5/4)), "
            "where a ~ A/8 MeV^-1 is the level density parameter and U = E - Delta.");
    }
    static int mode11 = 0;
    const char* modes11[] = {"Bethe formula", "Constant temperature", "Back-shifted Fermi gas"};
    ImGui::Combo("Model##Sim11", &mode11, modes11, 3);
    static double Emax11 = 50.0;
    ImGui::InputDouble("E_max (MeV)##Sim11", &Emax11, 5.0, 10.0);

    if (ImGui::Button("Compute##Sim11")) {
        clearPlot();
        std::vector<double> xE, yRho;
        nuc.computeLevelDensity(A, Emax11, mode11, xE, yRho);
        addCurve("rho(E)", xE, yRho);
        plotTitle = "Level Density"; plotXLabel = "E (MeV)"; plotYLabel = "rho (MeV^-1)";
        std::ostringstream oss;
        oss << "Level density for A=" << A << " (" << modes11[mode11] << ")";
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim11"))
        nuc.exportLevelDensityCSV("level_density.csv", A, Emax11);
}

// ── 12. Nuclear Moments ────────────────────────────────────────────
void GuiApp::renderSim12() {
    ImGui::Text("12. Nuclear Moments");
    if (ImGui::CollapsingHeader("Theory: Transition Probabilities##T12")) {
        ImGui::TextWrapped(
            "Electromagnetic transitions have reduced transition probabilities B(EL) and B(ML). "
            "Weisskopf single-particle estimates provide a scale. B(E2) values are large "
            "for collective (rotational/vibrational) nuclei, indicating deformation.");
    }
    static int L12 = 2;
    ImGui::SliderInt("Multipole L##Sim12", &L12, 1, 5);

    if (ImGui::Button("Compute##Sim12")) {
        clearPlot();
        std::vector<double> xE, yBEL, yBML;
        nuc.computeTransitionProbs(A, L12, xE, yBEL, yBML);
        addCurve("B(EL) Weisskopf", xE, yBEL);
        addCurve("B(ML) Weisskopf", xE, yBML);
        plotTitle = "Transition Probabilities"; plotXLabel = "E_gamma (MeV)"; plotYLabel = "B (W.u.)";
        std::ostringstream oss;
        oss << "Weisskopf estimates for L=" << L12 << ", A=" << A;
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim12"))
        nuc.exportNuclearMomentsCSV("nuclear_moments.csv", A);
}

// ── 13. Alpha Decay ────────────────────────────────────────────────
void GuiApp::renderSim13() {
    ImGui::Text("13. Alpha Decay");
    if (ImGui::CollapsingHeader("Theory: Gamow Model##T13")) {
        ImGui::TextWrapped(
            "Alpha decay occurs by quantum tunneling through the Coulomb barrier. "
            "The Gamow factor G = (2/hbar)*integral*sqrt(2m(V-E))dr determines the "
            "tunneling probability. The Geiger-Nuttall law: log(t_1/2) = a + b/sqrt(Q).");
    }
    static double Qalpha13 = 5.0;
    ImGui::InputDouble("Q_alpha (MeV)##Sim13", &Qalpha13, 0.5, 1.0);

    if (ImGui::Button("Compute##Sim13")) {
        clearPlot();
        std::vector<double> xQ, yLogT;
        nuc.computeGeigerNuttall(Z, xQ, yLogT);
        addCurve("log10(t_1/2)", xQ, yLogT);
        plotTitle = "Geiger-Nuttall Law"; plotXLabel = "Q_alpha (MeV)"; plotYLabel = "log10(t_1/2 / s)";
        std::ostringstream oss;
        double t = nuc.alphaHalfLife(Z, A, Qalpha13);
        oss << "t_1/2(Z=" << Z << ", A=" << A << ", Q=" << Qalpha13 << ") = " << t << " s";
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim13"))
        nuc.exportAlphaDecayCSV("alpha_decay.csv", Z);
}

// ── 14. Beta Decay ─────────────────────────────────────────────────
void GuiApp::renderSim14() {
    ImGui::Text("14. Beta Decay (Fermi Theory)");
    if (ImGui::CollapsingHeader("Theory: Beta Spectrum##T14")) {
        ImGui::TextWrapped(
            "The beta spectrum shape is dN/dT ~ F(Z,E)*p*E*(E0-E)^2 where F is the Fermi "
            "function accounting for Coulomb effects. Kurie plot: K(E) = sqrt(N/(F*p*E)) "
            "should be linear, with x-intercept at the endpoint energy E0.");
    }
    static int mode14 = 0;
    const char* modes14[] = {"Beta Spectrum", "Kurie Plot"};
    ImGui::Combo("Mode##Sim14", &mode14, modes14, 2);
    static double E0_14 = 1.0;
    ImGui::InputDouble("E0 (MeV)##Sim14", &E0_14, 0.1, 0.5);

    if (ImGui::Button("Compute##Sim14")) {
        clearPlot();
        std::ostringstream oss;
        if (mode14 == 0) {
            std::vector<double> xE, yN;
            nuc.computeBetaSpectrum(Z, E0_14, xE, yN);
            addCurve("dN/dT", xE, yN);
            plotTitle = "Beta Spectrum"; plotXLabel = "T_e (MeV)"; plotYLabel = "dN/dT (arb)";
        } else {
            std::vector<double> xE, yK;
            nuc.computeKuriePlot(Z, E0_14, xE, yK);
            addCurve("Kurie K(T)", xE, yK);
            plotTitle = "Kurie Plot"; plotXLabel = "T_e (MeV)"; plotYLabel = "K";
        }
        oss << "Beta decay Z=" << Z << ", E0=" << E0_14 << " MeV";
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim14"))
        nuc.exportBetaDecayCSV("beta_decay.csv", Z, E0_14);
}

// ── 15. Gamma Decay ────────────────────────────────────────────────
void GuiApp::renderSim15() {
    ImGui::Text("15. Gamma Decay");
    if (ImGui::CollapsingHeader("Theory: Weisskopf Estimates##T15")) {
        ImGui::TextWrapped(
            "Gamma transitions between nuclear states follow selection rules on spin and parity. "
            "Weisskopf estimates give single-particle transition rates: T(E1) ~ 10^14*A^(2/3)*E^3, "
            "T(M1) ~ 3*10^13*E^3. Internal conversion competes with gamma emission at low energies.");
    }
    if (ImGui::Button("Compute##Sim15")) {
        clearPlot();
        std::vector<double> xEg, yE1, yM1, yE2, yM2;
        nuc.computeWeisskopfRates(A, xEg, yE1, yM1, yE2, yM2);
        addCurve("log10 T(E1)", xEg, yE1);
        addCurve("log10 T(M1)", xEg, yM1);
        addCurve("log10 T(E2)", xEg, yE2);
        addCurve("log10 T(M2)", xEg, yM2);
        plotTitle = "Weisskopf Rates"; plotXLabel = "E_gamma (MeV)"; plotYLabel = "log10(T / s^-1)";
        std::ostringstream oss;
        oss << "Weisskopf estimates for A=" << A;
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim15"))
        nuc.exportGammaDecayCSV("gamma_decay.csv", A);
}

// ── 16. Decay Chains ───────────────────────────────────────────────
void GuiApp::renderSim16() {
    ImGui::Text("16. Decay Chains");
    if (ImGui::CollapsingHeader("Theory: Bateman Equations##T16")) {
        ImGui::TextWrapped(
            "For a chain A->B->C: N1(t)=N10*exp(-l1*t), N2(t)=N10*l1/(l2-l1)*[exp(-l1*t)-exp(-l2*t)]. "
            "Secular equilibrium: l1<<l2 gives A2~A1. Transient equilibrium: l1<l2 gives A2/A1=l2/(l2-l1).");
    }
    static double l1_16 = 0.1, l2_16 = 1.0, l3_16 = 0.01, N10_16 = 1e6, tMax16 = 50.0;
    ImGui::InputDouble("lambda1 (s^-1)##Sim16", &l1_16, 0.01, 0.1);
    ImGui::InputDouble("lambda2 (s^-1)##Sim16", &l2_16, 0.1, 0.5);
    ImGui::InputDouble("lambda3 (s^-1)##Sim16", &l3_16, 0.001, 0.01);
    ImGui::InputDouble("N1(0)##Sim16", &N10_16, 1e5, 1e6);
    ImGui::InputDouble("t_max (s)##Sim16", &tMax16, 5.0, 10.0);

    if (ImGui::Button("Compute##Sim16")) {
        clearPlot();
        std::vector<double> xT, yN1, yN2, yN3;
        nuc.computeDecayChain(l1_16, l2_16, l3_16, N10_16, tMax16, xT, yN1, yN2, yN3);
        addCurve("N1 (parent)", xT, yN1);
        addCurve("N2 (daughter)", xT, yN2);
        addCurve("N3 (grand-daughter)", xT, yN3);
        plotTitle = "Decay Chain"; plotXLabel = "t (s)"; plotYLabel = "N";
        resultText = "Bateman equations: 3-member decay chain";
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim16"))
        nuc.exportDecayChainCSV("decay_chain.csv", l1_16, l2_16, l3_16, N10_16, tMax16);
}

// ── 17. Radiocarbon Dating ─────────────────────────────────────────
void GuiApp::renderSim17() {
    ImGui::Text("17. Radiocarbon Dating");
    if (ImGui::CollapsingHeader("Theory: C-14 Dating##T17")) {
        ImGui::TextWrapped(
            "C-14 decays by beta emission with t_1/2 = 5730 years. Living organisms maintain "
            "constant C-14/C-12 ratio. After death, C-14 decays: N(t)=N0*exp(-lambda*t). "
            "Age = -ln(N/N0)/lambda. Effective up to ~50,000 years.");
    }
    static double ratio17 = 0.5, tMax17 = 50000.0;
    ImGui::InputDouble("N/N0 ratio##Sim17", &ratio17, 0.05, 0.1);
    ImGui::InputDouble("t_max (years)##Sim17", &tMax17, 5000, 10000);

    if (ImGui::Button("Compute##Sim17")) {
        clearPlot();
        std::vector<double> xT, yF;
        nuc.computeRadiocarbonDecay(tMax17, xT, yF);
        addCurve("N(t)/N0", xT, yF);
        plotTitle = "Radiocarbon Decay"; plotXLabel = "t (years)"; plotYLabel = "N/N0";
        std::ostringstream oss;
        double age = nuc.radiocarbonAge(ratio17);
        oss << "For ratio " << ratio17 << ": age = " << age << " years";
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim17"))
        nuc.exportRadiocarbonCSV("radiocarbon.csv", tMax17);
}

// ── 18. Neutron Activation ─────────────────────────────────────────
void GuiApp::renderSim18() {
    ImGui::Text("18. Neutron Activation");
    if (ImGui::CollapsingHeader("Theory: Activation Equation##T18")) {
        ImGui::TextWrapped(
            "Isotope production by neutron irradiation: A(t)=N*sigma*phi*(1-exp(-lambda*t_irr))*exp(-lambda*t_cool). "
            "Saturation activity A_sat = N*sigma*phi is reached after several half-lives.");
    }
    static double sigma18 = 100.0, flux18 = 1e13, lambda18 = 0.01, tirr18 = 100.0;
    ImGui::InputDouble("sigma (barn)##Sim18", &sigma18, 10, 50);
    ImGui::InputDouble("flux (n/cm2/s)##Sim18", &flux18, 1e12, 1e13);
    ImGui::InputDouble("lambda (s^-1)##Sim18", &lambda18, 0.001, 0.01);
    ImGui::InputDouble("t_irr (s)##Sim18", &tirr18, 10, 50);

    if (ImGui::Button("Compute##Sim18")) {
        clearPlot();
        std::vector<double> xT, yA;
        nuc.computeActivation(sigma18, flux18, lambda18, tirr18, 3.0 * tirr18, xT, yA);
        addCurve("Activity (Bq)", xT, yA);
        plotTitle = "Neutron Activation"; plotXLabel = "t (s)"; plotYLabel = "Activity (Bq)";
        resultText = "Activation and decay curves. Irradiation stops at t_irr.";
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim18"))
        nuc.exportActivationCSV("activation.csv", sigma18, flux18, lambda18, tirr18);
}

// ── 19. Nuclear Isomers ────────────────────────────────────────────
void GuiApp::renderSim19() {
    ImGui::Text("19. Nuclear Isomers");
    if (ImGui::CollapsingHeader("Theory: Isomeric States##T19")) {
        ImGui::TextWrapped(
            "Nuclear isomers are excited states with long half-lives due to large spin "
            "differences requiring high-multipole transitions. Transition rates decrease "
            "dramatically with multipole order L (Weisskopf units).");
    }
    if (ImGui::Button("Compute##Sim19")) {
        clearPlot();
        std::vector<double> xL, yTe, yTm;
        nuc.computeIsomerRates(A, xL, yTe, yTm);
        addCurve("log10 T(EL)", xL, yTe);
        addCurve("log10 T(ML)", xL, yTm);
        plotTitle = "Isomer Transition Rates"; plotXLabel = "L"; plotYLabel = "log10(T / s^-1)";
        std::ostringstream oss;
        oss << "Transition rates for A=" << A << " at E_gamma=0.5 MeV";
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim19"))
        nuc.exportIsomersCSV("isomers.csv", A);
}

// ── 20. Double Beta Decay ──────────────────────────────────────────
void GuiApp::renderSim20() {
    ImGui::Text("20. Double Beta Decay");
    if (ImGui::CollapsingHeader("Theory: 2nu and 0nu##T20")) {
        ImGui::TextWrapped(
            "Double-beta decay occurs when single beta decay is forbidden. "
            "Two-neutrino mode (2nu-bb): allowed in SM, spectrum ~ T^2*(Q-T)^5. "
            "Neutrinoless mode (0nu-bb): requires Majorana neutrinos, spectrum peaks at Q.");
    }
    static int mode20 = 0;
    const char* modes20[] = {"2-neutrino", "0-neutrino (Majorana)"};
    ImGui::Combo("Mode##Sim20", &mode20, modes20, 2);
    static double Qbb20 = 2.039;
    ImGui::InputDouble("Q_bb (MeV)##Sim20", &Qbb20, 0.1, 0.5);

    if (ImGui::Button("Compute##Sim20")) {
        clearPlot();
        std::vector<double> xE, yR;
        nuc.computeDoubleBeta(Qbb20, mode20, xE, yR);
        addCurve("Spectrum (arb)", xE, yR);
        plotTitle = "Double Beta Decay"; plotXLabel = "T_sum (MeV)"; plotYLabel = "Rate (arb)";
        std::ostringstream oss;
        oss << (mode20 == 0 ? "2nu" : "0nu") << "-bb, Q = " << Qbb20 << " MeV";
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim20"))
        nuc.exportDoubleBetaCSV("double_beta.csv", Qbb20);
}

// ── 21. Drip Lines ─────────────────────────────────────────────────
void GuiApp::renderSim21() {
    ImGui::Text("21. Proton/Neutron Drip Lines");
    if (ImGui::CollapsingHeader("Theory: Drip Lines##T21")) {
        ImGui::TextWrapped(
            "The neutron (proton) drip line marks where Sn (Sp) < 0, meaning the last "
            "neutron (proton) is unbound. SEMF predicts drip lines. Beyond them, nuclei are "
            "particle-unstable and decay by nucleon emission.");
    }
    static int Zmax21 = 100;
    ImGui::InputInt("Z_max##Sim21", &Zmax21);

    if (ImGui::Button("Compute##Sim21")) {
        clearPlot();
        std::vector<double> xZ, ySn, ySp;
        nuc.computeDripLines(Zmax21, xZ, ySn, ySp);
        addCurve("Sn (MeV)", xZ, ySn);
        addCurve("Sp (MeV)", xZ, ySp);
        plotTitle = "Separation Energies at Stability"; plotXLabel = "Z"; plotYLabel = "S (MeV)";
        resultText = "Sn, Sp at the valley of stability for each Z";
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim21"))
        nuc.exportDripLinesCSV("drip_lines.csv", Zmax21);
}

// ── 22. Exotic Decay Modes ─────────────────────────────────────────
void GuiApp::renderSim22() {
    ImGui::Text("22. Exotic Decay Modes");
    if (ImGui::CollapsingHeader("Theory: Cluster Radioactivity & SF##T22")) {
        ImGui::TextWrapped(
            "Beyond alpha decay, heavy nuclei can emit C-14, Ne-24, etc. (cluster radioactivity). "
            "Spontaneous fission occurs for very heavy nuclei when Z^2/A > ~35-47. "
            "Half-lives correlate with Z^2/A (fissility parameter).");
    }
    static int mode22 = 0;
    const char* modes22[] = {"Spontaneous Fission", "Cluster Decay"};
    ImGui::Combo("Mode##Sim22", &mode22, modes22, 2);
    static int Zc22 = 6, Ac22 = 14;
    if (mode22 == 1) {
        ImGui::InputInt("Z_cluster##Sim22", &Zc22);
        ImGui::InputInt("A_cluster##Sim22", &Ac22);
    }

    if (ImGui::Button("Compute##Sim22")) {
        clearPlot();
        std::ostringstream oss;
        if (mode22 == 0) {
            std::vector<double> xZ2A, yLogT;
            nuc.computeSpontaneousFission(120, xZ2A, yLogT);
            addCurve("log10(t_1/2)", xZ2A, yLogT);
            plotTitle = "Spontaneous Fission"; plotXLabel = "Z^2/A"; plotYLabel = "log10(t_1/2 / s)";
            oss << "SF half-lives vs fissility parameter";
        } else {
            std::vector<double> xQ, yLogT;
            nuc.computeClusterDecay(Z, A, Zc22, Ac22, xQ, yLogT);
            addCurve("log10(t_1/2)", xQ, yLogT);
            plotTitle = "Cluster Decay"; plotXLabel = "Q (MeV)"; plotYLabel = "log10(t_1/2 / s)";
            oss << "Cluster decay of Z=" << Z << ", A=" << A << " emitting Z_c=" << Zc22 << ", A_c=" << Ac22;
        }
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim22"))
        nuc.exportExoticDecayCSV("exotic_decay.csv");
}

// ── 23. Breit-Wigner ───────────────────────────────────────────────
void GuiApp::renderSim23() {
    ImGui::Text("23. Cross Sections & Breit-Wigner");
    if (ImGui::CollapsingHeader("Theory: Resonances##T23")) {
        ImGui::TextWrapped(
            "Near a nuclear resonance: sigma(E) = pi*lambdabar^2 * g * Ga*Gb/((E-E0)^2+G^2/4). "
            "The statistical factor g = (2J+1)/((2s1+1)(2s2+1)). Partial widths Ga, Gb describe "
            "entrance and exit channels. Total width Gamma = sum of partial widths.");
    }
    static double E0_23 = 10.0, Gamma23 = 1.0, GA23 = 0.5, GB23 = 0.5;
    static double J23 = 0.5, s1_23 = 0.5, s2_23 = 0.0;
    ImGui::InputDouble("E0 (MeV)##Sim23", &E0_23, 0.5, 1.0);
    ImGui::InputDouble("Gamma (MeV)##Sim23", &Gamma23, 0.1, 0.5);
    ImGui::InputDouble("Gamma_a (MeV)##Sim23", &GA23, 0.05, 0.1);
    ImGui::InputDouble("Gamma_b (MeV)##Sim23", &GB23, 0.05, 0.1);

    if (ImGui::Button("Compute##Sim23")) {
        clearPlot();
        std::vector<double> xE, yS;
        nuc.computeBreitWigner(E0_23, Gamma23, GA23, GB23, J23, s1_23, s2_23, xE, yS);
        addCurve("sigma (barn)", xE, yS);
        plotTitle = "Breit-Wigner Resonance"; plotXLabel = "E (MeV)"; plotYLabel = "sigma (barn)";
        std::ostringstream oss;
        oss << "Resonance at E0=" << E0_23 << " MeV, Gamma=" << Gamma23 << " MeV";
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim23"))
        nuc.exportBreitWignerCSV("breit_wigner.csv", E0_23, Gamma23, GA23, GB23);
}

// ── 24. Compound Nucleus ───────────────────────────────────────────
void GuiApp::renderSim24() {
    ImGui::Text("24. Compound Nucleus Model");
    if (ImGui::CollapsingHeader("Theory: Hauser-Feshbach##T24")) {
        ImGui::TextWrapped(
            "In the compound nucleus model, projectile is absorbed forming an excited compound "
            "nucleus that 'forgets' its formation. Evaporation spectrum: dN/dE ~ E*exp(-E/T), "
            "where T = sqrt(E*/a) is the nuclear temperature.");
    }
    static int Acomp24 = 60;
    static double Eexc24 = 20.0;
    ImGui::InputInt("A_compound##Sim24", &Acomp24);
    ImGui::InputDouble("E_excitation (MeV)##Sim24", &Eexc24, 2.0, 5.0);

    if (ImGui::Button("Compute##Sim24")) {
        clearPlot();
        std::vector<double> xE, yS;
        nuc.computeEvaporationSpectrum(Acomp24, Eexc24, xE, yS);
        addCurve("Evaporation yield", xE, yS);
        plotTitle = "Evaporation Spectrum"; plotXLabel = "E (MeV)"; plotYLabel = "Yield (arb)";
        std::ostringstream oss;
        double T = std::sqrt(Eexc24 / (Acomp24 / 8.0));
        oss << "T_nuclear = " << T << " MeV";
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim24"))
        nuc.exportCompoundNucleusCSV("compound_nucleus.csv", Acomp24, Eexc24);
}

// ── 25. Direct Reactions ───────────────────────────────────────────
void GuiApp::renderSim25() {
    ImGui::Text("25. Direct Reactions");
    if (ImGui::CollapsingHeader("Theory: DWBA & Angular Distributions##T25")) {
        ImGui::TextWrapped(
            "Direct reactions (stripping, pickup) proceed in a single step. Angular "
            "distributions peak at angles related to transferred angular momentum L. "
            "DWBA form factor: dσ/dΩ ∝ |j_L(qR)|^2 where q is momentum transfer.");
    }
    static int L25 = 0;
    static double qR25 = 5.0;
    ImGui::SliderInt("L transfer##Sim25", &L25, 0, 4);
    ImGui::InputDouble("q*R##Sim25", &qR25, 0.5, 1.0);

    if (ImGui::Button("Compute##Sim25")) {
        clearPlot();
        std::vector<double> xT, yD;
        nuc.computeAngularDistribution(L25, qR25, xT, yD);
        addCurve("dsigma/dOmega", xT, yD);
        plotTitle = "Angular Distribution"; plotXLabel = "theta (deg)"; plotYLabel = "dsigma/dOmega (arb)";
        std::ostringstream oss;
        oss << "L=" << L25 << " transfer, qR=" << qR25;
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim25"))
        nuc.exportDirectReactionsCSV("direct_reactions.csv", L25);
}

// ── 26. Nuclear Fission ────────────────────────────────────────────
void GuiApp::renderSim26() {
    ImGui::Text("26. Nuclear Fission");
    if (ImGui::CollapsingHeader("Theory: Fission Barrier & Mass Distribution##T26")) {
        ImGui::TextWrapped(
            "The fission barrier is determined by the competition between surface energy "
            "(resists deformation) and Coulomb energy (drives fission). For Z^2/A > ~47, "
            "the barrier vanishes. Mass distribution is asymmetric (double-peaked) for "
            "actinides due to shell effects near A~132.");
    }
    static int mode26 = 0;
    const char* modes26[] = {"Fission Barrier vs Z^2/A", "Mass Distribution"};
    ImGui::Combo("Mode##Sim26", &mode26, modes26, 2);
    static double sigma26 = 6.0;
    if (mode26 == 1) ImGui::InputDouble("sigma##Sim26", &sigma26, 0.5, 1.0);

    if (ImGui::Button("Compute##Sim26")) {
        clearPlot();
        std::ostringstream oss;
        if (mode26 == 0) {
            std::vector<double> xZ2A, yB;
            nuc.computeFissionBarrier(120, xZ2A, yB);
            addCurve("Barrier (MeV)", xZ2A, yB);
            plotTitle = "Fission Barrier"; plotXLabel = "Z^2/A"; plotYLabel = "B_f (MeV)";
            oss << "Liquid-drop fission barrier";
        } else {
            std::vector<double> xA, yY;
            nuc.computeFissionMassDist(A, sigma26, xA, yY);
            addCurve("Yield", xA, yY);
            plotTitle = "Fission Mass Distribution"; plotXLabel = "A_fragment"; plotYLabel = "Yield (arb)";
            oss << "Fission of A=" << A;
        }
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim26"))
        nuc.exportFissionCSV("fission.csv", Z, A);
}

// ── 27. Nuclear Fusion ─────────────────────────────────────────────
void GuiApp::renderSim27() {
    ImGui::Text("27. Nuclear Fusion");
    if (ImGui::CollapsingHeader("Theory: Gamow Peak##T27")) {
        ImGui::TextWrapped(
            "Fusion cross section: sigma(E) = S(E)/E * exp(-sqrt(E_G/E)) where E_G is the "
            "Gamow energy. The reaction rate peaks at the Gamow peak E0 = (b*kT/2)^(2/3). "
            "Lawson criterion for a fusion reactor: n*tau*T > threshold.");
    }
    static int mode27 = 0;
    const char* modes27[] = {"Cross Section", "Gamow Peak"};
    ImGui::Combo("Mode##Sim27", &mode27, modes27, 2);
    static int Z1_27 = 1, Z2_27 = 1;
    static double S_27 = 4e-22, T_27 = 15.0;
    ImGui::InputInt("Z1##Sim27", &Z1_27); ImGui::InputInt("Z2##Sim27", &Z2_27);
    if (mode27 == 0)
        ImGui::InputDouble("S(0) (keV*b)##Sim27", &S_27, 1e-23, 1e-22);
    else
        ImGui::InputDouble("T (keV)##Sim27", &T_27, 1.0, 5.0);

    if (ImGui::Button("Compute##Sim27")) {
        clearPlot();
        std::ostringstream oss;
        if (mode27 == 0) {
            std::vector<double> xE, yS;
            nuc.computeFusionCrossSection(Z1_27, Z2_27, S_27, xE, yS);
            addCurve("sigma (barn)", xE, yS);
            plotTitle = "Fusion Cross Section"; plotXLabel = "E (keV)"; plotYLabel = "sigma (barn)";
            oss << "Fusion Z1=" << Z1_27 << ", Z2=" << Z2_27;
        } else {
            std::vector<double> xE, yI;
            nuc.computeGamowPeak(Z1_27, Z2_27, T_27, xE, yI);
            addCurve("Integrand", xE, yI);
            plotTitle = "Gamow Peak"; plotXLabel = "E (keV)"; plotYLabel = "exp(-E/kT - sqrt(EG/E))";
            oss << "Gamow peak at T=" << T_27 << " keV";
        }
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim27"))
        nuc.exportFusionCSV("fusion.csv", Z1_27, Z2_27);
}

// ── 28. pp Chain ───────────────────────────────────────────────────
void GuiApp::renderSim28() {
    ImGui::Text("28. Stellar Nucleosynthesis (pp Chain)");
    if (ImGui::CollapsingHeader("Theory: pp Chain##T28")) {
        ImGui::TextWrapped(
            "The proton-proton chain: p+p -> d+e++nu_e, d+p -> He3+gamma, He3+He3 -> He4+2p. "
            "Dominates energy production in stars with T < ~17 MK (like the Sun). "
            "Rate ~ T^4 (weak temperature dependence). Total energy: 26.73 MeV per He-4.");
    }
    if (ImGui::Button("Compute##Sim28")) {
        clearPlot();
        std::vector<double> xT, yR;
        nuc.computePPChainRates(xT, yR);
        addCurve("log10(rate)", xT, yR);
        plotTitle = "pp Chain Rate"; plotXLabel = "T (MK)"; plotYLabel = "log10(rate)";
        resultText = "pp chain reaction rate vs temperature";
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim28"))
        nuc.exportPPChainCSV("pp_chain.csv");
}

// ── 29. CNO Cycle ──────────────────────────────────────────────────
void GuiApp::renderSim29() {
    ImGui::Text("29. CNO Cycle");
    if (ImGui::CollapsingHeader("Theory: CNO Cycle##T29")) {
        ImGui::TextWrapped(
            "C12+p->N13->C13+p->N14+p->O15->N15+p->C12+He4. Catalytic cycle using CNO as catalysts. "
            "Rate ~ T^16 (very steep). Dominates over pp chain for T > ~17 MK (massive stars).");
    }
    if (ImGui::Button("Compute##Sim29")) {
        clearPlot();
        std::vector<double> xT, yR;
        nuc.computeCNORates(xT, yR);
        addCurve("log10(rate)", xT, yR);
        plotTitle = "CNO Cycle Rate"; plotXLabel = "T (MK)"; plotYLabel = "log10(rate)";
        resultText = "CNO cycle rate vs temperature";
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim29"))
        nuc.exportCNOCSV("cno_cycle.csv");
}

// ── 30. r-Process ──────────────────────────────────────────────────
void GuiApp::renderSim30() {
    ImGui::Text("30. r-Process Nucleosynthesis");
    if (ImGui::CollapsingHeader("Theory: Rapid Neutron Capture##T30")) {
        ImGui::TextWrapped(
            "The r-process occurs in neutron-rich environments (neutron star mergers, supernovae). "
            "Rapid neutron captures push nuclei far from stability. Beta decay at 'waiting points' "
            "(closed shells N=50,82,126) creates abundance peaks at A~80,130,195.");
    }
    static double nn30 = 1e22;
    static double T9_30 = 1.5;
    static int nSteps30 = 500;
    ImGui::InputDouble("n_density (cm^-3)##Sim30", &nn30, 1e21, 1e22);
    ImGui::InputDouble("T9 (GK)##Sim30", &T9_30, 0.1, 0.5);
    ImGui::InputInt("Steps##Sim30", &nSteps30);

    if (ImGui::Button("Compute##Sim30")) {
        clearPlot();
        std::vector<double> xA, yAb;
        nuc.computeRProcess(nn30, T9_30, nSteps30, xA, yAb);
        addCurve("log10(abundance)", xA, yAb);
        plotTitle = "r-Process Abundances"; plotXLabel = "A"; plotYLabel = "log10(Y)";
        resultText = "r-process abundance pattern (simplified)";
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim30"))
        nuc.exportRProcessCSV("r_process.csv");
}

// ── 31. Spallation ─────────────────────────────────────────────────
void GuiApp::renderSim31() {
    ImGui::Text("31. Spallation");
    if (ImGui::CollapsingHeader("Theory: Spallation Reactions##T31")) {
        ImGui::TextWrapped(
            "High-energy protons striking a heavy target knock out nucleons/fragments. "
            "An intranuclear cascade ejects fast particles, leaving a hot residue that "
            "evaporates. Fragment mass distribution is roughly Gaussian centered near target mass.");
    }
    static int At31 = 208;
    static double Ebeam31 = 1000.0;
    ImGui::InputInt("A_target##Sim31", &At31);
    ImGui::InputDouble("E_beam (MeV)##Sim31", &Ebeam31, 100, 500);

    if (ImGui::Button("Compute##Sim31")) {
        clearPlot();
        std::vector<double> xA, yY;
        nuc.computeSpallation(At31, Ebeam31, xA, yY);
        addCurve("Yield (arb)", xA, yY);
        plotTitle = "Spallation Fragments"; plotXLabel = "A_fragment"; plotYLabel = "Yield (arb)";
        std::ostringstream oss;
        oss << "Spallation of A=" << At31 << " at " << Ebeam31 << " MeV";
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim31"))
        nuc.exportSpallationCSV("spallation.csv", At31, Ebeam31);
}

// ── 32. Q-Values ───────────────────────────────────────────────────
void GuiApp::renderSim32() {
    ImGui::Text("32. Nuclear Reaction Q-Values");
    if (ImGui::CollapsingHeader("Theory: Q-Value & Kinematics##T32")) {
        ImGui::TextWrapped(
            "Q = (M_initial - M_final)*c^2 = B_final - B_initial. Q>0: exothermic, Q<0: endothermic. "
            "Threshold energy E_th = -Q*(1 + m_proj/m_target) for Q<0. "
            "Center-of-mass energy: E_cm = E_lab * m_target / (m_proj + m_target).");
    }
    static int Z1_32=1, A1_32=1, Z2_32=7, A2_32=14, Z3_32=8, A3_32=14, Z4_32=0, A4_32=1;
    ImGui::Text("Reaction: (Z1,A1)+(Z2,A2)->(Z3,A3)+(Z4,A4)");
    ImGui::InputInt("Z1##Sim32", &Z1_32); ImGui::SameLine(); ImGui::InputInt("A1##Sim32", &A1_32);
    ImGui::InputInt("Z2##Sim32", &Z2_32); ImGui::SameLine(); ImGui::InputInt("A2##Sim32", &A2_32);
    ImGui::InputInt("Z3##Sim32", &Z3_32); ImGui::SameLine(); ImGui::InputInt("A3##Sim32", &A3_32);
    ImGui::InputInt("Z4##Sim32", &Z4_32); ImGui::SameLine(); ImGui::InputInt("A4##Sim32", &A4_32);

    if (ImGui::Button("Compute##Sim32")) {
        clearPlot();
        double Q = nuc.computeQValue(Z1_32,A1_32,Z2_32,A2_32,Z3_32,A3_32,Z4_32,A4_32);
        std::vector<double> xA, yQ;
        nuc.computeQSystematics(xA, yQ);
        addCurve("Q systematics", xA, yQ);
        plotTitle = "Q-Value Systematics"; plotXLabel = "A"; plotYLabel = "Q (MeV)";
        std::ostringstream oss;
        double Eth = nuc.thresholdEnergy(Q, A1_32 * 931.5, A2_32 * 931.5);
        oss << "Q = " << Q << " MeV, E_threshold = " << Eth << " MeV";
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim32"))
        nuc.exportQValuesCSV("q_values.csv");
}

// ── 33. Relativistic Kinematics ────────────────────────────────────
void GuiApp::renderSim33() {
    ImGui::Text("33. Relativistic Kinematics");
    if (ImGui::CollapsingHeader("Theory: Special Relativity##T33")) {
        ImGui::TextWrapped(
            "E^2 = p^2*c^2 + m^2*c^4, gamma = E/(mc^2), beta = p/E, "
            "rapidity y = atanh(beta) = 0.5*ln((E+p)/(E-p)). "
            "Lorentz boosts transform 4-vectors between frames.");
    }
    static int mode33 = 0;
    const char* modes33[] = {"gamma & beta vs p", "Rapidity vs p"};
    ImGui::Combo("Mode##Sim33", &mode33, modes33, 2);
    static double mass33 = 938.27, pmax33 = 10000.0;
    ImGui::InputDouble("Mass (MeV)##Sim33", &mass33, 10, 100);
    ImGui::InputDouble("p_max (MeV)##Sim33", &pmax33, 1000, 5000);

    if (ImGui::Button("Compute##Sim33")) {
        clearPlot();
        if (mode33 == 0) {
            std::vector<double> xP, yG, yB;
            nuc.computeLorentzBoost(mass33, pmax33, xP, yG, yB);
            addCurve("gamma", xP, yG);
            addCurve("beta", xP, yB);
            plotTitle = "Lorentz Factors"; plotXLabel = "p (MeV/c)"; plotYLabel = "gamma / beta";
        } else {
            std::vector<double> xP, yR;
            nuc.computeRapidity(mass33, pmax33, xP, yR);
            addCurve("rapidity y", xP, yR);
            plotTitle = "Rapidity"; plotXLabel = "p (MeV/c)"; plotYLabel = "y";
        }
        resultText = "Relativistic kinematics for mass = " + std::to_string(mass33) + " MeV";
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim33"))
        nuc.exportRelKinematicsCSV("rel_kinematics.csv", mass33);
}

// ── 34. Mandelstam Variables ───────────────────────────────────────
void GuiApp::renderSim34() {
    ImGui::Text("34. Mandelstam Variables");
    if (ImGui::CollapsingHeader("Theory: Mandelstam s,t,u##T34")) {
        ImGui::TextWrapped(
            "For 2->2 scattering: s=(p1+p2)^2, t=(p1-p3)^2, u=(p1-p4)^2. "
            "Constraint: s+t+u = sum(m_i^2). Crossing symmetry relates s-channel, "
            "t-channel, and u-channel processes.");
    }
    static double m1_34=938.3, m2_34=938.3, m3_34=938.3, m4_34=938.3, smax34=1e7;
    ImGui::InputDouble("m1 (MeV)##Sim34", &m1_34, 10, 100);
    ImGui::InputDouble("m2 (MeV)##Sim34", &m2_34, 10, 100);
    ImGui::InputDouble("sqrt(s)_max (MeV)##Sim34", &smax34, 1e5, 1e6);

    if (ImGui::Button("Compute##Sim34")) {
        clearPlot();
        std::vector<double> xS, yT, yU;
        nuc.computeMandelstam(m1_34, m2_34, m3_34, m4_34, smax34, xS, yT, yU);
        addCurve("t (MeV^2)", xS, yT);
        addCurve("u (MeV^2)", xS, yU);
        plotTitle = "Mandelstam Variables"; plotXLabel = "s (MeV^2)"; plotYLabel = "t, u (MeV^2)";
        resultText = "s + t + u = sum(m_i^2)";
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim34"))
        nuc.exportMandelstamCSV("mandelstam.csv");
}

// ── 35. Rutherford & Mott ──────────────────────────────────────────
void GuiApp::renderSim35() {
    ImGui::Text("35. Rutherford & Mott Scattering");
    if (ImGui::CollapsingHeader("Theory: Coulomb Scattering##T35")) {
        ImGui::TextWrapped(
            "Rutherford: dsigma/dOmega = (Z1*Z2*e^2/(4E))^2 / sin^4(theta/2). "
            "Mott scattering adds relativistic correction (1-beta^2*sin^2(theta/2)). "
            "Deviations from Rutherford reveal nuclear size through the form factor.");
    }
    static int mode35 = 0;
    const char* modes35[] = {"Rutherford", "Mott"};
    ImGui::Combo("Mode##Sim35", &mode35, modes35, 2);
    static int Z1_35 = 2, Z2_35 = 79;
    static double E_35 = 10.0;
    ImGui::InputInt("Z1##Sim35", &Z1_35);
    ImGui::InputInt("Z2##Sim35", &Z2_35);
    ImGui::InputDouble("E (MeV)##Sim35", &E_35, 1.0, 5.0);

    if (ImGui::Button("Compute##Sim35")) {
        clearPlot();
        std::vector<double> xT, yD;
        if (mode35 == 0)
            nuc.computeRutherford(Z1_35, Z2_35, E_35, xT, yD);
        else
            nuc.computeMott(Z1_35, Z2_35, E_35, xT, yD);
        addCurve("dsigma/dOmega", xT, yD);
        plotTitle = (mode35 == 0 ? "Rutherford" : "Mott");
        plotXLabel = "theta (deg)"; plotYLabel = "dsigma/dOmega (fm^2/sr)";
        std::ostringstream oss;
        oss << (mode35 == 0 ? "Rutherford" : "Mott") << " scattering Z1=" << Z1_35
            << " on Z2=" << Z2_35 << " at E=" << E_35 << " MeV";
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim35"))
        nuc.exportRutherfordCSV("rutherford.csv", Z1_35, Z2_35, E_35);
}

// ── 36. DIS ────────────────────────────────────────────────────────
void GuiApp::renderSim36() {
    ImGui::Text("36. Deep Inelastic Scattering");
    if (ImGui::CollapsingHeader("Theory: Structure Functions##T36")) {
        ImGui::TextWrapped(
            "In DIS, the electron probes quark structure. F2(x) = sum(e_q^2 * x * f_q(x)). "
            "Bjorken x = Q^2/(2*M*nu) is the momentum fraction. "
            "Callan-Gross relation F2 = 2*x*F1 confirms spin-1/2 quarks.");
    }
    static double Q2_36 = 10.0;
    ImGui::InputDouble("Q^2 (GeV^2)##Sim36", &Q2_36, 1.0, 5.0);

    if (ImGui::Button("Compute##Sim36")) {
        clearPlot();
        std::vector<double> xB, yF2, yF1;
        nuc.computeStructureFunctions(Q2_36, xB, yF2, yF1);
        addCurve("F2(x)", xB, yF2);
        addCurve("F1(x)", xB, yF1);
        plotTitle = "Structure Functions"; plotXLabel = "x_Bj"; plotYLabel = "F(x)";
        std::ostringstream oss;
        oss << "DIS at Q^2 = " << Q2_36 << " GeV^2";
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim36"))
        nuc.exportDISCSV("dis.csv", Q2_36);
}

// ── 37. Quark Model ────────────────────────────────────────────────
void GuiApp::renderSim37() {
    ImGui::Text("37. Quark Model");
    if (ImGui::CollapsingHeader("Theory: Hadron Masses & SU(3)##T37")) {
        ImGui::TextWrapped(
            "Constituent quark masses: m_u~336, m_d~340, m_s~486 MeV. "
            "Meson masses ~ m_q + m_qbar. Baryon masses ~ 3*m_q. "
            "Gell-Mann-Okubo: (M_Sigma+3*M_Lambda)/4 = (M_N+M_Xi)/2.");
    }
    static int mode37 = 0;
    const char* modes37[] = {"Hadron Mass Table", "Gell-Mann-Okubo"};
    ImGui::Combo("Mode##Sim37", &mode37, modes37, 2);

    if (ImGui::Button("Compute##Sim37")) {
        clearPlot();
        std::ostringstream oss;
        if (mode37 == 0) {
            std::vector<std::string> names; std::vector<double> masses;
            nuc.computeHadronMasses(names, masses);
            std::vector<double> xI(masses.size()), yM(masses.size());
            for (size_t i = 0; i < masses.size(); ++i) { xI[i] = (double)i; yM[i] = masses[i]; }
            addCurve("Mass (MeV)", xI, yM);
            plotTitle = "Hadron Masses"; plotXLabel = "Particle index"; plotYLabel = "Mass (MeV)";
            for (size_t i = 0; i < names.size(); ++i)
                oss << names[i] << ": " << masses[i] << " MeV\n";
        } else {
            std::vector<double> xI, yM;
            nuc.computeGellMannOkubo(xI, yM);
            addCurve("Baryon octet masses", xI, yM);
            plotTitle = "Gell-Mann-Okubo"; plotXLabel = "Index (N,L,S,Xi)"; plotYLabel = "Mass (MeV)";
            double lhs = (yM[2] + 3.0 * yM[1]) / 4.0;
            double rhs = (yM[0] + yM[3]) / 2.0;
            oss << "GMO: (M_Sigma+3*M_Lambda)/4 = " << lhs << ", (M_N+M_Xi)/2 = " << rhs;
        }
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim37"))
        nuc.exportQuarkModelCSV("quark_model.csv");
}

// ── 38. CKM Matrix ─────────────────────────────────────────────────
void GuiApp::renderSim38() {
    ImGui::Text("38. CKM Matrix");
    if (ImGui::CollapsingHeader("Theory: Wolfenstein Parametrization##T38")) {
        ImGui::TextWrapped(
            "The CKM matrix describes quark flavor mixing. Wolfenstein parametrization: "
            "lambda~0.227, A~0.79, rho_bar~0.14, eta_bar~0.36. "
            "The unitarity triangle has angles alpha, beta, gamma. CP violation from eta!=0.");
    }
    static int mode38 = 0;
    const char* modes38[] = {"CKM Matrix Elements", "Unitarity Triangle"};
    ImGui::Combo("Mode##Sim38", &mode38, modes38, 2);
    static double lam38=0.22650, Ackm38=0.790, rho38=0.141, eta38=0.357;
    ImGui::InputDouble("lambda##Sim38", &lam38, 0.001, 0.01);
    ImGui::InputDouble("A##Sim38", &Ackm38, 0.01, 0.05);
    ImGui::InputDouble("rho_bar##Sim38", &rho38, 0.01, 0.05);
    ImGui::InputDouble("eta_bar##Sim38", &eta38, 0.01, 0.05);

    if (ImGui::Button("Compute##Sim38")) {
        clearPlot();
        std::ostringstream oss;
        if (mode38 == 0) {
            std::array<std::array<double,3>,3> V;
            nuc.computeCKMMatrix(lam38, Ackm38, rho38, eta38, V);
            const char* labels[3][3] = {{"Vud","Vus","Vub"},{"Vcd","Vcs","Vcb"},{"Vtd","Vts","Vtb"}};
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    oss << labels[i][j] << " = " << V[i][j] << "\n";
            // Simple bar chart
            std::vector<double> xI = {0,1,2,3,4,5,6,7,8};
            std::vector<double> yV = {V[0][0],V[0][1],V[0][2],V[1][0],V[1][1],V[1][2],V[2][0],V[2][1],V[2][2]};
            addCurve("|V_ij|", xI, yV);
            plotTitle = "CKM Matrix"; plotXLabel = "Element"; plotYLabel = "|V_ij|";
        } else {
            std::vector<double> xT, yT;
            nuc.computeUnitarityTriangle(lam38, Ackm38, rho38, eta38, xT, yT);
            addCurve("Triangle", xT, yT);
            plotTitle = "Unitarity Triangle"; plotXLabel = "Re"; plotYLabel = "Im";
            oss << "Vertices: (0,0), (" << rho38 << "," << eta38 << "), (1,0)";
        }
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim38"))
        nuc.exportCKMCSV("ckm.csv");
}

// ── 39. Neutrino Oscillations ──────────────────────────────────────
void GuiApp::renderSim39() {
    ImGui::Text("39. Neutrino Oscillations");
    if (ImGui::CollapsingHeader("Theory: Neutrino Mixing##T39")) {
        ImGui::TextWrapped(
            "P(nu_a->nu_b) = sin^2(2theta)*sin^2(1.27*Delta_m^2*L/E). "
            "dm^2_21 ~ 7.5e-5 eV^2 (solar), dm^2_32 ~ 2.5e-3 eV^2 (atmospheric). "
            "MSW effect: matter potential modifies effective mixing in the Sun/Earth.");
    }
    static int mode39 = 0;
    const char* modes39[] = {"P vs Energy", "P vs Baseline"};
    ImGui::Combo("Mode##Sim39", &mode39, modes39, 2);
    static double dm2_39 = 2.5e-3, sin2th39 = 0.85, L39 = 300.0, E39 = 1.0, Emax39 = 10.0, Lmax39 = 1000.0;
    ImGui::InputDouble("dm^2 (eV^2)##Sim39", &dm2_39, 1e-4, 1e-3, "%.6f");
    ImGui::InputDouble("sin^2(2theta)##Sim39", &sin2th39, 0.01, 0.1);
    if (mode39 == 0) {
        ImGui::InputDouble("L (km)##Sim39", &L39, 50, 100);
        ImGui::InputDouble("E_max (GeV)##Sim39", &Emax39, 1, 5);
    } else {
        ImGui::InputDouble("E (GeV)##Sim39", &E39, 0.1, 0.5);
        ImGui::InputDouble("L_max (km)##Sim39", &Lmax39, 100, 500);
    }

    if (ImGui::Button("Compute##Sim39")) {
        clearPlot();
        if (mode39 == 0) {
            std::vector<double> xE, yP;
            nuc.computeNeutrinoOscillation(dm2_39, sin2th39, L39, Emax39, xE, yP);
            addCurve("P(survival)", xE, yP);
            plotTitle = "Neutrino Oscillation"; plotXLabel = "E (GeV)"; plotYLabel = "P_survival";
        } else {
            std::vector<double> xL, yP;
            nuc.computeNeutrinoOscVsL(dm2_39, sin2th39, E39, Lmax39, xL, yP);
            addCurve("P(survival)", xL, yP);
            plotTitle = "Neutrino Oscillation"; plotXLabel = "L (km)"; plotYLabel = "P_survival";
        }
        resultText = "Neutrino oscillation probability";
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim39"))
        nuc.exportNeutrinoOscCSV("neutrino_osc.csv", dm2_39, sin2th39);
}

// ── 40. Higgs Mechanism ────────────────────────────────────────────
void GuiApp::renderSim40() {
    ImGui::Text("40. Higgs Mechanism (Toy Model)");
    if (ImGui::CollapsingHeader("Theory: Spontaneous Symmetry Breaking##T40")) {
        ImGui::TextWrapped(
            "The Higgs potential V(phi) = -mu^2*|phi|^2 + lambda*|phi|^4 has a 'Mexican hat' shape. "
            "The minimum at v = mu/sqrt(lambda) breaks electroweak symmetry. "
            "The Higgs mass m_H = sqrt(2)*mu = sqrt(2*lambda)*v ~ 125 GeV.");
    }
    static double mu2_40 = 1.0, lam40 = 0.5;
    ImGui::InputDouble("mu^2##Sim40", &mu2_40, 0.1, 0.5);
    ImGui::InputDouble("lambda##Sim40", &lam40, 0.05, 0.1);

    if (ImGui::Button("Compute##Sim40")) {
        clearPlot();
        std::vector<double> xP, yV;
        nuc.computeHiggsPotential(mu2_40, lam40, xP, yV);
        addCurve("V(phi)", xP, yV);
        plotTitle = "Higgs Potential"; plotXLabel = "phi"; plotYLabel = "V";
        std::ostringstream oss;
        double v = std::sqrt(mu2_40 / lam40);
        double mH = std::sqrt(2.0 * mu2_40);
        oss << "v = " << v << ", m_H = " << mH;
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim40"))
        nuc.exportHiggsCSV("higgs.csv", mu2_40, lam40);
}

// ── 41. Running Coupling Constants ─────────────────────────────────
void GuiApp::renderSim41() {
    ImGui::Text("41. Running Coupling Constants");
    if (ImGui::CollapsingHeader("Theory: Beta Functions##T41")) {
        ImGui::TextWrapped(
            "QED: alpha(Q^2) increases with Q (screening). QCD: alpha_s(Q^2) decreases "
            "(asymptotic freedom). alpha_s(Q) = 1/(b0*ln(Q^2/Lambda^2)), b0=(33-2nf)/(12pi). "
            "Lambda_QCD ~ 200-300 MeV. All three SM couplings may unify at ~10^16 GeV.");
    }
    static int mode41 = 0;
    const char* modes41[] = {"QED 1/alpha", "QCD alpha_s"};
    ImGui::Combo("Mode##Sim41", &mode41, modes41, 2);
    static double Qmax41 = 200.0, Lambda41 = 0.217;
    static int nf41 = 5;
    ImGui::InputDouble("Q_max (GeV)##Sim41", &Qmax41, 10, 50);
    if (mode41 == 1) {
        ImGui::InputDouble("Lambda_QCD (GeV)##Sim41", &Lambda41, 0.01, 0.05);
        ImGui::InputInt("n_f##Sim41", &nf41);
    }

    if (ImGui::Button("Compute##Sim41")) {
        clearPlot();
        if (mode41 == 0) {
            std::vector<double> xQ, yA;
            nuc.computeRunningAlphaQED(Qmax41, xQ, yA);
            addCurve("1/alpha_QED", xQ, yA);
            plotTitle = "Running alpha (QED)"; plotXLabel = "Q (GeV)"; plotYLabel = "1/alpha";
        } else {
            std::vector<double> xQ, yA;
            nuc.computeRunningAlphaQCD(Qmax41, Lambda41, nf41, xQ, yA);
            addCurve("alpha_s", xQ, yA);
            plotTitle = "Running alpha_s (QCD)"; plotXLabel = "Q (GeV)"; plotYLabel = "alpha_s";
        }
        resultText = (mode41 == 0) ? "QED coupling increases with energy" : "QCD: asymptotic freedom";
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim41"))
        nuc.exportRunningCouplingCSV("running_coupling.csv");
}

// ── 42. QED Cross Sections ─────────────────────────────────────────
void GuiApp::renderSim42() {
    ImGui::Text("42. QED Tree-Level Cross Sections");
    if (ImGui::CollapsingHeader("Theory: QED Processes##T42")) {
        ImGui::TextWrapped(
            "e+e- -> mu+mu-: sigma = 4*pi*alpha^2/(3s). "
            "Compton scattering: Klein-Nishina formula reduces to Thomson at low energy. "
            "These are tree-level predictions from QED Feynman diagrams.");
    }
    static int mode42 = 0;
    const char* modes42[] = {"e+e- -> mu+mu-", "Compton (Klein-Nishina)"};
    ImGui::Combo("Mode##Sim42", &mode42, modes42, 2);
    static double smax42 = 1e6, Emax42 = 10.0;
    if (mode42 == 0) ImGui::InputDouble("sqrt(s)_max (MeV)##Sim42", &smax42, 1e4, 1e5);
    else ImGui::InputDouble("E_max (MeV)##Sim42", &Emax42, 1, 5);

    if (ImGui::Button("Compute##Sim42")) {
        clearPlot();
        if (mode42 == 0) {
            std::vector<double> xS, yS;
            nuc.computeEpEmToMuMu(smax42, xS, yS);
            addCurve("sigma (barn)", xS, yS);
            plotTitle = "e+e- -> mu+mu-"; plotXLabel = "sqrt(s) (MeV)"; plotYLabel = "sigma (barn)";
        } else {
            std::vector<double> xE, yS;
            nuc.computeComptonCrossSection(Emax42, xE, yS);
            addCurve("sigma (barn)", xE, yS);
            plotTitle = "Compton Scattering"; plotXLabel = "E_gamma (MeV)"; plotYLabel = "sigma (barn)";
        }
        resultText = (mode42 == 0) ? "QED: sigma ~ 1/s" : "Klein-Nishina cross section";
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim42"))
        nuc.exportQEDCrossSectionsCSV("qed_xsec.csv");
}

// ── 43. Reactor Physics ────────────────────────────────────────────
void GuiApp::renderSim43() {
    ImGui::Text("43. Nuclear Reactor Physics");
    if (ImGui::CollapsingHeader("Theory: Four-Factor Formula##T43")) {
        ImGui::TextWrapped(
            "k_inf = eta * f * p * epsilon. eta: reproduction factor, f: thermal utilization, "
            "p: resonance escape probability, epsilon: fast fission factor. "
            "k_eff = k_inf * P_NL. Criticality: k_eff=1 (steady), >1 (supercritical), <1 (subcritical).");
    }
    static double eta43=1.65, f43=0.71, p43=0.87, eps43=1.02;
    static double k43 = 1.0, l43 = 0.001, tmax43 = 0.1;
    ImGui::InputDouble("eta##Sim43", &eta43, 0.01, 0.05);
    ImGui::InputDouble("f##Sim43", &f43, 0.01, 0.05);
    ImGui::InputDouble("p##Sim43", &p43, 0.01, 0.05);
    ImGui::InputDouble("epsilon##Sim43", &eps43, 0.005, 0.01);
    ImGui::InputDouble("k_eff##Sim43", &k43, 0.001, 0.01);
    ImGui::InputDouble("l (s)##Sim43", &l43, 0.0001, 0.001);
    ImGui::InputDouble("t_max (s)##Sim43", &tmax43, 0.01, 0.05);

    if (ImGui::Button("Compute##Sim43")) {
        clearPlot();
        std::vector<double> xT, yN;
        nuc.computeNeutronLifecycle(k43, l43, tmax43, xT, yN);
        addCurve("n(t)/n(0)", xT, yN);
        plotTitle = "Neutron Population"; plotXLabel = "t (s)"; plotYLabel = "n/n0";
        std::ostringstream oss;
        double kinf = nuc.fourFactorFormula(eta43, f43, p43, eps43);
        oss << "k_inf = " << kinf << ", k_eff = " << k43;
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim43"))
        nuc.exportReactorCSV("reactor.csv");
}

// ── 44. Neutron Diffusion ──────────────────────────────────────────
void GuiApp::renderSim44() {
    ImGui::Text("44. Neutron Moderation & Diffusion");
    if (ImGui::CollapsingHeader("Theory: Diffusion Equation##T44")) {
        ImGui::TextWrapped(
            "D*nabla^2(phi) - Sigma_a*phi + S = 0. Diffusion length L = sqrt(D/Sigma_a). "
            "Moderation: xi = 1 + ((A-1)/(A+1))^2/(2)*ln((A-1)/(A+1)), number of collisions = ln(E0/Eth)/xi. "
            "H (xi=1) is best moderator. C-12: xi~0.158. U-238: xi~0.008.");
    }
    static double D44 = 0.16, SigA44 = 0.0197, S44 = 1e12, Lslab44 = 100.0;
    ImGui::InputDouble("D (cm)##Sim44", &D44, 0.01, 0.05);
    ImGui::InputDouble("Sigma_a (cm^-1)##Sim44", &SigA44, 0.001, 0.005);
    ImGui::InputDouble("S0 (n/cm^3/s)##Sim44", &S44, 1e11, 1e12);
    ImGui::InputDouble("Slab width (cm)##Sim44", &Lslab44, 10, 50);

    if (ImGui::Button("Compute##Sim44")) {
        clearPlot();
        std::vector<double> xP, yF;
        nuc.computeNeutronDiffusion(D44, SigA44, S44, Lslab44, xP, yF);
        addCurve("phi(x)", xP, yF);
        plotTitle = "Neutron Flux"; plotXLabel = "x (cm)"; plotYLabel = "phi (n/cm^2/s)";
        std::ostringstream oss;
        double L = std::sqrt(D44 / SigA44);
        double xi_H = nuc.moderationXi(1.0);
        oss << "L_diffusion = " << L << " cm, xi(H) = " << xi_H;
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim44"))
        nuc.exportNeutronDiffusionCSV("neutron_diffusion.csv", D44, SigA44);
}

// ── 45. Dosimetry ──────────────────────────────────────────────────
void GuiApp::renderSim45() {
    ImGui::Text("45. Dosimetry");
    if (ImGui::CollapsingHeader("Theory: Dose Quantities##T45")) {
        ImGui::TextWrapped(
            "Absorbed dose D = E_dep/m (Gray). Dose equivalent H = D*Q (Sievert). "
            "Quality factor Q: gamma/beta=1, neutrons=5-20, alpha=20. "
            "Kerma = kinetic energy released per unit mass. Inverse square + attenuation.");
    }
    static double act45 = 1e9, energy45 = 0.662, att45 = 0.1;
    ImGui::InputDouble("Activity (Bq)##Sim45", &act45, 1e8, 1e9);
    ImGui::InputDouble("E_gamma (MeV)##Sim45", &energy45, 0.1, 0.5);
    ImGui::InputDouble("Att. coeff (m^-1)##Sim45", &att45, 0.01, 0.05);

    if (ImGui::Button("Compute##Sim45")) {
        clearPlot();
        std::vector<double> xD, yDose;
        nuc.computeDoseVsDistance(act45, energy45, att45, xD, yDose);
        addCurve("Dose rate (Gy/s)", xD, yDose);
        plotTitle = "Dose vs Distance"; plotXLabel = "r (m)"; plotYLabel = "Dose rate (Gy/s)";
        resultText = "Gamma dose rate with inverse-square and attenuation";
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim45"))
        nuc.exportDosimetryCSV("dosimetry.csv", act45, energy45);
}

// ── 46. Bethe-Bloch ────────────────────────────────────────────────
void GuiApp::renderSim46() {
    ImGui::Text("46. Bethe-Bloch Stopping Power");
    if (ImGui::CollapsingHeader("Theory: Energy Loss##T46")) {
        ImGui::TextWrapped(
            "-dE/dx = K*z^2*Z/A/beta^2 * [0.5*ln(2me*beta^2*gamma^2*Tmax/I^2) - beta^2]. "
            "K = 0.307 MeV*cm^2/g. The Bragg peak occurs near end-of-range where beta is small. "
            "Used in radiation therapy (proton/ion beams) for precise dose delivery.");
    }
    static int mode46 = 0;
    const char* modes46[] = {"dE/dx vs E", "Bragg Peak"};
    ImGui::Combo("Mode##Sim46", &mode46, modes46, 2);
    static int Zp46 = 1; static double mp46 = 938.3;
    static int Zt46 = 13; static double At46 = 26.98;
    static double Iexc46 = 166.0, E0_46 = 200.0;
    ImGui::InputInt("Z_proj##Sim46", &Zp46);
    ImGui::InputDouble("m_proj (MeV)##Sim46", &mp46, 10, 100);
    ImGui::InputInt("Z_target##Sim46", &Zt46);
    ImGui::InputDouble("A_target##Sim46", &At46, 1, 5);
    ImGui::InputDouble("I (eV)##Sim46", &Iexc46, 10, 50);
    if (mode46 == 1) ImGui::InputDouble("E0 (MeV)##Sim46", &E0_46, 10, 50);

    if (ImGui::Button("Compute##Sim46")) {
        clearPlot();
        if (mode46 == 0) {
            std::vector<double> xE, yD;
            nuc.computeBetheBloch(Zp46, mp46, Zt46, At46, Iexc46, xE, yD);
            addCurve("dE/dx (MeV cm^2/g)", xE, yD);
            plotTitle = "Bethe-Bloch"; plotXLabel = "T (MeV)"; plotYLabel = "dE/dx (MeV cm^2/g)";
        } else {
            std::vector<double> xD, yD;
            nuc.computeBraggPeak(Zp46, mp46, Zt46, At46, Iexc46, E0_46, xD, yD);
            addCurve("dE/dx (MeV cm^2/g)", xD, yD);
            plotTitle = "Bragg Peak"; plotXLabel = "Depth (g/cm^2)"; plotYLabel = "dE/dx (MeV cm^2/g)";
        }
        resultText = "Bethe-Bloch stopping power";
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim46"))
        nuc.exportBetheBlochCSV("bethe_bloch.csv", Zp46, mp46, Zt46, At46);
}

// ── 47. Cherenkov Radiation ────────────────────────────────────────
void GuiApp::renderSim47() {
    ImGui::Text("47. Cherenkov Radiation");
    if (ImGui::CollapsingHeader("Theory: Cherenkov Effect##T47")) {
        ImGui::TextWrapped(
            "When beta > 1/n, a charged particle emits Cherenkov light. "
            "Cone angle: cos(theta) = 1/(n*beta). Threshold: beta_th = 1/n. "
            "Photon yield: dN/dx = 2*pi*alpha*sin^2(theta)*integral(1/lambda^2)dlambda.");
    }
    static int mode47 = 0;
    const char* modes47[] = {"Yield vs Momentum", "Spectrum"};
    ImGui::Combo("Mode##Sim47", &mode47, modes47, 2);
    static double n47 = 1.33, mass47 = 105.66, pmax47 = 1000.0;
    static double beta47 = 0.99;
    ImGui::InputDouble("n (refractive index)##Sim47", &n47, 0.01, 0.1);
    ImGui::InputDouble("Mass (MeV)##Sim47", &mass47, 10, 50);
    if (mode47 == 0) ImGui::InputDouble("p_max (MeV)##Sim47", &pmax47, 100, 500);
    else ImGui::InputDouble("beta##Sim47", &beta47, 0.001, 0.01);

    if (ImGui::Button("Compute##Sim47")) {
        clearPlot();
        std::ostringstream oss;
        if (mode47 == 0) {
            std::vector<double> xP, yPh;
            nuc.computeCherenkovYield(n47, pmax47, mass47, xP, yPh);
            addCurve("Photons/cm", xP, yPh);
            plotTitle = "Cherenkov Yield"; plotXLabel = "p (MeV/c)"; plotYLabel = "dN/dx (cm^-1)";
        } else {
            std::vector<double> xL, yDN;
            nuc.computeCherenkovSpectrum(beta47, n47, 300, 700, xL, yDN);
            addCurve("dN/dlambda", xL, yDN);
            plotTitle = "Cherenkov Spectrum"; plotXLabel = "lambda (nm)"; plotYLabel = "dN/dlambda";
        }
        double theta = nuc.cherenkovAngle(0.99, n47) * 180.0 / 3.14159;
        oss << "Cherenkov angle (beta=0.99) = " << theta << " deg";
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim47"))
        nuc.exportCherenkovCSV("cherenkov.csv", n47, mass47);
}

// ── 48. Synchrotron Radiation ──────────────────────────────────────
void GuiApp::renderSim48() {
    ImGui::Text("48. Synchrotron Radiation");
    if (ImGui::CollapsingHeader("Theory: Synchrotron Emission##T48")) {
        ImGui::TextWrapped(
            "Relativistic charged particles in magnetic fields emit synchrotron radiation. "
            "Critical frequency omega_c = 1.5*gamma^3*c/rho. Power ~ E^4/(rho^2*m^4). "
            "Spectral brightness peaks near omega_c. Key for synchrotron light sources.");
    }
    static double E48 = 3.0, B48 = 1.0;
    static double mass48 = 0.511;
    ImGui::InputDouble("E (GeV)##Sim48", &E48, 0.5, 1.0);
    ImGui::InputDouble("B (T)##Sim48", &B48, 0.1, 0.5);
    ImGui::InputDouble("Mass (MeV)##Sim48", &mass48, 0.1, 10);

    if (ImGui::Button("Compute##Sim48")) {
        clearPlot();
        std::vector<double> xO, yP;
        nuc.computeSynchrotronSpectrum(E48, B48, mass48, xO, yP);
        addCurve("Spectral power (arb)", xO, yP);
        plotTitle = "Synchrotron Spectrum"; plotXLabel = "omega (Hz)"; plotYLabel = "S(omega)";
        std::ostringstream oss;
        double gamma = E48 * 1000.0 / mass48;
        oss << "gamma = " << gamma;
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim48"))
        nuc.exportSynchrotronCSV("synchrotron.csv", E48, B48);
}

// ── 49. Cosmic Ray Showers ─────────────────────────────────────────
void GuiApp::renderSim49() {
    ImGui::Text("49. Cosmic Ray Showers");
    if (ImGui::CollapsingHeader("Theory: Heitler Model##T49")) {
        ImGui::TextWrapped(
            "Electromagnetic showers: gamma -> e+e-, e -> e+gamma. Particle number doubles "
            "each radiation length. Maximum at X_max = X0*ln(E0/Ec)/ln(2). "
            "Lateral spread characterized by Moliere radius R_M ~ 80 m in air.");
    }
    static int mode49 = 0;
    const char* modes49[] = {"Longitudinal Profile", "Lateral Distribution"};
    ImGui::Combo("Mode##Sim49", &mode49, modes49, 2);
    static double E0_49 = 1e3, Ec49 = 85.0, Rm49 = 80.0;
    ImGui::InputDouble("E0 (GeV)##Sim49", &E0_49, 100, 500);
    if (mode49 == 0) ImGui::InputDouble("Ec (MeV)##Sim49", &Ec49, 5, 20);
    else ImGui::InputDouble("R_Moliere (m)##Sim49", &Rm49, 5, 20);

    if (ImGui::Button("Compute##Sim49")) {
        clearPlot();
        if (mode49 == 0) {
            std::vector<double> xD, yN;
            nuc.computeHeitlerShower(E0_49, Ec49, xD, yN);
            addCurve("N(X)", xD, yN);
            plotTitle = "Shower Profile"; plotXLabel = "X (g/cm^2)"; plotYLabel = "N_particles";
        } else {
            std::vector<double> xR, yRho;
            nuc.computeLateralDistribution(E0_49, Rm49, xR, yRho);
            addCurve("rho(r)", xR, yRho);
            plotTitle = "Lateral Distribution"; plotXLabel = "r (m)"; plotYLabel = "density (m^-2)";
        }
        std::ostringstream oss;
        oss << "E0 = " << E0_49 << " GeV, N_max ~ " << E0_49 / (Ec49 / 1000.0);
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim49"))
        nuc.exportCosmicShowerCSV("cosmic_shower.csv", E0_49);
}

// ── 50. Monte Carlo Transport ──────────────────────────────────────
void GuiApp::renderSim50() {
    ImGui::Text("50. Monte Carlo Particle Transport");
    if (ImGui::CollapsingHeader("Theory: MC Transport##T50")) {
        ImGui::TextWrapped(
            "Particles transported through matter undergo random interactions. "
            "Mean free path = 1/Sigma_t. Exponential attenuation I = I0*exp(-Sigma_t*x). "
            "Monte Carlo: sample step lengths from -ln(xi)/Sigma_t. "
            "Validates against analytical Beer-Lambert law.");
    }
    static int mode50 = 0;
    const char* modes50[] = {"Exponential Attenuation", "Monte Carlo Simulation"};
    ImGui::Combo("Mode##Sim50", &mode50, modes50, 2);
    static double SigmaT50 = 0.5, xmax50 = 10.0;
    static int nPart50 = 10000;
    ImGui::InputDouble("Sigma_t (cm^-1)##Sim50", &SigmaT50, 0.05, 0.1);
    ImGui::InputDouble("x_max (cm)##Sim50", &xmax50, 1, 5);
    if (mode50 == 1) ImGui::InputInt("N_particles##Sim50", &nPart50);

    if (ImGui::Button("Compute##Sim50")) {
        clearPlot();
        std::ostringstream oss;
        if (mode50 == 0) {
            std::vector<double> xP, yI;
            nuc.computeExponentialAttenuation(SigmaT50, xmax50, xP, yI);
            addCurve("I/I0", xP, yI);
            plotTitle = "Exponential Attenuation"; plotXLabel = "x (cm)"; plotYLabel = "I/I0";
            oss << "Mean free path = " << 1.0 / SigmaT50 << " cm";
        } else {
            std::vector<double> xB, yC;
            nuc.runSimpleMC(SigmaT50, xmax50, nPart50, xB, yC);
            addCurve("MC interactions", xB, yC);
            std::vector<double> xA, yA;
            nuc.computeExponentialAttenuation(SigmaT50, xmax50, xA, yA);
            for (auto& v : yA) v *= SigmaT50;
            addCurve("Analytical", xA, yA);
            plotTitle = "MC vs Analytical"; plotXLabel = "x (cm)"; plotYLabel = "Interaction density";
            oss << "MC: " << nPart50 << " particles, MFP = " << 1.0 / SigmaT50 << " cm";
        }
        resultText = oss.str();
    }
    ImGui::SameLine();
    if (ImGui::Button("Export CSV##Sim50"))
        nuc.exportMonteCarloCSV("monte_carlo.csv", SigmaT50, nPart50);
}
