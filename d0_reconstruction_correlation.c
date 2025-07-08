// d0_reconstruction_correlation.C
// This ROOT macro simulates D0 meson decays (D0 -> K- + pi+) and a generic trigger particle.
// It then reconstructs the D0 invariant mass and calculates the azimuthal angle difference
// between the reconstructed D0 and the trigger particle, demonstrating basic angular correlation analysis.
//
// To run this macro in ROOT:
// .L d0_reconstruction_correlation.C
// d0_reconstruction_correlation();

#include <TROOT.h>          // ROOT core
#include <TCanvas.h>        // For creating drawing canvases
#include <TH1F.h>           // For 1D histograms
#include <TH2F.h>           // For 2D histograms
#include <TLorentzVector.h> // For 4-vectors (momentum and energy)
#include <TRandom3.h>       // For random number generation
#include <TFile.h>          // For ROOT file I/O
#include <TTree.h>          // For storing event data
#include <iostream>         // For standard I/O (cout)
#include <vector>           // For dynamic arrays

// Define particle masses (in GeV/c^2)
const double MASS_PION = 0.13957; // Mass of charged pion
const double MASS_KAON = 0.49367; // Mass of charged kaon
const double MASS_D0 = 1.86483;   // Mass of D0 meson

// --- Particle Class (Demonstrates OOP) ---
// A simple class to represent a particle with its 4-momentum.
class Particle
{
public:
    TLorentzVector p; // 4-momentum vector (Px, Py, Pz, E)
    int pdgCode;      // Particle Data Group ID (e.g., 211 for pi+, -211 for pi-, 321 for K+, -321 for K-)

    // Default constructor
    Particle() : pdgCode(0) {}

    // Constructor with 4-momentum components and PDG code
    Particle(double px, double py, double pz, double energy, int pdg) : p(px, py, pz, energy), pdgCode(pdg) {}

    // Constructor with TLorentzVector and PDG code
    Particle(const TLorentzVector &vec, int pdg) : p(vec), pdgCode(pdg) {}

    // Method to calculate transverse momentum (pT)
    double GetPt() const
    {
        return p.Pt();
    }

    // Method to calculate pseudorapidity (eta)
    double GetEta() const
    {
        return p.Eta();
    }

    // Method to calculate azimuthal angle (phi)
    double GetPhi() const
    {
        return p.Phi();
    }
};

// --- Main Analysis Function ---
void d0_reconstruction_correlation()
{
    // 1. Setup ROOT environment and histograms
    gROOT->SetStyle("Plain"); // Set a simple style
    gStyle->SetOptStat(1111); // Display statistics box
    gStyle->SetOptFit(111);   // Display fit parameters

    // Histograms
    TH1F *hInvMass = new TH1F("hInvMass", "Invariant Mass of K#pi Pairs;M_{K#pi} (GeV/c^{2});Counts", 100, 1.7, 2.0);
    TH1F *hD0Pt = new TH1F("hD0Pt", "Transverse Momentum of Reconstructed D^{0};p_{T} (GeV/c);Counts", 100, 0, 10);
    TH1F *hTriggerPt = new TH1F("hTriggerPt", "Transverse Momentum of Trigger Particle;p_{T} (GeV/c);Counts", 100, 0, 10);
    TH1F *hDeltaPhi = new TH1F("hDeltaPhi", "#Delta#phi (D^{0} - Trigger);#Delta#phi (rad);Counts", 100, -TMath::Pi() / 2, 3 * TMath::Pi() / 2); // Range for 2-particle correlation

    // 2D histogram for (pT, DeltaPhi)
    TH2F *hD0PtVsDeltaPhi = new TH2F("hD0PtVsDeltaPhi", "D^{0} p_{T} vs #Delta#phi;p_{T} (GeV/c);#Delta#phi (rad)", 50, 0, 10, 50, -TMath::Pi() / 2, 3 * TMath::Pi() / 2);

    // 2. Simulation Parameters
    TRandom3 *rand = new TRandom3(); // Random number generator
    int numEvents = 100000;          // Number of simulated events

    // Define acceptance cuts (example values, tune as needed)
    double minPt = 0.5;  // GeV/c
    double maxPt = 5.0;  // GeV/c
    double maxEta = 0.8; // Pseudorapidity

    // 3. Event Loop
    for (int i = 0; i < numEvents; ++i)
    {
        // Simulate a D0 meson decay (K- + pi+)
        // We'll generate the D0 momentum first, then decay it.
        // For simplicity, let's assume D0 has a flat pT distribution for now.
        double d0_pt = rand->Uniform(1.0, 8.0);            // D0 pT from 1 to 8 GeV/c
        double d0_phi = rand->Uniform(0, 2 * TMath::Pi()); // D0 phi from 0 to 2pi
        double d0_eta = rand->Uniform(-0.5, 0.5);          // D0 eta

        TLorentzVector d0_p4;
        d0_p4.SetPtEtaPhiM(d0_pt, d0_eta, d0_phi, MASS_D0);

        // Decay D0 into K- and pi+
        // Using TGenPhaseSpace for realistic 2-body decay kinematics
        // (Requires a separate example for full implementation, simplified here for brevity)
        // For this example, we'll just give K and pi some random momenta around the D0 direction
        // and add some smearing to simulate detector resolution and combinatorial background.

        // Simulate K- and pi+ with some random smearing around D0 kinematics
        // This is a simplified approach to generate 'daughter' particles
        // In a real analysis, you'd get these from a detector simulation or data.
        double k_pt = rand->Gaus(d0_pt * 0.6, 0.5);  // Kaon pT
        double pi_pt = rand->Gaus(d0_pt * 0.4, 0.5); // Pion pT
        double k_phi = rand->Gaus(d0_phi, 0.2);      // Kaon phi
        double pi_phi = rand->Gaus(d0_phi, 0.2);     // Pion phi
        double k_eta = rand->Gaus(d0_eta, 0.1);      // Kaon eta
        double pi_eta = rand->Gaus(d0_eta, 0.1);     // Pion eta

        // Ensure positive pT
        if (k_pt < 0.1)
            k_pt = 0.1;
        if (pi_pt < 0.1)
            pi_pt = 0.1;

        // Calculate energy from mass and momentum
        double k_energy = TMath::Sqrt(k_pt * k_pt * TMath::Cos(k_eta) * TMath::Cos(k_eta) + MASS_KAON * MASS_KAON);      // Simplified E from pT and eta
        double pi_energy = TMath::Sqrt(pi_pt * pi_pt * TMath::Cos(pi_eta) * TMath::Cos(pi_eta) + MASS_PION * MASS_PION); // Simplified E

        // Create TLorentzVectors for K- and pi+
        TLorentzVector p4_kaon, p4_pion;
        p4_kaon.SetPtEtaPhiM(k_pt, k_eta, k_phi, MASS_KAON);
        p4_pion.SetPtEtaPhiM(pi_pt, pi_eta, pi_phi, MASS_PION);

        // Apply acceptance cuts (simple example)
        if (p4_kaon.Pt() < minPt || p4_kaon.Pt() > maxPt || TMath::Abs(p4_kaon.Eta()) > maxEta ||
            p4_pion.Pt() < minPt || p4_pion.Pt() > maxPt || TMath::Abs(p4_pion.Eta()) > maxEta)
        {
            continue; // Skip if particles are outside acceptance
        }

        // Reconstruct D0 candidate from K- and pi+
        TLorentzVector p4_d0_candidate = p4_kaon + p4_pion;
        hInvMass->Fill(p4_d0_candidate.M()); // Fill invariant mass histogram

        // If the candidate is close to D0 mass, consider it a signal candidate
        if (TMath::Abs(p4_d0_candidate.M() - MASS_D0) < 0.015)
        { // Mass window for D0
            hD0Pt->Fill(p4_d0_candidate.Pt());

            // Simulate a generic trigger particle for correlation
            double trigger_pt = rand->Uniform(1.0, 10.0);
            double trigger_phi = rand->Uniform(0, 2 * TMath::Pi());
            hTriggerPt->Fill(trigger_pt);

            // Calculate DeltaPhi between D0 candidate and trigger particle
            double deltaPhi = p4_d0_candidate.Phi() - trigger_phi;

            // Normalize DeltaPhi to be within [-pi/2, 3pi/2] for correlation plots
            // (or [-pi, pi] if you prefer a different convention, but 2pi range is common for trigger-associated)
            while (deltaPhi < -TMath::Pi() / 2)
                deltaPhi += 2 * TMath::Pi();
            while (deltaPhi >= 3 * TMath::Pi() / 2)
                deltaPhi -= 2 * TMath::Pi();

            hDeltaPhi->Fill(deltaPhi);
            hD0PtVsDeltaPhi->Fill(p4_d0_candidate.Pt(), deltaPhi);
        }
    }

    // 4. Draw Results
    TCanvas *c1 = new TCanvas("c1", "D0 Invariant Mass", 800, 600);
    hInvMass->Draw();
    c1->SaveAs("d0_inv_mass.png");

    TCanvas *c2 = new TCanvas("c2", "D0 Pt and Trigger Pt", 800, 600);
    c2->Divide(2, 1);
    c2->cd(1);
    hD0Pt->Draw();
    c2->cd(2);
    hTriggerPt->Draw();
    c2->SaveAs("d0_trigger_pt.png");

    TCanvas *c3 = new TCanvas("c3", "Delta Phi (D0 - Trigger)", 800, 600);
    hDeltaPhi->Draw();
    c3->SaveAs("d0_delta_phi.png");

    TCanvas *c4 = new TCanvas("c4", "D0 Pt vs Delta Phi", 800, 600);
    hD0PtVsDeltaPhi->Draw("COLZ"); // COLZ for color map
    c4->SaveAs("d0_pt_vs_delta_phi.png");

    // 5. Clean up (optional, ROOT handles memory for histograms created with 'new' in macros)
    // delete hInvMass;
    // delete hD0Pt;
    // delete hTriggerPt;
    // delete hDeltaPhi;
    // delete hD0PtVsDeltaPhi;
    // delete rand;
    // delete c1; delete c2; delete c3; delete c4;
}