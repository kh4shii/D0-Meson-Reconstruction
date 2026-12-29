// D0 -> K- pi+ : simulate decays plus random pairs, fit the mass peak and
// look at the angle between the D0 and a trigger particle.
// Run: root -l -b -q d0_reconstruction_correlation.c
#include <TCanvas.h>
#include <TF1.h>
#include <TGenPhaseSpace.h>
#include <TH1F.h>
#include <TLorentzVector.h>
#include <TMath.h>
#include <TRandom3.h>
#include <TStyle.h>
#include <TSystem.h>
#include <iostream>

const double M_PI_CH = 0.13957, M_K = 0.49368, M_D0 = 1.86484; // GeV

TRandom3 rng(42);

// detector effect: smear pT by 1 %, angles by 1 mrad
TLorentzVector smear(const TLorentzVector &p)
{
    TLorentzVector q;
    q.SetPtEtaPhiM(p.Pt() * rng.Gaus(1, 0.01), p.Eta() + rng.Gaus(0, 0.001),
                   p.Phi() + rng.Gaus(0, 0.001), p.M());
    return q;
}

TLorentzVector randomTrack(double mass)
{
    TLorentzVector p;
    p.SetPtEtaPhiM(0.5 + rng.Exp(0.8), rng.Uniform(-0.8, 0.8), rng.Uniform(-TMath::Pi(), TMath::Pi()), mass);
    return p;
}

bool accepted(const TLorentzVector &p) { return p.Pt() > 0.5 && fabs(p.Eta()) < 0.8; }

double wrap(double dphi) // into [-pi/2, 3pi/2)
{
    while (dphi < -TMath::Pi() / 2) dphi += 2 * TMath::Pi();
    while (dphi >= 1.5 * TMath::Pi()) dphi -= 2 * TMath::Pi();
    return dphi;
}

void d0_reconstruction_correlation()
{
    gSystem->mkdir("plots", kTRUE);
    gStyle->SetOptStat(0);
    const int nSignal = 20000, nRandom = 400000;

    TH1F *hMass = new TH1F("hMass", "K#pi pairs;M(K#pi) (GeV/c^{2});pairs / 3 MeV", 100, 1.72, 2.02);
    TH1F *hPeak = new TH1F("hPeak", "D^{0} - trigger;#Delta#phi (rad);pairs", 36, -TMath::Pi() / 2, 1.5 * TMath::Pi());
    TH1F *hSide = (TH1F *)hPeak->Clone("hSide");
    hPeak->Sumw2();
    hSide->Sumw2();
    int trueInFit = 0;

    auto fill = [&](const TLorentzVector &k, const TLorentzVector &pi, double triggerPhi)
    {
        TLorentzVector d = k + pi;
        hMass->Fill(d.M());
        double dphi = wrap(d.Phi() - triggerPhi), off = fabs(d.M() - M_D0);
        if (off < 0.03) hPeak->Fill(dphi);                    // peak region
        if (off > 0.06 && off < 0.12) hSide->Fill(dphi, 0.5); // sidebands, twice as wide
        return d.M() > 1.72 && d.M() < 2.02;
    };

    // real decays: the trigger goes roughly opposite to the D0
    double daughters[2] = {M_K, M_PI_CH};
    TGenPhaseSpace decay;
    gRandom = &rng;
    for (int i = 0; i < nSignal; ++i)
    {
        TLorentzVector d0;
        d0.SetPtEtaPhiM(1 + rng.Exp(2.0), rng.Uniform(-0.5, 0.5), rng.Uniform(-TMath::Pi(), TMath::Pi()), M_D0);
        decay.SetDecay(d0, 2, daughters);
        decay.Generate(); // two-body decay, every event has weight 1
        TLorentzVector k = smear(*decay.GetDecay(0)), pi = smear(*decay.GetDecay(1));
        if (accepted(k) && accepted(pi))
            trueInFit += fill(k, pi, d0.Phi() + TMath::Pi() + rng.Gaus(0, 0.5));
    }
    // random pairs: no peak, no angular correlation
    for (int i = 0; i < nRandom; ++i)
        fill(randomTrack(M_K), randomTrack(M_PI_CH), rng.Uniform(-TMath::Pi(), TMath::Pi()));

    // Gaussian peak on a second-order polynomial
    TF1 *f = new TF1("f", "[0]*0.003/(sqrt(2*pi)*[2])*exp(-0.5*((x-[1])/[2])^2)+[3]+[4]*(x-1.865)+[5]*(x-1.865)^2", 1.72, 2.02);
    f->SetParameters(5000, 1.865, 0.012, hMass->GetBinContent(5), 0, 0);
    f->SetParLimits(2, 0.003, 0.04);
    hMass->Fit(f, "RQL");
    std::cout << "true D0 pairs in the fit range: " << trueInFit << "\n"
              << "fitted yield: " << f->GetParameter(0) << " +- " << f->GetParError(0) << "\n"
              << "fitted mass:  " << f->GetParameter(1) << " +- " << f->GetParError(1) << " GeV\n"
              << "fitted width: " << 1000 * f->GetParameter(2) << " MeV\n"
              << "chi2 / ndf:   " << f->GetChisquare() / f->GetNDF() << "\n";

    TCanvas *c = new TCanvas("c", "", 800, 600);
    hMass->SetMinimum(0);
    hMass->Draw("E");
    c->SaveAs("plots/d0_inv_mass.png");

    hPeak->Add(hSide, -1); // remove the background under the peak
    std::cout << "largest Delta phi bin at " << hPeak->GetBinCenter(hPeak->GetMaximumBin()) << " rad\n";
    hPeak->SetTitle("D^{0} - trigger, sidebands subtracted");
    hPeak->Draw("E");
    c->SaveAs("plots/d0_delta_phi.png");
    gRandom = nullptr;
}
