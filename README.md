cd ~/D0-Meson-Reconstruction
cat > README.md << 'EOF'
# D⁰ Meson Invariant Mass Reconstruction & Azimuthal Correlations

Self-directed ROOT/C++ project exploring open-charm reconstruction techniques relevant to ALICE analyses and the **BEACON project** (NCN OPUS 2024/55/B/ST2/01643) at Warsaw University of Technology.

## 🎯 Physics Goal
Reconstruct D⁰ → K⁻π⁺ decays via invariant mass method, practice combinatorial background subtraction, and explore azimuthal (Δη–Δφ) correlations for jet-like structure studies.

##  How to Run
```bash
# Requires ROOT ≥ 6.24
root -l -b -q d0_reconstruction_correlation.c