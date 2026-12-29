# D⁰ → K⁻π⁺ in simulated events

ROOT macro that hides D⁰ decays in a background of random Kπ pairs, finds the mass peak again and looks at the angle between the D⁰ and a trigger particle.

The decays use two-body kinematics from `TGenPhaseSpace`. Momenta are smeared by 1%, and both tracks need pT > 0.5 GeV/c and |η| < 0.8. The mass spectrum is fitted with a Gaussian on a second-order polynomial.

![Mass peak](plots/d0_inv_mass.png)

The fit finds 11008 ± 176 D⁰, and 10984 were really there. The fitted mass is 1.86488 ± 0.00018 GeV for an input of 1.86484 GeV.

![Angular correlation](plots/d0_delta_phi.png)

The angular distribution is what remains after subtracting the mass sidebands. The peak near π is there because I generated the trigger opposite to the D⁰, so this only shows that the subtraction works.

Real data is much harder. This has no event generator, no detector, no decay-vertex cuts and no pairs with swapped K and π masses, and the peak is far cleaner than it would be in an experiment.

```
root -l -b -q d0_reconstruction_correlation.c
```
