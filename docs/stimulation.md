# Stimulation modelling

Step 4 answers the question: **if we switch on a contact, which tissue does
it activate?** The answer comes in three layers. Each one is a model you can
check against the one before:

1. the **electric potential** in the tissue (a partial differential equation)
2. the **volume of tissue activated** (VTA) from an electric-field threshold
3. **axons** that do or don't fire (a cable equation with ion channels)

```bash
build/stx-stim data/slicer/MR-head.nrrd --atlas-dir atlas_out \
               --trajectory plan_out/trajectory.csv --out-dir stim_out
build/stx-viewer data/slicer/MR-head.nrrd --overlay stim_out/efield.nii.gz \
               --overlay-range 0.2 1.5 --trajectory stim_out/lead_trajectory.csv --zoom 5
```

Useful options:

* `--contact K`: the active contact (default 1).
* `--amplitude V`: voltage-controlled stimulation (default −3 V, cathodic).
* `--current-ma MA`: current-controlled stimulation instead (negative = cathodic).
* `--pulse-width US`: pulse width in µs (default 60).
* `--fiber UM`: axon fibre diameter (default 5.7 µm).
* `--threshold`: the VTA threshold in V/mm (default 0.2).
* `--homogeneous S`: use one conductivity everywhere.
* `--encapsulation MM`: add a fibrous sheath around the lead.
* `--spacing MM`: the grid spacing (default 0.25 mm).
* `--no-axons`: skip the axon model.

The whole run takes about 12 s on 4 cores (6 s with `--no-axons`).

## 1. The lead

`stx/stimulation/Lead.h` describes ring-contact leads by five numbers. The
values come from the [OSS-DBS electrode
docs](https://oss-dbsv2.readthedocs.io/en/stable/electrode_files/Medtronic_DBS.html):

| | diameter | insulated tip | contact length | gap | contact centres from tip |
|---|---|---|---|---|---|
| Medtronic 3389 | 1.27 mm | 1.5 mm | 1.5 mm | 0.5 mm | 2.25, 4.25, 6.25, 8.25 mm |
| Medtronic 3387 | 1.27 mm | 1.5 mm | 1.5 mm | 1.5 mm | 2.25, 5.25, 8.25, 11.25 mm |

`LeadPlacement::onTrajectory()` puts the lead on the step 3 path with the
chosen contact's centre on the target (`--contact-at-target`).

## 2. The potential: a Poisson problem

At DBS frequencies (around 130 Hz, with pulses of tens of µs) tissue acts
mostly like a resistor. Capacitive and inductive effects are small. This
is the *quasi-static approximation*. Charge is then conserved at every
instant, so the current density J = σE = −σ∇V has no divergence:

```
∇·(σ ∇V) = 0     in tissue           σ = conductivity (S/m)
V = V_contact    on the active contact          (Dirichlet)
σ ∂V/∂n = 0      on the insulation               (Neumann)
```

### Finite volumes: the grid is a resistor network

`buildLeadConductor()` builds a grid aligned with the lead: x and y run
across it and z runs along it, every 0.25 mm. The lead is then a staircase
cylinder centred on the grid axis. Each voxel is a node. Two neighbours
that share a face of area A, a distance h apart, are joined by a resistor:

```
G_ij = σ_face · A / h,      σ_face = 2 σ_i σ_j / (σ_i + σ_j)
```

The harmonic mean is two half-voxel resistors in series. This choice
conserves current across a boundary between, say, CSF and white matter. An
arithmetic mean would let current leak through an insulator. Kirchhoff's
current law at each free voxel (the currents into it sum to zero) gives a
row of a linear system **A V = b**:

* A is symmetric, positive definite, and has 7 non-zeros per row.
* Contact voxels are known values, so they move into b.
* Insulation voxels have σ = 0, so they drop out.
* *Inactive* contacts are given the conductivity of metal and left free.
  They then settle at one potential with zero net current, which is what
  a real unconnected ("floating") contact does.

Finite volumes on a regular grid give the same equations as the simplest
finite elements. The difference is in how the geometry is represented: here
a staircase, and in FEM a fitted tetrahedral mesh (see Limits).

### Solving it: preconditioned conjugate gradient

A has about a million rows and is stored only implicitly as three
face-conductance arrays. `solvePotential()` runs the **conjugate gradient**
method with a Jacobi (diagonal) preconditioner, parallelised with OpenMP.
The MRHead problem has 1.03 M voxels and converges to a relative residual
of 10⁻⁶ in about 1,100 iterations, in a few seconds.

### The far boundary

The real return electrode is the stimulator case in the chest, far outside
our 24 mm box. Grounding the box (`OuterBoundary::Ground`) would put the
return electrode 12 mm away and draw too much current. Instead the box
faces use a **far-field** (Robin) condition. Outside the box, V is assumed
to fall off as 1/r from the active contact, so on a face
∂V/∂n = −V cos θ / r. In the network this is one extra resistor from each
face voxel to "infinity":

```
G_boundary = σ A / (r / cos θ + h/2)
```

### Checks against exact answers (`tests/test_stimulation.cpp`)

* **Two slabs in series** between plate electrodes give a resistor chain,
  which the solver reproduces exactly (to float precision).
* **A sphere electrode** in an infinite medium has the exact solution
  V = V₀ a / r and I = 4πσaV₀. With the far-field box at 10 mm, the
  potential at 3, 5 and 8 mm is within 6%, |E| at 5 mm is within 8%, and
  the current is 4.4% low. The staircase sphere is slightly smaller than the
  true sphere. A grounded box draws more than 10% more current, which is why
  the far-field condition is the default.
* **A linear potential** on a rotated, anisotropic grid gives a constant |E|.
* **3389 lead, 0.2 S/m**: the field is rotationally symmetric about the lead
  axis. The impedance is **534 Ω**.

### Impedance and voltage vs current control

The problem is linear, so we solve it once with 1 V on the contact. The
current that flows out is I₁ (`electrodeCurrent()`), which gives the
impedance Z = 1 V / I₁. Any setting is then a rescaling:

* **voltage-controlled**: V = amplitude × V₁
* **current-controlled**: V = (I / I₁) × V₁

Clinical impedances are about 1 kΩ, higher than the 534 Ω above. Within
weeks of implantation the lead gets a sheath of scar tissue. Adding
`--encapsulation 0.5` (0.5 mm at 0.1 S/m) raises the MRHead impedance from
794 Ω to 908 Ω and shrinks the VTA. In voltage mode the sheath takes part of
the voltage. In current mode it would not change the field outside it.

## 3. Tissue conductivity

Conductivities are SimNIBS's standard low-frequency values: **CSF 1.654,
grey matter 0.275, white matter 0.126 S/m**. Each patient voxel is assigned
a class by the same 3-class k-means on T1 as step 3, and the atlas
ventricles are set to CSF. `--homogeneous 0.2` uses one value instead.

On MRHead the tissue within 5 mm of contact 1 comes out as 94% "white". The
STN and the structures around it are fibre-rich and fall between the grey
and white T1 intensities. This is a real weakness of T1-only segmentation.
Groups that model DBS often use a homogeneous value, or add
diffusion-tensor anisotropy.

In voltage mode, the conductivity matters less than you might expect. If σ
is the same everywhere, it cancels out of ∇·(σ∇V) = 0, so the potential (and
the VTA) don't depend on it at all. Only the current does:

| MRHead, contact 1, −3 V | impedance | current | VTA (0.2 V/mm) |
|---|---|---|---|
| homogeneous 0.2 S/m | 534 Ω | 5.6 mA | 158 mm³ |
| T1 tissue classes | 794 Ω | 3.8 mA | 156 mm³ |
| tissue classes + 0.5 mm sheath | 908 Ω | 3.3 mA | 135 mm³ |

## 4. Volume of tissue activated (E-field)

`fieldMagnitude()` computes |E| = |∇V| in V/mm by central differences. The
VTA is the tissue where |E| ≥ 0.2 V/mm. This is a common default (for
example in Lead-DBS), based on axon-model studies such as Åström et al.
(2015). The field is computed on the fine lead grid, then
resampled to the patient (`efield.nii.gz`, `vta.nii.gz`). The atlas overlap
is counted on the 0.25 mm lead grid.

**Result on MRHead** (step 3 plan for the right STN, 3389 with contact 1 on
the target, −3 V, 60 µs):

```
Impedance 794 ohm  ->  -3.00 V drives -3.78 mA
E-field VTA (|E| >= 0.20 V/mm): 156.1 mm^3, radius at the contact 3.4 mm
Structures in the VTA:
  right-subthalamic-nuclei         94.5 mm^3  (46.9% of it)
  right-substantia-nigra           19.8 mm^3  ( 2.5% of it)
  right-thalamus                    4.8 mm^3  ( 0.1% of it)
```

| E-field ≥ 0.2 V/mm around contact 1 | MASSP atlas at the same spot (STN blue, SN pink) |
|---|---|
| ![](images/stim-efield-mrhead.png) | ![](images/stim-atlas-mrhead.png) |

The VTA covers about half the STN and spills a little into the substantia
nigra below it. Spread into the SN is one reason a lower contact can cause
side effects. Try `--contact 2` or `--amplitude -2` and compare.

## 5. Axons: the cable equation

A field threshold stands in for the real question, which is whether an axon
fires. `stx/stimulation/Axon.h` answers that directly with a **myelinated
axon** model (McNeal 1976). Myelin insulates, so only the nodes of Ranvier
(1 µm wide, L = 100 × fibre diameter apart) exchange current with the
outside. For node n:

```
C dV_n/dt = Ga (V_{n−1} − 2V_n + V_{n+1})          axial current along the axon
          + Ga (Ve_{n−1} − 2Ve_n + Ve_{n+1})       the stimulus
          − I_ion(V_n, m_n, h_n)                    ion channels
```

V is the membrane potential relative to rest, Ve is the extracellular
potential from section 2 sampled at each node, and Ga = π d² / (4 ρᵢ L) is
the axial conductance between nodes.

* **The activating function** (Rattay 1986) is the stimulus term divided by
  C, `activatingFunction()`. It is the *second spatial difference* of Ve.
  Under a cathode, Ve has a negative peak, so its second difference is
  positive and depolarises the node. That is why cathodic pulses work at
  lower amplitudes. The nodes either side are hyperpolarised ("virtual
  anodes").
* **The ion channels** follow the Hodgkin-Huxley formalism with the CRRSS
  kinetics for mammalian nodes at 37 °C (Chiu et al. 1979, Sweeney et al.
  1987). These have only a fast Na⁺ current m²h and a leak, with
  gNa = 1445 mS/cm², gL = 128 mS/cm² and C = 2.5 µF/cm².
* **Integration** (`simulateAxon()`) is semi-implicit. The gates use
  exponential Euler. The voltages use backward Euler, which needs one
  tridiagonal (Thomas algorithm) solve per 0.5 µs step. This is the same
  scheme NEURON uses, and it stays stable at any time step.
* **Threshold** (`activationThreshold()`): an axon *fires* if an action
  potential reaches its ends. The search scans the amplitude upward and then
  bisects. A plain bisection can be fooled because firing is not monotonic.
  Far above threshold, the virtual anodes can block the spike (*cathodic
  block*). The test suite hit exactly this with 200 µs pulses.
* **Axon length**: the end nodes of a sealed axon feel the *first*
  difference of Ve. A short axon therefore gets falsely excited at its ends.
  The default is 41 nodes (23 mm), and beyond the field grid Ve continues as
  the 1/r far field. With 21 nodes, the MRHead activation radius came out
  as 7 mm. With 41 nodes it is 4 mm.

Textbook checks on a point source in 0.2 S/m (5.7 µm fibre, 60 µs):

| | threshold |
|---|---|
| cathodic, 1 mm away | 0.29 mA |
| cathodic, 2 mm away | 1.38 mA (about r², as the activating function predicts) |
| anodic, 1 mm away | 1.29 mA (4.5 × cathodic) |
| cathodic, 1 mm, 200 µs pulse | 0.22 mA (strength–duration) |
| 10 µm fibre, 2 mm | 0.66 mA (bigger fibres are easier to excite) |

### Axons around the MRHead lead

`stx-stim` lays 5.7 µm axons across the lead (along the lead grid's x axis)
at 1–7 mm from its axis and ±6 mm along it. It finds each threshold and
writes them to `axon_thresholds.csv`:

```
  distance (mm)  threshold at contact level
       1.0        0.23 V =   0.29 mA   (|E| there 0.45 V/mm)
       2.0        1.03 V =   1.29 mA   (|E| there 0.61 V/mm)
       3.0        2.20 V =   2.77 mA   (|E| there 0.57 V/mm)
       4.0        2.61 V =   3.28 mA   (|E| there 0.38 V/mm)
       5.0        4.18 V =   5.26 mA
Fibre activation at 3.0 V: radius 4.0 mm at the contact
|E| at threshold near the contact (median): 0.44 V/mm  (the E-field VTA used 0.20)
```

So for these fibres and this orientation, the axon model activates out to
4.0 mm, while the 0.2 V/mm VTA reaches 3.4 mm. The field strength at which
an axon fires is not one number. It depends on fibre diameter, pulse width,
orientation, and how the field *changes* along the axon. That last factor
is the activating function, which a field threshold ignores. Comparing the
two models is a good exercise: try `--fiber 2` or `--fiber 10`, and
`--pulse-width 120`.

## Limits (read before trusting any number)

* **Staircase geometry.** At 0.25 mm the 1.27 mm lead is about 5 voxels
  across. Production tools (OSS-DBS, Lead-DBS/FastField, COMSOL) use
  fitted tetrahedral FEM meshes that are refined near the contacts. Here,
  halving `--spacing` costs 8× the memory.
* **Isotropic, frequency-independent tissue.** White matter conducts better
  along its fibres (DTI-based anisotropy), and tissue is slightly
  capacitive. Both are ignored.
* **Monophasic single pulse.** Real devices use charge-balanced biphasic
  pulses at about 130 Hz. Multiple active contacts are supported by the
  solver (`ContactSetting`) but not exposed in `stx-stim` yet.
* **Axon model.** The model has straight axons in one orientation and no
  MRG-style paranode or internode detail. Thresholds carry about 2%
  bisection tolerance and come from a coarse 0.5 mm sampling grid.
* **T1-only tissue classes and the 2 mm atlas warp** carry over from steps
  2 and 3.
* Research and education only. Never use this to program a real device.

## References

* McNeal DR (1976) Analysis of a model for excitation of myelinated nerve.
  *IEEE Trans Biomed Eng* 23:329–337.
* Rattay F (1986) Analysis of models for external stimulation of axons.
  *IEEE Trans Biomed Eng* 33:974–977.
* Chiu SY, Ritchie JM, Rogart RB, Stagg D (1979) A quantitative description
  of membrane currents in rabbit myelinated nerve. *J Physiol* 292:149–166.
* Sweeney JD, Mortimer JT, Durand D (1987) Modeling of mammalian myelinated
  nerve for functional neuromuscular stimulation. *Proc IEEE EMBS* 9:1577–1578.
* Butson CR, McIntyre CC (2005) Tissue and electrode capacitance reduce
  neural activation volumes during deep brain stimulation.
  *Clin Neurophysiol* 116:2490–2500.
* Åström M et al. (2015) Relationship between neural activation and
  electric field distribution during deep brain stimulation.
  *IEEE Trans Biomed Eng* 62:664–672.
* Saturnino GB et al. (2019) SimNIBS 2.1: a comprehensive pipeline for
  individualized electric field modelling. In *Brain and Human Body
  Modeling* (Springer). Conductivity values.
