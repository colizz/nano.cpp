# nano.cpp

`nano.cpp` (also named as `NanoAODTools.Cpp`) is a C++ rewrite of selected [NanoAOD-tools](https://github.com/cms-nanoAOD/nanoAOD-tools)/[NanoHRTTools](https://github.com/hqucms/NanoHRT-tools) workflows.

The goal is to keep the analysis logic human-readable while making the event loop faster and easier to validate. The style is intentionally close to the traditional ROOT event loop:

- read one event
- build objects
- apply selections
- compute new features
- write a skim tree

The guiding idea is:

> Agents write, you review.

The framework is designed so AI agents can write straightforward C++ while humans can still review the physics logic in a direct, readable way.

## Why This Exists

The original NanoAOD-tools code is Python-based and flexible, but it is not as fast as columnar analysis frameworks such as RDataFrame or awkward-array/coffea. This repository keeps the useful NanoAOD-tools programming model and moves the event processing to C++ for faster ntuplization.

The intended style is explicit event-level code:

```cpp
auto fatjets = event.collection("FatJet").objects();

for (auto &jet : event.collection("Jet").objects()) {
  const auto btag = jet.get<float>("btagUParTAK4B");
  if (jet.pt() > 30.0f && std::abs(jet.eta()) < 2.4f && btag > btag_wp) {
    bjets.push_back(jet);
  }
}

event.set("bjets", bjets);
event.set("leptonicW", leptonic_w);

for (auto &fj : fatjets) {
  fj.set("subjets", linked_subjets);
  fj.set("dr_T", delta_r_to_top);
  fj.set("is_qualified", true);
}
```

In practice this means:

- Object collections are accessed from the event, for example `event.collection("FatJet")`.
- NanoAOD branches are accessed as typed object attributes, for example `fj.get<float>("msoftdrop")`.
- New event-level values can be attached to `event`, for example:
  - attach selected muons: `event.set("muons", selected_muons);`
  - attach corrected MET: `event.set("met_pt", corrected_met_pt);`
  - attach the reconstructed W candidate: `event.set("leptonicW", leptonic_w);`
- New object-level features can be attached to each object, for example:
  - attach corrected four-vectors: `auto corrected_p4 = polar_p4(obj); obj.set("p4", corrected_p4);`
  - attach linked subjets to a given fatjet: `fj.set("subjets", linked_subjets);`
- Channel producers are plain C++ event loops. In the main `analyze()` function, use `return false` to veto an event.
- A YAML card in `configs/run/` contains all information to guide the run.
- Corrections use modern correctionlib payloads where possible. JEC and MET corrections build on the [CMSJMECalculators](https://gitlab.cern.ch/cms-analysis/general/CMSJMECalculators) project.

You do not need to write this code or worry about C++ syntax; agents will fill in the implementation, and you only need to review it.

## Current Scope

The implemented channels are:

- `muon`: a heavy-flavour muon control region targeting semileptonic ttbar-like phase space, enriched in boosted top/W jets.
- `trigsf`: a semileptonic ttbar control region for measuring boosted AK8 event-level trigger efficiencies and data/MC scale factors.
- `minimal`: a lightweight boosted-AK8 stream that runs the shared lepton cleaning, JME, and fatjet preparation, then keeps the leading cleaned AK8 jet above the configured `channels.minimal.leading_fatjet_pt_min` threshold.
- `qcd`: a dijet control region that retains the two leading cleaned AK8 jets and requires at least one qualified fatjet satisfying the soft-drop mass selection, with secondary-vertex matching enabled by default. The region is enriched in heavy-flavor QCD jets and provides gluon-enriched proxy samples for X->bb/cc calibration studies, including sfBDT-based methods.
- `zbb`: a boosted dijet control region for Xbb tagging calibration. It selects the highest-Xbb AK8 candidate above 250 GeV and a second AK8 above 200 GeV, both with `|eta| < 2.5`. The Xbb threshold is optional. The matched trigger decision is stored in `passHTTrig`.
- `zmm`: a boosted Z→μμ recoil control region that constrains the inclusive Z+jets cross section. It requires two opposite-sign muons, dimuon pT of at least 400 GeV and a 75–105 GeV mass window. Muons with corrected pT between 20 and 55 GeV must pass LooseID. From 55 GeV they must pass Tracker HighPtID and TkIsoLoose. The matched trigger decision is stored in `passMuTrig`.

Both channels retain events regardless of the matched trigger decision. Zbb
replaces the `fatjetHLTSF*` branches with `passHTTrig` and
`trigger_probe_{pt,msd,gptmass_x2p}`. The probe coordinates describe the
highest-pT cleaned AK8 jet before Xbb ranking in each JME variation.

For Zmm MC, multiply `muonIDSF * muonIsoSF * muonHLTSF` into the event weight.
`muonIDSF` includes LooseID below 55 GeV and the product of Tracker HighPtID
and Global/Tracker reconstruction SFs from 55 GeV. `muonIsoSF` applies the
TkIsoLoose SF to the high-pT legs. The run cards specify the payload keys.

`muonHLTSF_source=3` identifies the direct Tracker HighPt trigger SF approximation
for the Mu50, CascadeMu100 and HighPtTkMu100 OR. It uses the per-muon SF for one eligible muon and
`SF1 + SF2 - SF1*SF2` for two. The efficiency-stat output branches carry
the nominal value for this source.

The Zmm channel requires a cleaned, muon-separated AK8 jet with corrected pT
above 200 GeV by default. Set `channels.zmm.require_fatjet: false` in the run
card, or pass `--set channels.zmm.require_fatjet=false`, to accept events without
such a jet. In those events `fj_1_is_qualified` is false and fatjet branches
retain their default values.

For Zbb v15 data, `channels.zbb.globalpart_xbb_min` defaults to `"off"`.
Pass `--set channels.zbb.globalpart_xbb_min=0.975` to require
`fj_1_globalParT3_Xbb / (fj_1_globalParT3_Xbb + fj_1_globalParT3_QCD) > 0.975`.
The optional `apply_xbb_cut` setting controls the existing three-tagger cut independently.

For Zbb data/MC comparisons, compute the score as
`fj_1_globalParT3_Xbb / (fj_1_globalParT3_Xbb + fj_1_globalParT3_QCD)`
and apply the same score bins to both samples, for example
`(0.95, 0.975]`, `(0.975, 0.99]`, and `(0.99, 1]`. For a Zmm recoil-jet
comparison with inclusive skims, require `fj_1_is_qualified` in both samples.

Main files:

- `app/nano_run.cpp`: local runner.
- `app/nano_make_condor.cpp`: Condor submission builder.
- `configs/run/`: runnable YAML cards.
- `configs/common/`: shared NanoAOD branch catalogues, input branch manifests, and stored tagger manifests.
- `configs/samples/`: dataset YAML files for batch submission.

For agents: for framework details, read `docs/framework-structure.md`.

## Build the Project

Clone the repository with its submodules:

```bash
git clone --recurse-submodules https://github.com/colizz/nano.cpp.git
cd nano.cpp
```

Or, from an existing checkout, update the repository and its submodules:

```bash
git pull --ff-only
git submodule sync --recursive
git submodule update --init --recursive
```

Use the ROOT/LCG runtime before configuring, building, or running:

```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_108/x86_64-el9-gcc13-opt/setup.sh
```

Build:

```bash
cmake -S . -B build
cmake --build build -j
```

## Process One Input

Example using a local validation file:

```bash
build/nano_run \
  --input-files /store/mc/RunIISummer20UL18NanoAODv9/TTToSemiLeptonic_TuneCP5_13TeV-powheg-pythia8/NANOAODSIM/106X_upgrade2018_realistic_v16_L1v1-v1/120000/87DEE912-70CF-A549-B10B-1A229B256E88.root \
  --output-file muon_2018_test.root \
  --config configs/run/muon_2018_v9.yaml \
  --channel muon \
  --num-events 5000
```

`--input-files` accepts one file or a comma-separated list. Local paths, `root://...` paths, and `/store/...` paths are supported.

If `--variations` is omitted, it defaults to `nominal`. Outputs are always written with a variation suffix, so the example above writes `muon_2018_test_nominal.root`.

Useful options:

```bash
--tree-name Events
--set output.include_lhe_weights=true
--variations nominal,jes_up,jes_down
```

`output.include_lhe_weights` defaults to `false`. Enabling it copies both `LHEPdfWeight` and
`LHEScaleWeight` as float vectors in nominal outputs. Their lengths are stored
by the vectors themselves. Non-nominal outputs retain empty vectors, and the
disabled setting omits both branches and their physical input reads. Data contain
empty vectors. Nominal MC missing either source branch fails before producing
outputs, including when no events pass the skim. Vector lengths are copied from
the source without an era-specific PDF/scale prescription.
`output.include_ps_weights` copies the full `PSWeight` vector when present in
nominal MC, with empty vectors for data, other variations, or files without
the branch. The 2024 and 2025 Zbb and Zmm run cards enable this option.
The full input `Runs` tree is copied into each MC output for normalization,
including when the skim selects no events.

In Zbb and Zmm, `lheVpt` copies the NanoAOD `LHE_Vpt` value. Some hadronic
W/Z samples store zero in this branch. A zero is replaced by the pT of the
unique W or Z in `LHEPart` when available. Data and inputs without
`LHE_Vpt` use `-1`.

`--variations` takes a comma-separated list and writes one ROOT file per requested variation. Supported names are `nominal`, `jes_up`, `jes_down`, `jer_up`, `jer_down`, `met_up`, `met_down`, `muon_scale_up`, `muon_scale_down`, `muon_smear_up`, and `muon_smear_down`.

## Run Validation

See [tests/README.md](tests/README.md).

## Make Condor Jobs

Create a Condor work directory from a sample YAML:

```bash
build/nano_make_condor \
  --input-yaml configs/samples/muon_2018_v9_MC.yaml \
  --job-dir jobs/condor_muon_2018_v9_MC \
  --output-dir /path/to/output \
  --config configs/run/muon_2018_v9.yaml \
  --channel muon \
  --nfiles-per-job 5 \
  --num-events -1
```

This creates the requested Condor work directory, copies a merged config snapshot, packs the repository, and writes `submit.jdl`.

Submit manually:

```bash
cd jobs/condor_muon_2018_v9_MC
condor_submit submit.jdl
```

Each job runs `process.sh`, unpacks the repository, builds it if needed, prints the full `nano_run` command, and writes variation-suffixed ROOT pieces under `<output-dir>/pieces/`. Without `--variations`, Condor jobs also default to nominal and write `*_nominal.root` pieces.

After jobs finish, return to the repository root and merge Condor pieces with:

```bash
build/nano_merge /path/to/output
```

Pass the base output directory, not the `pieces/` subdirectory. `nano_merge` reads input pieces from `<output-dir>/pieces/`.

It writes merged ROOT files to a temporary directory and copies each one under `<output-dir>/` as soon as its merge completes.

## Adding Channels

Follow `docs/create-new-channel.md`.

The intended workflow is that you define the physics purpose and review the logic, while agents help write a new channel by following the existing producer pattern.
