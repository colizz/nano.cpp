#include "nano/producers/HeavyFlavZmmSampleProducer.h"

#include "nano/core/Collection.h"
#include "nano/core/Helpers.h"

#include <correction.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <optional>
#include <stdexcept>

namespace nano {

/*
 * Channel summary: zmm
 *
 * Purpose
 * - Select boosted Z->mumu events for a clean recoil-jet control sample.
 *
 * Event selection implemented in this producer
 * - Apply the configured muon scale correction and MC resolution smearing.
 * - Require exactly two muons with pt > 20 GeV and |eta| < 2.4.
 *   Require LooseID below 55 GeV and Tracker HighPtID with TkIsoLoose from 55 GeV.
 * - Require opposite charges, dimuon pt >= 400 GeV and 75 <= mass <= 105 GeV.
 * - Build loose-lepton collections for jet cleaning through shared
 *   base-producer helpers, using nominal corrected muon momenta.
 * - Compute AK4/AK8/SubJet JME corrections once, then apply the requested
 *   variation before selecting the cleaned AK8 jets and corrected MET.
 * - When channels.zmm.require_fatjet is enabled (the default), require at
 *   least one cleaned AK8 jet with pt > 200 GeV, |eta| < 2.4, the base
 *   jet ID, and DeltaR > 0.8 from both selected muons.
 * - Keep only the leading separated AK8 jet for output.
 * - Store the matched trigger decision in passMuTrig. Match within DeltaR < 0.1
 *   and require muon pt > 55 GeV for Mu50 or > 105 GeV for the Mu100 paths.
 * - On MC, multiply the ID, reconstruction and isolation SFs for their
 *   respective legs and combine eligible trigger SFs as SF1 + SF2 - SF1*SF2.
 */

namespace {

constexpr float mu50_minimum_pt = 55.f;
constexpr std::array muon_sf_names{"muonHLTSF", "muonIDSF", "muonIsoSF"};
constexpr std::array muon_sf_suffixes{"", "_stat_up", "_stat_down", "_syst_up", "_syst_down"};
using Factors = std::array<float, muon_sf_suffixes.size()>;

Factors evaluate_sf(const correction::Correction &sf, double eta, double momentum) {
  const auto nominal = static_cast<float>(sf.evaluate({eta, momentum, "nominal"}));
  const auto stat = std::abs(static_cast<float>(sf.evaluate({eta, momentum, "stat"})));
  const auto syst = std::abs(static_cast<float>(sf.evaluate({eta, momentum, "syst"})));
  return {nominal, nominal + stat, nominal - stat, nominal + syst, nominal - syst};
}

std::optional<Factors> trigger_sf(const std::vector<ObjectView> &muons, const correction::Correction &sf) {
  // The selected pair is ordered by corrected pT.
  if (muons[0].pt() <= mu50_minimum_pt) {
    return std::nullopt;
  }

  auto factors = evaluate_sf(sf, muons[0].eta(), muons[0].pt());
  if (muons[1].pt() > mu50_minimum_pt) {
    const auto second_leg = evaluate_sf(sf, muons[1].eta(), muons[1].pt());
    // Approximate the trigger OR by applying inclusion-exclusion directly to SFs.
    std::transform(factors.begin(), factors.end(), second_leg.begin(), factors.begin(),
                   [](float first, float second) { return first + second - first * second; });
  }
  return factors;
}

bool pass_high_pt_selection(const ObjectView &muon) {
  return muon.get<std::int32_t>("highPtId") >= 1 && muon.get<std::int32_t>("tkIsoId") >= 1;
}

std::size_t muon_variation_index(JmeVariation variation) {
  switch (variation) {
  case JmeVariation::MuonScaleUp:
    return 1U;
  case JmeVariation::MuonScaleDown:
    return 2U;
  case JmeVariation::MuonSmearUp:
    return 3U;
  case JmeVariation::MuonSmearDown:
    return 4U;
  default:
    return 0U;
  }
}

}  // namespace

HeavyFlavZmmSampleProducer::HeavyFlavZmmSampleProducer(ProducerConfig config, const ZmmMuonCorrections &corrections,
                                                       std::vector<JmeVariation> variations)
    : HeavyFlavBaseProducer([&config] {
        config.channel = "zmm";
        return config;
      }()),
      nlo_ew_weight_producer_(config_), requested_variations_(std::move(variations)) {
  const auto campaign_key = config_.era + "_NanoAOD" + config_.nano_version;
  const auto campaign_entry = corrections.campaigns.find(campaign_key);
  if (campaign_entry == corrections.campaigns.end()) {
    throw std::runtime_error("Missing muon correction campaign: " + campaign_key);
  }
  const auto &campaign = campaign_entry->second;
  const auto payload_dir = corrections.payload_dir + "/" + campaign.payload_subdir + "/" + campaign.version;
  const auto scale_smearing_file = payload_dir + "/" + campaign.scale_smearing_file;
  const auto add_systematics = std::any_of(
      requested_variations_.begin(), requested_variations_.end(),
      [](JmeVariation variation) { return muon_variation_index(variation) != 0U; });
  if (std::filesystem::exists(scale_smearing_file)) {
    mc_muon_calculator_ = std::make_unique<MuonVariationsCalculator>(MuonVariationsCalculator::create(
        scale_smearing_file, add_systematics, true, corrections.smearing_file,
        corrections.smearing_tool));
    data_muon_calculator_ = std::make_unique<MuonVariationsCalculator>(MuonVariationsCalculator::create(scale_smearing_file,
        false, false, "", ""));
  }
  const auto z_sf = correction::CorrectionSet::from_file(payload_dir + "/" + campaign.sf_file);
  const auto high_pt_sf = correction::CorrectionSet::from_file(payload_dir + "/" + campaign.high_pt_sf_file);
  const auto &keys = config_.channel_options.strings;
  loose_id_sf_ = z_sf->at(keys.at("muon_loose_id_sf_key"));
  high_pt_id_sf_ = high_pt_sf->at(keys.at("muon_high_pt_id_sf_key"));
  global_tracker_sf_ = high_pt_sf->at(keys.at("muon_global_tracker_sf_key"));
  iso_sf_ = high_pt_sf->at(keys.at("muon_iso_sf_key"));
  hlt_sf_ = z_sf->at(keys.at("muon_hlt_sf_key"));

  const auto it = config_.channel_options.bools.find("require_fatjet");
  if (it != config_.channel_options.bools.end()) {
    require_fatjet_ = it->second;
  }
}

void HeavyFlavZmmSampleProducer::begin_file() {
  HeavyFlavBaseProducer::begin_file();
  nlo_ew_weight_producer_.begin_file(out_);
  out_.branch("passMuTrig", false);
  out_.branch("leptonicZ_pt", 0.0f);
  out_.branch("leptonicZ_mass", 0.0f);
  for (int index = 0; index < 2; ++index) {
    const auto prefix = "muon" + std::to_string(index) + "_";
    out_.branch(prefix + "pt", 0.0f);
    out_.branch(prefix + "eta", 0.0f);
    out_.branch(prefix + "phi", 0.0f);
    out_.branch(prefix + "mass", 0.0f);
    out_.branch(prefix + "miniIso", 0.0f);
  }
  out_.branch("muonHLTSF_effstat_up", 1.f);
  out_.branch("muonHLTSF_effstat_down", 1.f);
  out_.branch("muonHLTSF_valid", true);
  out_.branch("muonHLTSF_source", std::int32_t{0});
  for (const std::string name : muon_sf_names) {
    for (const auto *suffix : muon_sf_suffixes) {
      out_.branch(name + suffix, 1.f);
    }
  }
}

namespace {

JmeVariation muon_selection_variation(JmeVariation variation) {
  return muon_variation_index(variation) == 0U ? JmeVariation::Nominal : variation;
}

bool pass_matched_muon_trigger(Event &event, const std::vector<ObjectView> &muons) {
  const bool fired_mu50 = safe_bool(event, "HLT_Mu50");
  const bool fired_mu100 = safe_bool(event, "HLT_CascadeMu100") || safe_bool(event, "HLT_HighPtTkMu100");
  if (!fired_mu50 && !fired_mu100) {
    return false;
  }
  const auto trigger_objects = event.collection("TrigObj").objects();
  for (const auto &muon : muons) {
    // NanoAOD muon filter bits 10 and 11 group the Mu50 and Mu100 legs.
    const auto bits = ((fired_mu50 && muon.pt() > mu50_minimum_pt) ? (1ULL << 10) : 0ULL) |
                      ((fired_mu100 && muon.pt() > 105.f) ? (1ULL << 11) : 0ULL);
    if (bits && std::any_of(trigger_objects.begin(), trigger_objects.end(), [&](const ObjectView &object) {
          return object.get<std::int32_t>("id") == 13 &&
                 (object.get<std::uint64_t>("filterBits") & bits) && delta_r(muon, object) < 0.1f;
        })) {
      return true;
    }
  }
  return false;
}

void apply_muon_momenta(const MuonVariationsCalculator::result_t &result, JmeVariation variation,
                        std::vector<ObjectView> &muons) {
  const auto index = muon_variation_index(variation);
  if (index >= result.size()) {
    throw std::runtime_error("Requested muon variation is unavailable");
  }
  const auto &corrected_pt = result.pt(index);
  if (corrected_pt.size() != muons.size()) {
    throw std::runtime_error("Muon correction output size mismatch");
  }
  for (std::size_t i = 0; i < muons.size(); ++i) {
    muons[i].set("pt", corrected_pt[i]);
    muons[i].set("p4",
                 ObjectView::LorentzVector(corrected_pt[i], muons[i].eta(),
                                           muons[i].phi(), muons[i].mass()));
  }
}

}  // namespace

MuonVariationsCalculator::result_t
HeavyFlavZmmSampleProducer::compute_muon_momenta(
    Event &event, const std::vector<ObjectView> &muons) const {
  if (!mc_muon_calculator_ || !data_muon_calculator_)
    throw std::runtime_error("Muon momentum correction unavailable for this campaign");
  MuonVariationsCalculator::p4compv_t pt;
  MuonVariationsCalculator::p4compv_t eta;
  MuonVariationsCalculator::p4compv_t phi;
  MuonVariationsCalculator::p4compv_int charge;
  MuonVariationsCalculator::p4compv_int layers;
  pt.reserve(muons.size());
  eta.reserve(muons.size());
  phi.reserve(muons.size());
  charge.reserve(muons.size());
  layers.reserve(muons.size());
  for (const auto &muon : muons) {
    pt.push_back(muon.pt());
    eta.push_back(muon.eta());
    phi.push_back(muon.phi());
    charge.push_back(muon.get<std::int32_t>("charge"));
    layers.push_back(muon.get<std::int32_t>("nTrackerLayers"));
  }

  const auto seed =
      static_cast<int>(event.scalar<std::uint64_t>("event") & 0x7fffffffULL);
  // The calculator produces nominal and all enabled momentum shifts together.
  return event.is_mc()
             ? mc_muon_calculator_->produce(pt, eta, phi, charge, layers, seed)
             : data_muon_calculator_->produce(pt, eta, phi, charge, layers, seed);
}

HeavyFlavZmmSampleProducer::MuonWeights
HeavyFlavZmmSampleProducer::muon_weights(const std::vector<ObjectView> &muons) const {
  const auto multiply = [](Factors &total, const Factors &leg) {
    std::transform(total.begin(), total.end(), leg.begin(), total.begin(), std::multiplies<float>{});
  };

  MuonWeights weights;
  for (auto &factors : weights.factors) {
    factors.fill(1.f);
  }
  auto &[hlt, id, iso] = weights.factors;
  if (const auto trigger = trigger_sf(muons, *hlt_sf_)) {
    hlt = *trigger;
    weights.hlt_source = 3;
  }
  for (const auto &muon : muons) {
    const double pt = muon.pt();
    const double eta = muon.eta();
    if (pt < mu50_minimum_pt) {
      multiply(id, evaluate_sf(*loose_id_sf_, eta, pt));
      continue;
    }
    const double abs_eta = std::abs(eta);
    multiply(id, evaluate_sf(*high_pt_id_sf_, abs_eta, pt));
    multiply(id, evaluate_sf(*global_tracker_sf_, abs_eta, pt * std::cosh(eta)));
    multiply(iso, evaluate_sf(*iso_sf_, abs_eta, pt));
  }
  return weights;
}

// Compute muon momentum corrections once and cache the dimuon selection for
// each requested muon state.
bool HeavyFlavZmmSampleProducer::analyze_common(Event &event) {
  auto muons = event.collection("Muon").objects();
  // Either ID can qualify, depending on the corrected pT in each variation.
  const auto id_count = std::count_if(muons.begin(), muons.end(), [](const ObjectView &muon) {
    return std::abs(muon.eta()) < 2.4f && (muon.get<bool>("looseId") || pass_high_pt_selection(muon));
  });
  if (id_count < 2) {
    return false;
  }
  // Compute corrected muon pT once, including MC resolution smearing and the
  // scale/smear shifts when requested. Cache all states for later selection.
  auto variations = compute_muon_momenta(event, muons);
  event.set("muon_variations", std::move(variations));

  bool passes_any_variation = false;
  for (const auto variation : requested_variations_) {
    const auto muon_variation = muon_selection_variation(variation);
    const auto indices_key = "muon_indices_" + std::string(variation_name(muon_variation));
    if (!event.has(indices_key)) {
      // Select and cache the dimuon pair once per distinct muon state.
      select_muons(event, muon_variation);
    }
    passes_any_variation = !event.get<std::vector<std::size_t>>(indices_key).empty() || passes_any_variation;
  }
  if (!passes_any_variation) {
    return false;
  }
  // Common lepton cleaning uses nominal kinematics, independently of the
  // requested variation order. ObjectView instances share these mutable values.
  apply_muon_momenta(event.get<MuonVariationsCalculator::result_t>("muon_variations"), JmeVariation::Nominal, muons);
  prepare_common_objects(event);
  return true;
}

// Apply the cached muon pT corrections for this state.
// Cache the selected muons' indices in the original Muon collection, ordered by
// descending pT, and their combined four-vector under keys specific to this state.
void HeavyFlavZmmSampleProducer::select_muons(Event &event, JmeVariation variation) {
  const auto suffix = std::string(variation_name(variation));
  event.set("muon_indices_" + suffix, std::vector<std::size_t>{});
  auto muons = event.collection("Muon").objects();
  apply_muon_momenta(event.get<MuonVariationsCalculator::result_t>("muon_variations"), variation, muons);
  std::vector<ObjectView> selected;
  for (auto &muon : muons) {
    const bool pass_id = muon.pt() < mu50_minimum_pt ? muon.get<bool>("looseId")
                                                    : pass_high_pt_selection(muon);
    if (muon.pt() > 20.f && std::abs(muon.eta()) < 2.4f && pass_id) {
      selected.push_back(muon);
    }
  }
  if (selected.size() != 2U) {
    return;
  }
  std::sort(selected.begin(), selected.end(), [](const auto &a, const auto &b) { return a.pt() > b.pt(); });
  if (selected[0].get<std::int32_t>("charge") * selected[1].get<std::int32_t>("charge") >= 0) {
    return;
  }

  const auto z = selected[0].p4() + selected[1].p4();
  if (z.Pt() < 400.0 || z.M() < 75.0 || z.M() > 105.0) {
    return;
  }
  event.set("muon_indices_" + suffix, std::vector<std::size_t>{selected[0].index(), selected[1].index()});
  event.set("leptonicZ_" + suffix, z);
}

// Restore the cached muon state, apply the requested JME variation, and select
// the leading recoil jet. Fill accepted events once per requested variation;
// muon variations use nominal JME, while JME variations use nominal muons.
bool HeavyFlavZmmSampleProducer::analyze_variation(Event &event, const JmeEventResult &jme_result, JmeVariation variation) {
  const auto muon_variation = muon_selection_variation(variation);
  const auto suffix = std::string(variation_name(muon_variation));
  const auto &indices = event.get<std::vector<std::size_t>>("muon_indices_" + suffix);
  if (indices.empty()) {
    return false;
  }
  auto all_muons = event.collection("Muon").objects();
  apply_muon_momenta(event.get<MuonVariationsCalculator::result_t>("muon_variations"), muon_variation, all_muons);
  std::vector<ObjectView> selected;
  for (const auto index : indices) {
    selected.push_back(all_muons.at(index));
  }
  event.set("muons", std::move(selected));
  event.set("leptonicZ", event.get<LorentzVector>("leptonicZ_" + suffix));
  apply_jme_and_select_jets(event, jme_result, variation);
  const auto &muons = event.get<std::vector<ObjectView>>("muons");
  std::vector<ObjectView> probe_jets;
  for (const auto &jet : event.get<std::vector<ObjectView>>("fatjets")) {
    if (delta_r(jet, muons[0]) > 0.8f && delta_r(jet, muons[1]) > 0.8f) {
      probe_jets.push_back(jet);
      break;  // fatjets are already sorted by corrected pT.
    }
  }
  if (require_fatjet_ && probe_jets.empty()) {
    return false;
  }
  // Produce EWK weights after the selection.
  if (!event.has("genVpt")) {
    nlo_ew_weight_producer_.prepare(event);
  }

  fill_base_event_info(event, variation);
  fill_fatjet_info(event, probe_jets, 0U);
  nlo_ew_weight_producer_.fill(event, out_);
  out_.fill("passMuTrig", pass_matched_muon_trigger(event, muons));

  const auto &z = event.get<LorentzVector>("leptonicZ");
  out_.fill("leptonicZ_pt", static_cast<float>(z.Pt()));
  out_.fill("leptonicZ_mass", static_cast<float>(z.M()));
  for (std::size_t index = 0; index < muons.size(); ++index) {
    const auto prefix = "muon" + std::to_string(index) + "_";
    out_.fill(prefix + "pt", muons[index].pt());
    out_.fill(prefix + "eta", muons[index].eta());
    out_.fill(prefix + "phi", muons[index].phi());
    out_.fill(prefix + "mass", muons[index].mass());
    out_.fill(prefix + "miniIso", muons[index].get<float>("miniPFRelIso_all"));
  }

  if (event.is_mc()) {
    // JME variations use the same cached weights for the nominal muon state.
    const auto key = "muon_weights_" + suffix;
    if (!event.has(key)) {
      event.set(key, muon_weights(muons));
    }
    const auto &weights = event.get<MuonWeights>(key);
    const float hlt_nominal = weights.factors.front().front();
    // Keep the legacy output branches for consumers of existing skims.
    out_.fill("muonHLTSF_effstat_up", hlt_nominal);
    out_.fill("muonHLTSF_effstat_down", hlt_nominal);
    out_.fill("muonHLTSF_source", weights.hlt_source);
    for (std::size_t sf = 0; sf < muon_sf_names.size(); ++sf) {
      const std::string name = muon_sf_names[sf];
      for (std::size_t v = 0; v < muon_sf_suffixes.size(); ++v) {
        out_.fill(name + muon_sf_suffixes[v], weights.factors[sf][v]);
      }
    }
  }
  return true;
}

bool HeavyFlavZmmSampleProducer::analyze(Event &event) {
  if (!analyze_common(event)) {
    return false;
  }
  const auto jme_result = compute_jme_result(event);
  return analyze_variation(event, jme_result, JmeVariation::Nominal);
}

}  // namespace nano
