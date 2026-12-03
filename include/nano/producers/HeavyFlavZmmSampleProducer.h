#pragma once

#include "nano/producers/HeavyFlavBaseProducer.h"
#include "nano/helpers/NloEWWeightProducer.h"

#include "MuonVariationsCalculator.h"

#include <array>
#include <cstdint>
#include <memory>
#include <vector>

namespace nano {

class HeavyFlavZmmSampleProducer : public HeavyFlavBaseProducer {
public:
  explicit HeavyFlavZmmSampleProducer(ProducerConfig config);

  void begin_file() override;
  bool analyze(Event &event) override;
  bool analyze_common(Event &event) override;
  bool analyze_variation(Event &event, const JmeEventResult &jme_result, JmeVariation variation) override;

private:
  struct MuonWeights {
    std::array<std::array<float, 5>, 3> factors;
    std::int32_t hlt_source = 0;
  };

  NloEWWeightProducer nlo_ew_weight_producer_;
  void select_muons(Event &event, JmeVariation variation);
  MuonWeights muon_weights(const std::vector<ObjectView> &muons) const;
  MuonVariationsCalculator::result_t compute_muon_momenta(
      Event &event, const std::vector<ObjectView> &muons) const;
  std::unique_ptr<MuonVariationsCalculator> mc_muon_calculator_;
  std::unique_ptr<MuonVariationsCalculator> data_muon_calculator_;
  std::shared_ptr<const correction::Correction> loose_id_sf_, high_pt_id_sf_, global_tracker_sf_, iso_sf_, hlt_sf_;
  bool require_fatjet_ = true;
};

}  // namespace nano
