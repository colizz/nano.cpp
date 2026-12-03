#pragma once

#include "nano/producers/HeavyFlavBaseProducer.h"
#include "nano/helpers/TopPtWeightProducer.h"

namespace nano {

class HeavyFlavTrigSFProducer : public HeavyFlavBaseProducer {
public:
  HeavyFlavTrigSFProducer(ProducerConfig config, std::vector<std::string> studied_triggers);

  void begin_file() override;
  bool analyze(Event &event) override;
  bool analyze_common(Event &event) override;
  bool analyze_variation(Event &event, const JmeEventResult &jme_result, JmeVariation variation) override;

private:
  void select_trigger_jets(Event &event) const;
  std::vector<std::string> studied_triggers_;
  TopPtWeightProducer top_pt_weight_producer_;
};

}  // namespace nano
