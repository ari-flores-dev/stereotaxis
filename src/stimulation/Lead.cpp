#include "stx/stimulation/Lead.h"

#include <stdexcept>

namespace stx {

int LeadModel::contactAt(double z) const {
  for (int k = 0; k < contacts; ++k)
    if (z >= contactStartMm(k) && z <= contactEndMm(k)) return k;
  return -1;
}

LeadModel LeadModel::medtronic3389() { return {"Medtronic 3389", 1.27, 1.5, 1.5, 0.5, 4}; }
LeadModel LeadModel::medtronic3387() { return {"Medtronic 3387", 1.27, 1.5, 1.5, 1.5, 4}; }

LeadModel LeadModel::byName(const std::string& n) {
  if (n == "3389" || n == "medtronic3389") return medtronic3389();
  if (n == "3387" || n == "medtronic3387") return medtronic3387();
  throw std::invalid_argument("unknown lead '" + n + "' (use 3389 or 3387)");
}

LeadPlacement LeadPlacement::onTrajectory(const Trajectory& t, const LeadModel& lead,
                                          int contactAtTarget) {
  if (contactAtTarget < 0 || contactAtTarget >= lead.contacts)
    throw std::invalid_argument("contact index out of range");
  LeadPlacement p;
  p.axis = t.outward();
  p.tip = t.target - lead.contactCentreMm(contactAtTarget) * p.axis;
  return p;
}

}  // namespace stx
