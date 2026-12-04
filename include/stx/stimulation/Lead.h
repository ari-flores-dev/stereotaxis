#pragma once
// DBS lead geometry and where it sits in the patient.
//
// A ring-contact lead is a cylinder of insulation with metal bands. Measured
// from the distal tip along the lead axis:
//
//     tip ── insulated tip ── contact 0 ── gap ── contact 1 ── gap ── ... ── shaft
//          |<- tipLength ->|<-contactLength->|<-spacing->|
//
// The lead frame used throughout step 4: origin at the tip, z along the lead
// axis toward the proximal end (out of the brain), x and y across it.

#include <string>
#include <vector>

#include "stx/core/Types.h"
#include "stx/planning/Trajectory.h"

namespace stx {

struct LeadModel {
  std::string name;
  double diameterMm = 1.27;
  double tipLengthMm = 1.5;       // insulated tip below contact 0
  double contactLengthMm = 1.5;
  double contactSpacingMm = 0.5;  // insulated gap between contacts (edge to edge)
  int contacts = 4;

  double radiusMm() const { return 0.5 * diameterMm; }
  /// Distances from the tip along the axis.
  double contactStartMm(int k) const { return tipLengthMm + k * (contactLengthMm + contactSpacingMm); }
  double contactEndMm(int k) const { return contactStartMm(k) + contactLengthMm; }
  double contactCentreMm(int k) const { return contactStartMm(k) + 0.5 * contactLengthMm; }
  /// Contact index covering axial position z (mm from tip), or -1 for insulation.
  int contactAt(double zMm) const;

  /// Medtronic 3389: four 1.5 mm rings, 0.5 mm apart (span 7.5 mm).
  static LeadModel medtronic3389();
  /// Medtronic 3387: four 1.5 mm rings, 1.5 mm apart (span 10.5 mm).
  static LeadModel medtronic3387();
  /// "3389" or "3387".
  static LeadModel byName(const std::string& name);
};

/// A lead placed in the patient: tip position and unit axis (tip -> proximal), LPS.
struct LeadPlacement {
  Vec3 tip = Vec3::Zero();
  Vec3 axis = Vec3::UnitZ();

  Vec3 pointAt(double zMm) const { return tip + zMm * axis; }
  Vec3 contactCentre(const LeadModel& lead, int k) const { return pointAt(lead.contactCentreMm(k)); }

  /// Place the lead along a planned trajectory so that contact `contactAtTarget`'s
  /// centre sits on the target.
  static LeadPlacement onTrajectory(const Trajectory& t, const LeadModel& lead, int contactAtTarget);
};

}  // namespace stx
