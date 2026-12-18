// SPDX-License-Identifier: LGPL-3.0-or-later
// SPDX-FileCopyrightText: Copyright CERN for the benefit of the SHiP
// Collaboration

#include "ShipRunConfiguration.h"

#include <limits>

#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "exitHadronAbsorber.h"

double ShipSteppingAction::fgStopZ = std::numeric_limits<double>::infinity();

void ShipSteppingAction::SetStopZ(double z_cm) { fgStopZ = z_cm * CLHEP::cm; }

void ShipSteppingAction::SteppingAction(const G4Step* step) {
  exitHadronAbsorber::SplitStepHook(step);
  if (step->GetPostStepPoint()->GetPosition().z() > fgStopZ) {
    step->GetTrack()->SetTrackStatus(fStopAndKill);
  }
}

TG4SteppingAction* ShipRunConfiguration::CreateSteppingAction() {
  return new ShipSteppingAction();
}
