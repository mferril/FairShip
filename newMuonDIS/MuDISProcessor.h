// SPDX-License-Identifier: LGPL-3.0-or-later
// SPDX-FileCopyrightText: Copyright CERN for the benefit of the SHiP
// Collaboration

#ifndef NEWMUONDIS_MUDISPROCESSOR_H_
#define NEWMUONDIS_MUDISPROCESSOR_H_

#include <array>
#include <string>
#include <vector>

#include "FairLogger.h"  // for FairLogger, MESSAGE_ORIGIN
#include "MuDISDefs.h"
#include "MuGeoProcessor.h"
#include "MuonPath.h"
#include "TChain.h"  // for TTree
#include "TPythia6.h"
#include "TPythia6Calls.h"
#include "TROOT.h"
#include "TVector3.h"

class MuDISProcessor {
 public:
  /** default constructor **/
  MuDISProcessor();

  /** destructor **/
  ~MuDISProcessor() { delete ftree; }

  bool init(const int& aEvts, const int& aStart, const double& aMinPythiaP,
            const int& aDIS, const int& aSeed, const double& aZmax,
            const double& aZmin = 2500);
  void initPythia6();

  void rotate(const TVector3& pvec, const double& theta, const double& phi,
              TVector3& newp);

  Bool_t InitFile(const char*, int);
  Bool_t InitFile(const char*);
  Bool_t InitFiles(const std::vector<std::string>&, int);
  Bool_t InitFiles(const std::vector<std::string>&);
  void process_file(const std::string& input, const std::string& output);
  void process_file(const std::vector<std::string>& input,
                    const std::string& output);
  void initEvent();
  void fillMCTracks(const Int_t aIdx);
  void fillSBTHits(const Int_t aIdx);
  void fillUBTHits(const Int_t aIdx);
  void fillSSTHits(const Int_t aIdx);
  void fillTDHits(const Int_t aIdx);
  void CheckAllVolumes() { fGeoProcessor.CheckAllVolumes(); }
  void SetMuonShieldField(ShipBFieldMap* field, TGeoManager* geometry) {
    fGeoProcessor.SetMuonShieldField(field, geometry);
  }
  void SetPocaJumpThreshold(double threshold) {
    fGeoProcessor.SetPocaJumpThreshold(threshold);
  }
  // 0 (default): Pythia6 is started twice per muon and material, at the
  // momentum where the muon enters the material. r > 0: one start per muon
  // charge, target and logarithmic momentum bin of relative width r, binned by
  // the vertex momentum (momentum of the path piece holding the vertex).
  bool SetPythiaBinWidth(double r);
  // 0 (default): no warm-up. N > 0: after every Pythia6 start, N events are
  // generated and thrown away (not written, not counted, no weight change), so
  // that Pythia6 can raise the cross-section maxima it estimated too low at the
  // start (maximum violations, MSTI(10)) before the kept events are generated.
  bool SetPythiaWarmup(int n);

  void generateDISevents(const std::string& tType, const double& amuonW,
                         const std::string& aLabel, const MuonPath& aPath,
                         ShipMuDIS::MuonDISBranches& aDISBr);
  // --pythia-bin-width > 0, pass 1: vertices only, Pythia6 later.
  void sampleDISvertices(const std::string& tType, const double& amuonW,
                         const std::string& aLabel, const MuonPath& aPath,
                         unsigned aMat, ShipMuDIS::MuonDISBranches& aDISBr);
  // --pythia-bin-width > 0, passes 2 and 3: Pythia6 per bin, then output.
  void generateBinnedDIS();
  void writeBinnedMuons();

  void ProcessMuons();

 private:
  TChain* ftree;
  ShipMuDIS::CBMSimBranches finEv;

  TTree* fouttree;
  ShipMuDIS::MuonBranches foutEv;

  FairLogger* fLogger;  //!   don't make it persistent, magic ROOT command
  int fnEvts;
  int fstartEvt;

  TPythia6* fPythia;

  double fMinPythiaP;
  int fnDIS;
  int fP6seed;

  MuGeoProcessor fGeoProcessor;

  double fPythiaBinWidth = 0.;   // relative width of a momentum bin, 0 = off
  Long64_t fPythiaStarts = 0;    // calls of TPythia6::Initialize
  int fPythiaWarmup = 0;         // events thrown away after each start
  Long64_t fWarmupViolations = 0;  // warm-up events with MSTI(10) = 1
  Long64_t fKeptViolations = 0;    // kept events with MSTI(10) = 1
  Long64_t fKeptEvents = 0;        // kept events (generated and stored)
  double fWarmupSeconds = 0.;      // time spent in warm-up events
  Long64_t fFailedStarts = 0;  // starts with nothing to generate, MSTI(53) = 1
  Long64_t fDroppedDIS = 0;    // interactions of failed starts (bin width > 0)
  // Start Pythia6 for beam (e.g. "gamma/mu+") on target ("p+" or "n0") at
  // momentum P in GeV/c, then run the warm-up. Returns false, without warm-up,
  // if Pythia6 reports that it has nothing to generate (MSTI(53) = 1).
  bool startPythia6(const std::string& beam, const char* target, double P);
  // Generate one kept event and count it (and its maximum violation).
  void generateKeptEvent();
  Long64_t fBelowPythiaMin = 0;  // vertices with momentum below fMinPythiaP

  // One interaction waiting for Pythia6 (--pythia-bin-width > 0).
  struct PendingDIS {
    unsigned mat;
    bool proton;
    std::string beam;  // Pythia6 beam name, "gamma/mu+" or "gamma/mu-"
    double pVertex;    // momentum of the path piece holding the vertex
    double theta;      // direction of that piece, to rotate the products
    double phi;
    Long64_t bin;      // logarithmic momentum bin of pVertex
    double pPythia = -1.;
    double xsec = -1.;
    bool failed = false;  // its Pythia6 start had nothing to generate: dropped
    std::vector<DISparticle> daughters;
  };
  // One muon waiting for its interactions (--pythia-bin-width > 0).
  struct PendingMuon {
    Long64_t entry;
    double pathLength;
    std::array<double, ShipMuDIS::nMats> pathLengthByMat;
    std::array<ShipMuDIS::MuonDISBranches, ShipMuDIS::nMats> br;
    std::size_t firstDIS;  // its interactions: fPendingDIS[firstDIS, endDIS)
    std::size_t endDIS;
  };
  std::vector<PendingDIS> fPendingDIS;
  std::vector<PendingMuon> fPendingMuons;

  // void FillMuonTracks(int muon_id);
  // void FillVetoPoints(int muon_id);
  // void FillUBTPoints(int muon_id);
  // void FillSSTPoints(int muon_id);
};

#endif  // NEWMUONDIS_MUDISPROCESSOR_H_
