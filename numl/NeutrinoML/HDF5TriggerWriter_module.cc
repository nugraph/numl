#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "fhiclcpp/ParameterSet.h"

#include "hep_hpc/hdf5/File.hpp"
#include "hep_hpc/hdf5/Ntuple.hpp"

#include "detdataformats/trigger/TriggerPrimitive.hpp"
#include "nusimdata/SimulationBase/MCParticle.h"
#include "larcore/Geometry/Geometry.h"
#include "larcore/CoreUtils/ServiceUtil.h"
#include "lardata/DetectorInfoServices/DetectorClocksService.h"
#include "lardata/DetectorInfoServices/DetectorPropertiesService.h"

namespace dune {

  class HDF5tp : public art::EDAnalyzer {
  public:
    explicit HDF5tp(fhicl::ParameterSet const& p);
    void beginJob() override;
    void analyze(art::Event const& e) override;

  private:
    std::string fTriggerLabel;
    std::string fMCLabel;
    std::string fOutputFilename;

    std::unique_ptr<hep_hpc::hdf5::File> fH5File;

    using TPNtuple = hep_hpc::hdf5::Ntuple<int, int, float, float, float, float>;
    using MCNtuple = hep_hpc::hdf5::Ntuple<int, int, int, int, float, float, float, float, float, float>;

    std::unique_ptr<TPNtuple> fTPNtuple;
    std::unique_ptr<MCNtuple> fMCNtuple;
  };

  HDF5tp::HDF5tp(fhicl::ParameterSet const& p)
    : EDAnalyzer(p)
    , fTriggerLabel(p.get<std::string>("TriggerModuleLabel"))
    , fMCLabel(p.get<std::string>("MCModuleLabel"))
    , fOutputFilename(p.get<std::string>("OutputFilename"))
  {}

  void HDF5tp::beginJob() {
    fH5File = std::make_unique<hep_hpc::hdf5::File>(fOutputFilename, H5F_ACC_TRUNC);

    TPNtuple::column_info_t tp_cols{
      "event", "channel", "time", "adc", "x", "z"
    };
    fTPNtuple = std::make_unique<TPNtuple>(*fH5File, "trigger_primitives", tp_cols, 1000);

    MCNtuple::column_info_t mc_cols{
      "event", "track_id", "pdg_code", "mother_id", "start_x", "start_y", "start_z", "initial_energy", "EndX", "EndZ"
    };
    fMCNtuple = std::make_unique<MCNtuple>(*fH5File, "mc_particles", mc_cols, 1000);
  }

  void HDF5tp::analyze(art::Event const& e) {
    int event = e.id().event();

    auto const* geom = lar::providerFrom<geo::Geometry>();
    auto const clockData = art::ServiceHandle<detinfo::DetectorClocksService const>()->DataFor(e);
    auto const detProp = art::ServiceHandle<detinfo::DetectorPropertiesService const>()->DataFor(e, clockData);

    art::Handle<std::vector<dunedaq::trgdataformats::TriggerPrimitive>> tpHandle;
    e.getByLabel(fTriggerLabel, tpHandle);

    if (tpHandle.isValid()) {
      for (auto const& tp : *tpHandle) {
        float x_coord = -999.0;
        float z_coord = -999.0;

        std::vector<geo::WireID> wireIDs = geom->ChannelToWire(tp.channel);
        if (!wireIDs.empty()) {
            geo::WireID const& wid = wireIDs.front();
            if ( geom->SignalType(wid) != geo::kCollection ) {
                continue;
            }
            z_coord = geom->Wire(wid).GetCenter().Z();
            x_coord = detProp.ConvertTicksToX(tp.time_peak/31.25, wid.Plane, wid.TPC, wid.Cryostat);
        }

        fTPNtuple->insert(event, tp.channel, tp.time_peak, tp.adc_integral, x_coord, z_coord);
      }
    }

    art::Handle<std::vector<simb::MCParticle>> mcHandle;
    e.getByLabel(fMCLabel, mcHandle);

    if (mcHandle.isValid()) {
      for (auto const& mc : *mcHandle) {
        
        fMCNtuple->insert(event, 
                          mc.TrackId(), mc.PdgCode(), mc.Mother(), 
                          mc.Vx(), mc.Vy(), mc.Vz(), mc.E(), mc.EndX(), mc.EndZ());
      }
    }
  }

  DEFINE_ART_MODULE(HDF5tp)
}
