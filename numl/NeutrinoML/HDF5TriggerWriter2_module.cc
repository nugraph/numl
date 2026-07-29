#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "fhiclcpp/ParameterSet.h"

#include "hep_hpc/hdf5/File.hpp"
#include "hep_hpc/hdf5/Ntuple.hpp"

#include "canvas/Persistency/Common/FindManyP.h"
#include "detdataformats/trigger/TriggerPrimitive.hpp"
#include "nusimdata/SimulationBase/MCParticle.h"
#include "larcore/Geometry/Geometry.h"
#include "larcore/CoreUtils/ServiceUtil.h"
#include "lardata/DetectorInfoServices/DetectorClocksService.h"
#include "lardata/DetectorInfoServices/DetectorPropertiesService.h"

namespace dune {

  class HDF5tp2 : public art::EDAnalyzer {
  public:
    explicit HDF5tp2(fhicl::ParameterSet const& p);
    void beginJob() override;
    void analyze(art::Event const& e) override;

  private:
    std::string fTriggerLabel;
    std::string fMCLabel;
    std::string fLinksLabel;
    std::string fOutputFilename;

    std::unique_ptr<hep_hpc::hdf5::File> fH5File;

    using Ntuple = hep_hpc::hdf5::Ntuple<int, int, int, float, float, float, int, int, int, float, float, float, float, float, float>;

    std::unique_ptr<Ntuple> fNtuple;
  };

  HDF5tp2::HDF5tp2(fhicl::ParameterSet const& p)
    : EDAnalyzer(p)
    , fTriggerLabel(p.get<std::string>("TriggerModuleLabel"))
    , fMCLabel(p.get<std::string>("MCModuleLabel"))
    , fLinksLabel(p.get<std::string>("LinksModuleLabel"))
    , fOutputFilename(p.get<std::string>("OutputFilename"))
  {}

  void HDF5tp2::beginJob() {
    fH5File = std::make_unique<hep_hpc::hdf5::File>(fOutputFilename, H5F_ACC_TRUNC);

    Ntuple::column_info_t cols{
      "event", "channel", "time_peak", "adc_integral", "x", "z", "mc_track_id", "mc_pdg", "initial_energy", "mc_mother_id", "mc_Vx", "mc_Vz", "mc_EndX", "mc_EndZ", "purity"
    };
    fNtuple = std::make_unique<Ntuple>(*fH5File, "trigger_primitives_mc", cols, 1000);
  }

  void HDF5tp2::analyze(art::Event const& e) {
    int event = e.id().event();

    auto const* geom = lar::providerFrom<geo::Geometry>();
    auto const clockData = art::ServiceHandle<detinfo::DetectorClocksService const>()->DataFor(e);
    auto const detProp = art::ServiceHandle<detinfo::DetectorPropertiesService const>()->DataFor(e, clockData);

    const int ratio = 32;

    auto tpHandle = event.getValidHandle<std::vector<dunedaq::trgdataformats::TriggerPrimitive>>(fTriggerLabel);

    art::FindManyP<simb::MCParticle, sim::TrackIDE> assn(tpHandle, e, fLinksLabel);

    if (tpHandle.isValid()) {
        
      size_t tp_index = 0;

      std::cout << "Starting the TP Loop" << std::endl;

      for (auto const& tp : *tpHandle) {

        std::cout << "TP index N: " << tp_index << std::endl;
        float x_coord = -999.0;
        float z_coord = -999.0;

        std::vector<geo::WireID> wireIDs = geom->ChannelToWire(tp.channel);
        if (!wireIDs.empty()) {
            geo::WireID const& wid = wireIDs.front();
            if ( geom->SignalType(wid) != geo::kCollection ) {
                continue;
            }
            double peak_tick = tp.time_peak/ratio;

            z_coord = geom->Wire(wid).GetCenter().Z();
            x_coord = detProp.ConvertTicksToX(peak_tick, wid.Plane, wid.TPC, wid.Cryostat);

            std::cout << "X and Z coordinates calculated" << std::endl;
        }

        std::vector<art::Ptr<simb::MCParticle>> bt_mc = assn.at(tp_index);
        std::vector<<sim::TrackIDE const*> bt_track_ide = assn.data(tp_index);

        if(!bt_mc.isValid()) continue;

        if (bt_mc.empty()) {
            
            std::cout << "No matches found for tp, channel: " << tp.channel << " and time_peak: " << tp.time_peak << std::endl;
            // Do something for unmatched TPs (noise, etc.)
            
        } else {
            
            // --- MATCH FOUND ---
            std::cout << "Match found" << std::endl;
            
            float matches = 0;
            for (auto const& mc : bt_mc) {

                std::cout << "Found Match: " << matches << std::endl;
                
                fNtuple->insert(event, tp.channel, tp.time_peak, tp.adc_integral, x_coord, z_coord, mc->TrackId(), mc->PdgCode(), mc->E(), mc->Mother(), mc->Vx(), mc->Vz(), mc->EndX(), mc->EndZ(), bt_track_ide[matches]->energyFrac);
                // Do something with the MC Particle
                // e.g., mc_particle->PdgCode(), mc_particle->E()
                ++matches;
                
            }
        }

        ++tp_index;
      }
    }
  }

  DEFINE_ART_MODULE(HDF5tp2)
}
