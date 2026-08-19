#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Principal/Provenance.h"
#include "canvas/Persistency/Provenance/ProductID.h"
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
#include "lardataobj/Simulation/SimChannel.h"
#include "larcore/Geometry/WireReadout.h"
#include "larsim/MCCheater/BackTrackerService.h"
#include "larsim/MCCheater/ParticleInventoryService.h"


namespace dune {

  class HDF5tp2 : public art::EDAnalyzer {
  public:
    explicit HDF5tp2(fhicl::ParameterSet const& p);
    void beginJob() override;
    void analyze(art::Event const& e) override;

  private:
    std::string fTPLabel;
    std::string fG4Label;
    std::string fOutputFilename;
    int fOffsetU;
    int fOffsetV;
    int fOffsetZ;

    std::unique_ptr<hep_hpc::hdf5::File> fH5File;

    using Ntuple_tp = hep_hpc::hdf5::Ntuple<int, int, int, float, float, int, float>;
    using Ntuple_mc = hep_hpc::hdf5::Ntuple<int, int, std::array<char, 40>, float, int, float, float, float, float>;

    std::unique_ptr<Ntuple_tp> fNtuple_tp;
    std::unique_ptr<Ntuple_mc> fNtuple_mc;
  };

  HDF5tp2::HDF5tp2(fhicl::ParameterSet const& p)
    : EDAnalyzer(p)
    , fTPLabel(p.get<std::string>("TPLabel"))
    , fG4Label(p.get<std::string>("G4Label"))
    , fOutputFilename(p.get<std::string>("OutputFilename"))
    , fOffsetU(p.get<int>("OffsetU"))
    , fOffsetV(p.get<int>("OffsetV"))
    , fOffsetZ(p.get<int>("OffsetZ"))
  {}

  void HDF5tp2::beginJob() {
    fH5File = std::make_unique<hep_hpc::hdf5::File>(fOutputFilename, H5F_ACC_TRUNC);

  }

  void HDF5tp2::analyze(art::Event const& e) {
    int event = e.id().event();

    std::cout << "###########################################" << std::endl;
    std::cout << "#############    Event: "<< event <<"    ##############" << std::endl;
    std::cout << "###########################################" << std::endl;

    auto const clockData = art::ServiceHandle<detinfo::DetectorClocksService const>()->DataFor(e);
    auto const detProp = art::ServiceHandle<detinfo::DetectorPropertiesService const>()->DataFor(e, clockData);
    auto const& wire_serv= art::ServiceHandle<geo::WireReadout>()->Get();
    art::ServiceHandle<geo::Geometry const> geom;
    art::ServiceHandle<cheat::BackTrackerService const> bt_serv;
    art::ServiceHandle<cheat::ParticleInventoryService const> pi_serv;

    const int ratio = 32; // hardcoded dunetrigger::TPAlgTPCTool::ADC_SAMPLING_RATE_IN_DTS

    auto tpHandle = e.getValidHandle<std::vector<dunedaq::trgdataformats::TriggerPrimitive>>(fTPLabel);
    auto mcHandle = e.getValidHandle<std::vector<simb::MCParticle>>(fG4Label);
    auto truth_handles = e.getMany<std::vector<simb::MCTruth>>();

    std::string event_path = "Events/"+std::to_string(event);

    hep_hpc::hdf5::Group event_group(*fH5File, event_path);

    Ntuple_tp::column_info_t cols_tp{"channel", "time_peak", "adc_integral", "x", "z", "trackIDE_trackID", "trackIDE_fraction"};
    Ntuple_mc::column_info_t cols_mc{"trackID", "PDG", "generator_label", "initial_energy", "motherID", "Vx", "Vz", "EndX", "EndZ"};

    fNtuple_tp = std::make_unique<Ntuple_tp>(event_group, "TriggerPrimitives", cols_tp, 1000);
    fNtuple_mc = std::make_unique<Ntuple_mc>(event_group, "MCParticles", cols_mc, 1000);

    std::map<art::ProductID, std::string> id_to_label;
    for (auto const& handle : truth_handles) {
        id_to_label[handle.id()] = handle.provenance()->moduleLabel();
    }

    std::array<char, 40> gen_label;

    for (size_t i = 0; i < mcHandle->size(); ++i) {
      art::Ptr<simb::MCParticle> mcPtr(mcHandle, i);

      art::Ptr<simb::MCTruth> mctruth_ptr = pi_serv->TrackIdToMCTruth_P(mcPtr->TrackId());
      std::string generator_label = "unknown";

      if (mctruth_ptr.isNonnull()) {
        if (id_to_label.count(mctruth_ptr.id())) {
          generator_label = id_to_label[mctruth_ptr.id()];
        }
      }

      gen_label.fill('\0');
      std::strncpy(gen_label.data(), generator_label.c_str(), 40 - 1);
        
      fNtuple_mc->insert(mcPtr->TrackId(), mcPtr->PdgCode(), gen_label, mcPtr->E(), mcPtr->Mother(), mcPtr->Vx(), mcPtr->Vz(), mcPtr->EndX(), mcPtr->EndZ());
    }

    size_t tp_index = 0;

    std::cout << "Starting the TP Loop" << std::endl;

    for (auto const& tp : *tpHandle) {

      auto rop_id = wire_serv.ChannelToROP(tp.channel);
      geo::View_t view = wire_serv.View(rop_id);
      std::cout << "tp index:" << tp_index << "   view:  " << view << std::endl;
      if (view != geo::kZ) continue;
      int offset = 0;
      if      (view == geo::kU) offset = fOffsetU;
      else if (view == geo::kV) offset = fOffsetV;
      else if (view == geo::kW || view == geo::kZ) offset = fOffsetZ;

      // int sample_start = tp.time_start / dunetrigger::TPAlgTPCTool::ADC_SAMPLING_RATE_IN_DTS;
      // int samples_over_threshold = tp.time_over_threshold / dunetrigger::TPAlgTPCTool::ADC_SAMPLING_RATE_IN_DTS;
      int sample_start = tp.time_start / ratio;
      int samples_over_threshold = tp.time_over_threshold / ratio;
      int sample_end = sample_start + samples_over_threshold;

      sample_start += offset;
      sample_end += offset;

      sample_start = std::max(0, sample_start);
      sample_end = std::max(0, sample_end);

      art::Ptr<sim::SimChannel> sim_channel = bt_serv->FindSimChannel(tp.channel);
      std::vector<sim::TrackIDE> track_ides = sim_channel->TrackIDEs(sample_start, sample_end);

      float x_coord = -999.0;
      float z_coord = -999.0;

      geo::WireID const& wid = wire_serv.ChannelToWire(tp.channel).front();

      double peak_tick = tp.time_peak/ratio;

      z_coord = wire_serv.Wire(wid).GetCenter().Z();
      x_coord = detProp.ConvertTicksToX(peak_tick, wid.Plane, wid.TPC, wid.Cryostat);

      if (track_ides.empty()){
          std::cout<<"Warning: No matched trackIDEs were found for trigger primittive at channel: "<< tp.channel << " ,and time: " << tp.time_peak << std::endl;
          fNtuple_tp->insert(tp.channel, tp.time_peak, tp.adc_integral, x_coord, z_coord, -9999, -9999);
          continue;
      }
      for (const sim::TrackIDE& track_ide: track_ides){

        std::cout << "G4 MC particle ID:  " << track_ide.trackID << std::endl;

        fNtuple_tp->insert(tp.channel, tp.time_peak, tp.adc_integral, x_coord, z_coord, track_ide.trackID, track_ide.energyFrac);

      }

      ++tp_index;
    }
  }

  DEFINE_ART_MODULE(HDF5tp2)
}
