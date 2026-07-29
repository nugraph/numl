simple_plugin(HDF5Maker "module"
    ${ART_FRAMEWORK_PRINCIPAL}
    ${ART_FRAMEWORK_SERVICES_REGISTRY}
    ${ART_FRAMEWORK_SERVICES_BASIC}
    ${ART_FRAMEWORK_SERVICES_OPTIONAL}
    ${ART_PERSISTENCY_PROVENANCE}
    ${ART_ROOT_IO_TFILE_SUPPORT}
    ${ROOT_CORE}
    ${ART_ROOT_IO_TFILESERVICE_SERVICE}
    ${ART_PERSISTENCY_COMMON}
    canvas
    ${ART_UTILITIES}
    ${MF_MESSAGELOGGER}
    ${FHICLCPP}
    cetlib
    cetlib_except
    ${ROOT_BASIC_LIB_LIST}
    nusimdata_SimulationBase
    larsim_MCCheater_BackTrackerService_service           
    larsim_MCCheater_ParticleInventoryService_service
    lardata_DetectorInfoServices_DetectorPropertiesServiceStandard_service
    hep_hpc_hdf5
    hep_hpc_Utilities
    ${HDF5_LIBRARIES}
    dunedetdataformats
)

simple_plugin(PandoraNuSliceHitsProducer "module"
    ${ART_FRAMEWORK_PRINCIPAL}
    ${ART_FRAMEWORK_SERVICES_REGISTRY}
    ${ART_FRAMEWORK_SERVICES_BASIC}
    ${ART_FRAMEWORK_SERVICES_OPTIONAL}
    ${ART_PERSISTENCY_PROVENANCE}
    ${ART_ROOT_IO_TFILE_SUPPORT}
    ${ROOT_CORE}
    ${ART_ROOT_IO_TFILESERVICE_SERVICE}
    ${ART_PERSISTENCY_COMMON}
    canvas
    ${ART_UTILITIES}
    ${MF_MESSAGELOGGER}
    ${FHICLCPP}
    cetlib
    cetlib_except
    ${ROOT_BASIC_LIB_LIST}
    nusimdata_SimulationBase
    lardataobj_RecoBase
)

simple_plugin(HDF5TriggerWriter "module"
    ${ART_FRAMEWORK_PRINCIPAL}
    ${ART_FRAMEWORK_SERVICES_REGISTRY}
    ${ART_FRAMEWORK_SERVICES_BASIC}
    ${ART_FRAMEWORK_SERVICES_OPTIONAL}
    ${ART_PERSISTENCY_PROVENANCE}
    ${ART_ROOT_IO_TFILE_SUPPORT}
    ${ROOT_CORE}
    ${ART_ROOT_IO_TFILESERVICE_SERVICE}
    ${ART_PERSISTENCY_COMMON}
    canvas
    ${ART_UTILITIES}
    ${MF_MESSAGELOGGER}
    ${FHICLCPP}
    cetlib
    cetlib_except
    ${ROOT_BASIC_LIB_LIST}
    hep_hpc_hdf5
    hep_hpc_Utilities
    ${HDF5_LIBRARIES}
    dunedetdataformats
    nusimdata_SimulationBase
    larcorealg_Geometry
    larcore_Geometry_Geometry_service
    lardataalg_DetectorInfo
)

simple_plugin(HDF5TriggerWriter2 "module"
    ${ART_FRAMEWORK_PRINCIPAL}
    ${ART_FRAMEWORK_SERVICES_REGISTRY}
    ${ART_FRAMEWORK_SERVICES_BASIC}
    ${ART_FRAMEWORK_SERVICES_OPTIONAL}
    ${ART_PERSISTENCY_PROVENANCE}
    ${ART_ROOT_IO_TFILE_SUPPORT}
    ${ROOT_CORE}
    ${ART_ROOT_IO_TFILESERVICE_SERVICE}
    ${ART_PERSISTENCY_COMMON}
    canvas
    ${ART_UTILITIES}
    ${MF_MESSAGELOGGER}
    ${FHICLCPP}
    cetlib
    cetlib_except
    ${ROOT_BASIC_LIB_LIST}
    hep_hpc_hdf5
    hep_hpc_Utilities
    ${HDF5_LIBRARIES}
    dunedetdataformats
    nusimdata_SimulationBase
    larcorealg_Geometry
    larcore_Geometry_Geometry_service
    lardataalg_DetectorInfo
#  DICTIONARY_LIBRARIES
#    canvas
#    nusimdata::SimulationBase
#    detdataformats
)

include_directories($ENV{DETDATAFORMATS_INC})
include_directories($ENV{LARCOREOBJ_INC})

art_dictionary(
  DICTIONARY_LIBRARIES
    canvas
    nusimdata::SimulationBase
)

install_headers()
install_fhicl()
install_source()
