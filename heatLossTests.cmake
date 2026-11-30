opm_set_test_driver(${PROJECT_SOURCE_DIR}/tests/run-test.sh "")

if (BUILD_FLOW)
  # The summary reader is built and shipped by opm-common, not by
  # opm-simulators.
  find_program(OPM_SUMMARY_BIN
    NAMES summary
    HINTS ${PROJECT_SOURCE_DIR}/../opm-common/build/bin
          ${CMAKE_INSTALL_PREFIX}/bin
    PATH_SUFFIXES bin)

  if (OPM_SUMMARY_BIN)
    # Heat-loss columns against explicit layers of rock above and below a
    # reservoir, and behind the sealed face of a USEFLUX sector against its
    # parent; which faces get one, around an inactive layer and at a fault.
    set(_heat_loss_decks
      ${PROJECT_SOURCE_DIR}/tests/data/heatloss/HEATLOSS_LAYERS_3D.DATA
      ${PROJECT_SOURCE_DIR}/tests/data/heatloss/HEATLOSS_COLUMNS_3D.DATA
      ${PROJECT_SOURCE_DIR}/tests/data/sector/THERMAL_SEALED_DUMPFLUX_2D.DATA
      ${PROJECT_SOURCE_DIR}/tests/data/sector/THERMAL_SEALED_USEFLUX_2D.DATA
      ${PROJECT_SOURCE_DIR}/tests/data/sector/THERMAL_FAULT_DUMPFLUX_2D.DATA
      ${PROJECT_SOURCE_DIR}/tests/data/sector/THERMAL_FAULT_USEFLUX_2D.DATA)
    string(REPLACE ";" " " _heat_loss_decks "${_heat_loss_decks}")

    set(_heat_loss_columns_result_path ${PROJECT_BINARY_DIR}/tests/results/heatloss/flow_energy+heat_loss_columns)
    opm_add_test(heat_loss_columns
      EXE_TARGET
        flow_energy
      DRIVER_ARGS
        -i ${PROJECT_SOURCE_DIR}/tests/data/heatloss
        -r ${_heat_loss_columns_result_path}
        -f HEATLOSS_COLUMNS_3D
        -p "bash ${PROJECT_SOURCE_DIR}/tests/check-heat-loss-columns.sh ${PROJECT_BINARY_DIR}/bin/flow_energy ${OPM_SUMMARY_BIN} ${_heat_loss_decks}"
    )

    # The same with the sequential temperature model (TEMP). The driver runs
    # the THERMAL deck itself, so with flow_energy.
    set(_heat_loss_columns_temp_result_path ${PROJECT_BINARY_DIR}/tests/results/heatloss/flow_blackoil_temp+heat_loss_columns_temp)
    opm_add_test(heat_loss_columns_temp
      EXE_TARGET
        flow_energy
      DEPENDS
        flow_blackoil_temp
      DRIVER_ARGS
        -i ${PROJECT_SOURCE_DIR}/tests/data/heatloss
        -r ${_heat_loss_columns_temp_result_path}
        -f HEATLOSS_COLUMNS_3D
        -p "bash ${PROJECT_SOURCE_DIR}/tests/check-heat-loss-columns.sh ${PROJECT_BINARY_DIR}/bin/flow_blackoil_temp ${OPM_SUMMARY_BIN} ${_heat_loss_decks} TEMP"
    )

    # Heat-loss columns that the fluid crossing a USEFLUX face flows through,
    # for a sector whose parent had no temperature, against the parent run
    # thermal: cold water flows out of the sector and comes back.
    set(_heat_loss_advection_decks
      ${PROJECT_SOURCE_DIR}/tests/data/heatloss/HEATLOSS_ADVECTION_PARENT_1D.DATA
      ${PROJECT_SOURCE_DIR}/tests/data/heatloss/HEATLOSS_ADVECTION_SECTOR_1D.DATA)
    string(REPLACE ";" " " _heat_loss_advection_decks "${_heat_loss_advection_decks}")

    set(_heat_loss_advection_result_path ${PROJECT_BINARY_DIR}/tests/results/heatloss/flow_energy+heat_loss_advection)
    opm_add_test(heat_loss_advection
      EXE_TARGET
        flow_energy
      DEPENDS
        flow_blackoil
      DRIVER_ARGS
        -i ${PROJECT_SOURCE_DIR}/tests/data/heatloss
        -r ${_heat_loss_advection_result_path}
        -f HEATLOSS_ADVECTION_PARENT_1D
        -p "bash ${PROJECT_SOURCE_DIR}/tests/check-heat-loss-advection.sh ${PROJECT_BINARY_DIR}/bin/flow_energy ${PROJECT_BINARY_DIR}/bin/flow_blackoil ${OPM_SUMMARY_BIN} ${_heat_loss_advection_decks}"
    )

    set(_heat_loss_advection_temp_result_path ${PROJECT_BINARY_DIR}/tests/results/heatloss/flow_blackoil_temp+heat_loss_advection_temp)
    opm_add_test(heat_loss_advection_temp
      EXE_TARGET
        flow_energy
      DEPENDS
        flow_blackoil flow_blackoil_temp
      DRIVER_ARGS
        -i ${PROJECT_SOURCE_DIR}/tests/data/heatloss
        -r ${_heat_loss_advection_temp_result_path}
        -f HEATLOSS_ADVECTION_PARENT_1D
        -p "bash ${PROJECT_SOURCE_DIR}/tests/check-heat-loss-advection.sh ${PROJECT_BINARY_DIR}/bin/flow_blackoil_temp ${PROJECT_BINARY_DIR}/bin/flow_blackoil ${OPM_SUMMARY_BIN} ${_heat_loss_advection_decks} TEMP"
    )
  endif()
endif()
