find_package(Catch2 REQUIRED
        HINTS "${OPENSIM_DEPENDENCIES_DIR}/catch2")

OpenSimAddTest(NAME testCasADiModel
        LINKLIBS osimCasADi
        RESOURCES
            ${CMAKE_SOURCE_DIR}/OpenSim/Examples/Moco/example2DWalking/2D_gait.osim
            2D_gait_FunctionBasedPathSet.xml)
