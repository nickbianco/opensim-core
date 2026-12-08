# The casadi::SX form of a Model (CasADiModel), and the CasADi-specific
# pieces it needs: SimTK's scalar traits for casadi::SX, Simbody's templates
# instantiated for it, and the registry of the force types it supports.
file(GLOB INCLUDES *.h)
file(GLOB SOURCES *.cpp)

OpenSimAddLibrary(
    KIT CasADi
    AUTHORS "Nick_Bianco"
    LINKLIBS PUBLIC osimActuators casadi::casadi
    INCLUDES ${INCLUDES}
    SOURCES ${SOURCES}
    TESTDIRS "Test"
    EXCLUDEFROMPYTHON
    )
