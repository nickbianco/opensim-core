%module(package="opensim", directors="1") casadimodel
#pragma SWIG nowarn=822,451,503,516,325
#pragma SWIG nowarn=401

// CasADiModel (osimCasADi), for OpenSim built with OPENSIM_WITH_CASADI. Its
// expressions are passed to Python's casadi package as serialized
// casadi::Functions, so the two needn't share CasADi objects.

%{
#define SWIG_FILE_WITH_INIT
// First, before any other SimTK or OpenSim header.
#include <OpenSim/CasADi/CasADiModel.h>
#include <Bindings/OpenSimHeaders_common.h>
#include <Bindings/OpenSimHeaders_simulation.h>
%}

%{
using namespace OpenSim;
using namespace SimTK;
%}

%include <Bindings/preliminaries.i>
%include "python_preliminaries.i"

// Tell SWIG about the modules we depend on.
%import "python_simulation.i"

// Relay exceptions to the target language.
%include "exception.i"
%exception;
%exception {
    try {
        $action
    } catch (const std::exception& e) {
        std::string str("std::exception in '$fulldecl': ");
        std::string what(e.what());
        SWIG_exception_fail(SWIG_RuntimeError, (str + what).c_str());
    }
}

// A CasADiModel refers to its Model, which must outlive it.
%pythonappend OpenSim::CasADiModel::CasADiModel %{
    self._model = args[0]
%}

%extend OpenSim::CasADiModel {
%pythoncode %{
    def createDynamicsFunction(self, name="dynamics"):
        """The dynamics as a casadi.Function, f(x, e) -> xdot, with
        x = [q; u; z], e the controls, and xdot = [qdot; udot; zdot] (from
        serializeDynamicsFunction(); needs the casadi package, version 3.7.2
        or later)."""
        import casadi
        return casadi.Function.deserialize(
                self.serializeDynamicsFunction(name))
%}
};

%include <OpenSim/CasADi/osimCasADiDLL.h>
%include <OpenSim/CasADi/CasADiModel.h>
