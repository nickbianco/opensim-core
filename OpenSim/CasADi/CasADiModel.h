#ifndef OPENSIM_CASADIMODEL_H_
#define OPENSIM_CASADIMODEL_H_
/* -------------------------------------------------------------------------- *
 *                        OpenSim:  CasADiModel.h                             *
 * -------------------------------------------------------------------------- *
 * The OpenSim API is a toolkit for musculoskeletal modeling and simulation.  *
 * See http://opensim.stanford.edu and the NOTICE file for more information.  *
 * OpenSim is developed at Stanford University and supported by the US        *
 * National Institutes of Health (U54 GM072970, R24 HD065690) and by DARPA    *
 * through the Warrior Web program.                                           *
 *                                                                            *
 * Copyright (c) 2005-2026 Stanford University and the Authors                *
 * Author(s): Nicholas Bianco                                                 *
 *                                                                            *
 * Licensed under the Apache License, Version 2.0 (the "License"); you may    *
 * not use this file except in compliance with the License. You may obtain a  *
 * copy of the License at http://www.apache.org/licenses/LICENSE-2.0.         *
 *                                                                            *
 * Unless required by applicable law or agreed to in writing, software        *
 * distributed under the License is distributed on an "AS IS" BASIS,          *
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.   *
 * See the License for the specific language governing permissions and        *
 * limitations under the License.                                             *
 * -------------------------------------------------------------------------- */

// The scalar traits must come before any other SimTK header.
#include "CasADiScalar.h"

#include "osimCasADiDLL.h"

#include <OpenSim/Simulation/Model/Model.h>
#include <OpenSim/Simulation/Model/ForceConsumer.h>

#include <functional>
#include <memory>
#include <string>
#include <typeindex>
#include <unordered_map>
#include <vector>

namespace OpenSim {

/** A Model's dynamics as casadi::SX expressions: qdot, udot (forward
dynamics), the residual forces (inverse dynamics), zdot, and the kinematic
constraint errors, as functions of SX time, q, u, z, and controls. Build
casadi::Functions from them for optimal control and other methods.

    Model model = ...;
    model.initSystem();
    CasADiModel cm(model);
    const casadi::SX q = casadi::SX::sym("q", cm.getNQ()),
                     u = casadi::SX::sym("u", cm.getNU()), ...;
    cm.setQ(q); cm.setU(u); cm.setZ(z); cm.setControls(e);
    casadi::Function f("f", {q, u, z, e},
                       {cm.getQDot(), cm.calcUDot(), cm.getZDot()});

The skeleton (Simbody's multibody tree) and the OpenSim forces that are
native Simbody forces (model gravity, SmoothSphereHalfSpaceForce,
BushingForce, PointToPointSpring) are evaluated by Simbody. Other forces
must be of a registered type (see registerForceType()); the built-in ones are
CoordinateActuator, SpringGeneralizedForce, and DeGrooteFregly2016Muscle (with
a rigid tendon and a FunctionBasedPath of MultivariatePolynomialFunctions).
An enabled force of another type throws when the CasADiModel is created.

Parameters, discrete variables, and whether forces and constraints are
enabled come from the model's State when the CasADiModel is created.
The Model must outlive the CasADiModel. Include this header before any other
SimTK or OpenSim header. **/
class OSIMCASADI_API CasADiModel {
public:
    using SX = casadi::SX;

    /** From the model's working State (after initSystem()). **/
    explicit CasADiModel(Model& model);
    /** From \a state, a State of the model realized through Stage::Instance
    (e.g., with a different set of enabled forces or constraints). **/
    CasADiModel(Model& model, const SimTK::State& state);
    ~CasADiModel();
    CasADiModel(const CasADiModel&) = delete;
    CasADiModel& operator=(const CasADiModel&) = delete;

    /** @name Sizes and names
    In Simbody's order (SimTK::State::getQ(), getU(), and getZ()), with the
    state variables' paths: the q's are the coordinates' values (e.g.,
    "/jointset/knee/knee_angle/value"; empty for a q that's not a
    coordinate, such as a quaternion's 4th), the u's their speeds, and the
    z's the other state variables (e.g., muscle activations). The controls
    are in the order of Model::getControls(), named as
    createControlNamesFromModel() names them. **/
    /// @{
    int getNQ() const { return (int)_coordinateNames.size(); }
    int getNU() const { return (int)_speedNames.size(); }
    int getNZ() const { return (int)_stateVariableNames.size(); }
    int getNumControls() const { return _model.getNumControls(); }
    const std::vector<std::string>& getCoordinateNames() const {
        return _coordinateNames;
    }
    const std::vector<std::string>& getSpeedNames() const {
        return _speedNames;
    }
    const std::vector<std::string>& getStateVariableNames() const {
        return _stateVariableNames;
    }
    const std::vector<std::string>& getControlNames() const {
        return _controlNames;
    }
    /// @}

    /** @name Functions
    The dynamics as a casadi::Function, f(x, e) -> xdot, with x = [q; u; z],
    e the controls, and xdot = [qdot; udot; zdot] (and the time from the
    State). The inputs set with the methods below are unchanged. **/
    /// @{
    casadi::Function createDynamicsFunction(
            const std::string& name = "dynamics");
    /** The same, serialized (casadi::Function::serialize()), for another
    copy of the CasADi library, such as the Python package's (whose
    casadi.Function.deserialize() recreates it; in Python, use
    createDynamicsFunction()). It needs CasADi 3.7.2 or later there. **/
    std::string serializeDynamicsFunction(
            const std::string& name = "dynamics");
    /** One force's contribution as a casadi::Function, f(x, e) ->
    (bodyForces, mobilityForces), as calcForceContribution() computes it
    (e.g., for a contact's ground reaction force). **/
    casadi::Function createForceContributionFunction(
            const Force& force, const std::string& name = "force");
    /** The same, serialized (see serializeDynamicsFunction(); in Python, use
    createForceContributionFunction()). **/
    std::string serializeForceContributionFunction(
            const Force& force, const std::string& name = "force");
    /// @}

    /** @name Inputs
    Column vectors (with the sizes above). They default to the State's
    values (zero controls). **/
    /// @{
    void setTime(const SX& time);
    void setQ(const SX& q);
    void setU(const SX& u);
    void setZ(const SX& z);
    void setControls(const SX& controls);
    /// @}

    /** @name Kinematics and dynamics
    Column vectors. The dynamics ignore the constraints; add their forces
    with multiplyByGTranspose(). **/
    /// @{
    /** qdot = N u. **/
    SX getQDot() const;
    /** The forward dynamics: udot from the applied forces. **/
    SX calcUDot() const;
    /** The inverse dynamics: the residual forces M udot + C - f_applied
    (zero for the forward dynamics' udot). **/
    SX calcResidualForces(const SX& udot) const;
    /** The derivatives of all the z's: the OpenSim components' state
    variables, and the Simbody force elements' (e.g., a BushingForce's
    dissipated energy). **/
    SX getZDot() const;
    /** One force's contribution to the applied forces (e.g., a contact's
    ground reaction force), as SimTK::Force::calcForceContribution()
    computes it for a State: \a bodyForces is 6 x (number of bodies), with
    each body's torque and then force (in Ground) in its column (by
    MobilizedBodyIndex), and \a mobilityForces is a column vector (one per
    u). They are zero if the force is disabled. **/
    void calcForceContribution(const Force& force, SX& bodyForces,
            SX& mobilityForces) const;
    /// @}

    /** @name Constraints
    For the enabled constraints, as Simbody computes them for a
    State_. **/
    /// @{
    /** The position (holonomic and quaternion) errors. **/
    SX getQErr() const;
    /** The velocity (holonomic and nonholonomic) errors. **/
    SX getUErr() const;
    /** The acceleration errors for \a udot. **/
    SX calcUDotErr(const SX& udot) const;
    /** ~G lambda, the mobility forces of the constraint forces for the
    multipliers \a lambda (subtract it from the applied forces). **/
    SX multiplyByGTranspose(const SX& lambda) const;
    /// @}

    /** Support another OpenSim force type, F (exactly; not its subclasses),
    through its member templates for a SimTK::State_<T> (see
    ForceProducer): `produceForces()`, and
    `computeStateVariableDerivatives()` if it has state variables. Affects
    CasADiModels created afterwards. **/
    template <class F>
    static void registerForceType() {
        registerForceType(typeid(F), makeForceType<F>());
    }

private:
    // A force type's member templates for casadi::SX.
    struct ForceType {
        std::function<void(const Force&, const SimTK::State_<SX>&,
                ForceConsumer&)>
                produceForces;
        std::function<void(const Force&, const SimTK::State_<SX>&)>
                computeStateVariableDerivatives; // may be empty
    };
    template <class F>
    static ForceType makeForceType() {
        ForceType type;
        type.produceForces = [](const Force& f,
                const SimTK::State_<SX>& s, ForceConsumer& consumer) {
            static_cast<const F&>(f).produceForces(s, consumer);
        };
        if constexpr (requires(const F& f, const SimTK::State_<SX>& s) {
                          f.computeStateVariableDerivatives(s);
                      }) {
            type.computeStateVariableDerivatives =
                    [](const Force& f, const SimTK::State_<SX>& s) {
                        static_cast<const F&>(f)
                                .computeStateVariableDerivatives(s);
                    };
        }
        return type;
    }
    static void registerForceType(std::type_index type, ForceType forceType);
    struct Registry;
    static Registry& getRegistry();
    // The SimTK::ScalarForce_<SX> registered for a force element.
    class ForceImplementation;

    void initialize();
    // A function of x and e (see createDynamicsFunction()) with the given
    // outputs, which are computed with the inputs set to x's and e's
    // symbols.
    casadi::Function createFunction(const std::string& name,
            const std::function<std::vector<SX>()>& outputs,
            const std::vector<std::string>& outputNames);
    // The State_, realized through the stage, and the column vector of
    // a std::vector.
    const SimTK::State_<SX>& realize(SimTK::Stage stage) const;
    static SX toColumn(const std::vector<SX>& v);
    static std::vector<SX> toVector(const SX& column, int size,
            const std::string& name);

    Model& _model;
    SimTK::State _state;
    std::unique_ptr<SimTK::State_<SX>> _stateSX;
    std::vector<std::shared_ptr<ForceImplementation>> _forces;
    std::vector<std::string> _coordinateNames, _speedNames;
    std::vector<std::string> _stateVariableNames, _controlNames;
    // The OpenSim components' state variables (z's in the default
    // subsystem): their z indices, components, and names.
    struct ComponentStateVariable {
        int z;
        const Component* component;
        std::string name;
    };
    std::vector<ComponentStateVariable> _componentStateVariables;
};

} // namespace OpenSim

#endif // OPENSIM_CASADIMODEL_H_
