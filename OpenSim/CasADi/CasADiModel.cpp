/* -------------------------------------------------------------------------- *
 *                        OpenSim:  CasADiModel.cpp                           *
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

#include "CasADiModel.h"

#include <OpenSim/Actuators/CoordinateActuator.h>
#include <OpenSim/Actuators/DeGrooteFregly2016Muscle.h>
#include <OpenSim/Actuators/SpringGeneralizedForce.h>
#include <OpenSim/Simulation/Model/ForceApplier.h>
#include <OpenSim/Simulation/SimulationUtilities.h>

#include <simbody/internal/tree/MultibodyScalarImpl.h>

#include <cmath>
#include <mutex>

// Simbody's templates for casadi::SX, compiled once, here.
SimTK_INSTANTIATE_MULTIBODY_SCALAR(casadi::SX);

using namespace OpenSim;
using casadi::SX;

//==============================================================================
//                         REGISTRY AND IMPLEMENTATION
//==============================================================================
struct CasADiModel::Registry {
    std::mutex mutex;
    std::unordered_map<std::type_index, ForceType> types;
};

CasADiModel::Registry& CasADiModel::getRegistry() {
    static Registry* registry = [] {
        auto* r = new Registry();
        r->types[typeid(CoordinateActuator)] =
                makeForceType<CoordinateActuator>();
        r->types[typeid(SpringGeneralizedForce)] =
                makeForceType<SpringGeneralizedForce>();
        r->types[typeid(DeGrooteFregly2016Muscle)] =
                makeForceType<DeGrooteFregly2016Muscle>();
        return r;
    }();
    return *registry;
}

void CasADiModel::registerForceType(std::type_index type, ForceType forceType) {
    Registry& registry = getRegistry();
    std::lock_guard<std::mutex> lock(registry.mutex);
    registry.types[type] = std::move(forceType);
}

// An OpenSim force's forces, from its member templates for casadi::SX, or
// nothing (for the ForceAdapters that add nothing).
class CasADiModel::ForceImplementation : public SimTK::ScalarForce_<SX> {
public:
    ForceImplementation(const SimTK::SimbodyMatterSubsystem& matter,
            const Force* force = nullptr, ForceType type = {})
        : _matter(matter), _force(force), _type(std::move(type)) {}
    void calcForce(const SimTK::State_<SX>& s,
            std::vector<SimTK::SpatialVec_<SX>>& bodyForces,
            std::vector<SX>& mobilityForces) const override {
        if (!_force) return;
        ForceApplier applier(_matter, bodyForces, mobilityForces);
        _type.produceForces(*_force, s, applier);
    }
    void computeStateVariableDerivatives(
            const SimTK::State_<SX>& s) const {
        if (_force && _type.computeStateVariableDerivatives)
            _type.computeStateVariableDerivatives(*_force, s);
    }

private:
    const SimTK::SimbodyMatterSubsystem& _matter;
    const Force* _force;
    ForceType _type;
};

//==============================================================================
//                              CASADI MODEL
//==============================================================================
CasADiModel::CasADiModel(Model& model)
        : CasADiModel(model, model.getWorkingState()) {}

CasADiModel::CasADiModel(Model& model, const SimTK::State& state)
        : _model(model), _state(state) {
    initialize();
}

CasADiModel::~CasADiModel() {
    // Unregister the implementations that are still this CasADiModel's (a
    // State_ keeps the ones it was realized with).
    SimTK::GeneralForceSubsystem& forces = _model.updForceSubsystem();
    for (SimTK::ForceIndex i(0); i < forces.getNumForces(); ++i) {
        SimTK::Force& force = forces.updForce(i);
        const auto implementation = force.getScalarImplementation<SX>();
        for (const auto& f : _forces) {
            if (implementation == f) {
                force.setScalarImplementation<SX>(nullptr);
                break;
            }
        }
    }
}

void CasADiModel::initialize() {
    const SimTK::MultibodySystem& system = _model.getMultibodySystem();
    OPENSIM_THROW_IF(_state.getSystemStage() < SimTK::Stage::Instance,
            Exception, "Expected the State to be realized through "
                       "Stage::Instance; call Model::initSystem() first.");
    const SimTK::SimbodyMatterSubsystem& matter = _model.getMatterSubsystem();

    // Names, and the OpenSim state variables' z indices.
    const int nq = _state.getNQ(), nu = _state.getNU(), nz = _state.getNZ();
    _coordinateNames.assign(nq, "");
    _speedNames.assign(nu, "");
    _stateVariableNames.assign(nz, "");
    for (const auto& [name, y] : createSystemYIndexMap(_model)) {
        if (y < nq) {
            _coordinateNames[y] = name;
        } else if (y < nq + nu) {
            _speedNames[y - nq] = name;
        } else {
            _stateVariableNames[y - nq - nu] = name;
        }
    }
    std::vector<int> controlIndices;
    const std::vector<std::string> names =
            createControlNamesFromModel(_model, controlIndices);
    _controlNames.assign(_model.getNumControls(), "");
    for (int i = 0; i < (int)names.size(); ++i)
        _controlNames[controlIndices[i]] = names[i];
    // The components' state variables are the default subsystem's z's.
    const SimTK::SubsystemIndex dx =
            system.getDefaultSubsystem().getMySubsystemIndex();
    for (int z = _state.getZStart(dx); z < _state.getZStart(dx) +
                                                 _state.getNZ(dx); ++z) {
        const std::string& path = _stateVariableNames[z];
        const auto slash = path.rfind('/');
        _componentStateVariables.push_back({z,
                &_model.getComponent(path.substr(0, slash)),
                path.substr(slash + 1)});
    }

    // The force elements. Those of the enabled Simbody force elements that
    // Simbody supports for casadi::SX need nothing; for the others, register
    // the implementations for their OpenSim forces.
    SimTK::GeneralForceSubsystem& forces = _model.updForceSubsystem();
    std::vector<SimTK::ForceDescription> descriptions;
    forces.calcForceDescriptions(_state, descriptions);
    std::vector<const Force*> opensimForce(forces.getNumForces(), nullptr);
    for (const auto& f : _model.getComponentList<Force>()) {
        if (f.getForceIndex().isValid()) opensimForce[f.getForceIndex()] = &f;
    }
    std::string unsupported;
    {
        Registry& registry = getRegistry();
        std::lock_guard<std::mutex> lock(registry.mutex);
        for (const auto& d : descriptions) {
            if (d.equations) continue; // native
            SimTK::Force& force = forces.updForce(d.index);
            std::shared_ptr<ForceImplementation> implementation;
            if (const Force* f = opensimForce[d.index]) {
                const auto it = registry.types.find(typeid(*f));
                if (it == registry.types.end()) {
                    unsupported += "\n  " + f->getAbsolutePathString() +
                                   " (" + f->getConcreteClassName() + ")";
                    continue;
                }
                implementation = std::make_shared<ForceImplementation>(
                        matter, f, it->second);
            } else if (SimTK::Force::Custom::isInstanceOf(force)) {
                // Force::extendAddToSystem() gives every OpenSim force a
                // ForceAdapter (the only Force::Custom elements OpenSim
                // creates); a force that wraps a native Simbody force then
                // adds that one, and its ForceAdapter adds nothing.
                implementation = std::make_shared<ForceImplementation>(matter);
            } else {
                unsupported += "\n  Simbody force element " +
                               std::to_string(d.index);
                continue;
            }
            force.setScalarImplementation<SX>(implementation);
            _forces.push_back(implementation);
        }
    }
    OPENSIM_THROW_IF(!unsupported.empty(), Exception,
            "These forces are not supported by CasADiModel:{}", unsupported);

    // The State_, realized through Stage::Instance now, so it keeps
    // these implementations.
    _stateSX = std::make_unique<SimTK::State_<SX>>(
            system.createState<SX>(_state));
    system.realize(*_stateSX, SimTK::Stage::Instance);
    _model.setControls(*_stateSX,
            std::vector<SX>(_model.getNumControls(), SX(0)));
}

//------------------------------------------------------------------------------
//                                 INPUTS
//------------------------------------------------------------------------------
SX CasADiModel::toColumn(const std::vector<SX>& v) {
    return v.empty() ? SX(0, 1) : SX::vertcat(v);
}

std::vector<SX> CasADiModel::toVector(
        const SX& column, int size, const std::string& name) {
    OPENSIM_THROW_IF(column.size1() != size || (size && column.size2() != 1),
            Exception, "Expected {} to be a column vector of size {}, but it "
                       "is {}x{}.", name, size, column.size1(), column.size2());
    std::vector<SX> v(size);
    for (int i = 0; i < size; ++i) v[i] = column(i);
    return v;
}

void CasADiModel::setTime(const SX& time) {
    OPENSIM_THROW_IF(!time.is_scalar(), Exception,
            "Expected the time to be a scalar.");
    _stateSX->setTime(time);
}
void CasADiModel::setQ(const SX& q) {
    _stateSX->setQ(toVector(q, getNQ(), "q"));
}
void CasADiModel::setU(const SX& u) {
    _stateSX->setU(toVector(u, getNU(), "u"));
}
void CasADiModel::setZ(const SX& z) {
    _stateSX->setZ(toVector(z, getNZ(), "z"));
}
void CasADiModel::setControls(const SX& controls) {
    _model.setControls(*_stateSX,
            toVector(controls, getNumControls(), "controls"));
}

//------------------------------------------------------------------------------
//                                OUTPUTS
//------------------------------------------------------------------------------
const SimTK::State_<SX>& CasADiModel::realize(SimTK::Stage stage) const {
    _model.getMultibodySystem().realize(*_stateSX, stage);
    return *_stateSX;
}

SX CasADiModel::getQDot() const {
    return toColumn(_model.getMatterSubsystem().getQDot(
            realize(SimTK::Stage::Velocity)));
}

SX CasADiModel::calcUDot() const {
    const auto& system = _model.getMultibodySystem();
    const auto& s = realize(SimTK::Stage::Dynamics);
    std::vector<SX> udot;
    std::vector<SimTK::SpatialVec_<SX>> A_GB;
    _model.getMatterSubsystem().calcAccelerationIgnoringConstraints(s,
            system.getMobilityForces(s), system.getRigidBodyForces(s), udot,
            A_GB);
    return toColumn(udot);
}

SX CasADiModel::calcResidualForces(const SX& udot) const {
    const auto& system = _model.getMultibodySystem();
    const auto& s = realize(SimTK::Stage::Dynamics);
    std::vector<SX> residual;
    _model.getMatterSubsystem().calcResidualForceIgnoringConstraints(s,
            system.getMobilityForces(s), system.getRigidBodyForces(s),
            toVector(udot, getNU(), "udot"), residual);
    return toColumn(residual);
}

SX CasADiModel::getZDot() const {
    const auto& s = realize(SimTK::Stage::Dynamics);
    // The Simbody force elements' z's, then the components'; a component
    // z without a derivative is an error.
    std::vector<SX> zdot;
    _model.getMultibodySystem().calcForceZDot(s, zdot);
    for (const auto& f : _forces) f->computeStateVariableDerivatives(s);
    std::string missing;
    for (const auto& sv : _componentStateVariables) {
        // NaN until a component sets it.
        zdot[sv.z] = sv.component->getStateVariableDerivativeValue(s, sv.name);
        if (zdot[sv.z].is_constant() &&
                std::isnan(static_cast<double>(zdot[sv.z])))
            missing += "\n  " + _stateVariableNames[sv.z];
    }
    OPENSIM_THROW_IF(!missing.empty(), Exception,
            "The derivatives of these state variables are not supported by "
            "CasADiModel:{}", missing);
    return toColumn(zdot);
}

void CasADiModel::calcForceContribution(const Force& force, SX& bodyForces,
        SX& mobilityForces) const {
    OPENSIM_THROW_IF(&force.getModel() != &_model ||
                             !force.getForceIndex().isValid(),
            Exception, "Force '{}' is not a force of this model.",
            force.getName());
    std::vector<SimTK::SpatialVec_<SX>> F;
    std::vector<SX> f;
    _model.getForceSubsystem().getForce(force.getForceIndex())
            .calcForceContribution(realize(SimTK::Stage::Velocity), F, f);
    bodyForces = SX::zeros(6, (casadi_int)F.size());
    for (int b = 0; b < (int)F.size(); ++b) {
        for (int k = 0; k < 3; ++k) {
            bodyForces(k, b) = F[b][0][k];
            bodyForces(3 + k, b) = F[b][1][k];
        }
    }
    mobilityForces = toColumn(f);
}

casadi::Function CasADiModel::createFunction(const std::string& name,
        const std::function<std::vector<SX>()>& outputs,
        const std::vector<std::string>& outputNames) {
    // The current inputs, restored afterwards.
    const std::vector<SX> q = _stateSX->getQ(), u = _stateSX->getU(),
                          z = _stateSX->getZ();
    const std::vector<SX> controls = _model.getControls(*_stateSX);

    const SX x = SX::sym("x", getNQ() + getNU() + getNZ()),
             e = SX::sym("e", getNumControls());
    setQ(x(casadi::Slice(0, getNQ())));
    setU(x(casadi::Slice(getNQ(), getNQ() + getNU())));
    setZ(x(casadi::Slice(getNQ() + getNU(), x.size1())));
    setControls(e);
    const casadi::Function f(
            name, {x, e}, outputs(), {"x", "e"}, outputNames);

    _stateSX->setQ(q);
    _stateSX->setU(u);
    _stateSX->setZ(z);
    _model.setControls(*_stateSX, controls);
    return f;
}

casadi::Function CasADiModel::createDynamicsFunction(const std::string& name) {
    return createFunction(name, [this] {
        return std::vector<SX>{SX::vertcat({getQDot(), calcUDot(), getZDot()})};
    }, {"xdot"});
}

casadi::Function CasADiModel::createForceContributionFunction(
        const Force& force, const std::string& name) {
    return createFunction(name, [&] {
        SX bodyForces, mobilityForces;
        calcForceContribution(force, bodyForces, mobilityForces);
        return std::vector<SX>{bodyForces, mobilityForces};
    }, {"bodyForces", "mobilityForces"});
}

std::string CasADiModel::serializeForceContributionFunction(
        const Force& force, const std::string& name) {
    return createForceContributionFunction(force, name).serialize();
}

std::string CasADiModel::serializeDynamicsFunction(const std::string& name) {
    return createDynamicsFunction(name).serialize();
}

SX CasADiModel::getQErr() const {
    return toColumn(realize(SimTK::Stage::Position).getQErr());
}

SX CasADiModel::getUErr() const {
    return toColumn(realize(SimTK::Stage::Velocity).getUErr());
}

SX CasADiModel::calcUDotErr(const SX& udot) const {
    std::vector<SX> err;
    _model.getMatterSubsystem().calcConstraintAccelerationErrors(
            realize(SimTK::Stage::Velocity),
            toVector(udot, getNU(), "udot"), err);
    return toColumn(err);
}

SX CasADiModel::multiplyByGTranspose(const SX& lambda) const {
    const auto& s = realize(SimTK::Stage::Position);
    std::vector<SX> lambdaVector(lambda.size1());
    for (int i = 0; i < lambda.size1(); ++i) lambdaVector[i] = lambda(i);
    std::vector<SX> f;
    _model.getMatterSubsystem().multiplyByGTranspose(s, lambdaVector, f);
    return toColumn(f);
}
