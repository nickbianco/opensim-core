/* -------------------------------------------------------------------------- *
 *                     OpenSim:  testCasADiModel.cpp                          *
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

// First, before any other SimTK or OpenSim header.
#include <OpenSim/CasADi/CasADiModel.h>

#include <OpenSim/Actuators/CoordinateActuator.h>
#include <OpenSim/Actuators/DeGrooteFregly2016Muscle.h>
#include <OpenSim/Actuators/ModelOperators.h>
#include <OpenSim/Actuators/SpringGeneralizedForce.h>
#include <OpenSim/Common/MultivariatePolynomialFunction.h>
#include <OpenSim/Simulation/Model/BushingForce.h>
#include <OpenSim/Simulation/Model/ContactGeometry.h>
#include <OpenSim/Simulation/Model/ContactHalfSpace.h>
#include <OpenSim/Simulation/Model/CoordinateLimitForce.h>
#include <OpenSim/Simulation/Model/FunctionBasedPath.h>
#include <OpenSim/Simulation/Model/PointToPointSpring.h>
#include <OpenSim/Simulation/Model/SmoothSphereHalfSpaceForce.h>
#include <OpenSim/Simulation/SimbodyEngine/FreeJoint.h>
#include <OpenSim/Common/LinearFunction.h>
#include <OpenSim/Simulation/SimbodyEngine/CoordinateCouplerConstraint.h>
#include <OpenSim/Simulation/SimbodyEngine/PinJoint.h>
#include <OpenSim/Simulation/SimbodyEngine/PointConstraint.h>
#include <OpenSim/Simulation/SimbodyEngine/SliderJoint.h>

#include <catch2/catch_all.hpp>

using namespace OpenSim;
using casadi::DM;
using casadi::SX;
using SimTK::Vec3;

namespace {

std::vector<double> toStd(const SimTK::Vector& v) {
    return std::vector<double>(v.size() ? &v[0] : nullptr,
            v.size() ? &v[0] + v.size() : nullptr);
}

// The largest difference relative to the largest value.
double relativeError(const std::vector<double>& actual,
        const SimTK::Vector& expected) {
    REQUIRE((int)actual.size() == expected.size());
    double error = 0, scale = 1e-12;
    for (int i = 0; i < expected.size(); ++i) {
        error = std::max(error, std::abs(actual[i] - expected[i]));
        scale = std::max(scale, std::abs(expected[i]));
    }
    return error / scale;
}

// Random states and controls (q near the State's), and OpenSim's qdot, udot,
// zdot, and the residual forces for a random udot, against CasADiModel's.
void checkDynamics(Model& model, double qSpread) {
    SimTK::State state = model.getWorkingState();
    CasADiModel cm(model);
    const int nq = cm.getNQ(), nu = cm.getNU(), nz = cm.getNZ(),
              ne = cm.getNumControls();
    CHECK(nq == state.getNQ());
    CHECK(nu == state.getNU());
    CHECK(nz == state.getNZ());
    CHECK(ne == model.getNumControls());
    const SX q = SX::sym("q", nq), u = SX::sym("u", nu), z = SX::sym("z", nz),
             e = SX::sym("e", ne), udot = SX::sym("udot", nu);
    cm.setQ(q);
    cm.setU(u);
    cm.setZ(z);
    cm.setControls(e);
    casadi::Function f("f", {q, u, z, e, udot},
            {cm.getQDot(), cm.calcUDot(), cm.getZDot(),
                    cm.calcResidualForces(udot)});

    const auto& system = model.getMultibodySystem();
    const auto& matter = model.getMatterSubsystem();
    SimTK::Random::Uniform rand(-1, 1);
    rand.setSeed(7);
    for (int trial = 0; trial < 5; ++trial) {
        SimTK::State s = state;
        for (int i = 0; i < nq; ++i) s.updQ()[i] += qSpread * rand.getValue();
        for (int i = 0; i < nu; ++i) s.updU()[i] = rand.getValue();
        for (int i = 0; i < nz; ++i) s.updZ()[i] = 0.5 + 0.45 * rand.getValue();
        SimTK::Vector controls(ne), knownUDot(nu);
        for (int i = 0; i < ne; ++i) controls[i] = 0.5 + 0.5 * rand.getValue();
        for (int i = 0; i < nu; ++i) knownUDot[i] = rand.getValue();
        model.realizeVelocity(s);
        model.setControls(s, controls);
        model.realizeAcceleration(s);
        SimTK::Vector residual;
        matter.calcResidualForceIgnoringConstraints(s,
                system.getMobilityForces(s, SimTK::Stage::Dynamics),
                system.getRigidBodyForces(s, SimTK::Stage::Dynamics),
                knownUDot, residual);

        const std::vector<DM> out = f(std::vector<DM>{DM(toStd(s.getQ())),
                DM(toStd(s.getU())), DM(toStd(s.getZ())), DM(toStd(controls)),
                DM(toStd(knownUDot))});
        CHECK(relativeError(out[0].nonzeros(), s.getQDot()) < 1e-14);
        CHECK(relativeError(out[1].nonzeros(), s.getUDot()) < 1e-12);
        CHECK(relativeError(out[2].nonzeros(), s.getZDot()) < 1e-12);
        CHECK(relativeError(out[3].nonzeros(), residual) < 1e-12);
    }

    // The derivatives are finite.
    const casadi::Function J = f.jacobian();
    std::vector<DM> args{DM::zeros(nq), DM::zeros(nu), DM::ones(nz) * 0.5,
            DM::ones(ne) * 0.5, DM::zeros(nu)};
    for (int i = 0; i < nq; ++i) args[0](i) = state.getQ()[i];
    for (int i = 0; i < 4; ++i) args.push_back(DM::zeros(f.size1_out(i), 1));
    for (const DM& jacobian : J(args)) CHECK(jacobian.is_regular());
}

// A pendulum (Pin, Pin) with a slider, and a free body, with each supported
// force type, the native ones, and muscles with polynomial paths.
Model createSmallModel() {
    Model model;
    model.setName("small");
    auto* b1 = new Body("b1", 1.2, Vec3(0, -0.4, 0),
            SimTK::Inertia(0.1, 0.12, 0.08));
    auto* b2 = new Body("b2", 0.8, Vec3(0.1, -0.3, 0),
            SimTK::Inertia(0.05, 0.06, 0.04));
    auto* b3 = new Body("b3", 0.5, Vec3(0), SimTK::Inertia(0.02));
    auto* b4 = new Body("b4", 2.0, Vec3(0, 0.1, 0),
            SimTK::Inertia(0.2, 0.3, 0.25));
    model.addBody(b1);
    model.addBody(b2);
    model.addBody(b3);
    model.addBody(b4);
    model.addJoint(new PinJoint("j1", model.getGround(), Vec3(0, 1.5, 0),
            Vec3(0), *b1, Vec3(0), Vec3(0)));
    model.addJoint(new PinJoint("j2", *b1, Vec3(0, -0.8, 0), Vec3(0), *b2,
            Vec3(0), Vec3(0, 0, 0.3)));
    model.addJoint(new SliderJoint("j3", *b2, Vec3(0, -0.5, 0),
            Vec3(0, 0, -0.5 * SimTK::Pi), *b3, Vec3(0), Vec3(0)));
    model.addJoint(new FreeJoint("j4", model.getGround(), Vec3(1, 0.3, 0),
            Vec3(0), *b4, Vec3(0), Vec3(0)));

    auto* act1 = new CoordinateActuator("j1_coord_0");
    act1->setName("act1");
    act1->setOptimalForce(30);
    model.addForce(act1);
    auto* spring = new SpringGeneralizedForce("j2_coord_0");
    spring->setName("spring2");
    spring->setStiffness(12);
    spring->setRestLength(0.2);
    spring->setViscosity(1.5);
    model.addForce(spring);
    model.addForce(new PointToPointSpring(
            *b1, Vec3(0.1, 0, 0), *b4, Vec3(0, 0.2, 0.1), 40, 0.5));
    model.addForce(new BushingForce("bushing", *b2, *b4, Vec3(10, 20, 30),
            Vec3(1, 2, 3), Vec3(0.5, 0.6, 0.7), Vec3(0.1, 0.2, 0.3)));
    auto* sphere = new ContactSphere(0.2, Vec3(0, -0.1, 0), *b4, "sphere");
    auto* floor = new ContactHalfSpace(Vec3(0), Vec3(0, 0, -0.5 * SimTK::Pi),
            model.getGround(), "floor");
    model.addContactGeometry(sphere);
    model.addContactGeometry(floor);
    auto* contact = new SmoothSphereHalfSpaceForce("contact", *sphere, *floor);
    contact->set_stiffness(1e4);
    contact->set_dissipation(1);
    model.addForce(contact);

    // Muscles across j1 and j2, with polynomial paths of their coordinates:
    // one with activation dynamics, one without.
    for (bool activationDynamics : {true, false}) {
        FunctionBasedPath path;
        path.setCoordinatePaths({"/jointset/j1/j1_coord_0",
                "/jointset/j2/j2_coord_0"});
        // 1, x, x^2, y, xy, y^2 (in MultivariatePolynomialFunction's order).
        path.setLengthFunction(MultivariatePolynomialFunction(
                SimTK::Vector(SimTK::Vec6(activationDynamics ? 0.35 : 0.3,
                        0.03, -0.01, activationDynamics ? -0.04 : 0.05, 0.005,
                        0.002)),
                2, 2));
        auto* muscle = new DeGrooteFregly2016Muscle();
        muscle->setName(activationDynamics ? "muscle1" : "muscle2");
        muscle->set_max_isometric_force(500);
        muscle->set_optimal_fiber_length(0.12);
        muscle->set_tendon_slack_length(0.2);
        muscle->set_pennation_angle_at_optimal(0.1);
        muscle->set_ignore_tendon_compliance(true);
        muscle->set_ignore_activation_dynamics(!activationDynamics);
        muscle->set_fiber_damping(0.01);
        muscle->set_path(path);
        model.addForce(muscle);
    }
    model.finalizeConnections();
    return model;
}

// A damper on a coordinate, scaled by a state variable ("charge", with
// dcharge/dt = -charge): a user force with produceForces() for a
// SimTK::State_<T>. Its subclasses differ in whether they compute the
// charge's derivative for a State_.
class ChargedDamperBase : public ForceProducer {
    OpenSim_DECLARE_ABSTRACT_OBJECT(ChargedDamperBase, ForceProducer);

public:
    OpenSim_DECLARE_PROPERTY(coordinate, std::string, "The coordinate.");
    OpenSim_DECLARE_PROPERTY(damping, double, "The damping.");
    ChargedDamperBase() {
        constructProperty_coordinate("");
        constructProperty_damping(0);
    }
    using ForceProducer::produceForces;
    template <class T>
    void produceForces(const SimTK::State_<T>& s,
            ForceConsumer& forceConsumer) const {
        const Coordinate& coord = getCoordinate();
        forceConsumer.consumeGeneralizedForce(s, coord,
                calcForce(coord.getSpeedValue(s),
                        getStateVariableValue(s, "charge")));
    }
    template <class T>
    static T calcChargeDerivative(const T& charge) {
        return -charge;
    }

protected:
    const Coordinate& getCoordinate() const {
        return getModel().getCoordinateSet().get(get_coordinate());
    }
    template <class T>
    T calcForce(const T& speed, const T& charge) const {
        return -get_damping() * (1 + charge) * speed;
    }
    void extendAddToSystem(SimTK::MultibodySystem& system) const override {
        Super::extendAddToSystem(system);
        addStateVariable("charge");
    }
    void computeStateVariableDerivatives(const SimTK::State& s) const override {
        setStateVariableDerivativeValue(s, "charge",
                calcChargeDerivative(getStateVariableValue(s, "charge")));
    }

private:
    void implProduceForces(const SimTK::State& s,
            ForceConsumer& forceConsumer) const override {
        const Coordinate& coord = getCoordinate();
        forceConsumer.consumeGeneralizedForce(s, coord,
                calcForce(coord.getSpeedValue(s),
                        getStateVariableValue(s, "charge")));
    }
};

class ChargedDamper : public ChargedDamperBase {
    OpenSim_DECLARE_CONCRETE_OBJECT(ChargedDamper, ChargedDamperBase);

public:
    template <class T>
    void computeStateVariableDerivatives(const SimTK::State_<T>& s) const {
        setStateVariableDerivativeValue(s, "charge",
                calcChargeDerivative(getStateVariableValue(s, "charge")));
    }
};

class ChargedDamperWithoutDerivative : public ChargedDamperBase {
    OpenSim_DECLARE_CONCRETE_OBJECT(
            ChargedDamperWithoutDerivative, ChargedDamperBase);
};

template <class F>
Model createDamperModel() {
    Model model;
    auto* body = new Body("body", 1, Vec3(0), SimTK::Inertia(1));
    model.addBody(body);
    model.addJoint(new PinJoint("pin", model.getGround(), Vec3(0), Vec3(0),
            *body, Vec3(0, 1, 0), Vec3(0)));
    auto* damper = new F();
    damper->setName("damper");
    damper->set_coordinate("pin_coord_0");
    damper->set_damping(2);
    model.addForce(damper);
    model.finalizeConnections();
    return model;
}

} // namespace

TEST_CASE("CasADiModel matches OpenSim: small model") {
    Model model = createSmallModel();
    model.initSystem();
    checkDynamics(model, 0.5);

    // Each force's contribution, against Simbody's for the State.
    {
        CasADiModel cm(model);
        const int nq = cm.getNQ(), nu = cm.getNU(), nz = cm.getNZ(),
                  ne = cm.getNumControls();
        const SX q = SX::sym("q", nq), u = SX::sym("u", nu),
                 z = SX::sym("z", nz), e = SX::sym("e", ne);
        cm.setQ(q);
        cm.setU(u);
        cm.setZ(z);
        cm.setControls(e);
        SimTK::State s = model.getWorkingState();
        SimTK::Random::Uniform rand(-1, 1);
        rand.setSeed(5);
        for (int i = 0; i < nq; ++i) s.updQ()[i] += 0.5 * rand.getValue();
        for (int i = 0; i < nu; ++i) s.updU()[i] = rand.getValue();
        for (int i = 0; i < nz; ++i) s.updZ()[i] = 0.5 + 0.45 * rand.getValue();
        SimTK::Vector controls(ne);
        for (int i = 0; i < ne; ++i) controls[i] = 0.5 + 0.5 * rand.getValue();
        model.realizeVelocity(s);
        model.setControls(s, controls);
        model.realizeDynamics(s);
        const std::vector<DM> args{DM(toStd(s.getQ())), DM(toStd(s.getU())),
                DM(toStd(s.getZ())), DM(toStd(controls))};
        int checked = 0;
        for (const auto& force : model.getComponentList<Force>()) {
            SX bodyForces, mobilityForces;
            cm.calcForceContribution(force, bodyForces, mobilityForces);
            const std::vector<DM> out = casadi::Function("f", {q, u, z, e},
                    {bodyForces, mobilityForces})(args);
            SimTK::Vector_<SimTK::SpatialVec> F;
            SimTK::Vector_<Vec3> particleForces;
            SimTK::Vector f;
            model.getForceSubsystem().getForce(force.getForceIndex())
                    .calcForceContribution(s, F, particleForces, f);
            SimTK::Vector expected(6 * F.size() + f.size());
            for (int b = 0; b < F.size(); ++b)
                for (int k = 0; k < 6; ++k)
                    expected[6 * b + k] = F[b][k / 3][k % 3];
            for (int i = 0; i < f.size(); ++i) expected[6 * F.size() + i] = f[i];
            std::vector<double> actual(6 * F.size());
            const DM full = casadi::DM::densify(out[0]);
            for (int b = 0; b < F.size(); ++b)
                for (int k = 0; k < 6; ++k)
                    actual[6 * b + k] = double(full(k, b));
            const std::vector<double> mf = casadi::DM::densify(out[1]).nonzeros();
            actual.insert(actual.end(), mf.begin(), mf.end());
            CHECK(relativeError(actual, expected) < 1e-12);
            // The same, as a function of x = [q; u; z] and e, and serialized.
            std::vector<double> x = toStd(s.getQ());
            for (double v : toStd(s.getU())) x.push_back(v);
            for (double v : toStd(s.getZ())) x.push_back(v);
            for (const casadi::Function& h :
                    {cm.createForceContributionFunction(force),
                            casadi::Function::deserialize(
                                    cm.serializeForceContributionFunction(
                                            force))}) {
                const std::vector<DM> hout =
                        h(std::vector<DM>{DM(x), DM(toStd(controls))});
                CHECK(double(DM::norm_inf(hout[0] - out[0])) <=
                        1e-12 * (1 + double(DM::norm_inf(out[0]))));
                CHECK(double(DM::norm_inf(hout[1] - out[1])) <=
                        1e-12 * (1 + double(DM::norm_inf(out[1]))));
            }
            ++checked;
        }
        CHECK(checked == 7);
    }

    // The dynamics function, and the same function serialized, against
    // OpenSim.
    {
        CasADiModel cm(model);
        const casadi::Function f = cm.createDynamicsFunction();
        const casadi::Function g = casadi::Function::deserialize(
                cm.serializeDynamicsFunction());
        SimTK::State s = model.getWorkingState();
        SimTK::Random::Uniform rand(-1, 1);
        rand.setSeed(9);
        for (int i = 0; i < s.getNQ(); ++i) s.updQ()[i] += 0.5 * rand.getValue();
        for (int i = 0; i < s.getNU(); ++i) s.updU()[i] = rand.getValue();
        for (int i = 0; i < s.getNZ(); ++i)
            s.updZ()[i] = 0.5 + 0.45 * rand.getValue();
        SimTK::Vector controls(cm.getNumControls());
        for (int i = 0; i < controls.size(); ++i)
            controls[i] = 0.5 + 0.5 * rand.getValue();
        model.realizeVelocity(s);
        model.setControls(s, controls);
        model.realizeAcceleration(s);
        std::vector<double> x = toStd(s.getQ()), xdot = toStd(s.getQDot());
        for (double v : toStd(s.getU())) x.push_back(v);
        for (double v : toStd(s.getZ())) x.push_back(v);
        for (double v : toStd(s.getUDot())) xdot.push_back(v);
        for (double v : toStd(s.getZDot())) xdot.push_back(v);
        const SimTK::Vector expected(
                (int)xdot.size(), xdot.data());
        for (const casadi::Function& h : {f, g}) {
            const std::vector<DM> out =
                    h(std::vector<DM>{DM(x), DM(toStd(controls))});
            CHECK(relativeError(out[0].nonzeros(), expected) < 1e-12);
        }
    }

    // The names.
    CasADiModel cm(model);
    const auto& qNames = cm.getCoordinateNames();
    CHECK(std::find(qNames.begin(), qNames.end(),
                  "/jointset/j2/j2_coord_0/value") != qNames.end());
    const auto& zNames = cm.getStateVariableNames();
    CHECK(std::find(zNames.begin(), zNames.end(),
                  "/forceset/muscle1/activation") != zNames.end());
    CHECK(cm.getControlNames().size() == 3);
    CHECK(cm.getControlNames()[0] == "/forceset/act1");
}

TEST_CASE("CasADiModel matches OpenSim: 2D gait model") {
    ModelProcessor processor("2D_gait.osim");
    processor.append(ModOpReplacePathsWithFunctionBasedPaths(
            "2D_gait_FunctionBasedPathSet.xml"));
    Model model = processor.process();
    model.initSystem();
    checkDynamics(model, 0.1);
}

TEST_CASE("CasADiModel constraint errors") {
    // A pendulum whose end is attached to Ground by a PointConstraint.
    Model model;
    auto* b1 = new Body("b1", 1, Vec3(0, -0.5, 0), SimTK::Inertia(0.1));
    auto* b2 = new Body("b2", 1, Vec3(0, -0.5, 0), SimTK::Inertia(0.1));
    auto* b3 = new Body("b3", 1, Vec3(0), SimTK::Inertia(0.1));
    auto* b4 = new Body("b4", 1, Vec3(0, -0.2, 0), SimTK::Inertia(0.1));
    model.addBody(b1);
    model.addBody(b2);
    model.addBody(b3);
    model.addBody(b4);
    model.addJoint(new PinJoint("j1", model.getGround(), Vec3(0), Vec3(0),
            *b1, Vec3(0), Vec3(0)));
    model.addJoint(new PinJoint("j2", *b1, Vec3(0, -1, 0), Vec3(0), *b2,
            Vec3(0), Vec3(0)));
    model.addJoint(new SliderJoint("j3", *b2, Vec3(0, -1, 0), Vec3(0), *b3,
            Vec3(0), Vec3(0)));
    model.addJoint(new PinJoint("j4", *b3, Vec3(0), Vec3(0), *b4, Vec3(0),
            Vec3(0)));
    model.addConstraint(new PointConstraint(
            model.getGround(), Vec3(1, -1, 0), *b2, Vec3(0, -1, 0)));
    // The slider follows j4 (the function is evaluated as an external call
    // in the SX expressions).
    auto* coupler = new CoordinateCouplerConstraint();
    coupler->setIndependentCoordinateNames(Array<std::string>("j4_coord_0", 1));
    coupler->setDependentCoordinateName("j3_coord_0");
    coupler->setFunction(LinearFunction(0.3, 0.1));
    model.addConstraint(coupler);
    model.finalizeConnections();
    SimTK::State state = model.initSystem();

    CasADiModel cm(model);
    const int nq = cm.getNQ(), nu = cm.getNU();
    const SX q = SX::sym("q", nq), u = SX::sym("u", nu),
             udot = SX::sym("udot", nu);
    cm.setQ(q);
    cm.setU(u);
    const SX qerr = cm.getQErr(), uerr = cm.getUErr();
    const SX lambda = SX::sym("lambda", uerr.size1());
    casadi::Function f("f", {q, u, udot, lambda},
            {qerr, uerr, cm.calcUDotErr(udot), cm.multiplyByGTranspose(lambda)});

    const auto& matter = model.getMatterSubsystem();
    SimTK::Random::Uniform rand(-1, 1);
    rand.setSeed(3);
    SimTK::State s = state;
    for (int i = 0; i < nq; ++i) s.updQ()[i] = rand.getValue();
    for (int i = 0; i < nu; ++i) s.updU()[i] = rand.getValue();
    SimTK::Vector knownUDot(nu), lambdaValue(uerr.size1()), udotErr, GtLambda;
    for (int i = 0; i < nu; ++i) knownUDot[i] = rand.getValue();
    for (int i = 0; i < lambdaValue.size(); ++i) lambdaValue[i] = rand.getValue();
    model.realizeVelocity(s);
    matter.calcConstraintAccelerationErrors(s, knownUDot, udotErr);
    matter.multiplyByGTranspose(s, lambdaValue, GtLambda);

    const std::vector<DM> out = f(std::vector<DM>{DM(toStd(s.getQ())),
            DM(toStd(s.getU())), DM(toStd(knownUDot)), DM(toStd(lambdaValue))});
    CHECK(s.getQErr().size() == 4); // the PointConstraint's 3, the coupler
    CHECK(relativeError(out[0].nonzeros(), s.getQErr()) < 1e-14);
    CHECK(relativeError(out[1].nonzeros(), s.getUErr()) < 1e-14);
    CHECK(relativeError(out[2].nonzeros(), udotErr) < 1e-14);
    CHECK(relativeError(out[3].nonzeros(), GtLambda) < 1e-14);
}

TEST_CASE("CasADiModel unsupported forces") {
    Model model = createSmallModel();
    model.addForce(new CoordinateLimitForce(
            "j2_coord_0", 1, 10, -1, 10, 1, 0.1));
    model.initSystem();
    CHECK_THROWS_WITH(CasADiModel(model),
            Catch::Matchers::ContainsSubstring("CoordinateLimitForce"));

    // A disabled force is fine.
    model.updComponent<Force>("/forceset/j2_coord_0_LimitForce")
            .set_appliesForce(false);
    model.initSystem();
    CHECK_NOTHROW(CasADiModel(model));
}

TEST_CASE("CasADiModel user force types") {
    // Not registered yet.
    {
        Model model = createDamperModel<ChargedDamper>();
        model.initSystem();
        CHECK_THROWS_WITH(CasADiModel(model),
                Catch::Matchers::ContainsSubstring("ChargedDamper"));
    }
    CasADiModel::registerForceType<ChargedDamper>();
    {
        Model model = createDamperModel<ChargedDamper>();
        model.initSystem();
        checkDynamics(model, 0.5);
    }
    // A state variable without a derivative for casadi::SX.
    CasADiModel::registerForceType<ChargedDamperWithoutDerivative>();
    {
        Model model = createDamperModel<ChargedDamperWithoutDerivative>();
        model.initSystem();
        CasADiModel cm(model);
        CHECK_THROWS_WITH(cm.getZDot(),
                Catch::Matchers::ContainsSubstring("/forceset/damper/charge"));
    }
}
