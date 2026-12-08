#ifndef OPENSIM_FORCE_CONSUMER_H_
#define OPENSIM_FORCE_CONSUMER_H_

/* -------------------------------------------------------------------------- *
 *                         OpenSim: ForceConsumer.h                           *
 * -------------------------------------------------------------------------- *
 * The OpenSim API is a toolkit for musculoskeletal modeling and simulation.  *
 * See http://opensim.stanford.edu and the NOTICE file for more information.  *
 * OpenSim is developed at Stanford University and supported by the US        *
 * National Institutes of Health (U54 GM072970, R24 HD065690) and by DARPA    *
 * through the Warrior Web program.                                           *
 *                                                                            *
 * Copyright (c) 2005-2024 Stanford University and the Authors                *
 * Author(s): Adam Kewley                                                     *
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

#include <SimTKcommon/SmallMatrix.h>              // for `SimTK::Vec3`
#include <SimTKcommon/internal/MassProperties.h>  // for `SimTK::SpatialVec`

// For the templates for other scalar types.
#include <OpenSim/Common/Exception.h>
#include <OpenSim/Simulation/Model/PhysicalFrame.h>
#include <OpenSim/Simulation/SimbodyEngine/Coordinate.h>

#include <typeinfo>
#include <vector>

namespace OpenSim { class Coordinate; }
namespace OpenSim { class PhysicalFrame; }
namespace SimTK { class State; }

namespace OpenSim
{

/**
* A `ForceConsumer` is an abstract class that can consume forces via its `consume*`
* methods. It is typically used in conjunction with `ForceProducer`s, which produce
* the forces that this API consumes.
*
* The `ForceConsumer` API does not dictate how concrete implementations should
* handle the forces. This is to support several use-cases (examples):
*
* - Implementations that actually apply the forces (see: `ForceProducer::computeForce`, `ForceApplier`),
* - Implementations that print force debugging information
* - Implementations that want to render force vectors in 3D (e.g. UIs)
*/
class ForceConsumer {
protected:
    ForceConsumer() = default;
    ForceConsumer(const ForceConsumer&) = default;
    ForceConsumer(ForceConsumer&&) noexcept = default;
    ForceConsumer& operator=(const ForceConsumer&) = default;
    ForceConsumer& operator=(ForceConsumer&&) noexcept = default;

public:
    virtual ~ForceConsumer() noexcept = default;

    /**
     * Consumes a generalized force.
     *
     * This is the `ForceConsumer`'s dual to `OpenSim::Force::applyGeneralizedForce`
     *
     * @param state    the state that was used to evaluate the force
     * @param coord    the generalized coordinate to which the force applies
     * @param force    the (scalar) force change in the generalized coordinate
     */
    void consumeGeneralizedForce(
        const SimTK::State& state,
        const Coordinate& coord,
        double force)
    {
        implConsumeGeneralizedForce(state, coord, force);
    }

    /**
     * Consumes a body torque (index 0) and force (index 1) as a `SimTK::SpatialVec`
     *
     * If callers to this function are handling point-force-like data, then they should
     * prefer calling `consumePointForce` and `consumeTorque` seperately instead of
     * calling this. This so that concrete `ForceConsumer` implementations are able
     * to introspect the point forces, rather than only receiving fully-resolved body
     * forces.
     *
     * @param state         the state that was used to evaluate the force
     * @param body          the body (frame) to which the force applies (at its center)
     * @param spatialVec    a `SimTK::SpatialVector` that contains the torque at index 0 and force at index 1
     */
    void consumeBodySpatialVec(
        const SimTK::State& state,
        const PhysicalFrame& body,
        const SimTK::SpatialVec& spatialVec)
    {
        implConsumeBodySpatialVec(state, body, spatialVec);
    }

    /**
     * Consumes a body torque.
     *
     * This is the `ForceConsumer`'s dual to `OpenSim::Force::applyTorque`.
     *
     * If a caller to this function has both a body torque and a body (not point) force
     * available, then it should prefer calling `consumeBodySpatialVec`.
     *
     * @param state     the state that was used to evaluate the torque
     * @param body      the body to which the torque applies
     * @param torque    the torque vector, specified in the inertial frame
     */
    void consumeTorque(
        const SimTK::State& state,
        const PhysicalFrame& body,
        const SimTK::Vec3& torque)
    {
        consumeBodySpatialVec(state, body, SimTK::SpatialVec{torque, SimTK::Vec3{0.0, 0.0, 0.0}});
    }

    /**
     * Consumes a point force. That is, a force applied at a point (a "station") within
     * a frame.
     *
     * This is the `ForceConsumer`'s dual to `OpenSim::Force::applyForceToPoint`
     *
     * @param state    the state that was used to evaluate the force
     * @param frame    the frame in which `point` is defined
     * @param point    a point in `frame` where `force` applies
     * @param force    the force vector, specified in the inertial (ground) frame
     */
    void consumePointForce(
        const SimTK::State& state,
        const PhysicalFrame& frame,
        const SimTK::Vec3& point,
        const SimTK::Vec3& force)
    {
        implConsumePointForce(state, frame, point, force);
    }

#ifndef SWIG
    /** @name Other scalar types
     * For a `SimTK::State_<T>` (the State's time and continuous
     * variables with another scalar type, e.g., `casadi::SX`; see
     * OpenSim/CasADi/CasADiModel.h), as a `ForceProducer`'s
     * `produceForces(const SimTK::State_<T>&, ForceConsumer&)` produces
     * them. These mirror the methods above but, as templates, they can't be
     * virtual: they add the forces to the arrays of a `ForceApplier`
     * constructed for `T`, and other `ForceConsumer`s don't accept them.
     */
    /// @{
    template <class T>
    void consumeGeneralizedForce(const SimTK::State_<T>& state,
            const Coordinate& coord, const T& force) {
        getScalarMatter<T>().getMobilizedBody(coord.getBodyIndex())
                .applyOneMobilityForce(state, coord.getMobilizerQIndex(), force,
                        *static_cast<std::vector<T>*>(_scalarGeneralizedForces));
    }
    template <class T>
    void consumeBodySpatialVec(const SimTK::State_<T>& state,
            const PhysicalFrame& body, const SimTK::SpatialVec_<T>& spatialVec) {
        getScalarMatter<T>().getMobilizedBody(body.getMobilizedBodyIndex())
                .applyBodyForce(state, spatialVec,
                        *static_cast<std::vector<SimTK::SpatialVec_<T>>*>(
                                _scalarBodyForces));
    }
    template <class T>
    void consumeTorque(const SimTK::State_<T>& state,
            const PhysicalFrame& body, const SimTK::Vec<3, T>& torque) {
        consumeBodySpatialVec(state, body,
                SimTK::SpatialVec_<T>(torque, SimTK::Vec<3, T>(T(0))));
    }
    template <class T>
    void consumePointForce(const SimTK::State_<T>& state,
            const PhysicalFrame& frame, const SimTK::Vec<3, T>& point,
            const SimTK::Vec<3, T>& force) {
        // The point in the frame's base frame (as ForceApplier converts it).
        const SimTK::Transform X_BF = frame.findTransformInBaseFrame();
        SimTK::Vec<3, T> pointInBase;
        for (int i = 0; i < 3; ++i) {
            pointInBase[i] = T(X_BF.p()[i]);
            for (int j = 0; j < 3; ++j)
                pointInBase[i] += X_BF.R()[i][j] * point[j];
        }
        getScalarMatter<T>().getMobilizedBody(frame.getMobilizedBodyIndex())
                .applyForceToBodyPoint(state, pointInBase, force,
                        *static_cast<std::vector<SimTK::SpatialVec_<T>>*>(
                                _scalarBodyForces));
    }
    /// @}

protected:
    /** For a ForceApplier constructed for T: where the methods above add the
     * forces. */
    template <class T>
    void setScalarForces(const SimTK::SimbodyMatterSubsystem& matter,
            std::vector<SimTK::SpatialVec_<T>>& bodyForces,
            std::vector<T>& generalizedForces) {
        _scalarMatter = &matter;
        _scalarBodyForces = &bodyForces;
        _scalarGeneralizedForces = &generalizedForces;
        _scalarType = &typeid(T);
    }
#endif

private:
#ifndef SWIG
    template <class T>
    const SimTK::SimbodyMatterSubsystem& getScalarMatter() const {
        OPENSIM_THROW_IF(!_scalarType || *_scalarType != typeid(T), Exception,
                "This ForceConsumer doesn't accept forces of this scalar "
                "type (see ForceApplier).");
        return *_scalarMatter;
    }
    const SimTK::SimbodyMatterSubsystem* _scalarMatter = nullptr;
    void* _scalarBodyForces = nullptr;
    void* _scalarGeneralizedForces = nullptr;
    const std::type_info* _scalarType = nullptr;
#endif

    /**
     * Subclasses of `ForceConsumer` may implement this method. There are no expectations
     * on how an implementation should handle a call to this function.
     *
     * @param state    the state that was used to evaluate the force
     * @param coord    the generalized coordinate to which the force applies
     * @param force    the (scalar) force change in the generalized coordinate
     */
    virtual void implConsumeGeneralizedForce(
        const SimTK::State& state,
        const Coordinate& coord,
        double force)
    {}

    /**
    * Subclasses of `ForceConsumer` may implement this method. There are no expectations
    * on how an implementation should handle a call to this function.
    *
    * @param state         the state that was used to evaluate the force
    * @param body          the body (frame) to which the force applies (at its center)
    * @param spatialVec    a `SimTK::SpatialVector` that contains the torque at index 0 and force at index 1
    */
    virtual void implConsumeBodySpatialVec(
        const SimTK::State& state,
        const PhysicalFrame& body,
        const SimTK::SpatialVec& spatialVec)
    {}

    /**
     * Subclasses of `ForceConsumer` may implement this method. There are no expectations
     * on how an implementation should handle a call to this function.
     *
     * @param state    the state that was used to evaluate the force
     * @param frame    the frame in which `point` is defined
     * @param point    a point in `frame` where `force` applies
     * @param force    the force vector, specified in the inertial (ground) frame
     */
    virtual void implConsumePointForce(
        const SimTK::State& state,
        const PhysicalFrame& frame,
        const SimTK::Vec3& point,
        const SimTK::Vec3& force)
    {}
};

}  // namespace OpenSim

#endif  // OPENSIM_FORCE_CONSUMER_H_
