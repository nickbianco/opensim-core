"""CasADiModel through the Python bindings: its dynamics as a casadi.Function
(the casadi package, version 3.7.2 or later, is needed).

"""

import unittest

import opensim as osim

try:
    import casadi
except ImportError:
    casadi = None


@unittest.skipIf(casadi is None or not hasattr(osim, 'CasADiModel'),
                 'needs the casadi package and OpenSim built with CasADi')
class TestCasADiModel(unittest.TestCase):
    def test_sliding_mass_dynamics(self):
        model = osim.Model()
        body = osim.Body('body', 2.0, osim.Vec3(0), osim.Inertia(0))
        model.addComponent(body)
        joint = osim.SliderJoint('slider', model.getGround(), body)
        coord = joint.updCoordinate(osim.SliderJoint.Coord_TranslationX)
        coord.setName('position')
        model.addComponent(joint)
        actu = osim.CoordinateActuator()
        actu.setCoordinate(coord)
        actu.setName('actuator')
        actu.setOptimalForce(1)
        model.addComponent(actu)
        model.finalizeConnections()
        model.initSystem()

        cm = osim.CasADiModel(model)
        self.assertEqual(cm.getNQ(), 1)
        self.assertEqual(cm.getNumControls(), 1)
        self.assertEqual(cm.getCoordinateNames()[0], '/slider/position/value')
        self.assertEqual(cm.getControlNames()[0], '/actuator')

        f = cm.createDynamicsFunction()
        self.assertIsInstance(f, casadi.Function)
        # xdot = [u; force / mass], with gravity along -y.
        xdot = f(casadi.DM([0.3, 1.5]), casadi.DM([10]))
        self.assertAlmostEqual(float(xdot[0]), 1.5, places=12)
        self.assertAlmostEqual(float(xdot[1]), 5.0, places=12)
        # Symbolic inputs and derivatives.
        x = casadi.SX.sym('x', 2)
        e = casadi.SX.sym('e')
        J = casadi.Function('J', [x, e],
                            [casadi.jacobian(f(x, e), casadi.vertcat(x, e))])
        self.assertAlmostEqual(float(J(casadi.DM([0, 0]), 0)[1, 2]), 0.5,
                               places=12)

        # The actuator's contribution: its force on the slider's mobility.
        g = cm.createForceContributionFunction(actu)
        bodyForces, mobilityForces = g(casadi.DM([0.3, 1.5]), casadi.DM([10]))
        self.assertEqual(bodyForces.shape, (6, 2))
        self.assertAlmostEqual(float(mobilityForces[0]), 10.0, places=12)


if __name__ == '__main__':
    unittest.main()
