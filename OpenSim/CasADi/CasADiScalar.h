#ifndef OPENSIM_CASADI_SCALAR_H_
#define OPENSIM_CASADI_SCALAR_H_
/* -------------------------------------------------------------------------- *
 *                        OpenSim:  CasADiScalar.h                            *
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

/** @file
Support for using CasADi's symbolic scalar type casadi::SX as
the element type of SimTK small matrix and mechanics types (Vec, Mat, SymMat,
Row, Rotation_, Transform_, SpatialVec, etc.), and with Simbody's
scalar-templatized multibody tree computations using a
State_<casadi::SX> (see SimTKcommon/internal/State_.h).

This uses the general mechanism in SimTKcommon/internal/RealScalarType.h.
Include this header (or CasADiModel.h, which includes it) \e before any
other SimTKcommon, Simbody, or OpenSim header in translation units that use
SimTK types with casadi::SX.

Semantics of value-dependent queries for symbolic values:
  - isNaN() and isInf() return false and isFinite() returns true for a
    symbolic (non-constant) expression; constant expressions are evaluated.
  - isNumericallyEqual() returns true only if the two expressions are
    constant and numerically equal, or structurally identical.
  - Branching on the value of a symbolic expression is not possible, and
    casadi::SX does not convert to bool, so code that compares values (e.g.
    `if (x > 0)`) will not compile with casadi::SX elements. **/

#include <casadi/casadi.hpp>

#include "SimTKcommon/Scalar.h"
#include "SimTKcommon/internal/RealScalarType.h"

#include <cmath>

namespace SimTK {

/// Returns true only if \a x is a constant NaN.
inline bool isNaN(const casadi::SX& x)
{   return x.is_constant() && std::isnan(static_cast<double>(x)); }
/// Returns true unless \a x is a constant NaN or Inf.
inline bool isFinite(const casadi::SX& x)
{   return !x.is_constant() || std::isfinite(static_cast<double>(x)); }
/// Returns true only if \a x is a constant +/-Inf.
inline bool isInf(const casadi::SX& x)
{   return x.is_constant() && std::isinf(static_cast<double>(x)); }

/// Returns true if \a a and \a b are structurally identical expressions, or
/// if both are constants that are numerically equal to within \a tol.
inline bool isNumericallyEqual(const casadi::SX& a, const casadi::SX& b,
                               double tol)
{
    if (a.is_constant() && b.is_constant())
        return isNumericallyEqual(static_cast<double>(a),
                                  static_cast<double>(b), tol);
    return casadi::SX::is_equal(a, b, 2);
}

} // namespace SimTK

SimTK_DEFINE_REAL_SCALAR_TRAITS(casadi::SX);

// The small matrix classes can only be included once the traits above are
// defined.
#include "SimTKcommon/SmallMatrix.h"

SimTK_DEFINE_REAL_SCALAR_MATRIX_OPERATORS(casadi::SX);

// Evaluating a (Real) SimTK::Function with casadi::SX arguments (for
// CoordinateCoupler constraints) embeds it in the expression as an external
// call (which needs CasADi 3.7 or later).

#include "SimTKcommon/internal/FunctionEvaluator.h"

#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

namespace SimTK {
namespace CasADiScalarDetail {

/* A casadi::Callback that evaluates a SimTK::Function, or one of its partial
derivatives, of a column vector of the Function's arguments. Its Jacobian is
made of the callbacks for the next partial derivatives, so CasADi can
differentiate it as many times as the Function provides derivatives; beyond
the Function's maximum derivative order, the derivatives are zero. */
class FunctionCallback : public casadi::Callback {
public:
    // The callback for f and these derivative components. Callbacks must
    // outlive the expressions that call them, so they are created once and
    // kept for the life of the program. The Function must outlive them, and
    // its address must not be reused for a different Function. (In this
    // class, Function is casadi::Function, the base class.)
    static const FunctionCallback& get(const SimTK::Function& f,
                                       const std::vector<int>& components) {
        static std::mutex mutex;
        static std::map<std::pair<const SimTK::Function*, std::vector<int>>,
                        std::unique_ptr<FunctionCallback>> callbacks;
        std::lock_guard<std::mutex> lock(mutex);
        std::unique_ptr<FunctionCallback>& callback = 
            callbacks[std::make_pair(&f, components)];
        if (!callback) callback.reset(new FunctionCallback(f, components));
        return *callback;
    }

    casadi_int get_n_in() override {return 1;}
    casadi_int get_n_out() override {return 1;}
    casadi::Sparsity get_sparsity_in(casadi_int) override
    {   return casadi::Sparsity::dense(f.getArgumentSize(), 1); }
    casadi::Sparsity get_sparsity_out(casadi_int) override
    {   return casadi::Sparsity::dense(1, 1); }

    std::vector<casadi::DM> eval(const std::vector<casadi::DM>& arg)
        const override {
        const std::vector<double> values = arg[0].nonzeros();
        Vector x((int)values.size());
        for (int i=0; i < x.size(); ++i) x[i] = values[i];
        return {casadi::DM(components.empty() 
                           ? f.calcValue(x) : f.calcDerivative(components, x))};
    }

    bool has_jacobian() const override {return true;}
    casadi::Function get_jacobian(const std::string& name,
                                  const std::vector<std::string>& inames,
                                  const std::vector<std::string>& onames,
                                  const casadi::Dict& opts) const override {
        const int n = f.getArgumentSize();
        const casadi::SX x = casadi::SX::sym("x", n);
        const casadi::SX out = casadi::SX::sym("out", 1, 1); // unused
        casadi::SX jacobian = casadi::SX::zeros(1, n);
        if ((int)components.size() < f.getMaxDerivativeOrder()) {
            std::vector<int> next = components;
            next.push_back(0);
            for (int i=0; i < n; ++i) {
                next.back() = i;
                jacobian(0, i) = get(f, next)(std::vector<casadi::SX>{x})[0];
            }
        }
        return casadi::Function(name, {x, out}, {jacobian}, inames, onames,
                                opts);
    }

private:
    FunctionCallback(const SimTK::Function& f, std::vector<int> components)
    :   f(f), components(std::move(components)) {
        std::string name = "SimTKFunction";
        for (int c : this->components) name += "_d" + std::to_string(c);
        construct(name, casadi::Dict());
    }

    const SimTK::Function&  f;
    std::vector<int> components;
};

} // namespace CasADiScalarDetail

/// Evaluates a (Real) SimTK::Function with casadi::SX arguments as an
/// external call (see SimTKcommon/internal/FunctionEvaluator.h).
template <> struct FunctionEvaluator<casadi::SX> {
    static casadi::SX calcValue(const Function& f,
                                const std::vector<casadi::SX>& x)
    {   return call(f, {}, x); }
    static casadi::SX calcDerivative(const Function& f,
                                     const std::vector<int>& derivComponents,
                                     const std::vector<casadi::SX>& x)
    {   return call(f, derivComponents, x); }
private:
    static casadi::SX call(const Function& f, const std::vector<int>& c,
                           const std::vector<casadi::SX>& x) {
        const auto& callback = CasADiScalarDetail::FunctionCallback::get(f, c);
        return callback(std::vector<casadi::SX>{casadi::SX::vertcat(x)})[0];
    }
};

} // namespace SimTK

#endif // OPENSIM_CASADI_SCALAR_H_
