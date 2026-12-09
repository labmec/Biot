#ifndef INITIALCONDITIONS_H
#define INITIALCONDITIONS_H

#include <functional>
#include "pzreal.h"
#include "pzvec.h"
#include <json.hpp>

/**
 * @brief Initial-condition functions read from the input file.
 *
 * A function w(x) fills one component of w (the others are zero). It has the same signature as
 * TPZDynamicHybridElasticity2D::ProjectionFunction, so it can be projected by either path.
 *
 * Input (one entry of the "InitialConditions" block, e.g. "Displacement" or "Velocity"):
 *   { "Type" : "Zero" }
 *   { "Type" : "Constant", "Value" : c }                     // c: number (into Component) or array (one value per component)
 *   { "Type" : "SineMode", "Amplitude" : A, "Mode" : m, "Length" : L }  // A sin((2m-1) pi x / (2L)), fixed-free bar mode
 *   { "Type" : "Sine",     "Amplitude" : A, "Wavenumber" : k, "Phase" : phi }  // A sin(k x + phi)
 *   { "Type" : "Gaussian", "Amplitude" : A, "Center" : x0, "Width" : s }       // A exp(-(x - x0)^2 / (2 s^2))
 * Optional for all types except an array "Value": "Component" (0 = x, 1 = y, ...; default 0).
 * Defaults: "Mode" = 1, "Phase" = 0, "Length" = defaultLength (the caller passes the bar length).
 * The functions depend on the x coordinate only.
 * Invalid input (unknown type, missing or invalid parameter) calls DebugStop().
 */
namespace InitialConditions {

    using InitialFunction = std::function<void(const TPZVec<REAL> &x, TPZVec<STATE> &w)>;

    /**
     * @brief Quantity that a projected function represents. It sets the Dirichlet value of the projection:
     * the prescribed displacement u_D(0) for EDisplacement, 0 for EVelocity (constant Dirichlet values only).
     */
    enum class ProjectionTarget {EDisplacement, EVelocity};

    /**
     * @brief Builds the function described by spec.
     * @param spec           JSON object of one initial condition
     * @param dim            number of components of the unknown (1 for the bar, 2 for 2D elasticity)
     * @param defaultLength  length used by "SineMode" when "Length" is not given (<= 0: no default)
     */
    InitialFunction MakeInitialFunction(const nlohmann::json &spec, int dim, REAL defaultLength = -1.);

}

#endif
