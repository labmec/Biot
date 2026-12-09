#include "InitialConditions.h"
#include "pzerror.h"
#include "pzmanvector.h"
#include <cmath>
#include <string>

namespace {

    using nlohmann::json;

    [[noreturn]] void InputError(const std::string &msg){
        PZError << "InitialConditions: " << msg << "\n";
        DebugStop();
        throw std::bad_exception(); // not reached: DebugStop throws
    }

    // Required numeric parameter
    REAL Number(const json &spec, const char *key, const std::string &type){
        if(!spec.contains(key)) InputError("\"" + type + "\" needs the parameter \"" + key + "\"");
        if(!spec.at(key).is_number()) InputError("\"" + std::string(key) + "\" must be a number");
        return spec.at(key).get<REAL>();
    }

    // Optional numeric parameter
    REAL Number(const json &spec, const char *key, const std::string &type, REAL def){
        if(!spec.contains(key)) return def;
        return Number(spec, key, type);
    }

    int Component(const json &spec, int dim){
        int comp = 0;
        if(spec.contains("Component")){
            if(!spec.at("Component").is_number_integer()) InputError("\"Component\" must be an integer");
            comp = spec.at("Component").get<int>();
        }
        if(comp < 0 || comp >= dim) InputError("\"Component\" = " + std::to_string(comp) + " is outside [0, " + std::to_string(dim - 1) + "]");
        return comp;
    }

    // Wraps a scalar profile f(x) into a function that fills component comp
    InitialConditions::InitialFunction Scalar(int comp, std::function<STATE(REAL)> f){
        return [comp, f](const TPZVec<REAL> &x, TPZVec<STATE> &w){
            if(w.size() <= comp) DebugStop();
            w.Fill(0.);
            w[comp] = f(x[0]);
        };
    }
}

InitialConditions::InitialFunction InitialConditions::MakeInitialFunction(const json &spec, int dim, REAL defaultLength){

    if(dim < 1) DebugStop();
    if(!spec.is_object()) InputError("an initial condition must be a JSON object");
    if(!spec.contains("Type") || !spec.at("Type").is_string()) InputError("missing \"Type\" (string)");
    const std::string type = spec.at("Type").get<std::string>();
    const REAL pi = std::acos(-1.);

    if(type == "Zero"){
        return [](const TPZVec<REAL> &, TPZVec<STATE> &w){ w.Fill(0.); };
    }

    if(type == "Constant"){
        if(!spec.contains("Value")) InputError("\"Constant\" needs the parameter \"Value\"");
        const json &val = spec.at("Value");
        if(val.is_number()){
            const STATE c = val.get<STATE>();
            return Scalar(Component(spec, dim), [c](REAL){ return c; });
        }
        if(val.is_array()){
            if(spec.contains("Component")) InputError("\"Component\" cannot be used with an array \"Value\"");
            if((int)val.size() != dim) InputError("\"Value\" must have " + std::to_string(dim) + " entries");
            TPZManVector<STATE, 3> c(dim, 0.);
            for(int i = 0; i < dim; i++){
                if(!val[i].is_number()) InputError("\"Value\" entries must be numbers");
                c[i] = val[i].get<STATE>();
            }
            return [c, dim](const TPZVec<REAL> &, TPZVec<STATE> &w){
                if(w.size() < dim) DebugStop();
                w.Fill(0.);
                for(int i = 0; i < dim; i++) w[i] = c[i];
            };
        }
        InputError("\"Value\" must be a number or an array");
    }

    if(type == "SineMode"){
        const REAL A = Number(spec, "Amplitude", type);
        REAL m = Number(spec, "Mode", type, 1.);
        if(m < 1. || m != std::floor(m)) InputError("\"Mode\" must be an integer >= 1");
        const REAL L = spec.contains("Length") ? Number(spec, "Length", type) : defaultLength;
        if(!(L > 0.)) InputError("\"SineMode\" needs a positive \"Length\" (none given and no default available)");
        const REAL k = (2.*m - 1.) * pi / (2.*L);
        return Scalar(Component(spec, dim), [A, k](REAL x){ return A * std::sin(k * x); });
    }

    if(type == "Sine"){
        const REAL A = Number(spec, "Amplitude", type);
        const REAL k = Number(spec, "Wavenumber", type);
        const REAL phase = Number(spec, "Phase", type, 0.);
        return Scalar(Component(spec, dim), [A, k, phase](REAL x){ return A * std::sin(k * x + phase); });
    }

    if(type == "Gaussian"){
        const REAL A = Number(spec, "Amplitude", type);
        const REAL x0 = Number(spec, "Center", type);
        const REAL s = Number(spec, "Width", type);
        if(!(s > 0.)) InputError("\"Width\" must be positive");
        return Scalar(Component(spec, dim), [A, x0, s](REAL x){ return A * std::exp(-(x - x0)*(x - x0) / (2.*s*s)); });
    }

    InputError("unknown \"Type\" \"" + type + "\" (valid: Zero, Constant, SineMode, Sine, Gaussian)");
}
