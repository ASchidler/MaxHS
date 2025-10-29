


#include "maxhs/ifaces/optimizer.h"
#include "maxhs/utils/params.h"
#ifdef WITH_CPLEX
#include "maxhs/ifaces/cplex.h"
#endif
#ifdef WITH_SCIP
#include "maxhs/ifaces/scip.h"
#endif
#ifdef WITH_SCIP_EXACT
#include "maxhs/ifaces/scip_exact.h"
#endif


using namespace MaxHS_Iface;
using std::cout;
using std::endl;
using std::min;


namespace MaxHS_Iface {

Optimizer* optimizer_create(Bvars& b, SumManager* s, vector<lbool>& ubmodelsofts,
             vector<lbool>& ubmodel, bool integerWts,
             Optimizer_solver_type solver_type) {
    
#ifdef WITH_CPLEX
    if (params.optimizer == "cplex")
        return new Cplex(b, s, ubmodelsofts, ubmodel, integerWts, solver_type);
#endif
#ifdef WITH_SCIP
    if (params.optimizer == "scip")
        return new Scip(b, s, ubmodelsofts, ubmodel, integerWts, solver_type);
#endif
#ifdef WITH_SCIP_EXACT
    if (params.optimizer == "scip_exact")
        return new Scip_exact(b, s, ubmodelsofts, ubmodel, integerWts, true, solver_type);
#endif
std::cout << "c No optimizer backend available, cannot create optimizer." << std::endl;
return nullptr;
}

    

}  // namespace MaxHS_Iface