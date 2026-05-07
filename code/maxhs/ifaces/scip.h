/***********[scip.h]
Copyright (c) 2012-2013 Jessica Davies, Fahiem Bacchus

Permission is hereby granted, free of charge, to any person obtaining a
copy of this software and associated documentation files (the
"Software"), to deal in the Software without restriction, including
without limitation the rights to use, copy, modify, merge, publish,
distribute, sublicense, and/or sell copies of the Software, and to
permit persons to whom the Software is furnished to do so, subject to
the following conditions:

The above copyright notice and this permission notice shall be included
in all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE
LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION
WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

***********/

#ifndef SCIP_H
#define SCIP_H

#include "../ifaces/optimizer.h"

#include <scip/scip.h>
#include <scip/scipdefplugins.h>
#include <utility>
#include <vector>
#include <unordered_map> // For ex2in

#ifdef GLUCOSE
#include "../glucose/core/SolverTypes.h"
#include "../glucose/utils/System.h"
#else
#include "../minisat/core/SolverTypes.h"
#include "../minisat/utils/System.h"
#endif

#include "../core/bvars.h"
#include "../core/maxsolvertypes.h"
#include "../core/summanager.h"
#include "../core/wcnf.h"

#ifdef GLUCOSE
namespace Minisat = Glucose;
#endif

using Minisat::var_Undef;
using std::vector;

namespace MaxHS_Iface {

struct SCIPConsFlags {
  bool initial = true;
  bool separate = true;
  // bool separate = false;
  bool enforce = true;
  bool check = true;
  bool propagate = false;
  // bool propagate = true;
  bool local = false;
  bool modifiable = false;
  bool dynamic = false;
  bool removable = false;
  bool stickingatnode = false;
};

class Scip : public Optimizer {
 public:
  Scip(Bvars& b, SumManager* s, vector<lbool>& ubModelSofts,
        vector<lbool>& ubModel, bool integerWts,
        Optimizer_solver_type solver_type = Optimizer_solver_type::with_lp);
  ~Scip() override;

  SCIPConsFlags cons_flags;

  std::pair<WeightEstimate, Optimizer_soln_status> solveBudget(
      vector<Lit>& solution, uint64_t UB, double timeLimit,
      Optimizer_callback_type callback_type) override {
    // Find best solution within time and call back limits.  return
    // <wt, Optimizer_soln_status> a pair, where wt is the objective cost
    // of the best solution found (if one was found) and
    // Optimizer_soln_status is set appropriately. If a solution was
    // returned (Optimizer_soln_status = optimal or feasible) in solution
    // return a setting of all bvars in best solution. If the bvar is
    // not mentioned in the scip problem, return the literal that has
    // zero weight in the solution. Also return the setting of all
    // ordinary variables that have been added to scip.
    auto stime = cpuTime();
    prevTotalTime = totalTime;

    auto val = solve_(solution, UB, timeLimit, callback_type);
    totalTime += cpuTime() - stime;
    numSolves++;
    return val;
  }

  std::pair<WeightEstimate, Optimizer_soln_status> solve(
      vector<Lit>& solution, uint64_t UB,
      Optimizer_callback_type callback_type) override {
    double timeLimit{-1.0};
    auto ret = solveBudget(solution, UB, timeLimit, callback_type);
    return ret;
  }

  // try to populate scip solutions using a time limit...don't return
  // them return the number of solutions.
  int populate(double timeLimit, double gap) override;
  int populate(double gap) override { return populate(-1, gap); }
  void getPopulatedSolution(int, vector<Lit>&) override;

  // solve the lp relaxation...return objective value of LP relaxation
  // vector of solution weights and reduced costs indexed by soft clause index
  // e.g., solution[i] = weight of blit of i-th soft clause.
  WeightEstimate solve_lp_relaxation(vector<double>& solution,
                             vector<double>& reduced_costs,
                             vector<Var>& scip_vars) override {
    auto startTime = cpuTime();
    auto val = solve_lp_relaxation_(solution, reduced_costs, scip_vars);
    totalLPTime += cpuTime() - startTime;
    numLPSolves++;
    return val;
  }

  bool is_valid() override { return solver_valid; }
  bool filter_by_units(vector<Lit>& theCon) override;
  void add_clausal_constraint(vector<Lit>& con) override;
  void add_processed_clause(const vector<Lit>& theCon) override;

  bool add_mutex_constraint(const SC_mx& mx) override;
  bool add_sum_constraint(vector<Lit>&, int64_t) override;
  bool var_in_optimizer(Var v) override { return ex2in(v) != var_Undef; }
  bool lit_in_optimizer(Lit l) override { return var_in_optimizer(var(l)); }

  // stats
  int nCnstr() override { return numConstraints; }
  uint64_t totalCnstrSize() override { return totalConstraintSize; }
  int nNonCores() override { return numNonCoreConstraints; }
  uint64_t totalNonCore() override { return totalNonCoreSize; }

  double solveTime() override { return totalTime - prevTotalTime; }
  double total_time() override { return totalTime; }

  double total_lp_time() override { return totalLPTime; }
  int nSolves() override { return numSolves; }
  int nLPSolves() override { return numLPSolves; }

  // public for call back access --- friend should work?
  void processError(int status, bool terminal, const char* msg) override;

 protected:
  Bvars& bvars;
  SumManager* summations;

  vector<lbool>& ubModelSofts;
  vector<lbool>& ubModel;
  
  // the environment in scip is incupsulated in the scip object
  bool init_env();

  SCIP* mip = nullptr;
  // use this lp to do lp-relaxation and trial hardening
  SCIP* linp = nullptr;
  bool solver_valid{true};
  bool intWts;
  double LB{};
  double absGap;

  long double largestWeight{0.0};
  long double secondlargestWeight{0.0};
  long double thirdlargestWeight{0.0};
  long double fourthlargestWeight{0.0};
  long double fifthlargestWeight{0.0};
  int largestVarIndex{0};
  int secondlargestVarIndex{0};
  int thirdlargestVarIndex{0};
  int fourthlargestVarIndex{0};
  int fifthlargestVarIndex{0};

  vector<SCIP_VAR*> variablesMIP;
  vector<SCIP_VAR*> variablesLINP;
  vector<SCIP_CONS*> constraints;

  void add_sum_unit(Lit tout);
  void add_sum_output_defn(Lit lt);
  void add_sum_output_constraint(Lit lt);
  // bool add_sum_atmost(Lit lt);

  // forced units (in external ordering)
  vector<lbool> exUnits;
  void setExUnits(Lit l);
  lbool getExUnits(Lit l);

  // main processing code
  void addNewVar(Var ex);
  std::pair<WeightEstimate, Optimizer_soln_status> getSolution(vector<Lit>& solution,
                                                   bool optimal);

  std::pair<WeightEstimate, Optimizer_soln_status> solve_(
      vector<Lit>& solution, double UB, double timeLimit,
      Optimizer_callback_type callback_type);

  WeightEstimate solve_lp_relaxation_(vector<double>& solution,
                              vector<double>& reduced_costs,
                              vector<Var>& scip_vars);

  // void useBestModelStart(CPXLPptr);
  void useBestModelStart(SCIP* lp);


  // Stats
  int numSolves{};
  double totalTime{}, prevTotalTime{};
  int numLPSolves{};
  double totalLPTime{};

  int numConstraints{}, numNonCoreConstraints{};
  uint64_t totalConstraintSize{0}, totalNonCoreSize{0};

  // mapping between external and internal variables
  vector<SCIP_VAR*> variableMap; // internal to external mapping
  std::unordered_map<SCIP_VAR*, int> reverseVariableMap; // external to internal mapping

  // external to internal mapping function
  // SCIP_VAR* scipex2in(Var externalVarIndex) const {
  //     if (externalVarIndex < 0 || externalVarIndex >= variableMap.size()) {
  //         std::cout << "c ERROR: External variable index " << externalVarIndex << " is out of range." << std::endl;
  //         return nullptr; // Handle out-of-range index
  //     }
  //     return variableMap[externalVarIndex];
  // }

  // SCIP_VAR* scipex2in(Lit lt) const { return scipex2in(var(lt)); }

  // internal to external mapping function
  int scipin2ex(SCIP_VAR* internalVar) {
      auto it = reverseVariableMap.find(internalVar);
      if (it == reverseVariableMap.end()) {
          std::cout << "c ERROR: Internal variable not found in reverse mapping." << std::endl;
          return var_Undef; // Variable not found
      }
      return it->second;
  }


  // External to Internal Mapping
  vector<Var> in2ex_map;
  vector<int> ex2in_map;


  void ensure_mapping(Var ex);
  void ensure_mapping(const Lit lt) { ensure_mapping(var(lt)); }

  Var in2ex(int v) const {
    if (v >= (int)in2ex_map.size())
      return var_Undef;
    else
      return in2ex_map[v];
  }

  // In most applications every internal variable of the Scip Solver
  // is associated with an external literal on creation.
  // So this array function is safe...i.e., won't add var_Undef to output
  // vector. An array version of ex2in is typically not safe in this way.
  // so is not provided.
  void in2ex(const vector<int>& from, vector<Var>& to) const {
    to.clear();
    for (int i : from) to.push_back(in2ex(i));
  }

  int ex2in(Var v) const {
    if (v >= static_cast<int>(ex2in_map.size()))
      return var_Undef;
    else
      return ex2in_map[v];
  }

  int ex2in(Lit lt) const { return ex2in(var(lt)); }
};
}  // namespace MaxHS_Iface
#endif
