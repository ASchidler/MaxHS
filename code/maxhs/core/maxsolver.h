/***********[maxsolver.h]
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

#ifndef MaxSolver_h
#define MaxSolver_h

#include <iostream>
#include <string>
#include <vector>

#ifdef GLUCOSE
#include "../glucose/core/SolverTypes.h"
#else
#include "../minisat/core/SolverTypes.h"
#endif

#include "../core/bvars.h"
#include "../core/maxsolvertypes.h"
#include "../ds/packed.h"

class Wcnf;
class Assumps;
class SumManager;

namespace MaxHS_Iface {
class Optimizer;
class SatSolver;
class Muser;
class GreedySolver;
}  // namespace MaxHS_Iface

namespace MaxHS {

// note that each Seed_type implies the previous, so Seed_type::all implies
// cores, non_cores mixed, and ordinary
  enum class Seed_type { none = 0, cores, non_cores, mixed, all, all_no_limit };

class MaxSolver {
 public:
  MaxSolver(Wcnf* f);
  ~MaxSolver();
  void solve();  // Solve the initialized Wcnf
  [[nodiscard]] uint64_t UB() const;
  [[nodiscard]] WeightEstimate LB() const { return lower_bnd; }
  [[nodiscard]] bool isSolved() const { return solved; }
  [[nodiscard]] bool isUnsat() const { return unsat; }
  const std::vector<lbool>& getBestModel() { return UBmodel; }
  [[nodiscard]] const Wcnf* getWcnf() const { return theWcnf; }

  // Not private but not for general users.
  // Used by interrupt trap
  void printStatsAndExit(int signum, int exitType);

  // Called by the SAT solver to tell whether or not a learnt clause
  // can be deleted
  [[nodiscard]] bool deleteLearntTest(const std::vector<Lit>& c) const;
  uint64_t updateUB();
  uint64_t updateUB_from_true_lits(vector<Lit>&);
  void updateLB(WeightEstimate wt) {
    if (wt != InvalidEstimate && wt > lower_bnd) {
      lower_bnd = wt;
    }
  }
  bool check_termination() const;

 protected:
  Wcnf* theWcnf;
  Bvars bvars;
  MaxHS_Iface::SatSolver* satsolver{};
  MaxHS_Iface::GreedySolver* greedysolver{};
  MaxHS_Iface::Muser* muser{};
  MaxHS_Iface::Optimizer* optimizer{};
  // MaxHS_Iface::Cplex* cplex{};
  SumManager* summations{};
  int top_freq{};

  // solvers
  bool solve_hitting_set();
  bool solve_lsu();
  bool solve_unwt_lsu();
  bool solve_wt_lsu();

  // BOUNDS
  uint64_t sat_wt{};  // wt of soft clauses known to be satisfiable.
  uint64_t forced_wt{};

  WeightEstimate lower_bnd{0, 0};  // lower bound on wt false soft clauses.
  long double absGap;  // Stop when (UB() - LB()) <= absGap (absGap will be zero for
                  // integer weights).
  bool check_termination(const std::string& location);
  uint64_t getForcedWt();  // wt of softs falsified by forced units
  uint64_t getSatClsWt();  // wt of satisfied softs in current model
  uint64_t getWtOfBvars(const std::vector<Lit>& blits);  // sum a vector of wts.
  std::vector<lbool> UBmodel;  // Holds the current best (upper bound) model
  std::vector<lbool>
      UBmodelSofts;  // Holds true/false for satisfied softs in the UB model.
  std::vector<lbool> tmpModelSofts;  // Temp vector for holding satisfied status
                                     // of softs in latest model.

  bool haveUBModel{false};
  bool have_new_UB_model{false};
  void setUBModel();

  // SAT solver interaction
  //  set up bvars
  void configBvar(Var, MaxHS_Iface::SatSolver*);

  // add clauses to sat solver
  void addHards(MaxHS_Iface::SatSolver*);
  void addSofts(MaxHS_Iface::SatSolver*);

  // b-var equivalent clauses for Fbeq (potentially removable).
  // removable b-vars implemented by adding extra control variable to all eq
  // clauses. If the eq clauses are specified as being removable one must assume
  // the literal returned by "activateSoftEqLit" during sat solving. rmSoftEqs
  // removes "removable" eqs.
  void addSoftEqs(MaxHS_Iface::SatSolver*, bool removable);
  Var eqCvar{};  // control variable for b-var equivalences.
  Lit eqCvarPos{Minisat::lit_Undef};  // Postive literal of eqCvar
  void rmSoftEqs(MaxHS_Iface::SatSolver* slv) {
    // assert eqCvar and thus remove all eq clauses after
    // a call to simplify. Can't add eq clauses again
    if (eqCvarPos != Minisat::lit_Undef) slv->addClause(eqCvarPos);
  }
  [[nodiscard]] Lit activateSoftEqLit() const {
    // return assumption that activates the soft equivalent clauses
    return mkLit(eqCvar, true);
  }

  // If not using Fbeq allow forcing negated b-vars after each sat call.
  void satSolverAddBvarsFromSofts();  // with Fb force negated b-vars when soft
                                      // is satisfied.
  void initSftSatisfied();  // for var --> satisfied softs map for forcing neg
                            // b-vars in Fb

  // Manage Optimizer and Greedy solver Clauses.
  std::vector<vector<Lit>> dsjnt_cores;
  std::vector<vector<Lit>> find_seeding_clauses(Seed_type seed_type);
  bool allClausesSeeded{false};

  std::vector<int> bLitOccur;
  Packed_vecs<Lit> optimizerClauses{};
  Packed_vecs<Lit> greedyClauses{};
  Packed_vecs<int>
      sftSatisfied{};  // map from ordinary var --> satisfied sft clauses

  int optimizerAddNewClauses();
  int greedyAddNewClauses();
  void optimizerAddCls(std::vector<Lit>&& cls);
  void store_optimizer_greedy_cls(const std::vector<Lit>& cls);

  // Transfer units between sub-solvers.
  int greedyAddNewForcedBvars();
  int optimizerAddNewForcedBvars();

  struct GetNewUnits {
    int not_seen{0};
    std::vector<Lit> forced;
    void update(MaxHS_Iface::SatSolver* slv) {
      forced = slv->getForced(not_seen);
      not_seen += static_cast<int>(forced.size());
    }
    std::vector<Lit>& new_units(MaxHS_Iface::SatSolver* slv) {
      update(slv);
      return forced;
    }
  };

  GetNewUnits greedyNU, satBvarNU, optimizerNU;

  // Statistics
  int amountConflictMin{};
  double globalStartTime{};

  // output routines
  void printErrorAndExit(const char* msg);
  void printSolution(const std::vector<lbool>& model);
  void printCurClause(const std::vector<Lit>& cls);
  void reportOptimizer(WeightEstimate optimizerLB, uint64_t solnWt);
  void reportSAT_min(lbool result, double iTime, size_t orig_size, int nMins,
                     double mTime, size_t final_size);
  void reportForced(const std::vector<Lit>& forced, uint64_t wt);
  void outputConflict(const std::vector<Lit>& conf);
  void optFound(const std::string& reason);
  void unsatFound();
  void checkModel(const std::string& location);
  void printNclausesInSatSolver(const std::string& msg);

  bool printStatsExecuted{false};

  // status flags
  bool solved{false};  // True when finished solving.
  bool unsat{false};   // Hards are UNSAT or no solution of cost < dimacs top

  // internal Subroutines
  void disjointPhase(double time_limit = params.noLimit);
  bool allClausesSeeded_maxsat();
  void seqOfSAT_maxsat();
  [[nodiscard]] std::vector<Lit> extract_costBoundinglits(const std::vector<Lit>& soln) const;
  [[nodiscard]] std::vector<Lit> extract_NonCoreBvars(const std::vector<Lit>& soln) const;
  [[nodiscard]] std::vector<Lit> extract_UnValued(const std::vector<Lit>& soln) const;
  [[nodiscard]] bool any_forced_false(const std::vector<Lit>& soln) const;
  [[nodiscard]] bool all_bvars(const std::vector<Lit>& soln) const;

  std::vector<Lit> abstractSolution(const std::vector<Lit>&);
  bool tryHarden_with_lp_soln(WeightEstimate lp_objval,
                              std::vector<double>& lp_redvals,
                              std::vector<Var>& optimizer_vars);
  int n_softs_forced_hard_not_in_optimizer{};
  int n_softs_forced_hard{};
  int n_softs_forced_false{};

  int n_ovars_forced_true{};
  int n_ovars_forced_false{};
  int n_touts_forced_true{};
  int n_touts_forced_false{};

  bool get_optimizer_conflicts(const std::vector<Lit>&, char type, double timeout,
                           int max_cores);
  bool get_greedy_conflicts(double timeout, int max_cores);
  bool get_populate_conflicts(double timeout, int max_cores, double gap);
  bool get_ub_conflicts(double timeout);
  int get_seq_of_conflicts(const std::vector<Lit>&, double first_core_cpu_lim,
                           double other_core_cpu_lim, double timeout,
                           int max_cores);
  bool assumps_are_blocked(const std::vector<Lit>&);

  // mutexes
  void processMutexes();
  const uint8_t inMxdvar = 2;
  const uint8_t inMxbvar = 1;
  std::vector<uint8_t> inMx;
  void setInMutex(Lit b, int type) {
    ensureInMx(b);
    inMx[bvars.toIndex(b)] = (uint8_t)type;
  }
  void ensureInMx(Lit b) {
    if (static_cast<size_t>(bvars.toIndex(b)) >= inMx.size())
      inMx.resize(bvars.toIndex(b) + 1, (uint8_t)0);
  }

  // Noncore stuff
  bool vec_isCore(const std::vector<Lit>& core);

  // Accumulate Cores
  std::vector<Lit> getAssumpUpdates(int sinceOptimizer, std::vector<Lit>& core);
  std::vector<Lit> greedySoln(bool need_soln);
  std::vector<Lit> fracOfCore(int nOptimizer, std::vector<Lit>& core);
  Lit maxOccurring(const std::vector<Lit>& core);
  void incrBLitOccurrences(const std::vector<Lit>& core);
  lbool satsolve_min(const Assumps& inAssumps, std::vector<Lit>& outConflict,
                     double sat_cpu_lim, double mus_cpu_lim);
  void minimize_muser(std::vector<Lit>& con, double mus_cpu_lim);
  double m_sum_reduced_frac{};
  double mtime{};
  int mcalls{};
  bool doMin{true};
  bool blit_true_warning{true};

  void check_mus(std::vector<Lit>& con);  // debugging

  // Functor to sort blits for assumptions, minimization, and
  // agumenting the hitting set during Karp.
  struct BLitOrderLt {
    // on function call (b1, b2) return true if b1 satisfies fewer
    // cores per unit weight, or if it satifies the same number of
    // cores per unit weight and its corresponding soft clause is
    // longer.  If b1 < b2 then relaxing b1's soft clause is not as
    // good as relaxing b2's soft clause for making the formula
    // satisfiable at lower cost.

    const std::vector<int>* const occurCount;  // How many cores
                                               // will blit relax.
    Bvars& bvars;  // reference to solver's bvar structure
    bool gt;       // true: > ordering; false < ordering

    BLitOrderLt(const std::vector<int>* const o, Bvars& b, bool g)
        : occurCount{o}, bvars(b), gt{g} {}

    bool operator()(Lit l1, Lit l2) const;
  };

  BLitOrderLt blit_lt;
  BLitOrderLt blit_gt;

  // data for tracking triggers for abstraction.
  struct AbsTracking {
    std::vector<WeightEstimate> deltas{};
    std::vector<WeightEstimate> gaps{};
    std::vector<int> n_constraints{};
    std::vector<bool> did_abstraction{};
  };

  AbsTracking track_abs_triggers{};
  [[nodiscard]] bool do_abstraction() const;
  [[nodiscard]] bool iteration_is_bad(const WeightEstimate &desired_delta, const WeightEstimate& delta,const  WeightEstimate& gap) const;

};  // namespace MaxHS

}  // namespace MaxHS

#endif
