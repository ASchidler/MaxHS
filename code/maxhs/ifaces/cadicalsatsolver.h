/***********[cadicalSatSolver.h]
Copyright (c) 2012-2020 Fahiem Bacchus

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

/* Cadical interface
 */

#ifndef CADICALSATSOLVER_H
#define CADICALSATSOLVER_H

#include <utility>

#include "../ifaces/satsolver.h"
#include "../cadical/src/cadical.hpp"
#include "../cadical/src/tracer.hpp"
#include "../maxhs/ifaces/satsolver.h"

#ifdef GLUCOSE
#include "../glucose/core/SolverTypes.h"
#else
#include "../minisat/core/SolverTypes.h"
#endif
#ifdef GLUCOSE
namespace Minisat = Glucose;
#endif

using Minisat::lit_Undef;
using Minisat::mkLit;
using Minisat::var_Undef;
using Minisat::vec;

namespace MaxHS_Iface {

// Minisat Solver
class cadicalSolver : public SatSolver, protected CaDiCaL::Solver, protected CaDiCaL::Tracer, protected CaDiCaL::FixedAssignmentListener {
 public:
  cadicalSolver() {
    set ("factor", false);
    set ("verbose", 3);
    set("ilb", 0);
    set("ilbassumptions", 0);
    set("luckyassumptions", 0);
    connect_proof_tracer (this, false);
    connect_fixed_listener (this);
  }
  ~cadicalSolver() override {
    disconnect_proof_tracer (this);
    disconnect_fixed_listener ();
  }

  // TESTER FUNCTION
  const char* input_dimacs(const char* path, int& vars, int strict) override {
    return read_dimacs(path, vars, strict);
  }
  [[nodiscard]] bool theory_is_unsat() const override { return status() == 20; }
  bool in_conflict(Lit l) override;
  lbool simplify(int rounds) override;
  lbool no_elim_simplify() override;
  // return false if assumps are inconsistent (i.e., cause a conflict)
  bool findImplications(const vector<Lit>& assumps, vector<Lit>& unitImps) override;
  // backtrack the solver to level 0 and run unit prop (useful to obtain
  // Effects of propagation effects added unit clauses)
  bool unit_propagate() override;
  void addClause(const vector<Lit>& lts) override;
  void setPolarity(lbool pol, Var v) override;
  [[nodiscard]] lbool modelValue(Lit p) const override;
  [[nodiscard]] lbool modelValue(Var x) const override;
  // if you want to force an update of which literals are fixed
  // most routines call this automatically.
  void  updateFixed() override;

  [[nodiscard]] lbool fixedValue(Var x) const override;
  [[nodiscard]] lbool fixedValue(Lit x) const override;
  vector<Lit> getForced(int) override;

  // solver equalities
  Lit eqLit(Lit x) override;

  [[nodiscard]] int64_t getNPropagations() const override { return get_statistic_value ("propagations"); }
  [[nodiscard]] int64_t getNDecisions() const override { return get_statistic_value ("decisions"); }
  [[nodiscard]] int64_t getNConflicts() const override { return get_statistic_value ("conflicts"); }
  [[nodiscard]] int64_t getNEliminated() const override { return get_statistic_value ("eliminated"); }
  [[nodiscard]] int64_t getNSubstituted() const override { return get_statistic_value ("substituted"); }
  [[nodiscard]] int64_t get_internal_fixed () const { return get_statistic_value ("fixed"); }
  [[nodiscard]] int64_t getNFixed() const override { return static_cast<int64_t>(fixed_lits.size()); }
  [[nodiscard]] int64_t getNRedundant() const override { return get_statistic_value ("redundant"); }
  [[nodiscard]] int64_t getNIrredundant() const override { return get_statistic_value ("irredundant"); }

  // preprocessing freeze and or melt both polarities.
  void freezeLit(Lit l) override {
    freeze(lit2cadi(l));
    freeze(lit2cadi(~l));
  }
  void thawLit(Lit l) override {
    melt(lit2cadi(l));
    melt(lit2cadi(~l));
  }

  // get clauses of sat solver
  [[nodiscard]] size_t getNclauses() const override { return get_statistic_value ("clauses"); }
  bool reduce_clause_by_eqs_and_fixed_values(std::vector<Lit>&) override;
  std::pair<MaxHS::Packed_vecs<Lit>, std::vector<Lit>> get_all_clauses() override;

  bool traverse_solver_clauses(FnOnClause&) const override;
  bool traverse_extension_clauses(FnOnClause&) const override;

  // output
  void print_options() override { CaDiCaL::Solver::options(); }
  void print_resource_usage() override { CaDiCaL::Solver::resources(); }
  void print_statistics() override { CaDiCaL::Solver::statistics(); }
  bool set_option(const char* name, int val) override {
    return CaDiCaL::Solver::set(name, val);
  }
  int get_option(const char* name) override { return CaDiCaL::Solver::get(name); }

  [[nodiscard]] int lit2cadi(Lit) const;
  [[nodiscard]] Lit cadi2lit(int) const;
  [[nodiscard]] int var2cadi(Var) const;
  [[nodiscard]] Var cadi2var(int) const;

 protected:
  void notify_fixed_assignment (int lit) override {
    fixed_lits.push_back (cadi2lit (lit));
  }

  
  void notify_equivalence (int litA, int litB) override;
  
 private:
  friend class CaDiCaL::WitnessIterator;
  friend class Units_in_witnesses;

  lbool solve_(const vector<Lit>& assumps, vector<Lit>& conflict,
               int64_t confBudget, int64_t propagationBudget) override;
  lbool solve_(const vector<Lit>& assumps, vector<Lit>& conflict,
               double timeLimit) override;
  vector<int8_t> v_in_s{};
  [[nodiscard]] bool lit_in_solver(Lit l) const { return var_in_solver(var(l)); }
  [[nodiscard]] bool var_in_solver(Var v) const {
    return (static_cast<size_t>(v) < v_in_s.size() && v_in_s[v]);
  }
  void mark_var_in_solver(Var v);
  void mark_lit_in_solver(Lit l) { mark_var_in_solver(var(l)); }
  size_t n_ifixed{};
  vector<lbool> var_fixed_vals{};
  vector<Lit> fixed_lits{}, notified_units {};
  vector<int> eq_map{0,1,2};
  vector<int> var_mapping{};

  int max_declared_var = 0;

  int get_and_declare_new_fresh_var ();

  void ensure_eq_map_large_enough (int lit);
  int eqLit (int);
};

}  // namespace MaxHS_Iface

#endif
