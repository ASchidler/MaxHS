/***********[cadicalSatSolver.cc]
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

/* Interface to minisat.
 */

#include <algorithm>
#include <ostream>
#include <vector>

#include "../cadical/src/cadical.hpp"
#include "../ifaces/cadicalsatsolver.h"
#include "../utils/clause_utils.h"
#include "../utils/io.h"
#include "../utils/params.h"

using namespace MaxHS_Iface;
using sat_solver = CaDiCaL::Solver;
using Minisat::mkLit;
using Minisat::var;

/*************************************************/
// Private
int cadicalSolver::get_and_declare_new_fresh_var () {
  int solver_fresh = vars () + 1;
  if (solver_fresh >= max_declared_var) {
    max_declared_var = solver_fresh;
    return solver_fresh;
  }
  return max_declared_var++;
}
int cadicalSolver::var2cadi(const Var v) const {
  return v+1;
  /*
  if ((size_t)v < var_mapping.size ()) {
    if (var_mapping[v] == -1) {
      var_mapping[v] = get_and_declare_new_fresh_var ();
    }
    return var_mapping[v];
  }
  var_mapping.resize (v, -1);
  
  var_mapping[v] = get_and_declare_new_fresh_var ();
  return var_mapping[v];*/
}
int cadicalSolver::lit2cadi(const Lit l) const {
  int v = var(l) + 1;
  return sign(l) ? -v : v;
}

Var cadicalSolver::cadi2var(const int c) const { return abs(c) - 1; }
Lit cadicalSolver::cadi2lit(const int c) const {
  int v = cadi2var(c);
  return c < 0 ? mkLit(v, true) : mkLit(v);
}

void cadicalSolver::mark_var_in_solver(const Var v) {
  if (static_cast<size_t>(v) >= v_in_s.size()) {
    v_in_s.resize(v + 1, 0);
    var_fixed_vals.resize(v + 1, l_Undef);
  }
  v_in_s[v] = 1;
}

/*************************************************/
// Solver interface routines

lbool cadicalSolver::solve_(const vector<Lit>& assumps, vector<Lit>& conflict,
                            int64_t confBudget, int64_t propagationBudget) {
  // cout << "cadicalSolver confBudget = " << confBudget << " propagationBudget
  // "
  //      << propagationBudget << "\n";
  // reset_assumptions();
  conflict.clear();
  for (auto l : assumps) {
    // if lit not in solver then it can't impose any restriction when assumed
    mark_lit_in_solver(l);
    sat_solver::assume(lit2cadi(l));
  }
  auto lim_res = limit("conflicts", confBudget);
  assert(lim_res);
  lim_res = limit("propagations", propagationBudget);
  assert(lim_res);
  int res = sat_solver::solve();
  if (res == 0) return l_Undef;
  if (res == 10) return l_True;

  for (auto l : assumps)
    // find all lits in conflict (they are all negated assumptions)
    if (lit_in_solver(l) && in_conflict(~l)) conflict.push_back(~l);
  return l_False;
}

class Time_terminator : public CaDiCaL::Terminator {
 public:
  Time_terminator(double st) : stop_time{st} {}
  ~Time_terminator() = default;
  bool terminate() {
    if (cpuTime() >= stop_time) {
      return true;
    } else {
      return false;
    }
  }
  double stop_time;
};

lbool cadicalSolver::solve_(const vector<Lit>& assumps, vector<Lit>& conflict,
                            double timeLimit) {
  // cout << "cadicalSolver confBudget = " << confBudget << " propagationBudget
  // "
  //      << propagationBudget << "\n";
  // reset_assumptions();
  log(2, "called cadicalsolve time budget = ", time_fmt(timeLimit), '\n');

  conflict.clear();
  for (auto l : assumps) {
    // if lit not in solver then it can't impose any restriction when assumed
    mark_lit_in_solver(l);
    sat_solver::assume(lit2cadi(l));
  }
  limit("conflicts", -1);
  limit("propagations", -1);
  auto time_term{Time_terminator(cpuTime() + timeLimit)};
  connect_terminator(&time_term);
  int res = sat_solver::solve();
  disconnect_terminator();

  log(2, "finished cadicalsolve res = ", res, "\n");

  if (res == 0) return l_Undef;
  if (res == 10) return l_True;

  for (auto l : assumps)
    // find all lits in conflict (they are all negated assumptions)
    if (lit_in_solver(l) && in_conflict(~l)) conflict.push_back(~l);
  return l_False;
}

bool cadicalSolver::in_conflict(Lit l) {
  // l is in the conflict if ~l is a failed assumption
  return (sat_solver::failed(lit2cadi(~l)));
}

lbool cadicalSolver::simplify(int rounds) {
  int res = sat_solver::simplify(rounds);
  if (res == 10) return l_True;
  if (res == 20)
    return l_False;
  else
    return l_Undef;
}

lbool cadicalSolver::no_elim_simplify() {
  sat_solver::set ("elim", false);
  sat_solver::set ("fastelim", false);
  lbool res = simplify (3);
  sat_solver::set ("elim", true);
  sat_solver::set ("fastelim", true);
  return res;
}

bool cadicalSolver::findImplications(const vector<Lit>& assumps,
                                     vector<Lit>& imps) {
  vector<int> iassumps, iimps;
  for (auto lit : assumps) {
    if (lit_in_solver(lit)) sat_solver::assume (lit2cadi(lit));
  }
  auto res = sat_solver::propagate ();
  if (res)
    return res;
  sat_solver::implied (iimps);
  imps.clear();
  for (auto ilit : iimps) imps.push_back(cadi2lit(ilit));
  // else
  // cout << "findImplications bad result " << assumps << " res " << res <<
  // '\n';
  return res;
}

bool cadicalSolver::unit_propagate() {
  Solver::reset_assumptions();
  // TODO: Backtrack here could yield more units.
  auto res = sat_solver::propagate ();
  return res;
}

void cadicalSolver::addClause(const vector<Lit>& lts) {
  for (auto lt : lts) {
    mark_lit_in_solver(lt);
    add(lit2cadi(lt));
  }
  add(0);
}

void cadicalSolver::setPolarity(lbool pol, Var v) {
  // cout << "setPolarity(" << v << "," << pol << ")\n";
  if (!var_in_solver(v)) return;
  int cvar = var2cadi(v);
  if (pol == l_Undef)
    sat_solver::unphase(cvar);
  else
    sat_solver::phase(pol == l_False ? -cvar : cvar);
  // cout << "cadi = " << var2cadi(v)
  //      << " cadilit = " << lit2cadi(mkLit(v, pol == l_True ? true : false))
  //      << "\n";
}

lbool cadicalSolver::modelValue(Lit p) const {
  if (!lit_in_solver(p) || status() != 10) return l_Undef;
  int res = val(lit2cadi(p));
  assert (res);
  return res == lit2cadi (p) ? l_True : l_False;
}

lbool cadicalSolver::modelValue(Var x) const {
  if (!var_in_solver(x) || status() != 10) return l_Undef;
  int res = val(var2cadi(x));
  assert (res);
  return res == var2cadi (x) ? l_True : l_False;
}

lbool cadicalSolver::fixedValue(const Var x) const {
  if (!var_in_solver(x)) return l_Undef;
  int res = sat_solver::fixed(var2cadi(x));
  return !res ? l_Undef : (res > 0 ? l_True : l_False);
}

lbool cadicalSolver::fixedValue(const Lit p) const {
  if (!lit_in_solver(p)) return l_Undef;
  int res = sat_solver::fixed(lit2cadi(p));
  return !res ? l_Undef : (res > 0 ? l_True : l_False);
}

Lit cadicalSolver::eqLit(Lit p) {
  if (!lit_in_solver(p)) return p;
  return cadi2lit(eqLit(lit2cadi(p)));
}

// wrap interface level FnOnClause class in cadical specific clause
// iterators

class cadical_ClauseIterator : public CaDiCaL::ClauseIterator {
 public:
  cadical_ClauseIterator(FnOnClause& f, const cadicalSolver &s) : fn{f}, solver{s} {}
  bool clause(const std::vector<int>& icls) {
    cls.clear();
    for (auto ilt : icls) cls.push_back(solver.cadi2lit(ilt));
    return fn.on_clause(cls);
  }

 private:
  FnOnClause& fn;
  vector<Lit> cls;
  const cadicalSolver &solver;
};

class cadical_EX_ClauseIterator : public CaDiCaL::WitnessIterator {
  // the extension clauses are not always reduced by units and
  // equalities, if, e.g., these clauses were added to the extension
  // stack before a unit was discovered. So the returned clauses might
  // need to be post-processed

 public:
  cadical_EX_ClauseIterator(FnOnClause& f, const cadicalSolver &s) : fn{f}, solver {s} {}

  bool witness(const std::vector<int>& icls,
               [[maybe_unused]] const std::vector<int>& witness, int64_t id = 0) {
    cls.clear();
    for (auto ilt : icls) cls.push_back(solver.cadi2lit(ilt));
    return fn.on_clause(cls);
  }

 private:
  FnOnClause& fn;
  vector<Lit> cls;
  const cadicalSolver &solver;
};

bool cadicalSolver::reduce_clause_by_eqs_and_fixed_values(vector<Lit>& cls) {
  // clauses on extension stack have not necessarily been reduced by
  // units nor by equality substitutions. Do those steps on the clause
  // return false if clause is satisfied (no longer have a clause)
  // else return true (clause returned might be empty)
  size_t j{0}, i{0};
  for (; i < cls.size(); ++i) {
    auto eq = eqLit(cls[i]);
    auto tval = fixedValue(eq);

    if (tval == l_True) {
      cls.clear();
      return false;
    } else if (tval == l_Undef) {
      cls[j++] = eq;
    }
  }
  cls.resize(j);
  return true;
}

std::pair<MaxHS::Packed_vecs<Lit>, vector<Lit>>
cadicalSolver::get_all_clauses() {
  MaxHS::Packed_vecs<Lit> all_cls;
  vector<Lit> units;
  vector<Lit> new_cls;
  auto ex_clauses_fn = [&](vector<Lit>& cls) {
    if (reduce_clause_by_eqs_and_fixed_values(cls) &&
        MaxHS::rm_dups_and_check_tautology(cls)) {
      if (cls.size() == 1)
        units.push_back(cls[0]);
      else
        all_cls.addVec(cls);
    }
    return true;
  };
  FnTraverse collect_ex{ex_clauses_fn};
  log(1, "c getting all clauses from sat solver\n");
  traverse_extension_clauses(collect_ex);
  struct {
    size_t ncls, nunits;
  } before, after;
  before = {all_cls.size(), units.size()};
  log(1, "c obtained ", before.ncls, " clauses and ", before.nunits,
      " units from extension stack\n");
  auto in_clauses_fn = [&](vector<Lit>& cls) {
    // internal clauses are already equality and fixedvalue reduced by cadical
    if (cls.size() == 1)
      units.push_back(cls[0]);
    else
      all_cls.addVec(cls);
    return true;
  };
  FnTraverse collect_in{in_clauses_fn};
  traverse_solver_clauses(collect_in);
  after = {all_cls.size(), units.size()};
  log(1, "c obtained ", after.ncls - before.ncls, " clauses and ",
      after.nunits - before.nunits, " units from internal clauses\n");
  log(1, "c obtains ", after.ncls, " clauses and ", after.nunits,
      " units from sat solver\n");

  return {all_cls, units};
}

bool cadicalSolver::traverse_solver_clauses(FnOnClause& fn) const {
  cadical_ClauseIterator ci(fn, *this);
  return traverse_clauses(ci);
}

bool cadicalSolver::traverse_extension_clauses(FnOnClause& fn) const {
  cadical_EX_ClauseIterator ci(fn, *this);
  return traverse_witnesses_forward(ci);
}

// This can be called whenever the sat solver could fix more
// variables, e.g., after solve.

void cadicalSolver::updateFixed() {
  if (notified_units.empty()) {
    // nothing new was fixed in solver since last call.
    return;
  }
  for (Lit fixedLit : notified_units) {
    if (var_fixed_vals[var(fixedLit)] == l_Undef) {
      fixed_lits.push_back(fixedLit);
      var_fixed_vals[var(fixedLit)] = sign(fixedLit) ? l_False : l_True;
    }
  }

  if (params.verbosity > 2 && !notified_units.empty ())
    cout << "c cadical found " << notified_units.size ()
         << " forced lits\n";
  notified_units.clear ();

  // auto prev1_fixed{fixed_lits.size()};

  // Units_in_witnesses uw{this};
  // sat_solver::traverse_witnesses_backward(uw);

  // if (params.verbosity > 2 && prev1_fixed < fixed_lits.size())
  //   cout << "c cadical extension stack yielded " << fixed_lits.size() -
  //   prev1_fixed
  //        << " additional forced lits\n"
  //        << "fixed_lits.size() = " << fixed_lits.size() << '\n';
}

vector<Lit> cadicalSolver::getForced(int index) {
  updateFixed();
  return vector<Lit>(fixed_lits.begin() + index, fixed_lits.end());
}

void cadicalSolver::ensure_eq_map_large_enough (int lit) {
  if (lit < 0)
    lit = -lit;
  const size_t old_size = eq_map.size ();
  size_t new_size = old_size;
  if (new_size > (size_t)lit)
    return;
  while ((size_t)lit >= new_size)
    new_size *= 2;
  assert (new_size > (size_t)lit);
  eq_map.resize (new_size);
  for (size_t k = old_size; k < new_size; ++k)
    eq_map[k] = k;
}

void cadicalSolver::notify_equivalence (int litA, int litB) {
  ensure_eq_map_large_enough (litA);
  ensure_eq_map_large_enough (litB);

  if (params.verbosity > 2)
    cout << "c cadical found new equivalence " << litA << " = " << litB << "\n";
  if (std::abs (litA) < std::abs (litB))
    std::swap (litA, litB);
  
  if (litA < 0)
    litA = -litA, litB = -litB;
  assert ((size_t)std::abs(litA) < eq_map.size ());
  assert (litA > 0);
  eq_map[litA] = litB;

  if (params.verbosity > 2)
    cout << "c cadical found new equivalence " << litA << " = " << litB << "\n";
}

int cadicalSolver::eqLit (int l) {
  bool negated = (l < 0);
  int orig_l = l;
  if (l < 0)
    l = -l;
  int e = l;
  //bool show = (std::abs(l) == 30);
  while ((size_t)e < eq_map.size() && eq_map[e] != e) {
    //if (show) std::cout << "mapping " << orig_l << " to " << (negated ? -e : e) << "\n";
    e = eq_map[e];
    if (e < 0)
      negated = !negated, e = -e;
  }

  e = (negated ? -e : e);
  // compression
  if (e != l && e != -l) {
    // e_vlit(l) out of range ==> e == l, so this is safe
    assert (l > std::abs (e));
    assert (l != std::abs (e));
    if (orig_l < 0)
       eq_map[l] = -e;
    else
      eq_map[l] = e;
  }
  /*
  if (e != l) {
    std::cout << "translating " << orig_l << " to " << e << "\n";
  }*/
  return e;
}
