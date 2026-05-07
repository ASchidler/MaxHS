/***********[cplex.cc]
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

#include <algorithm>
#include <cmath>
#include <cstring>
#include <iostream>
#include <string>
#include <utility>

#ifdef GLUCOSE
#include "../glucose/utils/System.h"
#else
#include "../minisat/utils/System.h"
#endif

#include "../ifaces/cplex.h"
#include "../utils/io.h"
#include "../utils/params.h"

//#include <stdexcept>

using namespace MaxHS_Iface;
using std::cout;
using std::endl;
using std::min;

CPXENVptr Cplex::env{nullptr};

bool Cplex::init_env() {
  int status;
  env = CPXXopenCPLEX(&status);
  if (!env) {
    processError(status, true, "Could not open CPLEX environment");
    return false;
  }
  cout << "c Using IBM CPLEX version " << CPXXversion(env)
       << " under IBM's Academic Initiative licencing program\n";
  if (params.optimizer_output &&
      ((status = CPXXsetintparam(env, CPX_PARAM_SCRIND, CPX_ON))))
    cout << "c WARNING. failure to turn on CPLEX screen indicator, error "
         << status << "\n";
  if ((status = CPXXsetdblparam(env, CPX_PARAM_EPAGAP, absGap)))
    processError(status, false, "Could not set CPLEX absolute gap");
  if ((status = CPXXsetdblparam(env, CPX_PARAM_EPGAP, 0.0)))
    processError(status, false, "Could not set CPLEX relative gap");
  if ((status = CPXXsetintparam(env, CPX_PARAM_CLOCKTYPE, 1)))
    processError(status, false, "Could not set CPLEX CLOCKTYPE");
  if ((status = CPXXsetintparam(env, CPX_PARAM_THREADS, params.optimizer_threads)))
    processError(status, false, "Could not set CPLEX global threads");
  if ((status = CPXXsetintparam(env, CPX_PARAM_DATACHECK, params.optimizer_data_chk)))
    processError(status, false, "Could not set CPLEX Data Check");
  if ((status = CPXXsetintparam(env, CPX_PARAM_MIPEMPHASIS,
                                CPX_MIPEMPHASIS_OPTIMALITY)))
    processError(status, false, "Could not set CPLEX Optimality Emphasis");
  if ((status =
       CPXXsetintparam(env, CPX_PARAM_POPULATELIM, params.optimizer_pop_nsoln)))
    processError(status, false, "Could not set CPLEX Population limit");
  if ((status = CPXXsetintparam(env, CPX_PARAM_SOLNPOOLCAPACITY,
                                params.optimizer_pop_nsoln)))
    processError(status, false, "Could not set CPLEX Solution Pool limit");
  if ((status = CPXXsetintparam(env, CPX_PARAM_SOLNPOOLINTENSITY, 2)))
    processError(status, false, "Could not set CPLEX Solution Pool limit");
  if (params.optimizer_tune) {
    cout << "c Using cplex tune parameters\n";
    if ((status = CPXXsetintparam(env, CPX_PARAM_MIPEMPHASIS,
                                  CPX_MIPEMPHASIS_BALANCED)))
      processError(status, false, "Could not set CPLEX Optimality Emphasis");
    if ((status = CPXXsetintparam(env, CPX_PARAM_HEURFREQ, -1)))
      processError(status, false, "Could not set CPLEX heuristic frequency");
    if ((status = CPXXsetintparam(env, CPX_PARAM_MIRCUTS, 1)))
      processError(status, false, "Could not set CPLEX mir cuts");
    if ((status = CPXXsetintparam(env, CPX_PARAM_FLOWCOVERS, 1)))
      processError(status, false, "Could not set CPLEX mir cuts");
    if ((status = CPXXsetdblparam(env, CPX_PARAM_BTTOL, 0.75)))
      processError(status, false, "Could not set CPLEX backtrack tolerance");
    if ((status = CPXXsetdblparam(env, CPX_PARAM_SOLNPOOLGAP, 0.0)))
      processError(status, false, "Could not set CPLEX pool relative gap");
  }
  return true;
}

Cplex::Cplex(Bvars& b, SumManager* s, vector<lbool>& ubmodelsofts,
             vector<lbool>& ubmodel, bool integerWts,
             Optimizer_solver_type solver_type)
    : bvars(b),
      summations(s),
      ubModelSofts(ubmodelsofts),
      ubModel(ubmodel),
      intWts{integerWts},
      absGap{params.tolerance} {
  if (integerWts) absGap = 0.75;
  if (!env) init_env();
  int status;
  if (!((mip = CPXXcreateprob(env, &status, "cplex_prob"))))
    Cplex::processError(status, true, "Could not create CPLEX MIP problem");
  if (solver_type == Optimizer_solver_type::with_lp &&
      !((linp = CPXXcreateprob(env, &status, "lp_cplex_prob"))))
    Cplex::processError(status, true, "Could not create CPLEX LP problem");
  if ((status = CPXXchgprobtype(env, mip, CPXPROB_MILP)))
    Cplex::processError(status, false, "Could not change CPLEX MIP problem to MIP");
}

Cplex::~Cplex() {
  int status;
  if (mip && ((status = CPXXfreeprob(env, &mip))))
    Cplex::processError(status, false, "Could not free the cplex mip model");
  if (linp && ((status = CPXXfreeprob(env, &linp))))
    Cplex::processError(status, false, "Could not free the trial cplex mip model");
}

void Cplex::processError(int status, bool terminal, const char* msg) {
  char errmsg[CPXMESSAGEBUFSIZE];
  auto errstr = CPXXgeterrorstring(env, status, errmsg);
  cout << "c WARNING. " << msg << "\n";
  if (errstr)
    cout << "c WARNING. " << errmsg << "\n";
  else
    cout << "c WARNING. error code = " << status << "\n";
  if (terminal) solver_valid = false;
}

void Cplex::ensure_mapping(const Var ex) {
  // Create new cplex bool variable if one does not already exist
  if (ex >= (int)ex2in_map.size()) ex2in_map.resize(ex + 1, var_Undef);
  if (ex2in_map[ex] == var_Undef) {
    int newCplexVar = CPXXgetnumcols(env, mip);
    ex2in_map[ex] = newCplexVar;
    if (newCplexVar >= (int)in2ex_map.size())
      in2ex_map.resize(newCplexVar + 1, var_Undef);
    in2ex_map[newCplexVar] = ex;
    addNewVar(ex);
  }
}

void Cplex::addNewVar(Var ex) {
  // add bvar "ex" to Cplex as a new column with its weight being
  // in the objective fn.
  double lb{0};
  double ub{1};
  char type{'B'};
  double intPart;
  double varWt;
  varWt = bvars.isBvar(ex) ? static_cast<double>(bvars.wt(ex)) : 0.0;

  if (modf(varWt, &intPart) >
      0) {  // reset abs gap to zero if dealing with non-int weights
    cout << "c Non-int weights detected Resetting cplex absolute gap to zero\n";
    if (int status = CPXXsetdblparam(env, CPX_PARAM_EPAGAP, 0))
      processError(status, false, "Could not set CPLEX absolute gap");
  }

  int status{};
  if ((status = CPXXnewcols(env, mip, 1, &varWt, &lb, &ub, &type, nullptr))) {
    processError(status, false, "Could not create new CPLEX variable");
    cout << "c WARNING. var = " << ex << " wt = " << wt_fmt(varWt) << "\n";
  }

  if (linp &&
      ((status =
        CPXXnewcols(env, linp, 1, &varWt, &lb, &ub, nullptr, nullptr)))) {
    processError(status, false,
                 "Could not create new CPLEX variable in trial mip");
    cout << "c WARNING. var = " << ex << " wt = " << wt_fmt(varWt) << "\n";
  }
}

void Cplex::setExUnits(Lit l) {
  // mark external lit as being true in exUnits.
  size_t i = var(l);
  if (i >= exUnits.size()) exUnits.resize(i + 1, l_Undef);
  auto val = sign(l) ? l_False : l_True;
  if (exUnits[i] != l_Undef) {
    if (!summations->isSoutput(l))
      cout << "c WARNING double add of unit to CPLEX lit = " << l << "\n";
    if (exUnits[i] != val)
      cout << "c ERROR: positive and negative units of same variable added to "
              "Cplex\n";
  }
  exUnits[i] = val;
  /*
    cout << "setExUnits(" << l << ") exUnits[" << i << "] = " << exUnits[i] <<
    "\n";
  */
}

lbool Cplex::getExUnits(Lit l) {
  // return value of lit l if its variable was previously added as a unit
  size_t i = var(l);
  /*  cout << "getExUnits(" << l << ") exUnits[" << i << "]\n";
      cout << "exUnits.size() = " << exUnits.size() << "\n";
      if(exUnits.size() > i)
      cout << "exUnits[" << i << "] = " << exUnits[i] << "\n";*/
  if (i >= exUnits.size())
    return l_Undef;
  else if (exUnits[i] == l_True)
    return sign(l) ? l_False : l_True;
  else if (exUnits[i] == l_False)
    return sign(l) ? l_True : l_False;
  else
    return l_Undef;
}

bool Cplex::filter_by_units(vector<Lit>& theCon) {
  size_t cur_size, examine;
  for (cur_size = examine = 0; examine < theCon.size(); examine++) {
    lbool v = getExUnits(theCon[examine]);
    if (v == l_True) {
      return true;  // tautological constraint
    } else if (v == l_False)
      continue;  // can remove this lit
    else
      theCon[cur_size++] = theCon[examine];
  }
  theCon.resize(cur_size);
  return false;
}

void Cplex::add_clausal_constraint(vector<Lit>& theCon) {
  /*cout << "Cplex adding clause [";
  for(auto l : theCon) {
    cout << l << "[" << getExUnits(l) << ",";
    if(summation->isSoutput(l)) {
      cout << "S:" << summations->get_olit_index(l) << "["
           << summations->get_olit_idx(l) << "]";
    }
    cout << "], ";
  }
  cout << "]\n";*/

  if (!solver_valid) return;
  if (filter_by_units(theCon)) return;
  if (theCon.empty()) {
    cout << "c ERROR cplex got contradictory clausal constraint\n";
    return;
  }

  if (theCon.size() == 1) {
    setExUnits(theCon[0]);
    if (summations->isSoutput(theCon[0])) {
      add_sum_unit(theCon[0]);
      return;
    } else if (ex2in(theCon[0]) == var_Undef && bvars.isNonCore(theCon[0])) {
      // Non-core forced bvars never seen before need not be added
      // to CPLEX model. Instead we put these into exunits
      // and use them to reduce future passed constraints.
      // In particular, CPLEX will automatically set a b-var to its
      // non-core value, making the nonCore lit true---as this
      // adds zero cost to the hitting set.
      return;
    }
    // otherwise process unit core bvar as ordinary clausal constraint
  }

  for (auto lt : theCon) {
    // must do ensure_mapping after add_sum_output_defn
    if (summations->isSoutput(lt)) add_sum_output_defn(lt);
    ensure_mapping(lt);
  }
  add_processed_clause(theCon);
}

void Cplex::add_processed_clause(const vector<Lit>& theCon) {
  numConstraints++;
  totalConstraintSize += theCon.size();

  bool nonCore{false};
  vector<int> cplex_vars{};
  vector<double> cplex_coeff{};
  int numNeg{0};
  char sense{'G'};
  double rhs;
  CPXNNZ beg{0};

  for (auto lt : theCon) {
    cplex_vars.push_back(ex2in(lt));
    if (bvars.isCore(lt) || summations->isPositiveSoutput(lt) ||
        (!bvars.isBvar(lt) && !summations->isSoutput(lt) && !sign(lt)))
      cplex_coeff.push_back(1.0);
    else {
      cplex_coeff.push_back(-1.0);
      // cout << "nonCore: " << lt<< "\n";
      nonCore = true;
      numNeg++;
    }
  }
  if (nonCore) {
    numNonCoreConstraints++;
    totalNonCoreSize += theCon.size();
  }
  rhs = 1.0 - numNeg;
  // cout << "rhs: " << rhs << ", numNeg: " << numNeg << "\n";
  int status{};
  if ((status =
       CPXXaddrows(env, mip, 0, 1, static_cast<CPXNNZ>(cplex_vars.size()), &rhs, &sense, &beg,
                   cplex_vars.data(), cplex_coeff.data(), nullptr, nullptr)))
    processError(
        status, false,
        "add_processed_clause could not create CPLEX clausal constraint");
  if (linp &&
      ((status = CPXXaddrows(env, linp, 0, 1, static_cast<CPXNNZ>(cplex_vars.size()), &rhs, &sense,
                             &beg, cplex_vars.data(), cplex_coeff.data(),
                             nullptr, nullptr))))
    processError(
        status, false,
        "add_processed_clause could not create trial CPLEX clausal constraint");
}

void Cplex::add_sum_unit(Lit sout) {
  assert(summations->isSoutput(sout));
  assert(getExUnits(sout) == l_True);
  vector<Lit> forced_sum_outs;

  if (summations->isPositiveSoutput(sout))
    for (auto idx = summations->get_olit_index(sout) - 1; idx >= 0; --idx) {
      auto t = summations->get_olits_from_olit(sout)[idx];
      auto val = getExUnits(t);
      if (val == l_True) continue;
      if (val == l_False) {
        cout << "c ERROR: forced sum out already set to opposite value in "
                "Cplex\n";
        return;
      }
      setExUnits(t);
      if (ex2in(t) != var_Undef) forced_sum_outs.push_back(t);
    }
  else if (summations->isNegativeSoutput(sout))
    for (auto idx = summations->get_olit_index(sout) + 1;
         static_cast<size_t>(idx) <
         summations->get_olits_from_olit(sout).size();
         ++idx) {
      auto t = ~summations->get_olits_from_olit(sout)[idx];
      auto val = getExUnits(t);
      if (val == l_True) continue;
      if (val == l_False) {
        cout << "c ERROR: forced sum out already set to opposite value in "
                "Cplex\n";
        return;
      }
      setExUnits(t);
      if (ex2in(t) != var_Undef) forced_sum_outs.push_back(t);
    }

  for (auto t_forced : forced_sum_outs) add_processed_clause({t_forced});

  if (ex2in(sout) == var_Undef)
    // for unseen souts only add the implied summation constraint
    add_sum_output_constraint(sout);
  // add_sum_output_defn(sout);

  else
    add_processed_clause({sout});
}

void Cplex::add_sum_output_constraint(Lit sout) {
  // add only souts constraint on its input bvars.
  assert(summations->isSoutput(sout));
  assert(ex2in(sout) == var_Undef);
  assert(getExUnits(sout) == l_True);

  // add constraint in terms of positive sum
  if (summations->isNegativeSoutput(sout)) sout = ~sout;
  // Construct cplex constraints
  vector<int> cplex_vars{};
  vector<double> cplex_coeff{};
  char sense;
  double rhs;
  CPXNNZ beg{0};
  int nt{0}, nf{0};
  int sout_idx{summations->get_olit_index(sout)};
  int sout_coeff{sout_idx + 1};
  int tmax{static_cast<int>(summations->get_olits_from_olit(sout).size())};

  // add unvalued inputs to cplex constraint.
  for (auto l : summations->get_ilits_from_olit(sout)) {
    assert(bvars.isCore(l));
    auto val = getExUnits(l);
    if (val == l_True) {
      ++nt;
      continue;
    }
    if (val == l_False) {
      ++nf;
      continue;
    }
    ensure_mapping(l);
    cplex_vars.push_back(ex2in(l));
    cplex_coeff.push_back(1.0);
  }
  if (cplex_vars.empty()) {
    assert(getExUnits(sout) != l_True || sout_coeff <= nt);
    assert(getExUnits(sout) != l_False || sout_coeff > nt);
    return;
  }
  // 2. Add cplex constraints.
  if (getExUnits(sout) == l_True && nt < sout_coeff) {
    sense = 'G';
    rhs = sout_coeff - nt;
    if (static_cast<double>(cplex_vars.size()) < rhs) {
      cout << "c ERROR in add_sout_constraint. Can't have " << rhs
           << " tins true since " << nf << " out of " << tmax
           << " are already false\n";
      return;
    }
    int status{};
    if ((status = CPXXaddrows(env, mip, 0, 1, static_cast<CPXNNZ>(cplex_vars.size()), &rhs, &sense,
                              &beg, cplex_vars.data(), cplex_coeff.data(),
                              nullptr, nullptr))) {
      processError(status, false,
                   "add_sout_constraint could not create CPLEX (A) constraint");
    }
    if (linp &&
        ((status = CPXXaddrows(env, linp, 0, 1, static_cast<CPXNNZ>(cplex_vars.size()), &rhs, &sense,
                               &beg, cplex_vars.data(), cplex_coeff.data(),
                               nullptr, nullptr))))
      processError(status, false,
                   "add_sout_constraint could not create trial CPLEX (A) "
                   "constraint");
  } else if (getExUnits(sout) == l_False &&
             static_cast<int>(cplex_vars.size()) >= (sout_coeff - nt)) {
    // constraint is trivial if less than sout_coeff-nt tins are left
    rhs = sout_coeff - nt - 1;  //'L' is <= not <
    sense = 'L';
    int status{};
    if ((status = CPXXaddrows(env, mip, 0, 1, static_cast<CPXNNZ>(cplex_vars.size()), &rhs, &sense,
                              &beg, cplex_vars.data(), cplex_coeff.data(),
                              nullptr, nullptr))) {
      processError(status, false,
                   "add_sout_constraint could not create CPLEX (B) constraint");
    }
    if (linp &&
        ((status = CPXXaddrows(env, linp, 0, 1, static_cast<CPXNNZ>(cplex_vars.size()), &rhs, &sense,
                               &beg, cplex_vars.data(), cplex_coeff.data(),
                               nullptr, nullptr))))
      processError(
          status, false,
          "add_sout_constraint could not create trial CPLEX (B) constraint");
  }
}

void Cplex::add_sum_output_defn(Lit sout) {
  assert(summations->isSoutput(sout));
  if (ex2in(sout) != var_Undef)  // defn already in place.
    return;
  // add defn in terms of positive sum
  if (summations->isNegativeSoutput(sout)) sout = ~sout;

  // add cplex constraints capturing the equivalence between
  // a sum output and its inputs
  // 1. check if the defn would be subsumed by a superseeding sout

  vector<int> cplex_vars{};
  vector<double> cplex_coeff{};
  char sense;
  double rhs;
  CPXNNZ beg{0};
  int nt{0}, nf{0};
  int sout_idx{summations->get_olit_index(sout)};
  int sout_coeff{sout_idx + 1};
  int tmax{static_cast<int>(summations->get_olits_from_olit(sout).size())};

  // add \sum unvalued inputs to cplex constraint.
  for (auto l : summations->get_ilits_from_olit(sout)) {
    assert(bvars.isCore(l) || summations->isPositiveSoutput(l));
    auto val = getExUnits(l);
    if (val == l_True) {
      ++nt;
      continue;
    }
    if (val == l_False) {
      ++nf;
      continue;
    }
    ensure_mapping(l);
    cplex_vars.push_back(ex2in(l));
    cplex_coeff.push_back(1.0);
  }
  if (cplex_vars.empty()) {
    assert(getExUnits(sout) != l_True || sout_coeff <= nt);
    assert(getExUnits(sout) != l_False || sout_coeff > nt);
    return;
  }

  // 2. Add cplex constraints.
  //   Sout <==> \sum in >= sout_coeff
  //
  // A) Sout ==> \sum in >= sout_coeff
  //    CPLEX: \sum_in - sout_coeff * sout >= 0
  //         sout = 1 ==> \sum in >= sout_coeff; Sout = 0 ==> trivial
  //         constraint
  //    We sum over only unvalued inputs so we can subtract number true (nt)
  //    from both sizes FINAL CPLEX constraint: \sum unvalued_in - coeff*Sout
  //    >= -nt (A) is trivial if nt >= sout_coeff
  // if Sout is TRUE add only \sum in >= sout_coeff

  if (nt < sout_coeff &&
      getExUnits(sout) != l_False) {  // non-trivial constraint
    sense = 'G';
    rhs = -nt;
    bool sout_added{false};
    if (getExUnits(sout) == l_Undef) {
      ensure_mapping(var(sout));
      cplex_vars.push_back(ex2in(sout));
      cplex_coeff.push_back(-sout_coeff);
      sout_added = true;
    } else {  // sout is TRUE
      assert(getExUnits(sout) == l_True);
      rhs += sout_coeff;
    }

    /*cout << "Adding sum defn (A)\n"
         << sout << "[" << sout_coeff << ":" << getExUnits(sout) << ":"
         << summations->get_olit_idx(sout) << "]: ";
    for (size_t i = 0; i < cplex_vars.size(); ++i)
      cout << cplex_coeff[i] << "*" << in2ex(cplex_vars[i]) << " + ";
      cout << sense << " " << rhs << "\n";*/

    int status{};
    if ((status = CPXXaddrows(env, mip, 0, 1, static_cast<CPXNNZ>(cplex_vars.size()), &rhs, &sense,
                              &beg, cplex_vars.data(), cplex_coeff.data(),
                              nullptr, nullptr))) {
      processError(status, false,
                   "add_sum_output_defn could not create CPLEX (A) constraint");
    }
    if (linp &&
        ((status = CPXXaddrows(env, linp, 0, 1, static_cast<CPXNNZ>(cplex_vars.size()), &rhs, &sense,
                               &beg, cplex_vars.data(), cplex_coeff.data(),
                               nullptr, nullptr))))
      processError(status, false,
                   "add_sum_output_defn could not create trial CPLEX (A) "
                   "constraint");
    if (sout_added) {
      cplex_vars.pop_back();
      cplex_coeff.pop_back();
    }
  }
  //(B) \sum_in >= sout_coeff ==> Sout
  //    == Sout = 0 ==> \sum_in < sout_coeff
  //    == Sout = 0 ==> \sum_in <= sout_idx
  //
  //    CPLEX: \sum in - (max - sout_idx)*Sout <= sout_idx
  //         == \sum in -max*Sout + sout_idx*Sout <= sout_idx
  //         Sout = 1: sum in -max <= 0 -- trivial
  //         Sout = 0: \sum_in <= sout_idx <==> \sum_in < sout_coeff
  // As in (A) subtract nt from each side:
  //    FINAL CPLEX: \sum unvalued_in - (max-sout_idx)*Sout <= sout_idx - nt
  // We know that sum_in <= max - nf
  //     so Sout = 0 ==> \sum_in < sout_coeff becomes trival if we already
  //     have \sum_in < sout_coeff so max-nf < sout_coeff means constraint
  //     would be trivial and max-nf >= sout_coeff is when constraint is
  //     non-trivial
  if ((tmax - nf) >= sout_coeff && getExUnits(sout) != l_True) {
    rhs = sout_idx - nt;
    sense = 'L';
    if (getExUnits(sout) == l_Undef) {
      ensure_mapping(var(sout));
      cplex_vars.push_back(ex2in(sout));
      cplex_coeff.push_back(-(tmax - sout_idx));
    } else {
      assert(getExUnits(sout) == l_False);
    }

    /*cout << "Adding sum defn (B)\n"
         << sout << "[" << sout_coeff << ":" << getExUnits(sout) << ":"
         << summations->get_olit_idx(sout) << "]: ";
    for (size_t i = 0; i < cplex_vars.size(); ++i)
      cout << cplex_coeff[i] << "*" << in2ex(cplex_vars[i]) << " + ";
      cout << sense << " " << rhs << "\n";*/

    int status{};
    if ((status = CPXXaddrows(env, mip, 0, 1, static_cast<CPXNNZ>(cplex_vars.size()), &rhs, &sense,
                              &beg, cplex_vars.data(), cplex_coeff.data(),
                              nullptr, nullptr))) {
      processError(status, false,
                   "add_sum_output_defn could not create CPLEX (B) constraint");
    }
    if (linp &&
        ((status = CPXXaddrows(env, linp, 0, 1, static_cast<CPXNNZ>(cplex_vars.size()), &rhs, &sense,
                               &beg, cplex_vars.data(), cplex_coeff.data(),
                               nullptr, nullptr))))
      processError(
          status, false,
          "add_sum_output_defn could not create trial CPLEX (B) constraint");
  }
}

bool Cplex::add_mutex_constraint(const SC_mx& mx) {
  if (!solver_valid) return false;

  // the ~encoding lit + all of the soft clause lits must sum to 1
  // If the encoding lit does not exist the soft clause lits must sum to <= 1
  // If a non-core, then the sum condition applies to the negated lits.

  auto mx_lits{mx.soft_clause_lits()};
  bool have_encoding_lit = (mx.encoding_lit() != lit_Undef);
  if (have_encoding_lit) mx_lits.push_back(~mx.encoding_lit());

  if (!mx.is_core())
    for (auto & mx_lit : mx_lits) mx_lit = ~mx_lit;

  // mx_lits must sum to <= 1. simplify if any are one set others to zero
  // if any are zero remove from mx_lits.

  bool oneTrue{false};
  size_t cur_size, examine;
  for (cur_size = examine = 0; examine < mx_lits.size(); examine++) {
    lbool val = getExUnits(mx_lits[examine]);
    if (val == l_True) {
      if (oneTrue) {
        cout << "c ERROR: Cplex passed mutex with more than one lit forced to "
                "be true\n"
             << "c " << mx << "\n";
        return false;
      }
      oneTrue = true;
    } else if (val == l_False)
      continue;
    else
      // keep the lit.
      mx_lits[cur_size++] = mx_lits[examine];
  }
  mx_lits.resize(cur_size);

  if (mx_lits.empty()) return true;

  if (oneTrue) {  // force remaining to false
    vector<Lit> forced(1);
    for (auto mx_lit : mx_lits) {
      forced[0] = ~mx_lit;
      add_clausal_constraint(forced);
    }
    return true;
  }

  // Otherwise add the constraint that the lits sum to 1 or to <= 1

  vector<int> cplex_vars{};
  vector<double> cplex_coeff{};
  int numNeg{0};
  char sense{(have_encoding_lit ? 'E' : 'L')};
  double rhs{1.0};
  CPXNNZ beg{0};

  // add cplex constraint lt1 + lt2 ... ltk = (<=) 1
  for (auto lt : mx_lits) {
    ensure_mapping(lt);
    cplex_vars.push_back(ex2in(lt));
    if (bvars.isCore(lt) || (!bvars.isBvar(lt) && !sign(lt)))
      cplex_coeff.push_back(1.0);
    else {
      cplex_coeff.push_back(-1.0);
      numNeg++;
    }
  }

  rhs -= numNeg;
  int status{};
  if ((status =
       CPXXaddrows(env, mip, 0, 1, static_cast<CPXNNZ>(cplex_vars.size()), &rhs, &sense, &beg,
                   cplex_vars.data(), cplex_coeff.data(), nullptr, nullptr)))
    processError(status, false, "Could not create CPLEX mutex constraint");
  if (linp &&
      ((status = CPXXaddrows(env, linp, 0, 1, static_cast<CPXNNZ>(cplex_vars.size()), &rhs, &sense,
                             &beg, cplex_vars.data(), cplex_coeff.data(),
                             nullptr, nullptr))))
    processError(status, false, "Could not create CPLEX mutex constraint");
  return true;
}

bool Cplex::add_sum_constraint(vector<Lit>& sc_lits, int64_t k) {
  if (!solver_valid) return false;

  // all of the soft clause lits must sum to k, if is_exact = 'e'
  size_t sk = sc_lits.size() - k;
  cout << "sc_lits size: " << sc_lits.size() << " k: " << k << "\n";
  char exact = 'G';  // sc.is_exact();
  // sc_lits must sum to <= k. simplify if any are one set decrease k
  // if any are zero remove from sc_lits.
  // Otherwise add the constraint that the lits sum to k or to <= k
  bool k_True{false};
  bool sk_False{false};
  size_t cur_size, examine;

  // check to see which vars are already set
  for (cur_size = examine = 0; examine < sc_lits.size(); examine++) {
    lbool val = getExUnits(
        sc_lits[examine]);  // if previously defined as a unit set to true,
    if (val == l_True) {
      if (k_True) {
        cout << "c ERROR: Cplex passed sumcons with more than k lits forced to "
                "be true\n";
        return false;
      }
      k--;  // decrease size of k
      // check for exact cases
      if ((k == 0 && (exact == 'E')) || (exact == 'L')) { k_True = true; }
    } else if (val == l_False) {
      sk--;
      if (sk == 0) { sk_False = true; }
      continue;
    } else
      // keep the lit.
      sc_lits[cur_size++] = sc_lits[examine];
  }
  sc_lits.resize(cur_size);

  if (sc_lits.empty())
    return true;  // no sum constraints to be added all vars assigned true or
                  // false
  cout << "sclits.size: " << sc_lits.size() << "\n";

  // Only if equal to K
  /*
    if(k_True) { //force remaining to false
      vector<Lit> forced (1);
      for(size_t i = 0; i < sc_lits.size(); i++) {
        forced[0] = ~sc_lits[i];
        add_clausal_constraint(forced);
      }
      return true;
    }
  */
  if (sk_False) {  // force remaining to true
    cout << "A| sk is True, force remaining to true\n";
    vector<Lit> forced(1);
    for (auto sc_lit : sc_lits) {
      forced[0] = sc_lit;
      add_clausal_constraint(forced);
    }
    return true;
  }

  // Otherwise add the constraint that the lits sum to >=k

  vector<int> cplex_vars{};
  vector<double> cplex_coeff{};
  int numNeg{0};
  // char sense{'G'};
  char sense{exact};
  double rhs{static_cast<double>(k)};  // rhs = k?
  CPXNNZ beg{0};
  // std::cout << "a sc_lits:\n";
  // add cplex constraint lt1 + lt2 ... ltk = (<=) 1
  for (auto lt : sc_lits) {
    // std::cout << lt << " ";
    ensure_mapping(lt);
    cplex_vars.push_back(ex2in(lt));
    if (bvars.isCore(lt) || (!bvars.isBvar(lt) && !sign(lt)))
      cplex_coeff.push_back(1.0);
    else {
      // cout<< "neg coeff: "  << lt << "\n";
      cplex_coeff.push_back(-1.0);
      numNeg++;
    }
  }
  // std::cout<< "\n";
  rhs -= numNeg;

  /*std::cout << "cplex_vars: ";
  for (int l:cplex_vars){
    std::cout << "[" <<l << ", " << in2ex(l) << "]";
    }
    std::cout<< "\n";*/
  sort(cplex_vars.begin(), cplex_vars.end());
  for (size_t i = 0; i < cplex_vars.size() - 1; i++)
    if (cplex_vars[i] == cplex_vars[i + 1])
      cout << "ERROR: trying to add duplicate: " << in2ex(cplex_vars[i])
           << "\n";
  cout << "cplex vars.size(): " << cplex_vars.size()
       << " cplex coeff.size(): " << cplex_coeff.size() << "\n";
  cout << "A| rhs: " << rhs << " numNeg: " << numNeg << " sense: " << sense
       << "\n";
  int status{};
  if ((status =
       CPXXaddrows(env, mip, 0, 1, static_cast<CPXNNZ>(cplex_vars.size()), &rhs, &sense, &beg,
                   cplex_vars.data(), cplex_coeff.data(), nullptr, nullptr)))
    processError(status, false, "Could not create CPLEX summation constraint");
  if (linp &&
      ((status = CPXXaddrows(env, linp, 0, 1, static_cast<CPXNNZ>(cplex_vars.size()), &rhs, &sense,
                             &beg, cplex_vars.data(), cplex_coeff.data(),
                             nullptr, nullptr))))
    processError(status, false, "Could not create CPLEX summation constraint");
  return true;
}

/* Callbacks */

// struct CBInfo {
//   // we only add constraints to the model. So optimal solution to
//   // previous solve is LB on this solve. Hence if we find an incumbent
//   // with obj-value equal to LB we can terminate: that incumbent is optimal
//   //(pointed out by George Katsirelos).
//   Cplex* optimizerObject;
//   double LB;
//   double UB;
//   double absGap;
//   double optimizer_start_ticks;
//   bool found_opt;
//   bool found_better_soln;
// };

extern "C" {
static int CPXPUBLIC stop_less_than_ub_callback(CPXCENVptr env, void* cbdata,
                                                int wherefrom, void* cbhandle) {
  // Use info callback ensure use of dynamic search.
  // Abort early if we found incumbent with cost < UB.
  // or if we found incmbent with cost == LB (then incumbent is optimal).
  int status{0};
  int hasincumbent{0};
  double objval{std::numeric_limits<double>::max()};

  CBInfo* info{static_cast<CBInfo*>(cbhandle)};

  if ((status = CPXXgetcallbackinfo(env, cbdata, wherefrom,
                                    CPX_CALLBACK_INFO_MIP_FEAS, &hasincumbent)))
    info->optimizerObject->processError(
        status, false, "Could not get MIP_FEAS in CPLEX call back");

  if (hasincumbent) {
    if ((status = CPXXgetcallbackinfo(env, cbdata, wherefrom,
                                      CPX_CALLBACK_INFO_BEST_INTEGER, &objval)))
      info->optimizerObject->processError(
          status, false, "Could not get incumbent value in CPLEX call back");

    // info->LB should be a true lower bound on the cost of this model.
    //  if we found a solution within our tolerance, we can stop declaring this
    //  solution to be "optimal" (within tolerance).
    if (fabs(info->LB.as_double() - objval) <= info->absGap) {
      // printf("c CPLEX Terminating early on found incumbent achieving
      // optimum\n");
      info->found_opt = true;
      return (1);
    }

    double cplex_current_ticks{};
    CPXXgettime(env, &cplex_current_ticks);
    /*
    CPXLONG nodes_solved{};
    CPXXgetcallbackinfo(env, cbdata, wherefrom,
                        CPX_CALLBACK_INFO_NODE_COUNT_LONG, &nodes_solved);
    CPXLONG nodes_left{};
    CPXXgetcallbackinfo(env, cbdata, wherefrom,
                        CPX_CALLBACK_INFO_NODES_LEFT_LONG, &nodes_left);
    double cplex_rel_gap{};
    CPXXgetcallbackinfo(env, cbdata, wherefrom, CPX_CALLBACK_INFO_MIP_REL_GAP,
                        &cplex_rel_gap);

    cout << "c CPLEX callback current ticks = " << cplex_current_ticks
         << " nodes solved = " << nodes_solved
         << " nodes left = " << nodes_left
         << " (total nodes = " << nodes_solved+nodes_left << ")"
         << std::setprecision(10)
         << " objective gap = " << cplex_rel_gap
         << "\n";*/

    if ((cplex_current_ticks - info->optimizer_start_ticks) >=
            params.optimizer_min_ticks &&
        static_cast<long double>(info->UB) - objval > info->absGap) {
      cout << "c Cplex found better incumbent than UB (" << objval << " < "
           << info->UB << ")\n";
      info->found_better_soln = true;
      return (1);
    }
  }
  return (0);
}

static int CPXPUBLIC stop_less_than_equal_ub_callback(CPXCENVptr env,
                                                      void* cbdata,
                                                      int wherefrom,
                                                      void* cbhandle) {
  // Use info callback ensure use of dynamic search.
  // Abort early if we found incumbent with cost < UB.
  // or if we found incmbent with cost == LB (then incumbent is optimal).
  int status{0};
  int hasincumbent{0};
  double objval{std::numeric_limits<double>::max()};

  CBInfo* info{static_cast<CBInfo*>(cbhandle)};

  if ((status = CPXXgetcallbackinfo(env, cbdata, wherefrom,
                                    CPX_CALLBACK_INFO_MIP_FEAS, &hasincumbent)))
    info->optimizerObject->processError(
        status, false, "Could not get MIP_FEAS in CPLEX call back");

  if (hasincumbent) {
    if ((status = CPXXgetcallbackinfo(env, cbdata, wherefrom,
                                      CPX_CALLBACK_INFO_BEST_INTEGER, &objval)))
      info->optimizerObject->processError(
          status, false, "Could not get incumbent value in CPLEX call back");

    // info->LB should be a true lower bound on the cost of this model.
    //  if we found a solution within our tolerance, we can stop declaring this
    //  solution to be "optimal" (within tolerance).
    if (fabs(info->LB.as_double() - objval) <= info->absGap) {
      // printf("c CPLEX Terminating early on found incumbent achieving
      // optimum\n");
      info->found_opt = true;
      return (1);
    }
    if (static_cast<long double>(info->UB) - objval >= info->absGap) {
      cout << "c Cplex found incumbent of equal or better value than UB ("
           << objval << " < " << info->UB << ")\n";
      info->found_better_soln = true;
      return (1);
    }
  }
  return (0);
}
}

std::pair<WeightEstimate, Optimizer_soln_status> Cplex::solve_(
    vector<Lit>& solution, uint64_t UB, double timeLimit,
    Optimizer_callback_type callback_type) {
  // return a setting of all bvariables and lower bound on cplex model
  // as function value.
  // 1. Return solution cost of best solution found as the Weight
  //    and the soln status.
  // 2. Will try to return solution of cost < UB.

  int status;
  timeLimit = (timeLimit < 0) ? 1e+75 : timeLimit;
  if (timeLimit < 1e+75)
    log(1, "c Cplex solve using timeout of ", timeLimit, '\n');

  if ((status = CPXXsetdblparam(env, CPX_PARAM_TILIM, timeLimit)))
    processError(status, false, "Could not set CPLEX time limit");

  solution.clear();

  if (params.optimizer_write_model) writeCplexModel();

  if (params.bestmodel_mipstart) useBestModelStart(mip);

  double optimizer_start_ticks{};
  if ((status = CPXXgettime(env, &optimizer_start_ticks)))
    processError(status, false,
                 "Failed to get the Cplex deterministic start time");

  CBInfo myloginfo{this, LB, UB, absGap, optimizer_start_ticks, false, false};
  if (callback_type != Optimizer_callback_type::no_callback) {
    if (callback_type == Optimizer_callback_type::stop_less_than_ub) {
      if ((status = CPXXsetinfocallbackfunc(env, stop_less_than_ub_callback,
                                            &myloginfo)))
        processError(status, false,
                     "Failed to set stop_less_than_ub callback function");
    } else if (callback_type == Optimizer_callback_type::stop_less_than_equal_ub) {
      if ((status = CPXXsetinfocallbackfunc(
             env, stop_less_than_equal_ub_callback, &myloginfo)))
        processError(status, false,
                     "Failed to set stop_less_than_equal_ub callback function");
    }
  }

  status = CPXXmipopt(env, mip);

  if (callback_type != Optimizer_callback_type::no_callback) {
    // Check Call backs.
    if (myloginfo.found_opt) {
      log(1, "c callback found optimal: ", LB, "\n");
      return getSolution(solution, true);
    }
    if (myloginfo.found_better_soln) {
      log(1, "c callback found incumbent with better cost: ", wt_fmt(UB), "\n");
      return getSolution(solution, false);
    }
  }

  // Else mipopt returned via normal means.
  if (status)
    processError(status, false, "CPLEX encountered error in optimization");
  status = CPXXgetstat(env, mip);
  if (status == CPXMIP_OPTIMAL || status == CPXMIP_OPTIMAL_TOL) {
    return getSolution(solution, true);

  } else if (status == CPXMIP_TIME_LIM_FEAS)
    return getSolution(solution, false);
  else if (CPXMIP_TIME_LIM_INFEAS) {
    solution.clear();
    return {InvalidEstimate, Optimizer_soln_status::no_solution};
  }

  char buf[CPXMESSAGEBUFSIZE];
  char* p = CPXXgetstatstring(env, status, buf);
  if (p)
    cout << "c WARNING. Cplex status = " << status << " " << buf << "\n";
  else
    cout << "c WARNING. Cplex status = " << status << "\n";
  return {InvalidEstimate, Optimizer_soln_status::error};
}

WeightEstimate Cplex::solve_lp_relaxation_(vector<double>& solution,
                                   vector<double>& reduced_costs,
                                   vector<Var>& cplex_vars) {
  /* Unlike other solvers lp_relaxation returns the lp optimal value
     of all cplex variables---not just the bvars */

  if (!linp) return InvalidEstimate;

  int status{0};
  WeightEstimate objval = InvalidEstimate;
  int nvars = CPXXgetnumcols(env, linp);
  if (nvars <= 0) return InvalidEstimate;

  solution.clear();
  reduced_costs.clear();
  solution.resize(nvars, 0.0);
  reduced_costs.resize(nvars, 0.0);

  if ((status = CPXXlpopt(env, linp))) {
    processError(status, false, "CPLEX Failed to optmize lp relaxation");
    return InvalidEstimate;
  }

  status = CPXXgetstat(env, linp);
  if (status != CPX_STAT_OPTIMAL) {
    char buf[CPXMESSAGEBUFSIZE];
    char* p = CPXXgetstatstring(env, status, buf);
    if (p)
      cout << "c WARNING. Cplex status = " << status << " " << buf << "\n";
    else
      cout << "c WARNING. Cplex status = " << status << "\n";
  } else {
    double out_val;
    if ((status = CPXXgetobjval(env, linp, &out_val)))
      processError(status, false,
                   "Problem getting objective value of lp-relaxation");
    if ((status = CPXXgetx(env, linp, solution.data(), 0, nvars - 1)))
      processError(status, false,
                   "Problem getting lp-relaxation variable assignments");
    if ((status = CPXXgetdj(env, linp, reduced_costs.data(), 0, nvars - 1)))
      processError(status, false,
                   "Problem getting lp-relaxation variable assignments");
    objval = WeightEstimate(out_val);

    cplex_vars.clear();
    for (int i = 0; i < nvars; i++) cplex_vars.push_back(in2ex(i));
  }

  return objval;
}

void Cplex::writeCplexModel() {
  // write out the cplex models for debugging
  auto fn_start = params.instance_file_name.find_last_of('/');
  std::string fname = "mip_" + params.instance_file_name.substr(fn_start + 1) +
      std::to_string(numSolves) + ".mps";
  int status{};
  if ((status = CPXXwriteprob(env, mip, fname.c_str(), nullptr)))
    processError(status, false, "Could not write MIPS model");
}

void Cplex::useBestModelStart(CPXLPptr this_mip) {
  // use the current upper bound model as a mip start in the passed problem

  // clear old starts
  /*if (CPXXgetnummipstarts(env, this_mip) > 0) {
    if (int status = CPXXdelmipstarts(env, this_mip, 0,
                                      CPXXgetnummipstarts(env, this_mip) - 1))
      processError(status, false, "CPLEX Failed to Delete MIP Starts");
    }*/
  vector<int> cplex_vars{};
  vector<double> cplex_vals{};
  CPXNNZ beg{0};
  int effort{1};

  for (int sftCls = 0; sftCls < static_cast<int>(bvars.n_bvars()); sftCls++) {
    auto ci = ex2in(bvars.varOfCls(sftCls));
    if (ci != var_Undef) {
      cplex_vars.push_back(ci);
      double val = (ubModelSofts[sftCls] == l_True) ? 0.0 : 1.0;
      cplex_vals.push_back(val);
    }
  }
  for (int v = 0; v < static_cast<int>(bvars.n_ovars()); v++)
    if (!bvars.isBvar(v)) {
      auto ci = ex2in(v);
      if (ci != var_Undef) {
        cplex_vars.push_back(ci);
        double val = (ubModel[v] == l_True) ? 1.0 : 0.0;
        cplex_vals.push_back(val);
      }
    }

  if (!cplex_vars.empty()) {
    int status{};
    if ((status = CPXXaddmipstarts(env, this_mip, 1, static_cast<CPXNNZ>(cplex_vars.size()), &beg,
                                   cplex_vars.data(), cplex_vals.data(), &effort,
                                   nullptr)))
      processError(status, false,
                   "CPLEX Failed to add best model as MIP start");
  }
}

std::pair<WeightEstimate, Optimizer_soln_status> Cplex::getSolution(vector<Lit>& solution,
                                                        bool optimal) {
  // Return incumbent in solution and lower bound on objective value
  // as function value If passed bool "optimal" is true then cplex
  // found optimal solution to its current model. Note this function
  // is called only if a solution was found (optimal or feasible).

  double objval{};
  int status;
  if ((status = CPXXgetobjval(env, mip, &objval)))
    processError(status, false,
                 "Problem getting mip objective value of incumbent");

  if (optimal) {
    if (objval > LB.as_double()) LB = WeightEstimate(objval);
  } else {
    // set LB to current lower bound. Int weights ==> can round up.
    double bstobjval{};
    if ((status = CPXXgetbestobjval(env, mip, &bstobjval)))
      processError(status, false, "Problem getting mip best objective value");

    // DEBUG
    // cout << "Cplex getSolution objval = " << objval << " bstobjval = " <<
    // bstobjval
    //	<< " current LB = " << LB << " integer wts = " << intWts <<
    //"\n";

    if (bstobjval > LB.as_double()) LB = WeightEstimate(bstobjval);
  }

  // cout << "Updated LB = " << LB << "\n";

  int nvars = CPXXgetnumcols(env, mip);
  vector<double> vals(nvars, 0.0);

  if (nvars > 0) {
    status = CPXXgetx(env, mip, vals.data(), 0, nvars - 1);
    if (status)
      processError(status, false, "Problem getting mip variable assignments");
  }

  for (int iv = 0; iv < static_cast<int>(vals.size()); ++iv) {
    auto ev = in2ex(iv);
    if (ev != var_Undef) {
      auto val = vals[iv];
      if (val > 0.99) {
        if (bvars.isBvar(ev))
          solution.push_back(bvars.coreLit(ev));
        else
          solution.push_back(mkLit(ev));
      } else if (val < 0.01) {
        if (bvars.isBvar(ev))
          solution.push_back(bvars.nonCoreLit(ev));
        else
          solution.push_back(mkLit(ev, true));
      } else {  // found unset value
        solution.clear();
        return {InvalidEstimate, Optimizer_soln_status::no_solution};
      }
    } else if (bvars.isBvar(ev))
      solution.push_back(bvars.nonCoreLit(ev));
  }
  return {LB,
          (optimal ? Optimizer_soln_status::optimal : Optimizer_soln_status::feasible)};
}

int Cplex::populate(double timeLimit, double gap) {
  int status;
  timeLimit = (timeLimit < 0) ? 1e+75 : timeLimit;
  if ((status = CPXXsetdblparam(env, CPX_PARAM_TILIM, timeLimit)))
    processError(status, false, "Could not set CPLEX time limit for populate");

  if ((status = CPXXsetdblparam(env, CPX_PARAM_SOLNPOOLAGAP, gap)))
    processError(status, false,
                 "Could not set CPLEX pool absolute gap in populate");

  if ((status = CPXXsetinfocallbackfunc(env, nullptr, nullptr)))
    processError(status, false,
                 "Failed to unset logging callback function in populate");

  status = CPXXpopulate(env, mip);
  if (status) processError(status, false, "CPLEX Failed to Populate");
  int nsolns = CPXXgetsolnpoolnumsolns(env, mip);
  if (nsolns == 0)
    cout << "c Tried populate but cplex n Pool found no solutions\n";
  return nsolns;
}

void Cplex::getPopulatedSolution(int i, vector<Lit>& solution) {
  int nvars = CPXXgetnumcols(env, mip);
  int nsolns = CPXXgetsolnpoolnumsolns(env, mip);
  vector<double> vals(nvars, 0.0);
  solution.clear();

  if (nvars > 0 && nsolns > i) {
    auto status = CPXXgetsolnpoolx(env, mip, i, vals.data(), 0, nvars - 1);
    if (status) {
      processError(status, false,
                   "Problem getting solution from solution pool");
      return;
    }

    for (int sftCls = 0; sftCls < static_cast<int>(bvars.n_bvars()); sftCls++) {
      auto ci = ex2in(bvars.varOfCls(sftCls));
      if (ci == var_Undef)
        solution.push_back(~bvars.litOfCls(sftCls));
      else {
        auto val = vals[ci];
        if (val > 0.99)
          solution.push_back(bvars.litOfCls(sftCls));
        else if (val < 0.01)
          solution.push_back(~bvars.litOfCls(sftCls));
        else {  // found unset value
          solution.clear();
          return;
        }
      }
    }
  }
}
