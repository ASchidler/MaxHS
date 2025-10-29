/***********[scip.cc]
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

#define SCIP_CALL_CHECK(expr) do { \
  SCIP_RETCODE _retcode = expr; \
  if (_retcode != SCIP_OKAY) { \
    std::cout << "c ERROR <" << _retcode << "> in function call expression: <" << #expr << ">\n"; \
  } \
} while (false)

#define CREATE_LINEAR_CONS(scip, cons, name, nvars, vars, coefs, lhs, rhs) \
  SCIP_CALL_CHECK(SCIPcreateConsLinear(scip, cons, name, nvars, vars, coefs, lhs, rhs, \
    cons_flags.initial, cons_flags.separate, cons_flags.enforce, \
    cons_flags.check, cons_flags.propagate, cons_flags.local, \
    cons_flags.modifiable, cons_flags.dynamic, cons_flags.removable, \
    cons_flags.stickingatnode))

#define CREATE_EXACT_LINEAR_CONS(scip, cons, name, nvars, vars, coefs, lhs, rhs) \
  SCIP_CALL_CHECK(SCIPcreateConsExactLinear(scip, cons, name, nvars, vars, coefs, lhs, rhs, \
    cons_flags.initial, cons_flags.separate, cons_flags.enforce, \
    cons_flags.check, cons_flags.propagate, cons_flags.local, \
    cons_flags.modifiable, cons_flags.dynamic, cons_flags.removable, \
    cons_flags.stickingatnode))



#include <algorithm>
#include <cmath>
#include <cstring>
#include <iostream>
#include <string>
#include <utility>

#ifdef GLUCOSE
#include "glucose/utils/System.h"
#else
#include "minisat/utils/System.h"
#endif

#include "maxhs/ifaces/scip_exact.h"
#include "maxhs/utils/io.h"
#include "maxhs/utils/params.h"


using namespace MaxHS_Iface;
using std::cout;
using std::endl;
using std::min;

bool MaxHS_Iface::Scip_exact::init_env() {
  SCIP_CALL_CHECK(SCIPsetIntParam(mip, "display/verblevel", 0));
  if (linp) SCIP_CALL_CHECK(SCIPsetIntParam(linp, "display/verblevel", 0));
  if (params.optimizer_output) {
    SCIP_CALL_CHECK(SCIPsetIntParam(mip, "display/verblevel", 4));
    if (linp) SCIP_CALL_CHECK(SCIPsetIntParam(linp, "display/verblevel", 4));
  }
  SCIP_CALL_CHECK(SCIPsetRealParam(mip, "limits/absgap", absGap));
  if (linp) SCIP_CALL_CHECK(SCIPsetRealParam(linp, "limits/absgap", absGap));

  SCIP_CALL_CHECK(SCIPsetRealParam(mip, "limits/gap", 0.0));
  if (linp) SCIP_CALL_CHECK(SCIPsetRealParam(linp, "limits/gap", 0.0));

  SCIP_CALL_CHECK(SCIPsetIntParam(mip, "timing/clocktype", 1));
  if (linp) SCIP_CALL_CHECK(SCIPsetIntParam(linp, "timing/clocktype", 1));

  SCIP_CALL_CHECK(SCIPsetIntParam(mip, "lp/threads", params.optimizer_threads));
  if (linp) SCIP_CALL_CHECK(SCIPsetIntParam(linp, "lp/threads", params.optimizer_threads));


  SCIP_CALL_CHECK(SCIPsetIntParam(mip, "presolving/maxrounds", -1)); 
  // SCIP_CALL_CHECK(SCIPsetHeuristics(mip, SCIP_PARAMSETTING_AGGRESSIVE, TRUE));
  // SCIP_CALL_CHECK(SCIPsetEmphasis(mip, SCIP_PARAMEMPHASIS_FEASIBILITY, true));

  

  
  SCIP_CALL_CHECK(SCIPsetIntParam(mip, "limits/bestsol", -1));        // No limit on improving solutions
  if (linp) SCIP_CALL_CHECK(SCIPsetIntParam(linp, "limits/bestsol", -1));        // No limit on improving solutions

  // Enable heuristics for finding multiple solutions
  // SCIP_CALL_CHECK(SCIPsetHeuristics(mip, SCIP_PARAMSETTING_AGGRESSIVE, true));
  
  // Possible values: SCIP_PARAMEMPHASIS_DEFAULT, SCIP_PARAMEMPHASIS_FEASIBILITY,
  // SCIP_PARAMEMPHASIS_HARDLP, SCIP_PARAMEMPHASIS_OPTIMALITY, SCIP_PARAMEMPHASIS_CPSOLVER
  // SCIP_CALL_CHECK(SCIPsetEmphasis(mip, SCIP_PARAMEMPHASIS_OPTIMALITY, true));
  // linp is for lp relaxation so we should emphasize on feasibility
  if (linp) {
    // Presolving for LINP has be deactivated. We are not interested in a solution but in the reduced costs of each variable. So removing them in presolving leads to wrong results.
    SCIP_CALL_CHECK(SCIPsetIntParam(linp, "presolving/maxrounds", 0));  // deactivate presolving rounds
    SCIP_CALL_CHECK(SCIPsetEmphasis(linp, SCIP_PARAMEMPHASIS_FEASIBILITY, true));
  } 


  if (params.optimizer_tune) {
    cout << "c Using scip tune parameters\n";
    SCIP_CALL_CHECK( SCIPsetIntParam(mip, "limits/solutions", 1) );
    if (linp) SCIP_CALL_CHECK( SCIPsetIntParam(linp, "limits/solutions", 1) );

    SCIP_CALL_CHECK( SCIPsetIntParam(mip, "heuristics/freq", -1) );
    if (linp) SCIP_CALL_CHECK( SCIPsetIntParam(linp, "heuristics/freq", -1) );

    SCIP_CALL_CHECK( SCIPsetIntParam(mip, "cuts/mircuts/freq", 1) );
    if (linp) SCIP_CALL_CHECK( SCIPsetIntParam(linp, "cuts/mircuts/freq", 1) );

    SCIP_CALL_CHECK( SCIPsetIntParam(mip, "cuts/flowcover/freq", 1) );
    if (linp) SCIP_CALL_CHECK( SCIPsetIntParam(linp, "cuts/flowcover/freq", 1) );

    SCIP_CALL_CHECK( SCIPsetRealParam(mip, "limits/backtracktol", 0.75) );
    if (linp) SCIP_CALL_CHECK( SCIPsetRealParam(linp, "limits/backtracktol", 0.75) );
  }

  return true;
}

MaxHS_Iface::Scip_exact::Scip_exact(Bvars& b, SumManager* s, vector<lbool>& ubmodelsofts,
             vector<lbool>& ubmodel, bool integerWts, bool exact,
             Optimizer_solver_type solver_type)
    : bvars(b),
      summations(s),
      ubModelSofts(ubmodelsofts),
      ubModel(ubmodel),
      intWts{integerWts},
      exact_mode{exact},
      absGap{params.tolerance} {
  cout << "c Using SCIP version ";
  // SCIPprintVersion(mip, NULL);
  cout << SCIPversion() << "." << SCIPminorVersion() << "." << SCIPsubversion();
  cout << " Licensed under the Apache License\n";
  if (integerWts) absGap = 0.75;

  SCIP_CALL_CHECK(SCIPcreate(&mip));
  if (exact_mode)
    SCIPsetBoolParam(mip, "exact/enable", TRUE);
  SCIP_Bool exact_enabled = FALSE;
  if (exact_mode) {
    SCIP_CALL_CHECK(SCIPgetBoolParam(mip, "exact/enable", &exact_enabled));
    if (!exact_enabled) {
      cout << "c ERROR: exact mode requested but 'exact/enable' not enabled in SCIP." << std::endl;
      exit(1);
    }
  }
  SCIP_CALL_CHECK(SCIPcreateProbBasic(mip, "mip_problem"));
  SCIP_CALL_CHECK(SCIPincludeDefaultPlugins(mip));

  if (solver_type == Optimizer_solver_type::with_lp) {
    SCIP_CALL_CHECK(SCIPcreate(&linp));
    SCIP_CALL_CHECK(SCIPcreateProbBasic(linp, "linp_problem"));
    SCIP_CALL_CHECK(SCIPincludeDefaultPlugins(linp));
  }

  init_env();
}

MaxHS_Iface::Scip_exact::~Scip_exact() {
  SCIP_CALL_CHECK(SCIPfree(&mip));
  if (linp) SCIP_CALL_CHECK(SCIPfree(&linp));
}

void MaxHS_Iface::Scip_exact::processError(int status, bool terminal, const char* msg) {
  char errmsg[4];
  auto errstr = " ";
  cout << "c WARNING. " << msg << "\n";
  if (errstr)
    cout << "c WARNING. " << errmsg << "\n";
  else
    cout << "c WARNING. error code = " << status << "\n";
  if (terminal) solver_valid = false;
}

void MaxHS_Iface::Scip_exact::ensure_mapping(const Var ex) {
  // Create new scip bool variable if one does not already exist
  if (ex >= (int)ex2in_map.size()) ex2in_map.resize(ex + 1, var_Undef);
  if (ex2in_map[ex] == var_Undef) {
    int newScipVar = SCIPgetNVars(mip);
    ex2in_map[ex] = newScipVar;
    if (newScipVar >= (int)in2ex_map.size())
      in2ex_map.resize(newScipVar + 1, var_Undef);
    in2ex_map[newScipVar] = ex;
    addNewVar(ex);
  }
}

void MaxHS_Iface::Scip_exact::addNewVar(Var ex) {
  // add bvar "ex" to Scip as a new column with its weight being
  // in the objective fn.
  // if (SCIPgetStage(mip) > 1)
  //   return;
  SCIP_Real lb{0};
  SCIP_Real ub{1};
  // char type{'B'};
  SCIP_VARTYPE type = SCIP_VARTYPE_BINARY;
  double intPart;
  SCIP_Real varWt;
  varWt = bvars.isBvar(ex) ? bvars.wt(ex) : 0;

  if (modf(varWt, &intPart) >
      0) {  // reset abs gap to zero if dealing with non-int weights
    cout << "c Non-int weights detected Resetting scip absolute gap to zero\n";
    SCIP_CALL_CHECK(SCIPsetRealParam(mip, "limits/absgap", 0.0));
    if (linp) SCIP_CALL_CHECK(SCIPsetRealParam(linp, "limits/absgap", 0.0));
  }

  SCIP_VAR* var;
  SCIP_VAR* varlp;
  if (exact_mode) {
    // SCIP_RATIONAL lb, ub, varWt;
    SCIP_RATIONAL* lbexact = nullptr;
    SCIP_RATIONAL* ubexact = nullptr;
    SCIP_RATIONAL* varWtexact = nullptr;
    SCIP_CALL_CHECK(SCIPrationalCreate(&lbexact));
    SCIP_CALL_CHECK(SCIPrationalCreate(&ubexact));
    SCIP_CALL_CHECK(SCIPrationalCreate(&varWtexact));
    SCIPrationalSetReal(lbexact, lb);
    SCIPrationalSetReal(ubexact, ub);
    SCIPrationalSetReal(varWtexact, varWt);
    SCIPcreateVarBasic(mip, &var, NULL, lb, ub, varWt, type);
    SCIPaddVarExactData(mip, var, lbexact, ubexact, varWtexact);
    SCIP_CALL_CHECK(SCIPaddVar(mip, var));
    SCIP_CALL_CHECK(SCIPreleaseVar(mip, &var));
    SCIPrationalFree(&lbexact);
    SCIPrationalFree(&ubexact);
    SCIPrationalFree(&varWtexact);
  } else {
    SCIP_CALL_CHECK(SCIPcreateVarBasic(mip, &var, NULL, lb, ub, varWt, type));
    SCIP_CALL_CHECK(SCIPaddVar(mip, var));
    SCIP_CALL_CHECK(SCIPreleaseVar(mip, &var));
  }
  if (linp) {
    SCIP_CALL_CHECK(SCIPcreateVarBasic(linp, &varlp, NULL, lb, ub, varWt, SCIP_VARTYPE_CONTINUOUS));
    SCIP_CALL_CHECK(SCIPaddVar(linp, varlp));
    SCIP_CALL_CHECK(SCIPreleaseVar(linp, &varlp));
  }
}

void MaxHS_Iface::Scip_exact::setExUnits(Lit l) {
  // mark external lit as being true in exUnits.
  size_t i = var(l);
  if (i >= exUnits.size()) exUnits.resize(i + 1, l_Undef);
  auto val = sign(l) ? l_False : l_True;
  if (exUnits[i] != l_Undef) {
    if (!summations->isSoutput(l))
      cout << "c WARNING double add of unit to SCIP lit = " << l << "\n";
    if (exUnits[i] != val)
      cout << "c ERROR: positive and negative units of same variable added to "
              "Scip\n";
  }
  exUnits[i] = val;
  /*
    cout << "setExUnits(" << l << ") exUnits[" << i << "] = " << exUnits[i] <<
    "\n";
  */
}

lbool MaxHS_Iface::Scip_exact::getExUnits(Lit l) {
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

bool MaxHS_Iface::Scip_exact::filter_by_units(vector<Lit>& theCon) {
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

void MaxHS_Iface::Scip_exact::add_clausal_constraint(vector<Lit>& theCon) {
  /*cout << "Scip adding clause [";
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
    cout << "c ERROR scip got contradictory clausal constraint\n";
    return;
  }

  if (theCon.size() == 1) {
    setExUnits(theCon[0]);
    if (summations->isSoutput(theCon[0])) {
      add_sum_unit(theCon[0]);
      return;
    } else if (ex2in(theCon[0]) == var_Undef && bvars.isNonCore(theCon[0])) {
      // Non-core forced bvars never seen before need not be added
      // to SCIP model. Instead we put these into exunits
      // and use them to reduce future passed constraints.
      // In particular, SCIP will automatically set a b-var to its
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

void MaxHS_Iface::Scip_exact::add_processed_clause(const vector<Lit>& theCon) {
  numConstraints++;
  totalConstraintSize += theCon.size();

  bool nonCore{false};
  vector<SCIP_VAR*> vars{};
  vector<SCIP_VAR*> varsLp{};
  vector<SCIP_Real> coeff{};
  int numNeg{0};
  char sense{'G'};
  // double rhs;
  // CPXNNZ beg{0};
  for (auto lt : theCon) {
    SCIP_VAR* var = SCIPgetVars(mip)[ex2in(lt)];
    vars.push_back(var);
    if (linp) {
      SCIP_VAR* varlp = SCIPgetVars(linp)[ex2in(lt)];
      varsLp.push_back(varlp);
    }
    // SCIP_VAR* var = scipex2in(lt);
    if (bvars.isCore(lt) || summations->isPositiveSoutput(lt) ||
        (!bvars.isBvar(lt) && !summations->isSoutput(lt) && !sign(lt)))
      coeff.push_back(1.0);
    else {
      coeff.push_back(-1.0);
      // cout << "nonCore: " << lt<< "\n";
      nonCore = true;
      numNeg++;
    }
  }
  if (nonCore) {
    numNonCoreConstraints++;
    totalNonCoreSize += theCon.size();
  }
  SCIP_Real rhs{1.0 - numNeg};

  if (!vars.empty() && !coeff.empty()) {
  if (exact_mode) {
    SCIP_RATIONAL* lhsexact = nullptr;
    SCIP_RATIONAL* rhsexact = nullptr;
    SCIP_CALL_CHECK(SCIPrationalCreate(&lhsexact));
    SCIP_CALL_CHECK(SCIPrationalCreate(&rhsexact));
    SCIPrationalSetInfinity(lhsexact);
    SCIPrationalSetReal(rhsexact, rhs);
    SCIP_RATIONAL** coeffexact = nullptr;
    coeffexact = (SCIP_RATIONAL**)malloc(coeff.size() * sizeof(SCIP_RATIONAL*));
    for (size_t i = 0; i < coeff.size(); ++i) {
      SCIP_CALL_CHECK(SCIPrationalCreate(&coeffexact[i]));
      SCIPrationalSetReal(coeffexact[i], coeff[i]);
    }
    SCIP_CONS* cons = nullptr;
    CREATE_EXACT_LINEAR_CONS(mip, &cons, "add_processed_clause_exact", vars.size(), vars.data(), coeffexact, rhsexact, lhsexact);
    SCIP_CALL_CHECK(SCIPaddCons(mip, cons));
    SCIP_CALL_CHECK(SCIPreleaseCons(mip, &cons));
    SCIPrationalFree(&lhsexact);
    SCIPrationalFree(&rhsexact);
    for (size_t i = 0; i < coeff.size(); ++i) {
      SCIPrationalFree(&coeffexact[i]);
    }
    free(coeffexact);
  } else {
    SCIP_CONS* cons = nullptr;
    CREATE_LINEAR_CONS(mip, &cons, "add_processed_clause", vars.size(),
      vars.data(), coeff.data(), rhs, SCIPinfinity(mip));
    SCIP_CALL_CHECK(SCIPaddCons(mip, cons));
    SCIP_CALL_CHECK(SCIPreleaseCons(mip, &cons));
  }

  if (linp) {
    SCIP_CONS* cons2 = nullptr;
    CREATE_LINEAR_CONS(linp, &cons2, "add_processed_clause", varsLp.size(),
      varsLp.data(), coeff.data(), rhs, SCIPinfinity(linp));
    SCIP_CALL_CHECK(SCIPaddCons(linp, cons2));
    SCIP_CALL_CHECK(SCIPreleaseCons(linp, &cons2));
  }
  } else {
    std::cout << "c ERROR: vars or coeff is empty, cannot create SCIP constraint." << std::endl;
  }
  return;
}

void MaxHS_Iface::Scip_exact::add_sum_unit(Lit sout) {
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
                "Scip\n";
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
                "Scip\n";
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

void MaxHS_Iface::Scip_exact::add_sum_output_constraint(Lit sout) {
  // add only souts constraint on its input bvars.
  assert(summations->isSoutput(sout));
  assert(ex2in(sout) == var_Undef);
  assert(getExUnits(sout) == l_True);

  // add constraint in terms of positive sum
  if (summations->isNegativeSoutput(sout)) sout = ~sout;
  // Construct scip constraints
  vector<SCIP_VAR*> vars{};
  vector<SCIP_VAR*> varsLp{};
  vector<SCIP_Real> coeff{};
  char sense;
  SCIP_Real rhs;
  int nt{0}, nf{0};
  int sout_idx{summations->get_olit_index(sout)};
  int sout_coeff{sout_idx + 1};
  int tmax{static_cast<int>(summations->get_olits_from_olit(sout).size())};

  // add unvalued inputs to scip constraint.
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
    auto temp = ex2in(l);
    SCIP_VAR* var = SCIPgetVars(mip)[temp];
    vars.push_back(var);
    if (linp) {
      SCIP_VAR* varlp = SCIPgetVars(linp)[temp];
      varsLp.push_back(varlp);
    }
    // vars.push_back(scipex2in(l));
    coeff.push_back(1.0);
  }
  if (vars.empty()) {
    assert(getExUnits(sout) != l_True || sout_coeff <= nt);
    assert(getExUnits(sout) != l_False || sout_coeff > nt);
    return;
  }
  // 2. Add scip constraints.
  if (getExUnits(sout) == l_True && nt < sout_coeff) {
    sense = 'G';
    rhs = sout_coeff - nt;
    if (vars.size() < rhs) {
      cout << "c ERROR in add_sout_constraint. Can't have " << rhs
           << " tins true since " << nf << " out of " << tmax
           << " are already false\n";
      return;
    }
    if (exact_mode) {
      SCIP_RATIONAL* lhsexact = nullptr;
      SCIP_RATIONAL* rhsexact = nullptr;
      SCIP_CALL_CHECK(SCIPrationalCreate(&lhsexact));
      SCIP_CALL_CHECK(SCIPrationalCreate(&rhsexact));
      SCIPrationalSetInfinity(lhsexact);
      SCIPrationalSetReal(rhsexact, rhs);
      SCIP_RATIONAL** coeffexact = nullptr;
      coeffexact = (SCIP_RATIONAL**)malloc(coeff.size() * sizeof(SCIP_RATIONAL*));
      for (size_t i = 0; i < coeff.size(); ++i) {
        SCIP_CALL_CHECK(SCIPrationalCreate(&coeffexact[i]));
        SCIPrationalSetReal(coeffexact[i], coeff[i]);
      }
      SCIP_CONS* cons = nullptr;
      CREATE_EXACT_LINEAR_CONS(mip, &cons, "add_sum_output_constraint_exact", vars.size(), vars.data(), coeffexact, rhsexact, lhsexact);
      SCIP_CALL_CHECK(SCIPaddCons(mip, cons));
      SCIP_CALL_CHECK(SCIPreleaseCons(mip, &cons));
      SCIPrationalFree(&lhsexact);
      SCIPrationalFree(&rhsexact);
      for (size_t i = 0; i < coeff.size(); ++i) {
        SCIPrationalFree(&coeffexact[i]);
      }
      free(coeffexact);
    } else {
      SCIP_CONS* cons = nullptr;
      CREATE_LINEAR_CONS(mip, &cons, "add_sum_output_constraint", vars.size(),
      vars.data(), coeff.data(), rhs, SCIPinfinity(mip));
      SCIP_CALL_CHECK(SCIPaddCons(mip, cons));
      SCIP_CALL_CHECK(SCIPreleaseCons(mip, &cons));
    }
    if (linp) {
      SCIP_CONS* cons2 = nullptr;
      CREATE_LINEAR_CONS(linp, &cons2, "add_sum_output_constraint", varsLp.size(),
        varsLp.data(), coeff.data(), rhs, SCIPinfinity(linp));
      SCIP_CALL_CHECK(SCIPaddCons(linp, cons2));
      SCIP_CALL_CHECK(SCIPreleaseCons(linp, &cons2));
    }
  } else if (getExUnits(sout) == l_False &&
             static_cast<int>(vars.size()) >= (sout_coeff - nt)) {
    // constraint is trivial if less than sout_coeff-nt tins are left
    rhs = sout_coeff - nt - 1;  //'L' is <= not <
    sense = 'L';
    if (exact_mode) {
      SCIP_RATIONAL* lhsexact = nullptr;
      SCIP_RATIONAL* rhsexact = nullptr;
      SCIP_CALL_CHECK(SCIPrationalCreate(&lhsexact));
      SCIP_CALL_CHECK(SCIPrationalCreate(&rhsexact));
      SCIPrationalSetNegInfinity(lhsexact);
      SCIPrationalSetReal(rhsexact, rhs);
      SCIP_RATIONAL** coeffexact = nullptr;
      coeffexact = (SCIP_RATIONAL**)malloc(coeff.size() * sizeof(SCIP_RATIONAL*));
      for (size_t i = 0; i < coeff.size(); ++i) {
        SCIP_CALL_CHECK(SCIPrationalCreate(&coeffexact[i]));
        SCIPrationalSetReal(coeffexact[i], coeff[i]);
      }
      SCIP_CONS* cons = nullptr;
      CREATE_EXACT_LINEAR_CONS(mip, &cons, "add_sum_output_constraint_exact", vars.size(), vars.data(), coeffexact, lhsexact, rhsexact);
      SCIP_CALL_CHECK(SCIPaddCons(mip, cons));
      SCIP_CALL_CHECK(SCIPreleaseCons(mip, &cons));
      SCIPrationalFree(&lhsexact);
      SCIPrationalFree(&rhsexact);
      for (size_t i = 0; i < coeff.size(); ++i) {
        SCIPrationalFree(&coeffexact[i]);
      }
      free(coeffexact);
    } else {
      SCIP_CONS* cons = nullptr;
      CREATE_LINEAR_CONS(mip, &cons, "add_sum_output_constraint", vars.size(),
      vars.data(), coeff.data(), -SCIPinfinity(mip), rhs);
      SCIP_CALL_CHECK(SCIPaddCons(mip, cons));
      SCIP_CALL_CHECK(SCIPreleaseCons(mip, &cons));
    }
      if (linp) {
      SCIP_CONS* cons2 = nullptr;
      CREATE_LINEAR_CONS(linp, &cons2, "add_sum_output_constraint", varsLp.size(),
        varsLp.data(), coeff.data(), -SCIPinfinity(linp), rhs);
      SCIP_CALL_CHECK(SCIPaddCons(linp, cons2));
      SCIP_CALL_CHECK(SCIPreleaseCons(linp, &cons2));
    }
  }
  return;
}

void MaxHS_Iface::Scip_exact::add_sum_output_defn(Lit sout) {
  assert(summations->isSoutput(sout));
  if (ex2in(sout) != var_Undef)  // defn already in place.
    return;
  // add defn in terms of positive sum
  if (summations->isNegativeSoutput(sout)) sout = ~sout;

  // add scip constraints capturing the equivalence between
  // a sum output and its inputs
  // 1. check if the defn would be subsumed by a superseeding sout

  vector<SCIP_VAR*> vars{};
  vector<SCIP_VAR*> varsLp{};
  vector<SCIP_Real> coeff{};
  char sense;
  SCIP_Real rhs;
  // CPXNNZ beg{0};
  int nt{0}, nf{0};
  int sout_idx{summations->get_olit_index(sout)};
  int sout_coeff{sout_idx + 1};
  int tmax{static_cast<int>(summations->get_olits_from_olit(sout).size())};

  // add \sum unvalued inputs to scip constraint.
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
    auto temp = ex2in(l);
    SCIP_VAR* var = SCIPgetVars(mip)[temp];
    vars.push_back(var);
    if (linp) {
      SCIP_VAR* varlp = SCIPgetVars(linp)[temp];
      varsLp.push_back(varlp);
    }

    // vars.push_back(scipex2in(l));
    coeff.push_back(1.0);
  }
  if (vars.empty()) {
    assert(getExUnits(sout) != l_True || sout_coeff <= nt);
    assert(getExUnits(sout) != l_False || sout_coeff > nt);
    return;
  }

  // 2. Add scip constraints.
  //   Sout <==> \sum in >= sout_coeff
  //
  // A) Sout ==> \sum in >= sout_coeff
  //    SCIP: \sum_in - sout_coeff * sout >= 0
  //         sout = 1 ==> \sum in >= sout_coeff; Sout = 0 ==> trivial
  //         constraint
  //    We sum over only unvalued inputs so we can subtract number true (nt)
  //    from both sizes FINAL SCIP constraint: \sum unvalued_in - coeff*Sout
  //    >= -nt (A) is trivial if nt >= sout_coeff
  // if Sout is TRUE add only \sum in >= sout_coeff

  if (nt < sout_coeff &&
      getExUnits(sout) != l_False) {  // non-trivial constraint
    sense = 'G';
    rhs = -nt;
    bool sout_added{false};
    if (getExUnits(sout) == l_Undef) {
      ensure_mapping(var(sout));
      auto temp = ex2in(sout);
      SCIP_VAR* var = SCIPgetVars(mip)[temp];
      vars.push_back(var);
      if (linp) {
        SCIP_VAR* varlp = SCIPgetVars(linp)[temp];
        varsLp.push_back(varlp);
      }
      // vars.push_back(scipex2in(sout));
      coeff.push_back(-sout_coeff);
      sout_added = true;
    } else {  // sout is TRUE
      assert(getExUnits(sout) == l_True);
      rhs += sout_coeff;
    }

    /*cout << "Adding sum defn (A)\n"
         << sout << "[" << sout_coeff << ":" << getExUnits(sout) << ":"
         << summations->get_olit_idx(sout) << "]: ";
    for (size_t i = 0; i < scip_vars.size(); ++i)
      cout << scip_coeff[i] << "*" << in2ex(scip_vars[i]) << " + ";
      cout << sense << " " << rhs << "\n";*/
    
    if (exact_mode) {
      SCIP_RATIONAL* lhsexact = nullptr;
      SCIP_RATIONAL* rhsexact = nullptr;
      SCIP_CALL_CHECK(SCIPrationalCreate(&lhsexact));
      SCIP_CALL_CHECK(SCIPrationalCreate(&rhsexact));
      SCIPrationalSetInfinity(lhsexact);
      SCIPrationalSetReal(rhsexact, rhs);
      SCIP_RATIONAL** coeffexact = nullptr;
      coeffexact = (SCIP_RATIONAL**)malloc(coeff.size() * sizeof(SCIP_RATIONAL*));
      for (size_t i = 0; i < coeff.size(); ++i) {
        SCIP_CALL_CHECK(SCIPrationalCreate(&coeffexact[i]));
        SCIPrationalSetReal(coeffexact[i], coeff[i]);
      }
      SCIP_CONS* cons = nullptr;
      CREATE_EXACT_LINEAR_CONS(mip, &cons, "add_sum_output_defn_exact", vars.size(), vars.data(), coeffexact, rhsexact, lhsexact);
      SCIP_CALL_CHECK(SCIPaddCons(mip, cons));
      SCIP_CALL_CHECK(SCIPreleaseCons(mip, &cons));
      SCIPrationalFree(&lhsexact);
      SCIPrationalFree(&rhsexact);
      for (size_t i = 0; i < coeff.size(); ++i) {
        SCIPrationalFree(&coeffexact[i]);
      }
      free(coeffexact);
    } else {
      SCIP_CONS* cons = nullptr;
      CREATE_LINEAR_CONS(mip, &cons, "add_sum_output_defn", vars.size(),
      vars.data(), coeff.data(), rhs, SCIPinfinity(mip));
      SCIP_CALL_CHECK(SCIPaddCons(mip, cons));
      SCIP_CALL_CHECK(SCIPreleaseCons(mip, &cons));
    }
    if (linp) {
      SCIP_CONS* cons2 = nullptr;
      CREATE_LINEAR_CONS(linp, &cons2, "add_sum_output_defn", varsLp.size(),
        varsLp.data(), coeff.data(), rhs, SCIPinfinity(linp));
      SCIP_CALL_CHECK(SCIPaddCons(linp, cons2));
      SCIP_CALL_CHECK(SCIPreleaseCons(linp, &cons2));
    }
    if (sout_added) {
      vars.pop_back();
      varsLp.pop_back();
      coeff.pop_back();
    }
  }
  //(B) \sum_in >= sout_coeff ==> Sout
  //    == Sout = 0 ==> \sum_in < sout_coeff
  //    == Sout = 0 ==> \sum_in <= sout_idx
  //
  //    SCIP: \sum in - (max - sout_idx)*Sout <= sout_idx
  //         == \sum in -max*Sout + sout_idx*Sout <= sout_idx
  //         Sout = 1: sum in -max <= 0 -- trivial
  //         Sout = 0: \sum_in <= sout_idx <==> \sum_in < sout_coeff
  // As in (A) subtract nt from each side:
  //    FINAL SCIP: \sum unvalued_in - (max-sout_idx)*Sout <= sout_idx - nt
  // We know that sum_in <= max - nf
  //     so Sout = 0 ==> \sum_in < sout_coeff becomes trival if we already
  //     have \sum_in < sout_coeff so max-nf < sout_coeff means constraint
  //     would be trivial and max-nf >= sout_coeff is when constraint is
  //     non-trivial
  if ((tmax - nf) >= sout_coeff && getExUnits(sout) != l_True) {
    rhs = sout_idx - nt;
    // sense = 'L';
    // change for SCIP, if sense is 'L' then the constraint is <=, so we to swap rhs and lhs
    if (getExUnits(sout) == l_Undef) {
      ensure_mapping(var(sout));
      auto temp = ex2in(sout);
      SCIP_VAR* var = SCIPgetVars(mip)[temp];
      vars.push_back(var);
      if (linp) {
        SCIP_VAR* varlp = SCIPgetVars(linp)[temp];
        varsLp.push_back(varlp);
      }
      // vars.push_back(scipex2in(sout));
      coeff.push_back(-(tmax - sout_idx));
    } else {
      assert(getExUnits(sout) == l_False);
    }

    /*cout << "Adding sum defn (B)\n"
         << sout << "[" << sout_coeff << ":" << getExUnits(sout) << ":"
         << summations->get_olit_idx(sout) << "]: ";
    for (size_t i = 0; i < scip_vars.size(); ++i)
      cout << scip_coeff[i] << "*" << in2ex(scip_vars[i]) << " + ";
      cout << sense << " " << rhs << "\n";*/
    if (exact_mode) {
      SCIP_RATIONAL* lhsexact = nullptr;
      SCIP_RATIONAL* rhsexact = nullptr;
      SCIP_CALL_CHECK(SCIPrationalCreate(&lhsexact));
      SCIP_CALL_CHECK(SCIPrationalCreate(&rhsexact));
      SCIPrationalSetNegInfinity(lhsexact);
      SCIPrationalSetReal(rhsexact, rhs);
      SCIP_RATIONAL** coeffexact = nullptr;
      coeffexact = (SCIP_RATIONAL**)malloc(coeff.size() * sizeof(SCIP_RATIONAL*));
      for (size_t i = 0; i < coeff.size(); ++i) {
        SCIP_CALL_CHECK(SCIPrationalCreate(&coeffexact[i]));
        SCIPrationalSetReal(coeffexact[i], coeff[i]);
      }
      SCIP_CONS* cons = nullptr;
      CREATE_EXACT_LINEAR_CONS(mip, &cons, "add_sum_output_defn_exact", vars.size(), vars.data(), coeffexact, lhsexact, rhsexact);
      SCIP_CALL_CHECK(SCIPaddCons(mip, cons));
      SCIP_CALL_CHECK(SCIPreleaseCons(mip, &cons));
      SCIPrationalFree(&lhsexact);
      SCIPrationalFree(&rhsexact);
      for (size_t i = 0; i < coeff.size(); ++i) {
        SCIPrationalFree(&coeffexact[i]);
      }
      free(coeffexact);
    } else {
      SCIP_CONS* cons = nullptr;
      CREATE_LINEAR_CONS(mip, &cons, "add_sum_output_defn", vars.size(),
      vars.data(), coeff.data(), -SCIPinfinity(mip), rhs);
      SCIP_CALL_CHECK(SCIPaddCons(mip, cons));
      SCIP_CALL_CHECK(SCIPreleaseCons(mip, &cons));
    }
    if (linp) {
      SCIP_CONS* cons2 = nullptr;
      CREATE_LINEAR_CONS(linp, &cons2, "add_sum_output_defn", varsLp.size(),
        varsLp.data(), coeff.data(), -SCIPinfinity(linp), rhs);
      SCIP_CALL_CHECK(SCIPaddCons(linp, cons2));
      SCIP_CALL_CHECK(SCIPreleaseCons(linp, &cons2));
    }
  }
  return;
}

bool MaxHS_Iface::Scip_exact::add_mutex_constraint(const SC_mx& mx) {
  if (!solver_valid) return false;

  // the ~encoding lit + all of the soft clause lits must sum to 1
  // If the encoding lit does not exist the soft clause lits must sum to <= 1
  // If a non-core, then the sum condition applies to the negated lits.

  auto mx_lits{mx.soft_clause_lits()};
  bool have_encoding_lit = (mx.encoding_lit() != lit_Undef);
  if (have_encoding_lit) mx_lits.push_back(~mx.encoding_lit());

  if (!mx.is_core())
    for (size_t i = 0; i < mx_lits.size(); i++) mx_lits[i] = ~mx_lits[i];

  // mx_lits must sum to <= 1. simplify if any are one set others to zero
  // if any are zero remove from mx_lits.

  bool oneTrue{false};
  size_t cur_size, examine;
  for (cur_size = examine = 0; examine < mx_lits.size(); examine++) {
    lbool val = getExUnits(mx_lits[examine]);
    if (val == l_True) {
      if (oneTrue) {
        cout << "c ERROR: Scip passed mutex with more than one lit forced to "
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

  if (mx_lits.size() == 0) return true;

  if (oneTrue) {  // force remaining to false
    vector<Lit> forced(1);
    for (size_t i = 0; i < mx_lits.size(); i++) {
      forced[0] = ~mx_lits[i];
      add_clausal_constraint(forced);
    }
    return true;
  }

  // Otherwise add the constraint that the lits sum to 1 or to <= 1

  vector<SCIP_VAR*> vars{};
  vector<SCIP_VAR*> varsLp{};
  vector<SCIP_Real> coeff{};
  int numNeg{0};
  char sense{(have_encoding_lit ? 'E' : 'L')};
  SCIP_Real rhs{1.0};
  // CPXNNZ beg{0};

  // add scip constraint lt1 + lt2 ... ltk = (<=) 1
  for (auto lt : mx_lits) {
    ensure_mapping(lt);
    auto temp = ex2in(lt);
    SCIP_VAR* var = SCIPgetVars(mip)[temp];
    vars.push_back(var);
    if (linp){
      SCIP_VAR* varlp = SCIPgetVars(linp)[temp];
      varsLp.push_back(varlp);
    } 
    // vars.push_back(scipex2in(lt));
    if (bvars.isCore(lt) || (!bvars.isBvar(lt) && !sign(lt)))
      coeff.push_back(1.0);
    else {
      coeff.push_back(-1.0);
      numNeg++;
    }
  }

  rhs -= numNeg;
  if (exact_mode) {
    SCIP_RATIONAL* lhsexact = nullptr;
    SCIP_RATIONAL* rhsexact = nullptr;
    SCIP_CALL_CHECK(SCIPrationalCreate(&lhsexact));
    SCIP_CALL_CHECK(SCIPrationalCreate(&rhsexact));
    if (!have_encoding_lit)
      SCIPrationalSetNegInfinity(lhsexact);
    else
      SCIPrationalSetReal(lhsexact, rhs);
    SCIPrationalSetReal(rhsexact, rhs);
    SCIP_RATIONAL** coeffexact = nullptr;
    coeffexact = (SCIP_RATIONAL**)malloc(coeff.size() * sizeof(SCIP_RATIONAL*));
    for (size_t i = 0; i < coeff.size(); ++i) {
      SCIP_CALL_CHECK(SCIPrationalCreate(&coeffexact[i]));
      SCIPrationalSetReal(coeffexact[i], coeff[i]);
    }
    SCIP_CONS* cons = nullptr;
    CREATE_EXACT_LINEAR_CONS(mip, &cons, "add_mutex_constraint_exact", vars.size(), vars.data(), coeffexact, lhsexact, rhsexact);
    SCIP_CALL_CHECK(SCIPaddCons(mip, cons));
    SCIP_CALL_CHECK(SCIPreleaseCons(mip, &cons));
    SCIPrationalFree(&lhsexact);
    SCIPrationalFree(&rhsexact);
    for (size_t i = 0; i < coeff.size(); ++i) {
      SCIPrationalFree(&coeffexact[i]);
    }
    free(coeffexact);
  } else {
    SCIP_CONS* cons = nullptr;
    if (!have_encoding_lit)
      CREATE_LINEAR_CONS(mip, &cons, "add_mutex_constraint", vars.size(),
        vars.data(), coeff.data(), -SCIPinfinity(mip), rhs);
    else
      CREATE_LINEAR_CONS(mip, &cons, "add_mutex_constraint", vars.size(),
        vars.data(), coeff.data(), rhs, rhs);
    SCIP_CALL_CHECK(SCIPaddCons(mip, cons));
    SCIP_CALL_CHECK(SCIPreleaseCons(mip, &cons));
  }
  if (linp) {
    SCIP_CONS* cons2 = nullptr;
    if (!have_encoding_lit)
      CREATE_LINEAR_CONS(linp, &cons2, "add_mutex_constraint", varsLp.size(),
        varsLp.data(), coeff.data(), -SCIPinfinity(linp), rhs);
    else
      CREATE_LINEAR_CONS(linp, &cons2, "add_mutex_constraint", varsLp.size(),
        varsLp.data(), coeff.data(), rhs, rhs);
    SCIP_CALL_CHECK(SCIPaddCons(linp, cons2));
    SCIP_CALL_CHECK(SCIPreleaseCons(linp, &cons2));
  }
  return true;
}

bool MaxHS_Iface::Scip_exact::add_sum_constraint(vector<Lit>& sc_lits, int64_t k) {
  if (!solver_valid) return false;

  // all of the soft clause lits must sum to k, if is_exact = 'e'
  int sk = sc_lits.size() - k;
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
        cout << "c ERROR: Scip passed sumcons with more than k lits forced to "
                "be true\n";
        return false;
      }
      k--;  // decrease size of k
      // check for exact cases
      if (k == 0 && (exact == 'E') || (exact == 'L')) { k_True = true; }
    } else if (val == l_False) {
      sk--;
      if (sk == 0) { sk_False = true; }
      continue;
    } else
      // keep the lit.
      sc_lits[cur_size++] = sc_lits[examine];
  }
  sc_lits.resize(cur_size);

  if (sc_lits.size() == 0)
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
    for (size_t i = 0; i < sc_lits.size(); i++) {
      forced[0] = sc_lits[i];
      add_clausal_constraint(forced);
    }
    return true;
  }

  // Otherwise add the constraint that the lits sum to >=k

  vector<SCIP_VAR*> vars{};
  vector<SCIP_VAR*> varsLp{};
  vector<SCIP_Real> coeff{};
  int numNeg{0};
  // char sense{'G'};
  char sense{exact};
  SCIP_Real rhs{static_cast<double>(k)};  // rhs = k?
  // CPXNNZ beg{0};
  // std::cout << "a sc_lits:\n";
  // add scip constraint lt1 + lt2 ... ltk = (<=) 1
  for (auto lt : sc_lits) {
    // std::cout << lt << " ";
    ensure_mapping(lt);
    auto temp = ex2in(lt);
    SCIP_VAR* var = SCIPgetVars(mip)[temp];
    vars.push_back(var);
    if (linp) {
      SCIP_VAR* varlp = SCIPgetVars(linp)[temp];
      varsLp.push_back(varlp);
    } 
    // vars.push_back(scipex2in(lt));
    if (bvars.isCore(lt) || (!bvars.isBvar(lt) && !sign(lt)))
      coeff.push_back(1.0);
    else {
      // cout<< "neg coeff: "  << lt << "\n";
      coeff.push_back(-1.0);
      numNeg++;
    }
  }
  // std::cout<< "\n";
  rhs -= numNeg;

  /*std::cout << "scip_vars: ";
  for (int l:scip_vars){
    std::cout << "[" <<l << ", " << in2ex(l) << "]";
    }
    std::cout<< "\n";*/
  sort(vars.begin(), vars.end());
  sort(varsLp.begin(), varsLp.end());
  for (size_t i = 0; i < vars.size() - 1; i++)
    if (vars[i] == vars[i + 1])
      cout << "ERROR: trying to add duplicate: " << scipin2ex(vars[i])
           << "\n";
  cout << "scip vars.size(): " << vars.size()
       << " scip coeff.size(): " << coeff.size() << "\n";
  cout << "A| rhs: " << rhs << " numNeg: " << numNeg << " sense: " << sense
       << "\n";
  if (exact_mode) {
    SCIP_RATIONAL* lhsexact = nullptr;
    SCIP_RATIONAL* rhsexact = nullptr;
    SCIP_CALL_CHECK(SCIPrationalCreate(&lhsexact));
    SCIP_CALL_CHECK(SCIPrationalCreate(&rhsexact));
    if (exact == 'E')
      SCIPrationalSetNegInfinity(lhsexact);
    else
      SCIPrationalSetReal(lhsexact, rhs);
    SCIPrationalSetReal(rhsexact, rhs);
    SCIP_RATIONAL** coeffexact = nullptr;
    coeffexact = (SCIP_RATIONAL**)malloc(coeff.size() * sizeof(SCIP_RATIONAL*));
    for (size_t i = 0; i < coeff.size(); ++i) {
      SCIP_CALL_CHECK(SCIPrationalCreate(&coeffexact[i]));
      SCIPrationalSetReal(coeffexact[i], coeff[i]);
    }
    SCIP_CONS* cons = nullptr;
    CREATE_EXACT_LINEAR_CONS(mip, &cons, "add_sum_constraint_exact", vars.size(), vars.data(), coeffexact, lhsexact, rhsexact);
    SCIP_CALL_CHECK(SCIPaddCons(mip, cons));
    SCIP_CALL_CHECK(SCIPreleaseCons(mip, &cons));
    SCIPrationalFree(&lhsexact);
    SCIPrationalFree(&rhsexact);
    for (size_t i = 0; i < coeff.size(); ++i) {
      SCIPrationalFree(&coeffexact[i]);
    }
    free(coeffexact);
  } else {
    SCIP_CONS* cons = nullptr;
    if (exact == 'E') {
      CREATE_LINEAR_CONS(mip, &cons, "add_sum_constraint", vars.size(),
        vars.data(), coeff.data(), rhs, rhs);
    } else {
      CREATE_LINEAR_CONS(mip, &cons, "add_sum_constraint", vars.size(),
        vars.data(), coeff.data(), -SCIPinfinity(mip), rhs);
    }
    SCIP_CALL_CHECK(SCIPaddCons(mip, cons));
    SCIP_CALL_CHECK(SCIPreleaseCons(mip, &cons));
  }
  if (linp) {
    SCIP_CONS* cons2 = nullptr;
    if (exact == 'E') {
      CREATE_LINEAR_CONS(linp, &cons2, "add_sum_constraint", varsLp.size(),
        varsLp.data(), coeff.data(), rhs, rhs);
    } else {
      CREATE_LINEAR_CONS(linp, &cons2, "add_sum_constraint", varsLp.size(),
        varsLp.data(), coeff.data(), -SCIPinfinity(linp), rhs);
    }
    SCIP_CALL_CHECK(SCIPaddCons(linp, cons2));
    SCIP_CALL_CHECK(SCIPreleaseCons(linp, &cons2));
  }
  return true;
}

/* Callbacks */


SCIP_DECL_EVENTEXEC(stopLessThanUBCallBack) {
  // Use info callback ensure use of dynamic search.
  // Abort early if we found incumbent with cost < UB.
  // or if we found incmbent with cost == LB (then incumbent is optimal).
  assert(scip != nullptr);
  assert(event != nullptr);

  struct CBInfo* info = (struct CBInfo*)eventdata;
  assert(info != NULL);

  int status{0};
  double objval{std::numeric_limits<double>::max()};

  SCIP_Bool has_incumbent = (SCIPgetBestSol(scip) != NULL);
  if (has_incumbent) {
    SCIP_SOL* sol = SCIPgetBestSol(scip);
    objval = SCIPgetSolOrigObj(scip, sol);
    // info->LB should be a true lower bound on the cost of this model.
    //  if we found a solution within our tolerance, we can stop declaring this
    //  solution to be "optimal" (within tolerance).
    if (fabs(objval - info->LB) <= info->absGap) {
      // printf("c SCIP Terminating early on found incumbent achieving
      // optimum\n");
      info->found_opt = true;
      SCIP_CALL_CHECK(SCIPinterruptSolve(scip));
      return SCIP_OKAY;
    }
    double scip_current_ticks = SCIPgetSolvingTime(scip);
    if ((scip_current_ticks - info->optimizer_start_ticks) >=
            params.optimizer_min_ticks && info->UB - objval > info->absGap) {
      cout << "c Scip found better incumbent than UB ("
           << objval << " < " << info->UB << ")\n";
      info->found_better_soln = true;
      SCIP_CALL_CHECK(SCIPinterruptSolve(scip));
      return SCIP_OKAY;
    }
  }
  return SCIP_OKAY;
}


SCIP_DECL_EVENTEXEC(stopLessThanEqualUBCallBack) {
  // Use info callback ensure use of dynamic search.
  // Abort early if we found incumbent with cost < UB.
  // or if we found incmbent with cost == LB (then incumbent is optimal).
  assert(scip != nullptr);
  assert(event != nullptr);

  struct CBInfo* info = (struct CBInfo*)eventdata;
  assert(info != NULL);

  int status{0};
  double objval{std::numeric_limits<double>::max()};

  SCIP_Bool has_incumbent = (SCIPgetBestSol(scip) != NULL);
  if (has_incumbent) {
    SCIP_SOL* sol = SCIPgetBestSol(scip);
    objval = SCIPgetSolOrigObj(scip, sol);
    // info->LB should be a true lower bound on the cost of this model.
    //  if we found a solution within our tolerance, we can stop declaring this
    //  solution to be "optimal" (within tolerance).
    if (fabs(objval - info->LB) <= info->absGap) {
      // printf("c SCIP Terminating early on found incumbent achieving
      // optimum\n");
      info->found_opt = true;
      SCIP_CALL_CHECK(SCIPinterruptSolve(scip));
      return SCIP_OKAY;
    }
    if (info->UB - objval >= info->absGap) {
      cout << "c Scip found incumbent of equal or better value than UB ("
           << objval << " < " << info->UB << ")\n";
      info->found_better_soln = true;
      SCIP_CALL_CHECK(SCIPinterruptSolve(scip));
      return SCIP_OKAY;
    }
  }
  return SCIP_OKAY;
}


std::pair<Weight, Optimizer_soln_status> MaxHS_Iface::Scip_exact::solve_(
    vector<Lit>& solution, double UB, double timeLimit,
    Optimizer_callback_type callback_type) {
  // return a setting of all bvariables and lower bound on scip model
  // as function value.
  // 1. Return solution cost of best solution found as the Weight
  //    and the soln status.
  // 2. Will try to return solution of cost < UB.

  int status;
  // The allowed timelimit for cplex is smaller than for scip
  // timeLimit = (timeLimit < 0) ? 1e+75 : timeLimit;
  timeLimit = (timeLimit < 0) ? 1e+20 : timeLimit;
  if (timeLimit < 1e+75)
    log(1, "c Scip solve using timeout of ", timeLimit, '\n');

  SCIP_CALL_CHECK(SCIPsetRealParam(mip, "limits/time", timeLimit));
  if (linp) SCIP_CALL_CHECK(SCIPsetRealParam(linp, "limits/time", timeLimit));

  solution.clear();

  // if (params.optimizer_write_model) writeScipModel();


  double optimizer_start_ticks{};
  SCIP_CLOCK* scip_clock_mip{};
  SCIP_CLOCK* scip_clock_linp{};
  SCIP_CALL_CHECK(SCIPcreateClock(mip, &scip_clock_mip));

  SCIP_CALL_CHECK(SCIPstartClock(mip, scip_clock_mip));

  struct CBInfo* myloginfo = (struct CBInfo*)malloc(sizeof(struct CBInfo));
  // CBInfo myloginfo{LB, UB, absGap, optimizer_start_ticks,scip_clock_mip, scip_clock_linp, false, false};
  myloginfo->LB = LB;
  myloginfo->UB = UB;
  myloginfo->absGap = absGap;
  myloginfo->optimizer_start_ticks = SCIPgetSolvingTime(mip);
  myloginfo->found_opt = false;
  myloginfo->found_better_soln = false;

  SCIP_EVENTHDLR* eventhdlr = NULL;
  if (callback_type != Optimizer_callback_type::no_callback) {
    eventhdlr = SCIPfindEventhdlr(mip, callback_type == Optimizer_callback_type::stop_less_than_ub 
                                          ? "stop_less_than_ub" 
                                          : "stop_less_than_equal_ub");
    if (eventhdlr == NULL) {
      if (callback_type == Optimizer_callback_type::stop_less_than_ub) {
        SCIP_CALL_CHECK(SCIPincludeEventhdlrBasic(mip, &eventhdlr, "stop_less_than_ub", "EVENT_DESC", stopLessThanUBCallBack, NULL));
      } else if (callback_type == Optimizer_callback_type::stop_less_than_equal_ub) {
        SCIP_CALL_CHECK(SCIPincludeEventhdlrBasic(mip, &eventhdlr, "stop_less_than_equal_ub", "EVENT_DESC", stopLessThanEqualUBCallBack, NULL));
      }
    }
    SCIP_CALL_CHECK(SCIPtransformProb(mip));
    if (eventhdlr != NULL) {
      SCIP_CALL_CHECK(SCIPcatchEvent(mip, SCIP_EVENTTYPE_BESTSOLFOUND, eventhdlr, (SCIP_EVENTDATA*)myloginfo, NULL));
    }
  }

  SCIP_CALL_CHECK(SCIPsolve(mip));

  if (callback_type != Optimizer_callback_type::no_callback) {
    SCIP_CALL_CHECK(SCIPdropEvent(mip, SCIP_EVENTTYPE_BESTSOLFOUND, eventhdlr, (SCIP_EVENTDATA*)myloginfo, -1));
  }
  if (!myloginfo->found_opt && !myloginfo->found_better_soln) {
    SCIP_STATUS scip_status = SCIPgetStatus(mip);
    if (scip_status == SCIP_STATUS_OPTIMAL || scip_status == SCIP_STATUS_SOLLIMIT) {
      myloginfo->found_opt = true;
    } else if (scip_status == SCIP_STATUS_BESTSOLLIMIT) {
      myloginfo->found_better_soln = true;
    } else {
      free(myloginfo);
      return getSolution(solution, false);
    }
  }
  if (callback_type != Optimizer_callback_type::no_callback) {
    if (myloginfo->found_opt) {
      // Need to free myloginfo before returning. 
      free(myloginfo);
      log(1, "c callback found optimal: ", wt_fmt(LB), "\n");
      return getSolution(solution, true);
    }
    if (myloginfo->found_better_soln) {
      // Need to free myloginfo before returning. 
      free(myloginfo);
      log(1, "c callback found incumbent with better cost: ", wt_fmt(UB), "\n");
      return getSolution(solution, false);
    }
  }
  free(myloginfo);
  SCIP_CALL_CHECK(SCIPfreeTransform(mip));
  return {-1, Optimizer_soln_status::no_solution};
  // return {-1, Optimizer_soln_status::error};
}

Weight MaxHS_Iface::Scip_exact::solve_lp_relaxation_(vector<double>& solution,
                                   vector<double>& reduced_costs,
                                   vector<Var>& scip_vars) {
  /* Unlike other solvers lp_relaxation returns the lp optimal value
     of all scip variables---not just the bvars */

  if (!linp) return -1.0;

  // int status{0};
  double objval{-1.0};
  int nvars = SCIPgetNVars(linp);
  if (nvars <= 0) return -1.0;

  solution.clear();
  reduced_costs.clear();
  solution.resize(nvars, 0.0);
  reduced_costs.resize(nvars, 0.0);

  SCIP_CALL_CHECK(SCIPsolve(linp));

  
  SCIP_STATUS status = SCIPgetStatus(linp);
  if (status != SCIP_STATUS_OPTIMAL && status != SCIP_STATUS_SOLLIMIT) {
    cout << "c WARNING. SCIP status = " << status << "\n";
  } else {
    objval = SCIPgetPrimalbound(linp);
    double lp_objval = SCIPgetLPObjval(linp);
    // Make sure the primal bound is equal to the LP objective value
    if (objval != lp_objval) {
      SCIP_CALL_CHECK(SCIPfreeTransform(linp));
      return -1.0;
    }
    // cout << "c SCIP linp primal bound = " << objval << "\n";
    SCIP_SOL* sol = SCIPgetBestSol(linp);
    if (sol != nullptr) {
      for (int i = 0; i < nvars; ++i) {
        solution[i] = SCIPgetSolVal(linp, sol, SCIPgetVars(linp)[i]);
        reduced_costs[i] = SCIPgetVarRedcost(linp, SCIPgetVars(linp)[i]);
      }
    }
    scip_vars.clear();
    for (int i = 0; i < nvars; i++) scip_vars.push_back(in2ex(i));
  }
  SCIP_CALL_CHECK(SCIPfreeTransform(linp));
  return objval;
}

// void Scip::writeScipModel() {
//   // write out the scip models for debugging
//   auto fn_start = params.instance_file_name.find_last_of('/');
//   std::string fname = "mip_" + params.instance_file_name.substr(fn_start + 1) +
//       std::to_string(numSolves) + ".mps";
//   int status{};
//   if (status = CPXXwriteprob(env, mip, fname.c_str(), nullptr))
//     processError(status, false, "Could not write MIPS model");
// }

void MaxHS_Iface::Scip_exact::useBestModelStart(SCIP* this_mip) {
  // use the current upper bound model as a mip start in the passed problem

  // clear old starts
  /*if (CPXXgetnummipstarts(env, this_mip) > 0) {
    if (int status = CPXXdelmipstarts(env, this_mip, 0,
                                      CPXXgetnummipstarts(env, this_mip) - 1))
      processError(status, false, "SCIP Failed to Delete MIP Starts");
    }*/
  vector<SCIP_VAR*> scip_vars{};
  vector<double> scip_vals{};
  // CPXNNZ beg{0};
  int effort{1};

  for (size_t sftCls = 0; sftCls < bvars.n_bvars(); sftCls++) {
    auto ci = ex2in(bvars.varOfCls(sftCls));
    if (ci != var_Undef) {
      SCIP_VAR* var = SCIPgetVars(this_mip)[ci];
      scip_vars.push_back(var);
      double val = (ubModelSofts[sftCls] == l_True) ? 0.0 : 1.0;
      scip_vals.push_back(val);
    }
  }
  for (size_t v = 0; v < bvars.n_ovars(); v++)
    if (!bvars.isBvar(v)) {
      auto ci = ex2in(v);
      if (ci != var_Undef) {
        SCIP_VAR* var = SCIPgetVars(this_mip)[ci];
        scip_vars.push_back(var);
        double val = (ubModel[v] == l_True) ? 1.0 : 0.0;
        scip_vals.push_back(val);
      }
    }

  if (!scip_vars.empty()) {
    SCIP_SOL* sol;
    SCIPcreateSol(this_mip, &sol, NULL);
    SCIP_CALL_CHECK(SCIPsetSolVals(this_mip, sol, scip_vars.size(), scip_vars.data(), scip_vals.data()));
    SCIP_Bool feasible = FALSE;
    SCIP_CALL_CHECK(SCIPtrySol(this_mip, sol, FALSE, TRUE, TRUE, TRUE, TRUE, &feasible));
    SCIP_CALL_CHECK(SCIPfreeSol(this_mip, &sol));
  }
}

std::pair<Weight, Optimizer_soln_status> MaxHS_Iface::Scip_exact::getSolution(vector<Lit>& solution,
                                                        bool optimal) {
  // Return incumbent in solution and lower bound on objective value
  // as function value If passed bool "optimal" is true then scip
  // found optimal solution to its current model. Note this function
  // is called only if a solution was found (optimal or feasible).

  double objval{};
  int status;
  objval = SCIPgetPrimalbound(mip);
  if (optimal) {
    if (objval > LB) LB = objval;
  } else {
    // set LB to current lower bound. Int weights ==> can round up.
    double bstobjval{};
    bstobjval = SCIPgetDualbound(mip);
    // processError(status, false, "Problem getting mip best objective value");


    if (bstobjval > LB) LB = bstobjval;
  }

  // cout << "Updated LB = " << LB << "\n";

  // int nvars = SCIPgetNVars(mip);
  int nvars = SCIPgetNOrigVars(mip);
  int nvarssol = SCIPgetNVars(mip);
  vector<double> vals(nvars, 0.0);

  SCIP_VAR** vars = SCIPgetOrigVars(mip);
  SCIP_SOL* sol = SCIPgetBestSol(mip);
  // Check if solution is actually optimal as reported by SCIP
  SCIP_Bool is_feasible = FALSE;
  SCIP_RETCODE ret = SCIPcheckSol(mip, sol, FALSE, TRUE, TRUE, TRUE, TRUE, &is_feasible);
  if (nvars > 0) {
    // SCIP_VAR** vars = SCIPgetVars(mip);
    for (int i = 0; i < nvars; ++i) {
      vals[i] = SCIPgetSolVal(mip, sol, vars[i]);
    }
  }

  for (size_t iv = 0; iv < vals.size(); ++iv) {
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
        SCIP_CALL_CHECK(SCIPfreeTransform(mip));
        solution.clear();
        return {-1, Optimizer_soln_status::no_solution};
      }
    } else if (bvars.isBvar(ev))
      solution.push_back(bvars.nonCoreLit(ev));
  }
  SCIP_CALL_CHECK(SCIPfreeTransform(mip));
  return {LB,
          (optimal ? Optimizer_soln_status::optimal : Optimizer_soln_status::feasible)};
}

int MaxHS_Iface::Scip_exact::populate(double timeLimit, double gap) {
  int status;
  // The allowed timelimit for scip is smaller than for scip
  // timeLimit = (timeLimit < 0) ? 1e+75 : timeLimit;
  timeLimit = (timeLimit < 0) ? 1e+20 : timeLimit;
  SCIP_CALL_CHECK(SCIPsetRealParam(mip, "limits/time", timeLimit));
  // SCIP_CALL_CHECK(SCIPsetRealParam(linp, "limits/time", timeLimit));

  SCIP_CALL_CHECK(SCIPsetRealParam(mip, "limits/absgap", gap));

  SCIP_CALL_CHECK( SCIPsetIntParam(mip, "limits/solutions", params.optimizer_pop_nsoln) );

  SCIP_CALL_CHECK(SCIPtransformProb(mip));
  // Solve the problem
  SCIP_CALL_CHECK(SCIPsolve(mip));
  SCIP_CALL_CHECK(SCIPresetParam(mip, "limits/solutions"));

  SCIP_CALL_CHECK(SCIPsetRealParam(mip, "limits/absgap", 0.0));

  // Get the number of solutions in the solution pool
  int nsolns = SCIPgetNSols(mip);
  // int nsolns = SCIPgetNSols(linp);
  if (nsolns == 0) {
      std::cout << "c Tried populate but SCIP found no solutions\n";
  }
  SCIP_CALL_CHECK(SCIPfreeTransform(mip));
  return nsolns;
}

void MaxHS_Iface::Scip_exact::getPopulatedSolution(int i, vector<Lit>& solution) {
  int nvars = SCIPgetNVars(mip);
  int nsolns = SCIPgetNSols(mip);
  vector<double> vals(nvars, 0.0);
  solution.clear();

  if (nvars > 0 && nsolns > i) {
    SCIP_SOL** sols = SCIPgetSols(mip);
    SCIP_SOL* sol = sols[i];

    SCIP_VAR** vars = SCIPgetVars(mip);
    for (int j = 0; j < nvars; ++j) {
        vals[j] = SCIPgetSolVal(mip, sol, vars[j]);
    }

    for (size_t sftCls = 0; sftCls < bvars.n_bvars(); sftCls++) {
        auto ci = ex2in(bvars.varOfCls(sftCls));
        if (ci == var_Undef) {
            solution.push_back(~bvars.litOfCls(sftCls));
        } else {
            auto val = vals[ci];
            if (val > 0.99) {
                solution.push_back(bvars.litOfCls(sftCls));
            } else if (val < 0.01) {
                solution.push_back(~bvars.litOfCls(sftCls));
            } else {  // found unset value
                solution.clear();
                return;
            }
        }
    }
  }
}


void MaxHS_Iface::Scip_exact::resetScip() {
  SCIP_CALL_CHECK(SCIPfreeTransform(mip));
  if (linp) SCIP_CALL_CHECK(SCIPfreeTransform(linp));

  init_env();
}

